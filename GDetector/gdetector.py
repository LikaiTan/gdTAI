"""Standalone, CPU-safe inference core for frozen GDetector V4.6.

This module decouples GDetector V4.6 scoring from GPU training scripts (`cupy`)
and legacy V2 pickle loaders while preserving bit-exact feature composition,
Platt calibration, CD4/Treg program exclusions, and frozen threshold behavior.
"""

from __future__ import annotations

from dataclasses import dataclass
import hashlib
import json
from pathlib import Path
from typing import Any, Callable, Mapping, Sequence

import numpy as np


def sha256_file(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


CONTRACT_SHA256 = "68e95ba8aae735a7da501b33d7dd90e2ae6f2ae85f49581d3e83d62a3073a464"
MODEL_ARTIFACTS: dict[str, str] = {
    "stage1_model": "stage1_t_lineage_gate.ubj",
    "stage2_model": "stage2_gdt_classifier.ubj",
    "platt_calibration": "platt_calibration.json",
}

# Canonical slash-free spellings used by the frozen V4.6 feature contract.
SHARED_TRAV_DV_ALIASES: dict[str, str] = {
    "TRAV14/DV4": "TRAV14DV4",
    "TRAV23/DV6": "TRAV23DV6",
    "TRAV29/DV5": "TRAV29DV5",
    "TRAV36/DV7": "TRAV36DV7",
    "TRAV38-2/DV8": "TRAV38-2DV8",
}

# Exact frozen exclusion rules from model_contract.json (used when rules=None).
DEFAULT_EXCLUSION_RULES: dict[str, dict[str, Any]] = {
    "cd4_helper": {
        "marker": "CD4",
        "support_genes": ["IL7R", "CCR7", "SELL", "LTB", "MAL"],
        "support_detected_min": 2,
        "program_genes": ["CD4", "IL7R", "CCR7", "SELL", "LTB", "MAL"],
        "program_mean_min": 0.5,
    },
    "treg": {
        "marker": "FOXP3",
        "support_genes": ["IL2RA", "CTLA4", "TIGIT"],
        "support_detected_min": 1,
        "program_genes": ["FOXP3", "IL2RA", "CTLA4", "TIGIT"],
        "program_mean_min": 0.5,
    },
}

_DROPPED_SYMMETRIC_GAMMA_FEATURES = frozenset({
    "eng_TRGC_TRGV_joint",
    "eng_gd_receptor_sum",
    "eng_gd_minus_ab_receptor_sum",
})

# Theoretical maximum of log1p(CP10k) is log1p(10000) ~= 9.21044.
# Allow generous headroom for slightly different target sums while still catching raw counts.
MAX_PLAUSIBLE_LOG1P_CP10K = 15.0


@dataclass(frozen=True)
class PlattCalibration:
    """Sigmoid calibration mapping raw XGBoost probabilities to calibrated probabilities."""

    coefficient: float
    intercept: float

    @classmethod
    def from_dict(cls, payload: Mapping[str, Any]) -> "PlattCalibration":
        return cls(
            coefficient=float(payload["coefficient"]),
            intercept=float(payload["intercept"]),
        )

    def apply(self, raw_probability: np.ndarray) -> np.ndarray:
        clipped = np.clip(np.asarray(raw_probability, dtype=np.float64), 1e-7, 1.0 - 1e-7)
        logit = np.log(clipped / (1.0 - clipped))
        linear = np.clip(self.coefficient * logit + self.intercept, -40.0, 40.0)
        return (1.0 / (1.0 + np.exp(-linear))).astype(np.float32)

    def as_dict(self) -> dict[str, float]:
        return {"coefficient": self.coefficient, "intercept": self.intercept}


@dataclass(frozen=True)
class GDetectorBundle:
    """Hash-verified frozen GDetector V4.6 models, calibrators, and contract."""

    contract: dict[str, Any]
    stage1_model: Any
    stage2_model: Any
    stage1_calibration: PlattCalibration
    stage2_calibration: PlattCalibration
    architecture: str = "conditional_gamma"

    @property
    def required_genes(self) -> list[str]:
        return sorted(
            set(self.contract["stage1_feature_names"])
            | set(self.contract["stage2_base_feature_names"])
        )

    @property
    def stage1_threshold(self) -> float:
        return float(self.contract["stage1_threshold"])

    @property
    def highest_f1_threshold(self) -> float:
        return float(self.contract["operating_modes"]["highest_f1"]["threshold"])

    @property
    def high_purity_threshold(self) -> float:
        return float(self.contract["operating_modes"]["high_purity"]["threshold"])

    @property
    def exclusion_rules(self) -> dict[str, dict[str, Any]]:
        return self.contract.get("frozen_cd4_treg_exclusions", DEFAULT_EXCLUSION_RULES)


@dataclass(frozen=True)
class PredictionBatch:
    """Per-cell outputs produced by frozen GDetector V4.6."""

    score: np.ndarray
    stage1_probability: np.ndarray
    stage2_probability: np.ndarray
    highest_f1: np.ndarray
    high_purity: np.ndarray
    cd4_treg_excluded: np.ndarray


def calibration_from(payload: Mapping[str, Any]) -> PlattCalibration:
    """Backwards-compatible alias for `PlattCalibration.from_dict`."""
    return PlattCalibration.from_dict(payload)


def extract_columns(
    expression: np.ndarray,
    gene_to_col: Mapping[str, int],
    genes: Sequence[str],
) -> np.ndarray:
    """Extract ordered gene columns as float32 using explicit column indices."""
    missing = [gene for gene in genes if gene not in gene_to_col]
    if missing:
        raise KeyError(f"Missing required genes in expression matrix: {missing}")
    indices = [gene_to_col[gene] for gene in genes]
    return np.asarray(expression[:, indices], dtype=np.float32)


def _aggregate(values: np.ndarray, indexes: Sequence[int], operation: str) -> np.ndarray:
    if not indexes:
        return np.zeros(len(values), dtype=np.float32)
    block = values[:, indexes]
    if operation == "max":
        return np.max(block, axis=1).astype(np.float32)
    if operation == "sum":
        return np.sum(block, axis=1, dtype=np.float32)
    if operation == "count":
        return np.sum(block > 0, axis=1, dtype=np.float32)
    raise ValueError(f"Unsupported aggregation operation: {operation!r}")


def compose_stage2_symmetric(
    values: np.ndarray,
    names: Sequence[str],
) -> tuple[np.ndarray, list[str]]:
    """Build the full symmetric Stage-2 feature matrix (base + receptor aggregates)."""
    base = np.asarray(values, dtype=np.float32)
    name_list = [str(gene) for gene in names]
    lookup = {gene: idx for idx, gene in enumerate(name_list)}
    if "TRDC" not in lookup or "TRAC" not in lookup:
        raise KeyError("Stage-2 base features must include both TRDC and TRAC")

    groups: dict[str, list[int]] = {
        "TRDV_dedicated": [i for i, g in enumerate(name_list) if g.startswith("TRDV")],
        "TRDV_all": [
            i for i, g in enumerate(name_list)
            if g.startswith("TRDV") or (g.startswith("TRAV") and "DV" in g)
        ],
        "TRDJ": [i for i, g in enumerate(name_list) if g.startswith("TRDJ")],
        "TRGV": [i for i, g in enumerate(name_list) if g.startswith("TRGV")],
        "TRGC": [i for i, g in enumerate(name_list) if g.startswith("TRGC")],
        "TRAV_alpha": [
            i for i, g in enumerate(name_list)
            if g.startswith("TRAV") and "DV" not in g
        ],
        "TRAJ": [i for i, g in enumerate(name_list) if g.startswith("TRAJ")],
        "TRBV": [i for i, g in enumerate(name_list) if g.startswith("TRBV")],
        "TRBJ": [i for i, g in enumerate(name_list) if g.startswith("TRBJ")],
        "TRBC": [i for i, g in enumerate(name_list) if g.startswith("TRBC")],
    }

    engineered: list[np.ndarray] = []
    engineered_names: list[str] = []

    def add(feature_name: str, vector: np.ndarray) -> None:
        engineered_names.append(feature_name)
        engineered.append(np.asarray(vector, dtype=np.float32))

    trdc = base[:, lookup["TRDC"]]
    trac = base[:, lookup["TRAC"]]
    add("eng_TRDC_detected", trdc > 0)
    add("eng_TRAC_detected", trac > 0)

    cached: dict[tuple[str, str], np.ndarray] = {}
    for group_name, indexes in groups.items():
        for operation in ("max", "sum", "count"):
            stat = _aggregate(base, indexes, operation)
            cached[(group_name, operation)] = stat
            add(f"eng_{group_name}_{operation}", stat)

    add("eng_TRDV_dedicated_detected", cached[("TRDV_dedicated", "max")] > 0)
    add("eng_TRDV_all_detected", cached[("TRDV_all", "max")] > 0)
    add("eng_TRGV_detected", cached[("TRGV", "max")] > 0)
    add("eng_TRDC_TRDV_joint", np.minimum(trdc, cached[("TRDV_all", "max")]))
    add("eng_TRGC_TRGV_joint", np.minimum(cached[("TRGC", "max")], cached[("TRGV", "max")]))

    gd_sum = (
        trdc
        + cached[("TRDV_all", "sum")]
        + cached[("TRDJ", "sum")]
        + cached[("TRGC", "sum")]
        + cached[("TRGV", "sum")]
    )
    ab_v_sum = cached[("TRAV_alpha", "sum")] + cached[("TRBV", "sum")]
    ab_j_sum = cached[("TRAJ", "sum")] + cached[("TRBJ", "sum")]
    ab_constant_sum = trac + cached[("TRBC", "sum")]

    add("eng_gd_receptor_sum", gd_sum)
    add("eng_ab_v_sum", ab_v_sum)
    add("eng_ab_j_sum", ab_j_sum)
    add("eng_ab_constant_sum", ab_constant_sum)
    add("eng_gd_minus_ab_receptor_sum", gd_sum - ab_v_sum - ab_j_sum - ab_constant_sum)

    output = np.column_stack([base, *engineered]).astype(np.float32)
    return output, name_list + engineered_names


def compose_stage2_features(
    values: np.ndarray,
    names: Sequence[str],
    architecture: str = "conditional_gamma",
) -> tuple[np.ndarray, list[str]]:
    """Build Stage-2 effective features for `full_symmetric`, `delta_dominant`, or `conditional_gamma`.

    In `conditional_gamma` (frozen V4.6), the 13 standalone TRG genes are withheld
    as individual columns and only enter through summaries gated on delta-chain RNA
    (`max(TRDC, TRDV_all_max) > 0`).
    """
    full, full_names = compose_stage2_symmetric(values, names)
    if architecture == "full_symmetric":
        return full, full_names
    if architecture not in {"delta_dominant", "conditional_gamma"}:
        raise ValueError(f"Unknown V4.6 Stage-2 architecture: {architecture!r}")

    lookup = {name: idx for idx, name in enumerate(full_names)}
    keep_indexes = [
        idx
        for idx, name in enumerate(full_names)
        if not (
            (not name.startswith("eng_") and name.startswith("TRG"))
            or name.startswith(("eng_TRGV", "eng_TRGC"))
            or name in _DROPPED_SYMMETRIC_GAMMA_FEATURES
        )
    ]
    kept_names = [full_names[idx] for idx in keep_indexes]

    name_list = [str(gene) for gene in names]
    trdc = np.asarray(values[:, name_list.index("TRDC")], dtype=np.float32)
    delta_sum = trdc + full[:, lookup["eng_TRDV_all_sum"]] + full[:, lookup["eng_TRDJ_sum"]]
    ab_sum = (
        full[:, lookup["eng_ab_v_sum"]]
        + full[:, lookup["eng_ab_j_sum"]]
        + full[:, lookup["eng_ab_constant_sum"]]
    )

    extra_cols: list[np.ndarray] = [delta_sum, delta_sum - ab_sum]
    extra_names: list[str] = ["eng_delta_receptor_sum", "eng_delta_minus_ab_receptor_sum"]

    if architecture == "conditional_gamma":
        delta_support = np.maximum(trdc, full[:, lookup["eng_TRDV_all_max"]])
        gamma_max = np.maximum(full[:, lookup["eng_TRGV_max"]], full[:, lookup["eng_TRGC_max"]])
        gamma_sum = full[:, lookup["eng_TRGV_sum"]] + full[:, lookup["eng_TRGC_sum"]]
        conditional_max = np.minimum(gamma_max, delta_support)
        conditional_sum = gamma_sum * (delta_support > 0)
        extra_cols.extend([conditional_max, conditional_sum, delta_sum + conditional_sum])
        extra_names.extend([
            "eng_gamma_given_delta_max",
            "eng_gamma_given_delta_sum",
            "eng_conditional_gd_receptor_sum",
        ])

    columns = [full[:, keep_indexes], *[np.asarray(col, dtype=np.float32)[:, None] for col in extra_cols]]
    return np.column_stack(columns).astype(np.float32), kept_names + extra_names


def architecture_composer(
    architecture: str = "conditional_gamma",
) -> Callable[[np.ndarray, Sequence[str]], tuple[np.ndarray, list[str]]]:
    """Return a Stage-2 feature composer bound to a specific V4.6 architecture."""
    if architecture not in {"full_symmetric", "delta_dominant", "conditional_gamma"}:
        raise ValueError(f"Unknown V4.6 Stage-2 architecture: {architecture!r}")

    def compose(values: np.ndarray, names: Sequence[str]) -> tuple[np.ndarray, list[str]]:
        return compose_stage2_features(values, names, architecture=architecture)

    return compose


def _evaluate_program_gate(
    expression: np.ndarray,
    gene_to_col: Mapping[str, int],
    rule: Mapping[str, Any],
) -> np.ndarray:
    marker_gene = str(rule["marker"])
    support_genes = [str(g) for g in rule["support_genes"]]
    program_genes = [str(g) for g in rule["program_genes"]]
    support_min = int(rule["support_detected_min"])
    mean_min = float(rule["program_mean_min"])

    marker = extract_columns(expression, gene_to_col, [marker_gene])[:, 0]
    support = extract_columns(expression, gene_to_col, support_genes)
    program = extract_columns(expression, gene_to_col, program_genes)
    return (
        (marker > 0)
        & ((support > 0).sum(axis=1) >= support_min)
        & (program.mean(axis=1) >= mean_min)
    )


def evaluate_cd4_treg_exclusions(
    expression: np.ndarray,
    gene_to_col: Mapping[str, int],
    rules: Mapping[str, Mapping[str, Any]] | None = None,
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Evaluate the frozen CD4-helper and Treg exclusion gates using explicit gene column indices."""
    active_rules = DEFAULT_EXCLUSION_RULES if rules is None else rules
    cd4 = _evaluate_program_gate(expression, gene_to_col, active_rules["cd4_helper"])
    treg = _evaluate_program_gate(expression, gene_to_col, active_rules["treg"])
    return cd4, treg, cd4 | treg


def load_booster(path: Path, nthread: int = 16, device: str = "cpu") -> Any:
    """Load an XGBoost UBJ model configured for deterministic CPU (or chosen device) inference."""
    import xgboost as xgb

    model = xgb.Booster()
    model.load_model(path)
    model.set_param({"device": device, "nthread": int(nthread)})
    return model


def predict_booster(model: Any, values: np.ndarray, chunk: int = 100_000) -> np.ndarray:
    """Score float32 rows in chunks through an XGBoost Booster."""
    import xgboost as xgb

    if len(values) == 0:
        return np.empty(0, dtype=np.float32)
    outputs = []
    for start in range(0, len(values), chunk):
        block = xgb.DMatrix(np.asarray(values[start : start + chunk], dtype=np.float32))
        outputs.append(model.predict(block))
    return np.concatenate(outputs).astype(np.float32)


def verify_v46_model_dir(
    model_dir: Path,
    expected_contract_sha256: str = CONTRACT_SHA256,
) -> dict[str, Any]:
    """Verify SHA-256 hashes of the frozen V4.6 contract and all three model artifacts."""
    contract_path = model_dir / "model_contract.json"
    if sha256_file(contract_path) != expected_contract_sha256:
        raise ValueError(f"Frozen V4.6 contract hash mismatch at {contract_path}")
    contract = json.loads(contract_path.read_text(encoding="utf-8"))
    if contract.get("selected_candidate") != "conditional_gamma":
        raise ValueError(f"Unexpected V4.6 selected candidate: {contract.get('selected_candidate')!r}")
    for key, filename in MODEL_ARTIFACTS.items():
        artifact_path = model_dir / filename
        if sha256_file(artifact_path) != contract["artifact_hashes"][key]:
            raise ValueError(f"Frozen artifact hash mismatch: {filename}")
    return contract


def load_frozen_v46(
    model_dir: Path,
    *,
    verify_hashes: bool = True,
    expected_contract_sha256: str = CONTRACT_SHA256,
    nthread: int = 2,
    device: str = "cpu",
) -> GDetectorBundle:
    """Load and hash-verify the complete frozen GDetector V4.6 model bundle."""
    model_dir = Path(model_dir)
    if verify_hashes:
        contract = verify_v46_model_dir(model_dir, expected_contract_sha256)
    else:
        contract = json.loads((model_dir / "model_contract.json").read_text(encoding="utf-8"))

    calibration = json.loads((model_dir / MODEL_ARTIFACTS["platt_calibration"]).read_text(encoding="utf-8"))
    return GDetectorBundle(
        contract=contract,
        stage1_model=load_booster(model_dir / MODEL_ARTIFACTS["stage1_model"], nthread=nthread, device=device),
        stage2_model=load_booster(model_dir / MODEL_ARTIFACTS["stage2_model"], nthread=nthread, device=device),
        stage1_calibration=PlattCalibration.from_dict(calibration["stage1"]),
        stage2_calibration=PlattCalibration.from_dict(calibration["stage2"]),
        architecture=str(contract.get("selected_candidate", "conditional_gamma")),
    )


def score_matrix(
    expression: np.ndarray,
    gene_to_col: Mapping[str, int],
    bundle: GDetectorBundle,
) -> PredictionBatch:
    """Run the complete two-stage GDetector V4.6 cascade on a log1p(CP10k) matrix."""
    stage1_names = bundle.contract["stage1_feature_names"]
    stage2_names = bundle.contract["stage2_base_feature_names"]

    stage1_raw = predict_booster(
        bundle.stage1_model,
        extract_columns(expression, gene_to_col, stage1_names),
    )
    stage1_prob = bundle.stage1_calibration.apply(stage1_raw)

    stage2_base = extract_columns(expression, gene_to_col, stage2_names)
    stage2_values, effective_names = compose_stage2_features(
        stage2_base,
        stage2_names,
        architecture=bundle.architecture,
    )
    if effective_names != bundle.contract["stage2_effective_feature_names"]:
        raise RuntimeError("V4.6 effective feature order diverged from the frozen contract")

    stage2_raw = predict_booster(bundle.stage2_model, stage2_values)
    stage2_prob = bundle.stage2_calibration.apply(stage2_raw)

    _, _, excluded = evaluate_cd4_treg_exclusions(expression, gene_to_col, bundle.exclusion_rules)

    effective_score = stage2_prob.copy()
    effective_score[(stage1_prob < bundle.stage1_threshold) | excluded] = -1.0
    highest_f1 = effective_score >= bundle.highest_f1_threshold
    high_purity = effective_score >= bundle.high_purity_threshold

    return PredictionBatch(
        score=effective_score,
        stage1_probability=stage1_prob,
        stage2_probability=stage2_prob,
        highest_f1=highest_f1,
        high_purity=high_purity,
        cd4_treg_excluded=excluded,
    )


def validate_expression_scale(
    values: np.ndarray,
    input_scale: str,
    *,
    allow_noninteger_counts: bool = False,
) -> None:
    """Validate that matrix values are finite, non-negative, and consistent with `input_scale`."""
    arr = np.asarray(values)
    if arr.size == 0:
        return
    if not np.isfinite(arr).all() or (arr < 0).any():
        raise ValueError("Expression matrix contains non-finite or negative values")

    if input_scale == "log1p_cp10k":
        max_val = float(arr.max())
        if max_val > MAX_PLAUSIBLE_LOG1P_CP10K:
            raise ValueError(
                f"Maximum value {max_val:.2f} exceeds plausible log1p(CP10k) range "
                f"(<= {MAX_PLAUSIBLE_LOG1P_CP10K:.1f}; log1p(10000) ~= 9.21). "
                "Verify whether this matrix holds raw counts and pass --input-scale counts."
            )
    elif input_scale == "counts":
        if not allow_noninteger_counts and np.issubdtype(arr.dtype, np.floating):
            fractional = np.abs(arr - np.rint(arr)) > 1e-4
            if fractional.any():
                raise ValueError(
                    "Non-integer values encountered with --input-scale counts. "
                    "Verify whether the matrix is already normalized (--input-scale log1p_cp10k), "
                    "or pass --allow-noninteger-counts if supplying expected counts."
                )
    else:
        raise ValueError(f"Unsupported input_scale: {input_scale!r}")


def read_csr_chunk(matrix: Any, start: int, stop: int, n_vars: int) -> Any:
    """Read rows `[start, stop)` from an HDF5 CSR matrix group without loading the full matrix."""
    from scipy import sparse

    indptr = np.asarray(matrix["indptr"][start : stop + 1], dtype=np.int64)
    first, last = int(indptr[0]), int(indptr[-1])
    return sparse.csr_matrix(
        (
            np.asarray(matrix["data"][first:last]),
            np.asarray(matrix["indices"][first:last]),
            indptr - first,
        ),
        shape=(stop - start, n_vars),
    )
