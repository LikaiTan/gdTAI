#!/usr/bin/env python3
"""Read-only, CPU-safe H5AD inference runner for frozen GDetector V4.6.

Scores cells in chunks without mutating the input H5AD, without importing GPU
training dependencies (`cupy`), and with strict SHA-256 contract verification.
"""

import argparse
import gzip
import hashlib
import json
from pathlib import Path
from typing import Any, NamedTuple, Optional

import h5py
import numpy as np
import pandas as pd
from anndata.io import read_elem
from scipy import sparse

import gdetector

ROOT = Path(__file__).resolve().parent


def sha(path: Path) -> str:
    """Compute SHA-256 checksum of a file in 8 MiB chunks."""
    digest = hashlib.sha256()
    with open(path, "rb") as handle:
        for block in iter(lambda: handle.read(8 * 1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def fingerprint(path: Path) -> dict[str, Any]:
    """Capture file size and mtime to verify the input H5AD stayed unchanged."""
    stat = path.stat()
    return {"path": str(path), "size": stat.st_size, "mtime_ns": stat.st_mtime_ns}


def read_identifiers(group: h5py.Group, column: Optional[str] = None) -> np.ndarray:
    """Read unique non-empty string identifiers from an obs/var HDF5 group."""
    target = column or group.attrs["_index"]
    if isinstance(target, bytes):
        target = target.decode()
    values = pd.Series(read_elem(group[str(target)]), dtype="string")
    if values.isna().any() or values.str.strip().eq("").any():
        raise ValueError(f"Missing or empty identifiers in {group.name}/{target}")
    return values.astype(str).to_numpy()


def arguments() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", type=Path, required=True, help="Input H5AD file (read-only)")
    parser.add_argument("--output-dir", type=Path, required=True, help="New output directory")
    parser.add_argument("--matrix", required=True, help="Matrix location: X, raw/X, or layers/NAME")
    parser.add_argument("--input-scale", choices=["counts", "log1p_cp10k"], required=True)
    parser.add_argument("--gene-symbol-column", help="Optional var column holding HGNC gene symbols")
    parser.add_argument("--cell-id-column", help="Optional obs column holding unique cell IDs")
    parser.add_argument("--library-size-column", help="Original all-gene raw totals in obs")
    parser.add_argument("--allow-missing-genes", action="store_true")
    parser.add_argument(
        "--allow-noninteger-counts",
        action="store_true",
        help="Allow fractional expected counts (e.g. RSEM/SoupX) with --input-scale counts",
    )
    parser.add_argument("--preflight-only", action="store_true")
    parser.add_argument("--threads", type=int, default=2)
    parser.add_argument("--chunk-size", type=int, default=2000)
    return parser.parse_args()


def validate_arguments(args: argparse.Namespace) -> None:
    if args.threads < 1 or args.chunk_size < 1:
        raise ValueError("Threads and chunk size must be positive")
    valid_matrix = args.matrix in ("X", "raw/X") or (
        args.matrix.startswith("layers/") and args.matrix.count("/") == 1
    )
    if not valid_matrix:
        raise ValueError("Matrix must be X, raw/X, or layers/NAME")
    if args.library_size_column and args.input_scale != "counts":
        raise ValueError("Library-size column is only valid with --input-scale counts")


class PreparedInput(NamedTuple):
    """Validated H5AD schema and gene-column mapping ready for chunked scoring."""

    cell_ids: np.ndarray
    var_names: np.ndarray
    required_genes: list
    present_mask: np.ndarray
    missing_genes: list
    source_columns: list
    is_dense: bool
    library_totals: Optional[np.ndarray]
    aliases_applied: dict


def inspect_input(
    handle: h5py.File,
    args: argparse.Namespace,
    required_genes: list[str],
    aliases: dict[str, str],
) -> PreparedInput:
    """Validate matrix encoding, dimensions, ID uniqueness, and required-gene coverage."""
    matrix = handle[args.matrix]
    var_group = handle["raw/var" if args.matrix == "raw/X" else "var"]
    original_names = read_identifiers(var_group, args.gene_symbol_column)
    normalized_names = np.array([aliases.get(gene, gene) for gene in original_names])
    cell_ids = read_identifiers(handle["obs"], args.cell_id_column)

    if len(set(normalized_names)) != len(normalized_names) or len(set(cell_ids)) != len(cell_ids):
        raise ValueError("Gene symbols (after aliases) and cell IDs must be unique")

    is_dense = isinstance(matrix, h5py.Dataset)
    if not is_dense and matrix.attrs.get("encoding-type") != "csr_matrix":
        raise ValueError("Only CSR or dense matrices are supported; convert CSC in a separate copy")

    shape = matrix.shape if is_dense else tuple(int(dim) for dim in matrix.attrs["shape"])
    if shape != (len(cell_ids), len(normalized_names)) or len(cell_ids) == 0:
        raise ValueError("Empty input or matrix/metadata dimensions disagree")

    lookup = {gene: idx for idx, gene in enumerate(normalized_names)}
    present_mask = np.array([gene in lookup for gene in required_genes], dtype=bool)
    missing_genes = [gene for gene in required_genes if gene not in lookup]
    if missing_genes and not args.allow_missing_genes:
        raise ValueError(
            f"{len(missing_genes)} required genes absent: {missing_genes}. "
            "Review coverage before passing --allow-missing-genes."
        )

    library_totals = None
    if args.library_size_column:
        library_totals = np.asarray(read_elem(handle["obs"][args.library_size_column]), dtype=float)
        if (
            library_totals.shape != (len(cell_ids),)
            or not np.isfinite(library_totals).all()
            or (library_totals < 0).any()
        ):
            raise ValueError("Invalid original library sizes in obs")

    aliases_applied = {gene: aliases[gene] for gene in original_names if gene in aliases}
    source_columns = [lookup[gene] for gene in required_genes if gene in lookup]
    return PreparedInput(
        cell_ids=cell_ids,
        var_names=normalized_names,
        required_genes=required_genes,
        present_mask=present_mask,
        missing_genes=missing_genes,
        source_columns=source_columns,
        is_dense=is_dense,
        library_totals=library_totals,
        aliases_applied=aliases_applied,
    )


def build_report(
    args: argparse.Namespace,
    before: dict[str, Any],
    prepared: PreparedInput,
    contract: dict[str, Any],
    contract_sha: str,
) -> dict[str, Any]:
    return {
        "status": "PREFLIGHT",
        "input": before,
        "matrix": args.matrix,
        "input_scale": args.input_scale,
        "library_size_column": args.library_size_column,
        "cell_id_column": args.cell_id_column,
        "gene_symbol_column": args.gene_symbol_column,
        "aliases_applied": prepared.aliases_applied,
        "n_cells": len(prepared.cell_ids),
        "n_vars": len(prepared.var_names),
        "required_genes": len(prepared.required_genes),
        "missing_genes": prepared.missing_genes,
        "contract_sha256": contract_sha,
        "artifact_hashes": contract["artifact_hashes"],
        "operating_modes": {
            mode: {key: info[key] for key in ("threshold", "objective", "threshold_source")}
            for mode, info in contract["operating_modes"].items()
        },
        "stage1_threshold": contract["stage1_threshold"],
        "normalization": "log1p(raw_counts_per_10000)",
        "threads": args.threads,
        "chunk_size": args.chunk_size,
    }


def score_chunks(
    handle: h5py.File,
    args: argparse.Namespace,
    prepared: PreparedInput,
    bundle: Any,
    output_csv_gz: Path,
) -> dict[str, int]:
    """Stream chunks from HDF5, validate scale, normalize if counts, and score."""
    matrix = handle[args.matrix]
    model_lookup = {gene: idx for idx, gene in enumerate(prepared.required_genes)}
    counts = {"highest_f1": 0, "high_purity": 0, "cd4_treg_excluded": 0, "zero_total": 0}
    allow_nonint = bool(getattr(args, "allow_noninteger_counts", False))

    with gzip.open(output_csv_gz, "wt", encoding="utf-8") as stream:
        for start in range(0, len(prepared.cell_ids), args.chunk_size):
            stop = min(start + args.chunk_size, len(prepared.cell_ids))
            if prepared.is_dense:
                block = np.asarray(matrix[start:stop], dtype=np.float64)
                raw_values = block
            else:
                block = gdetector.read_csr_chunk(matrix, start, stop, len(prepared.var_names)).astype(np.float64)
                raw_values = block.data

            gdetector.validate_expression_scale(
                raw_values,
                args.input_scale,
                allow_noninteger_counts=allow_nonint,
            )

            observed_totals = np.asarray(block.sum(axis=1)).ravel()
            zero_total = observed_totals == 0
            selected = block[:, prepared.source_columns]
            selected_dense = selected.toarray() if sparse.issparse(selected) else selected

            if args.input_scale == "counts":
                denominator = (
                    observed_totals
                    if prepared.library_totals is None
                    else prepared.library_totals[start:stop]
                )
                if (denominator + 1e-5 < observed_totals).any():
                    raise ValueError("Original library totals are smaller than retained gene counts")
                scale_factor = (10000.0 / np.maximum(denominator, 1e-30))[:, None]
                selected_dense = np.log1p(selected_dense * scale_factor)

            features = np.zeros((stop - start, len(prepared.required_genes)), dtype=np.float32)
            features[:, prepared.present_mask] = selected_dense
            if not np.isfinite(features).all():
                raise ValueError("Non-finite feature values after normalization/float32 conversion")

            batch = gdetector.score_matrix(features, model_lookup, bundle)
            score = batch.score.copy()
            highest_f1 = batch.highest_f1.copy()
            high_purity = batch.high_purity.copy()
            score[zero_total] = -1.0
            highest_f1[zero_total] = False
            high_purity[zero_total] = False

            if not np.isfinite(score).all() or (high_purity & ~highest_f1).any():
                raise RuntimeError("Invalid score or operating-mode nesting violation")

            frame = pd.DataFrame({
                "row_index": np.arange(start, stop),
                "cell_id": prepared.cell_ids[start:stop],
                "score": score,
                "highest_f1": highest_f1,
                "high_purity": high_purity,
                "cd4_treg_excluded": batch.cd4_treg_excluded,
                "zero_total": zero_total,
            })
            frame.to_csv(stream, index=False, header=(start == 0))
            for key in counts:
                counts[key] += int(frame[key].sum())

    return counts


def run(args: argparse.Namespace) -> dict[str, Any]:
    validate_arguments(args)
    model_dir = ROOT / "model"
    contract = gdetector.verify_v46_model_dir(model_dir)
    required_genes = sorted(
        set(contract["stage1_feature_names"]) | set(contract["stage2_base_feature_names"])
    )

    source = args.input.resolve()
    before = fingerprint(source)
    with h5py.File(source, "r") as handle:
        prepared = inspect_input(handle, args, required_genes, gdetector.SHARED_TRAV_DV_ALIASES)
        report = build_report(args, before, prepared, contract, gdetector.CONTRACT_SHA256)
        if args.preflight_only:
            print(json.dumps(report, indent=2))
            return report

        out = args.output_dir.resolve()
        out.mkdir(parents=True, exist_ok=False)
        report["status"] = "RUNNING"
        report["project_code_sha256"] = {"gdetector.py": sha(Path(gdetector.__file__))}
        report["runner_sha256"] = sha(Path(__file__))

        summary_path = out / "summary.json"
        summary_path.write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")
        pd.DataFrame({"gene": prepared.required_genes, "present": prepared.present_mask}).to_csv(
            out / "gene_coverage.csv", index=False
        )

        bundle = gdetector.load_frozen_v46(
            model_dir,
            verify_hashes=False,  # already verified above
            nthread=args.threads,
            device="cpu",
        )
        counts = score_chunks(handle, args, prepared, bundle, out / "predictions.csv.gz")

    if fingerprint(source) != before:
        raise RuntimeError("Input file changed during inference; results not certified")

    report.update(status="COMPLETE", counts=counts, input_unchanged=True)
    summary_path.write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")
    print(json.dumps({"output_dir": str(out), "status": "COMPLETE", "counts": counts}, indent=2))
    return report


if __name__ == "__main__":
    run(arguments())
