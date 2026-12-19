# Human gamma-delta T-cell atlas: scVI query projection

Project **already identified human gamma-delta T cells** into the atlas's 20-dimensional
scVI latent space. Only your own raw-count H5AD is needed. No training cells,
reference expression matrix, per-cell embeddings, study identifiers, donor
metadata or training/validation row indices are distributed.

## Quick start

Use Python 3.10 on Linux. Run from the downloaded folder. Only load trusted
checkpoints: the native scVI format uses PyTorch serialization.

```bash
git clone --depth 1 --single-branch --branch codex/gdt-atlas-scvi https://github.com/LikaiTan/gdTAI.git gdt-scvi
cd gdt-scvi
sha256sum -c SHA256SUMS
python3.10 -m venv .venv
source .venv/bin/activate
python -m pip install torch==2.9.1 --index-url https://download.pytorch.org/whl/cpu
python -m pip install -r requirements.txt
python smoke_test.py
python project.py query.h5ad mapped.h5ad --technology 5p
```

Use `--layer counts` if raw counts are in `layers["counts"]` instead of
`X`. Supply a full gene matrix, not a normalized or HVG-only subset. Use unique
human gene symbols in `var_names` and unique cell IDs in `obs_names`. Extra
genes and gene order are handled automatically. All 3,022 genes in
`features.csv` are required by default; distinguish measured zeros from
unmeasured genes. `--pad-missing` permits up to 10% missing (an engineering
guardrail, not validated performance); missing symbols are logged. Missing
receptor genes can substantially change the answer.

One technology per run: `5p` (10x 5'), `3p` (10x 3'), `processed5p`,
`10x` (unspecified), `V1`, or `unknown` (default). Projection is local and CPU-only.
The output preserves your query, adding:

```python
import anndata as ad
mapped = ad.read_h5ad("mapped.h5ad")
z = mapped.obsm["X_gdt_scVI"]  # one row per query cell, 20 columns
print(z.shape, mapped.uns["gdt_projection"])
```

## Reference and mapping

The global S1 model was fitted to 326,211 cells across 41 sources with 3,000
variable genes and 22 gamma/delta receptor genes. Native scVI checkpoints
for seeds 97 (default, representative fit), 17 and 41 are provided in
`models/<seed>/model.pt`. Choose with `--seed`. Each fit has its own basis:
do not average coordinates across seeds or compare different seeds directly.

The encoder conditions on study and technology. For a new study the helper
registers an anonymous query batch with scvi-tools 1.3.3, preserves the
technology columns and initializes the new batch coefficients to the mean
of the 41 fitted study columns. The default uses this fixed input and returns
latent posterior means **without fitting**. This is an approximation for a
new study, not a claim that batch effects are eliminated.

Optional query-only scArches adaptation for new technical batches:

```bash
python project.py query.h5ad adapted.h5ad --layer counts --technology 5p --batch-key library --epochs 20
```

Use a technical batch column, not phenotype or disease. Without adaptation
all new batches have the same initialization. Adaptation changes only an
in-memory query model and does not overwrite the checkpoints. Check sensitivity
to batch definition, feature coverage and adaptation before interpreting results.

The smoke test uses artificial data to check software behavior, not biological
accuracy. The projection is **not** GDetector or a state classifier. It does
not transfer G0-G13 labels, place cells on the original 2D UMAP or reconstruct
the three-seed consensus graph. A UMAP computed from your query alone has its
own coordinates.
