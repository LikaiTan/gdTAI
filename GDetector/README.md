# GDetector V4.6: frozen RNA inference

Identify candidate gamma-delta T cells in **human T/NK single-cell RNA-seq**
data. This tool does not isolate T/NK cells from whole tissue, remove doublets,
or supply receptor-confirmed ground truth. Apply assay and cell QC first.
Use for research, not clinical decisions. No GPU, VDJ data or reference atlas
is required.

## Install and check

Tested with Python 3.10 on Linux. Start in a new directory:

```bash
git clone --depth 1 --branch main https://github.com/LikaiTan/gdTAI.git
cd gdTAI/GDetector
python3.10 -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements.txt
sha256sum -c SHA256SUMS
python smoke_test.py
```

The smoke tests use temporary artificial data. They check gene order, count
normalization, missing features, invalid scales, duplicate IDs, zero libraries,
input preservation and both call modes. They are not a biological benchmark.
Record the commit (`git rev-parse HEAD`) and package versions for each run.

## Choose an input

Use an H5AD file with cells in rows, unique cell identifiers, and unique
human gene symbols in columns. Supported matrices: CSR sparse and dense.
For CSC, make a separate CSR copy. Select `X`, `raw/X` or `layers/NAME`.
The location alone does not determine the expression scale.

- Prefer unmodified UMI counts. Normalization is natural log of one plus
  10,000 times each count divided by the original **all-RNA** cell total.
  Never normalize using just the 183 required genes.
- For a gene-filtered counts matrix, supply original per-cell RNA totals
  from obs with `--library-size-column total_counts_all_rna`. If those
  totals are unknown, recover the full counts instead.
- For previously verified log1p(CP10k) values, use `--input-scale log1p_cp10k`.
  Do not use scaled, residual, integrated or imputed data. Numerical checks
  cannot establish provenance.
- If var names are Ensembl IDs, specify a verified symbol column with
  `--gene-symbol-column gene_symbol`. For raw/X this column must be in raw.var.
  Use `--cell-id-column` if unique IDs are stored in an obs column.
  Five shared TRAV/DV spellings are normalized before duplicate checks.

## Preflight and score

Example for raw counts in the counts layer. Replace paths and matrix name
as appropriate. Preflight does not write outputs or validate every count.

```bash
python predict_h5ad.py --input /path/to/tnk.h5ad --matrix layers/counts \
  --input-scale counts --output-dir ./calls --preflight-only
```

Check cell count, scale, library totals and required gene coverage. For each
assay verify that missing measurements were not silently padded with zeros
during an upstream merge. After review, use the same command without preflight:

```bash
python predict_h5ad.py --input /path/to/tnk.h5ad --matrix layers/counts \
  --input-scale counts --output-dir ./calls --threads 2 --chunk-size 2000
```

The output directory must be new. Reduce chunk size if memory is limited.
Missing genes stop the run by default. Only for explicitly degraded exploratory
use, `--allow-missing-genes` fills absent model genes with zeros; these are not
measured negatives. Fractional counts require `--allow-noninteger-counts` and
are outside the standard UMI contract. See `python predict_h5ad.py --help`.

## Interpret results

Check `summary.json` for `COMPLETE` and inspect `gene_coverage.csv`. Join
`predictions.csv.gz` to the input using unique `cell_id`, not row position.
The original file is opened read-only. Outputs contain cell identifiers;
keep them private.

| Field | Interpretation |
| --- | --- |
| score | Calibrated stage-2 probability, or -1 if gated out or zero-total |
| highest_f1 | Primary candidate call at score >= 0.8943540453910828 |
| high_purity | More restrictive subset at score >= 0.9718304872512817 |
| cd4_treg_excluded | Frozen helper or regulatory expression rule triggered |
| zero_total | Empty measured library, forced negative |

Stage 1 uses 36 genes and a calibrated T-lineage gate at 0.009460741791874167.
Stage 2 transforms 158 input genes into 182 features, including gamma-chain
summaries conditional on delta-chain support. Stage probabilities are not
multiplied. The 183 unique input genes are the union of the two stage lists.
Neither mode guarantees its development performance in a new population.

## Provenance

Both UBJ model files and the calibration JSON are byte-identical to the
frozen V4.6 artifacts. The [inference contract](model/model_contract.json)
preserves the ordered features, exclusions, thresholds and artifact hashes.
It identifies the source contract by SHA-256 and omits internal evaluation
records. The code verifies the public contract and model files before use.
This is distribution of a fixed development model for reproducible research;
it does not change the source model's promotion status. No patient data,
training inputs or private research history are included in this subdirectory.
