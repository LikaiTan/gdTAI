"""Small synthetic inference checks; never write to real model/atlas inputs."""
import json
from pathlib import Path
import tempfile
from types import SimpleNamespace
import unittest

import anndata as ad
import numpy as np
import pandas as pd
from scipy import sparse

import predict_h5ad as runner

ROOT = Path(__file__).resolve().parent
CONTRACT = json.loads((ROOT / "model/model_contract.json").read_text())
GENES = sorted(set(CONTRACT['stage1_feature_names'] + CONTRACT['stage2_base_feature_names']))


def fixture(path, dense=False):
    rng = np.random.default_rng(17)
    counts = rng.poisson(1.3, (12, len(GENES) + 1)).astype(float)
    counts[:, -1] = 2000  # This non-model gene must enter the normalization denominator.
    counts[0] = 0
    counts[1:4, :-1] = 0
    for gene in ('CD3D', 'CD3E', 'CD3G', 'TRDC', 'TRDV2', 'TRGV9', 'TRGC1'):
        if gene in GENES:
            counts[1:4, GENES.index(gene)] = [3, 10, 30]
    a = ad.AnnData(counts if dense else sparse.csr_matrix(counts),
                   obs=pd.DataFrame(index=[f'cell-{i}' for i in range(12)]),
                   var=pd.DataFrame(index=GENES + ['NONMODEL_TEST']))
    a.write_h5ad(path)
    return a, counts


def args(path, out, **kwargs):
    options = dict(input=path, output_dir=out, matrix='X', input_scale='counts',
                   gene_symbol_column=None, cell_id_column=None, library_size_column=None,
                   allow_missing_genes=False, preflight_only=False, threads=1,
                   chunk_size=5)
    options.update(kwargs)
    return SimpleNamespace(**options)


def test_normalization_modes_and_reordered_genes(tmp_path):
    path = tmp_path / 'counts.h5ad'
    a, counts = fixture(path)
    before = runner.sha(path)
    runner.run(args(path, tmp_path / 'counts'))
    norm = np.log1p(counts * (10000 / np.maximum(counts.sum(1), 1))[:, None])
    a.X = norm
    normalized = tmp_path / 'normalized.h5ad'
    a[:, ::-1].copy().write_h5ad(normalized)
    runner.run(args(normalized, tmp_path / 'normalized', input_scale='log1p_cp10k'))
    actual = pd.read_csv(tmp_path / 'counts/predictions.csv.gz')
    other = pd.read_csv(tmp_path / 'normalized/predictions.csv.gz')
    pd.testing.assert_frame_equal(actual, other)
    assert runner.sha(path) == before
    assert actual.highest_f1.any()
    assert not (actual.high_purity & ~actual.highest_f1).any()
    assert actual.loc[0, 'zero_total'] and actual.loc[0, 'score'] == -1
    assert actual.highest_f1.tolist() == [False] + [True] * 3 + [False] * 8
    pruned = ad.AnnData(sparse.csr_matrix(counts[:, :-1]), obs=a.obs.copy(),
                       var=pd.DataFrame(index=GENES))
    pruned.obs['original_total'] = counts.sum(1)
    pruned.write_h5ad(tmp_path / 'pruned.h5ad')
    runner.run(args(tmp_path / 'pruned.h5ad', tmp_path / 'pruned',
                    library_size_column='original_total'))
    pd.testing.assert_frame_equal(actual, pd.read_csv(tmp_path / 'pruned/predictions.csv.gz'))


def test_missing_and_preflight_and_no_overwrite(tmp_path):
    path = tmp_path / 'input.h5ad'
    a, _ = fixture(path, dense=True)
    runner.run(args(path, tmp_path / 'output', preflight_only=True))
    assert not (tmp_path / 'output').exists()
    a[:, 1:].copy().write_h5ad(tmp_path / 'missing.h5ad')
    with unittest.TestCase().assertRaisesRegex(ValueError, 'required genes absent'):
        runner.run(args(tmp_path / 'missing.h5ad', tmp_path / 'missing'))
    report = runner.run(args(tmp_path / 'missing.h5ad', tmp_path / 'missing', allow_missing_genes=True))
    assert report['missing_genes'] == [GENES[0]]
    with unittest.TestCase().assertRaises(FileExistsError):
        runner.run(args(tmp_path / 'missing.h5ad', tmp_path / 'missing', allow_missing_genes=True))


def test_raw_var_and_bad_data(tmp_path):
    path = tmp_path / 'input.h5ad'
    a, _ = fixture(path)
    a.raw = a.copy()
    a = a[:, :2].copy()
    a.write_h5ad(path)
    report = runner.run(args(path, tmp_path / 'raw', matrix='raw/X'))
    assert report['missing_genes'] == []
    a.obs_names = ['duplicate'] * len(a)
    a.write_h5ad(tmp_path / 'duplicates.h5ad')
    with unittest.TestCase().assertRaisesRegex(ValueError, 'must be unique'):
        runner.run(args(tmp_path / 'duplicates.h5ad', tmp_path / 'dup', matrix='raw/X'))
    raw_path = tmp_path / 'raw_as_log.h5ad'
    a_raw, counts = fixture(raw_path)
    with unittest.TestCase().assertRaisesRegex(ValueError, 'plausible log1p'):
        runner.run(args(raw_path, tmp_path / 'bad_log', input_scale='log1p_cp10k'))
    a_raw.X = sparse.csr_matrix(np.log1p(counts * (10000 / np.maximum(counts.sum(1), 1))[:, None]))
    log_path = tmp_path / 'log_as_counts.h5ad'
    a_raw.write_h5ad(log_path)
    with unittest.TestCase().assertRaisesRegex(ValueError, 'Non-integer values'):
        runner.run(args(log_path, tmp_path / 'bad_cnt', input_scale='counts'))


if __name__ == '__main__':
    for test in (test_normalization_modes_and_reordered_genes,
                 test_missing_and_preflight_and_no_overwrite, test_raw_var_and_bad_data):
        with tempfile.TemporaryDirectory(prefix='gdetector_skill_test_') as directory:
            test(Path(directory))
        print(f'PASS {test.__name__}')
