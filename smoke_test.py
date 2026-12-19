"""Offline interface and numerical regression checks, using only artificial counts."""
from pathlib import Path
import sys
from tempfile import TemporaryDirectory
from unittest.mock import patch

import anndata as ad
import numpy as np
import pandas as pd
from scipy import sparse
import torch

import project


def main():
    rng = np.random.default_rng(97)
    genes = pd.read_csv(project.checked("features.csv")).gene
    x = sparse.csr_matrix(rng.poisson(.4, size=(64, len(genes))).astype("int32"))
    a = ad.AnnData(x, var=pd.DataFrame(index=genes))
    a.obs["sample"] = ["x","y"]*32
    for seed in (97,17,41):
        z, missing = project.project(a, seed=seed, technology="5p", batch_key="sample")
        assert not missing and np.std(z,axis=0).min() > 0
        # Independent forward pass with a soft uniform study input and fixed technology.
        w = torch.load(project.checked(f"models/{seed}/model.pt"),map_location="cpu",
                       weights_only=False)["model_state_dict"]
        f = torch.nn.functional
        h = torch.cat([torch.log1p(torch.tensor(x.toarray()).float()),torch.full((64,41),1/41),
                       f.one_hot(torch.full((64,),2),6).float()],dim=1)
        for i in (0,1):
            key = f"z_encoder.encoder.fc_layers.Layer {i}.0."
            h = f.relu(f.layer_norm(f.linear(h,w[key+"weight"],w[key+"bias"]),(128,),eps=1e-5))
        expected = f.linear(h,w["z_encoder.mean_encoder.weight"],w["z_encoder.mean_encoder.bias"])
        np.testing.assert_allclose(z,expected.numpy(),atol=1e-5)
    with TemporaryDirectory() as tmp:
        inp, out = Path(tmp)/"in.h5ad", Path(tmp)/"out.h5ad"
        b = a[:,::-1].copy()
        b.layers["counts"] = b.X.copy()
        b.X = b.X.log1p()
        b.write_h5ad(inp)
        cmd = ["project.py",str(inp),str(out),"--seed","41","--layer","counts","--technology","5p"]
        with patch.object(sys,"argv",cmd):
            project.main()
        mapped = ad.read_h5ad(out)
        assert mapped.obs_names.equals(a.obs_names) and mapped.var_names.equals(b.var_names)
        assert (mapped.X != b.X).nnz == 0 and (mapped.layers["counts"] != b.layers["counts"]).nnz == 0
        np.testing.assert_allclose(mapped.obsm["X_gdt_scVI"],z,atol=1e-5)
        for bad in [b, a[:,:-1], a[:,:10]]:
            try:
                project.prepare(bad)
            except ValueError:
                continue
            raise AssertionError("Invalid counts or missing genes accepted")
        q, lost = project.prepare(a[:,1:],pad=True)
        assert lost == [genes.iloc[0]] and not q.X[:,0].nnz
        adapted,_ = project.project(a, epochs=1, technology="5p", batch_key="sample")
        assert np.isfinite(adapted).all()
    print("PASS: three encoders, batch and technology positions, gene order, raw layer, padding and adaptation")


if __name__ == "__main__":
    main()
