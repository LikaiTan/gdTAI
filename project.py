"""Project a human gamma-delta T-cell raw-count H5AD without reference cells."""
import argparse
from hashlib import sha256
from pathlib import Path
import warnings

import anndata as ad
import numpy as np
import pandas as pd
from scipy import sparse
import scvi
import torch

ROOT = Path(__file__).resolve().parent
TECH = {"5p": "10x 5'", "3p": "10x 3'", "unknown": "unknown",
        "10x": "10x (unspecified)", "processed5p": "10x 5' (author processed)", "V1": "V1"}
N_REF, N_TECH = 41, 6


def checked(name):
    files = {p: h for h, p in (line.split("  ", 1) for line in (ROOT/"SHA256SUMS").read_text().splitlines())}
    path = ROOT/name
    if sha256(path.read_bytes()).hexdigest() != files[name]:
        raise ValueError(f"Checksum mismatch: {name}")
    return path


def prepare(a, layer=None, batch_key=None, technology="unknown", pad=False):
    panel = pd.read_csv(checked("features.csv"))
    if not a.var_names.is_unique or not a.obs_names.is_unique or not a.n_obs:
        raise ValueError("Need cells, unique cell IDs and unique gene symbols.")
    genes = pd.Index(panel.gene)
    missing = genes[~genes.isin(a.var_names)]
    if len(missing) and (not pad or len(missing) > .10*len(genes)):
        raise ValueError(f"Missing {len(missing)} of {len(genes)} genes, e.g. {list(missing[:8])}. "
                         "Use unfiltered gene symbols. --pad-missing permits up to 10% absent.")
    if len(missing):
        lost = list(panel.gene[panel.role.eq("receptor") & panel.gene.isin(missing)])
        warnings.warn(f"Zero-padding {len(missing)} unassayed genes, including receptors {lost}. Exploratory only.")
    matrix = a.X if layer is None else a.layers[layer]
    if matrix is None:
        raise ValueError("Supply raw counts in X or --layer.")
    x = sparse.csr_matrix(matrix)
    if not np.isfinite(x.data).all() or (x.data < 0).any() or not np.equal(x.data, np.floor(x.data)).all():
        raise ValueError("Expected nonnegative integer RNA counts, not normalized or log-transformed values.")
    if len(missing):
        x = sparse.hstack([x,sparse.csr_matrix((a.n_obs,len(missing)),dtype=x.dtype)],format="csr")
    x = x[:,a.var_names.append(missing).get_indexer(genes)].astype(np.float32)
    if (x.sum(axis=1).A1 <= 0).any():
        raise ValueError("Some cells have no counts on the model panel. Remove those cells before mapping.")
    obs = pd.DataFrame(index=a.obs_names.copy())
    if batch_key:
        if a.obs[batch_key].isna().any():
            raise ValueError("Missing query batch labels.")
        obs["source_gse_id"] = "query_" + a.obs[batch_key].astype(str)
    else:
        obs["source_gse_id"] = "query"
    obs["technology"] = TECH[technology]
    return ad.AnnData(x,obs=obs,var=pd.DataFrame(index=genes)), missing.tolist()


def load_query(q, seed):
    """Register new batches; preserve the trained technology columns after expansion."""
    if scvi.__version__ != "1.3.3":
        raise RuntimeError("Use scvi-tools==1.3.3; covariate expansion is version-specific.")
    directory = checked(f"models/{seed}/model.pt").parent
    m = scvi.model.SCVI.load_query_data(q, reference_model=str(directory), accelerator="cpu", device=1)
    nb = m.summary_stats.n_batch
    if nb != N_REF + q.obs.source_gse_id.nunique() or q.obs["_scvi_batch"].min() < N_REF:
        raise RuntimeError("Unexpected query category mapping.")
    # scvi-tools 1.3.3 appends columns at the right. The actual model input
    # is [expression (or z), study, technology], so insert new study columns
    # BEFORE the last six columns and initialize them with the study mean.
    with torch.no_grad():
        for net, width in [(m.module.z_encoder.encoder, q.n_vars),
                           (m.module.l_encoder.encoder, q.n_vars),
                           (m.module.decoder.px_decoder, 20)]:
            w = net.fc_layers[0][0].weight
            if w.shape[1] != width + nb + N_TECH:
                raise RuntimeError("Unexpected scVI first-layer width.")
            end = width + N_REF
            w[:,width+nb:] = w[:,end:end+N_TECH].clone()
            w[:,end:width+nb] = w[:,width:end].mean(dim=1,keepdim=True)
            # Only query columns may be updated during optional adaptation.
            mask = torch.zeros_like(w)
            mask[:,end:width+nb] = 1
            w.register_hook(lambda grad, mask=mask: grad*mask)
        m.module.px_r[:,N_REF:] = m.module.px_r[:,:N_REF].mean(dim=1,keepdim=True)
    return m


def project(a, *, seed=97, layer=None, technology="unknown", batch_key=None,
            pad=False, epochs=0):
    """Return latent posterior means in input cell order, and the list of missing genes."""
    if epochs < 0:
        raise ValueError("epochs must be nonnegative")
    q, missing = prepare(a, layer, batch_key, technology, pad)
    scvi.settings.seed = seed
    m = load_query(q,seed)
    if epochs:
        m.train(max_epochs=epochs, train_size=1., batch_size=256, accelerator="cpu",
                devices=1, plan_kwargs={"weight_decay":0.}, early_stopping=False,
                enable_checkpointing=False, logger=False, enable_progress_bar=False)
    m.module.eval()
    blocks = []
    with torch.inference_mode():
        for data in m._make_data_loader(adata=q, batch_size=512, shuffle=False):
            args = m.module._get_inference_input(data)
            blocks.append(m.module.inference(**args)["qz"].loc.cpu().numpy())
    z = np.vstack(blocks)
    if z.shape != (a.n_obs,20) or not np.isfinite(z).all():
        raise RuntimeError("Invalid latent matrix.")
    return z, missing


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("input",type=Path)
    p.add_argument("output",type=Path)
    p.add_argument("--layer",help="Raw count layer (default: X)")
    p.add_argument("--batch-key",help="Query obs field for independent technical batches")
    p.add_argument("--technology",choices=TECH,default="unknown")
    p.add_argument("--seed",choices=[97,17,41],type=int,default=97)
    p.add_argument("--pad-missing",action="store_true",help="Permit up to 10%% missing genes; exploratory")
    p.add_argument("--epochs",default=0,type=int,help="Optional query-only adaptation epochs; default: none")
    args = p.parse_args()
    if args.output.exists() or args.output.resolve() == args.input.resolve():
        p.error("Supply a new output path. Existing files are never overwritten.")
    a = ad.read_h5ad(args.input)
    if "X_gdt_scVI" in a.obsm or "gdt_projection" in a.uns:
        p.error("Input already contains a gdT projection.")
    z, missing = project(a,seed=args.seed,layer=args.layer,technology=args.technology,
                         batch_key=args.batch_key,pad=args.pad_missing,epochs=args.epochs)
    a.obsm["X_gdt_scVI"] = z
    a.uns["gdt_projection"] = dict(seed=args.seed,technology=args.technology,epochs=args.epochs,
        batch_key=args.batch_key or "", counts_layer=args.layer or "X", missing_genes=missing,
        model_sha256=sha256(checked(f"models/{args.seed}/model.pt").read_bytes()).hexdigest())
    a.write_h5ad(args.output,compression="gzip")
    print(f"Saved {z.shape} to {args.output} obsm['X_gdt_scVI']; {len(missing)} missing genes.")


if __name__ == "__main__":
    main()
