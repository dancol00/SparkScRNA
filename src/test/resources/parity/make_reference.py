#!/usr/bin/env python3
"""Generate a small synthetic scRNA fixture and run the scanpy reference
pipeline (mirroring old_pipeline/scanpy_test/scanpy_wf.py runTest step by step),
exporting input + per-stage results as CSV for the Scala parity tests.

Usage: make_reference.py <out_dir>
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import scanpy as sc
import anndata

OUT = Path(sys.argv[1])
OUT.mkdir(parents=True, exist_ok=True)

rng = np.random.default_rng(42)

# ---------------------------------------------------------------- fixture ---
N_CELLS, N_GENES = 400, 1500
N_MT = 20
var_names = [f"MT-{i:04d}" for i in range(1, N_MT + 1)] + [
    f"GENE-{i:04d}" for i in range(1, N_GENES - N_MT + 1)
]
obs_names = [f"CELL-{i:04d}" for i in range(N_CELLS)]

# gene baseline means: log-uniform in [0.5, 8]; MT genes modest; 60 rare genes
base = np.exp(rng.uniform(np.log(0.5), np.log(8.0), N_GENES))
base[:N_MT] = 0.3
rare_all = rng.choice(np.arange(N_MT, N_GENES), size=60, replace=False)
# 40 rare genes: nonzero only in 1-2 cells that survive the cell filter
# (dropped by min_cells=3 under BOTH filter orders); 20 doomed genes:
# nonzero in >=3 cells that all fail the cell filter (dropped only when the
# gene mask is counted AFTER cell filtering — exercises CORRECTNESS.md #4)
rare, doomed = rare_all[:40], rare_all[40:]
base[rare_all] = 0.0

# 5 latent factors -> strong low-rank structure (well-separated PCs)
n_factors = 5
L_cell = rng.normal(0, 1, (N_CELLS, n_factors))
L_gene = np.zeros((N_GENES, n_factors))
signal_genes = rng.choice(np.arange(N_MT, N_GENES), size=300, replace=False)
L_gene[signal_genes] = rng.normal(0, 1, (len(signal_genes), n_factors)) * 3.0

with np.errstate(divide="ignore"):
    log_mu = np.log(base)[None, :] + L_cell @ L_gene.T     # cells x genes
lib = np.exp(rng.normal(0, 0.3, N_CELLS))                   # library size
mu = np.exp(log_mu) * lib[:, None]
mu[:30] *= 0.02                                             # low-quality cells

# negative-binomial counts; signal genes get small NB size -> high dispersion
size = np.full(N_GENES, 80.0)
size[signal_genes] = 4.0
size[:N_MT] = 50.0
counts = rng.negative_binomial(size[None, :], size[None, :] / (size[None, :] + mu)).astype(np.int64)
# cells far below the min_genes=200 threshold, so the doomed-gene spikes below
# cannot push them across it
failing = np.where(np.count_nonzero(counts, axis=1) < 190)[0]
for g in rare:
    cells = rng.choice(np.arange(30, N_CELLS), size=int(rng.integers(1, 3)), replace=False)
    counts[cells, g] = rng.poisson(20, len(cells))
for g in doomed:
    cells = rng.choice(failing, size=int(rng.integers(3, 6)), replace=False)
    counts[cells, g] = rng.poisson(20, len(cells))

X = counts.astype(np.float32)
adata = anndata.AnnData(
    X=X,
    obs=pd.DataFrame(index=pd.Index(obs_names, name="cell")),
    var=pd.DataFrame(index=pd.Index(var_names, name="gene")),
)
h5ad_path = OUT / "input.h5ad"
adata.write_h5ad(h5ad_path)
np.savetxt(OUT / "input.csv", counts, fmt="%d", delimiter=",")

detected = np.count_nonzero(counts, axis=1)
print(f"fixture: {N_CELLS} cells x {N_GENES} genes; detected genes/cell: "
      f"min={detected.min()} median={np.median(detected)} max={detected.max()}; "
      f"cells with <200 detected: {(detected < 200).sum()}")

# ------------------------------------------------- scanpy reference (runTest)
sc.settings.verbosity = 1
adata = sc.read_h5ad(h5ad_path)
adata.var_names_make_unique()

adata.var["mt"] = adata.var_names.str.startswith("MT-")
sc.pp.calculate_qc_metrics(adata, qc_vars=["mt"], percent_top=None, log1p=False, inplace=True)
print(f"max pct_counts_mt: {adata.obs.pct_counts_mt.max():.4f} (obs filter < 5 removes: "
      f"{(adata.obs.pct_counts_mt >= 5).sum()} cells)")

sc.pp.filter_cells(adata, min_genes=200)
sc.pp.filter_genes(adata, min_cells=3)
adata = adata[adata.obs.n_genes_by_counts < 5000, :]
adata = adata[adata.obs.pct_counts_mt < 5, :]
print(f"after filtering: {adata.shape}")
# filtering only selects rows/columns, so export the exact original integer
# counts (adata.X is float32 and rounds very large counts)
keep_obs = [obs_names.index(o) for o in adata.obs_names]
keep_var = [var_names.index(v) for v in adata.var_names]
np.savetxt(OUT / "filtered.csv", counts[np.ix_(keep_obs, keep_var)], fmt="%d", delimiter=",")
(OUT / "filtered_var_names.txt").write_text("\n".join(adata.var_names) + "\n")
(OUT / "filtered_obs_names.txt").write_text("\n".join(adata.obs_names) + "\n")

sc.pp.normalize_total(adata, target_sum=1e4)
sc.pp.log1p(adata)
np.savetxt(OUT / "lognorm.csv", adata.X, fmt="%.10g", delimiter=",")

sc.pp.highly_variable_genes(adata, min_mean=0.0125, max_mean=3, min_disp=0.5, n_top_genes=1000)
hvg = adata.var["highly_variable"].to_numpy()
print(f"HVG selected: {hvg.sum()} / {len(hvg)}")
(OUT / "hvg_mask.csv").write_text("\n".join(str(bool(v)).lower() for v in hvg) + "\n")

adata.raw = adata
adata = adata[:, adata.var.highly_variable]
np.savetxt(OUT / "lognorm_hvg.csv", adata.X, fmt="%.10g", delimiter=",")

sc.pp.scale(adata, max_value=10)
np.savetxt(OUT / "scaled_hvg.csv", adata.X, fmt="%.10g", delimiter=",")

sc.tl.pca(adata, svd_solver="arpack")
pca = adata.obsm["X_pca"]
PCs = adata.varm["PCs"]
pca_uns = adata.uns.get("pca", {})
print(f"PCA: X_pca {pca.shape}, PCs {PCs.shape}, uns keys: {list(pca_uns.keys())}")
np.savetxt(OUT / "pca_X.csv", pca, fmt="%.10g", delimiter=",")
np.savetxt(OUT / "pca_PCs.csv", PCs, fmt="%.10g", delimiter=",")
evr = pca_uns.get("variance_ratio", pca_uns.get("explained_variance_ratio_", pca_uns.get("explained_variance_ratio")))
ev = pca_uns.get("variance", pca_uns.get("explained_variance_", pca_uns.get("explained_variance")))
if evr is not None:
    np.savetxt(OUT / "pca_evr.csv", np.atleast_1d(evr), fmt="%.10g", delimiter=",")
if ev is not None:
    np.savetxt(OUT / "pca_ev.csv", np.atleast_1d(ev), fmt="%.10g", delimiter=",")

(OUT / "summary.txt").write_text(
    f"scanpy {sc.__version__}\n"
    f"input {N_CELLS}x{N_GENES}\n"
    f"filtered {adata.n_obs}x{int(hvg.size)} (pre-HVG)\n"
    f"hvg {int(hvg.sum())}\n"
    f"pca_X {pca.shape}\n"
)
print("done ->", OUT)
