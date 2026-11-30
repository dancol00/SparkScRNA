# Parity fixtures — scanpy reference outputs

Reference input and per-stage results produced by the old pipeline
(`old_pipeline/scanpy_test/scanpy_wf.py`, runTest) on a small synthetic
fixture (400 cells x 1500 genes, seeded). The fixture includes 60 zero-baseline
genes: 40 spiked in 1-2 surviving cells and 20 "doomed" genes spiked in >=3
cells that all fail the min_genes=200 cell filter — the doomed ones are kept
as all-zero columns only if the gene mask is counted before cell filtering
(CORRECTNESS.md #4). The Spark stages in `src/main/scala/distributed/` are
tested against these files in `src/test/scala/distributed/ParitySpec.scala`.

Files (cells x genes unless noted):

- `input.h5ad`, `input.csv` — raw counts (h5ad for scanpy, dense CSV for the
  Spark reader; rows = cells, no header)
- `filtered.csv` + `filtered_obs_names.txt` / `filtered_var_names.txt` —
  after `filter_cells(min_genes=200)`, `filter_genes(min_cells=3)` and the
  `n_genes_by_counts < 5000` / `pct_counts_mt < 5` obs filters (both are
  no-ops on this fixture: max detected genes/cell = 1269, max pct_counts_mt
  = 0.054%)
- `lognorm.csv` — after `normalize_total(target_sum=1e4)` + `log1p`
- `hvg_mask.csv` — `highly_variable` flag per filtered gene (one per line),
  from `highly_variable_genes(min_mean=0.0125, max_mean=3, min_disp=0.5,
  n_top_genes=1000)` (scanpy seurat flavor)
- `lognorm_hvg.csv` — log-normalized matrix restricted to the HVGs
- `scaled_hvg.csv` — after `sc.pp.scale(max_value=10)` on the HVG subset
- `pca_X.csv`, `pca_PCs.csv`, `pca_ev.csv`, `pca_evr.csv` — `sc.tl.pca(svd_solver='arpack')`
  projections, gene loadings (genes x 50), explained variance and ratio
- `summary.txt` — shapes and scanpy version

Regenerate (uses the venv inside `old_pipeline/scanpy_test`):

    old_pipeline/scanpy_test/.venv/bin/python src/test/resources/parity/make_reference.py <out_dir>

Note: `scanpy_wf.py` as committed has its `if __name__ == "__main__"` block
inside `runTest` after a `return`, so it does nothing when run as a script;
`make_reference.py` mirrors `runTest` step by step instead of modifying the
nested repo.
