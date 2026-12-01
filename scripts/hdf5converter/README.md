# hdf5converter

Convert a 10x Genomics HDF5 feature-barcode matrix (`.h5`) to parquet, as the
input format for the Spark pipeline (see `docs/QC_METRICS.md`, "Prerequisite:
CSV → parquet input").

Both 10x layouts are supported:

- **v3** (Cell Ranger ≥ 3): top-level `/matrix` group with
  `barcodes, data, indices, indptr, shape` and `/matrix/features/{id, name,
  feature_type, genome, ...}`. With a `feature_type` dataset present, only
  `Gene Expression` features are kept by default (`--all-features` to disable).
- **v2** (Cell Ranger 2.x legacy): one group per genome at the root
  (`/mm10`, `/hg19`, ...) with flat `barcodes, genes, gene_names, data,
  indices, indptr, shape`. Pass `--group mm10` when the file has several
  genomes.

The stored matrix is genes × cells in CSC — identical arrays to cells × genes
CSR — so each cell's nonzeros are a contiguous slice of `indices`/`data`.

## Usage

```sh
uv run hdf5converter -i input.h5 -o out_dir [--group mm10] \
    [--chunk-rows 16384] [--compression zstd] [--max-rows N] [--all-features]
```

## Output

```
out_dir/
├── input_cells.parquet/     one row per cell, a directory of part-files
│   ├── part-00000.parquet   (Spark reads the directory as a single table)
│   └── ...
├── input_var.parquet        one row per gene (driver-side, small)
└── input_obs.parquet        one row per cell (ids only; 10x h5 has no other obs metadata)
```

Schemas:

| table | columns |
|---|---|
| `input_cells` | `cell_id: string`, `indices: array<int32>` (sorted gene indices), `values: array<double>` (counts) |
| `input_var` | `gene_id: int32` (positional), `feature_id: string` (Ensembl), `name: string`, `mt: bool` (`name` starts with `MT-`), plus `feature_type`/`genome` when present |
| `input_obs` | `cell_id: string` |

Notes:

- Conversion is chunked over cells (`--chunk-rows`, default 16384), so peak
  memory is one chunk's nnz, not the whole matrix. Each part-file is one
  row group; parquet `list` offsets are int32, so a chunk must stay below
  2³¹ nnz (the converter checks and errors otherwise).
- Validation: `indptr` monotonic with `indptr[-1] == len(indices) == len(data)`
  and per-chunk index bounds (`0 <= idx < n_features`). Indices are **sorted
  ascending within each cell** during conversion (required by `Vectors.sparse`
  on the Spark side); some 10x v2 files, including this repo's `input.h5`,
  store them descending, so the sort is applied when needed.
- `values` are cast to float64 regardless of the h5 dtype (int32 in v2 raw
  files, float32 in v3); `indices` to int32 after the bounds check.
- `--max-rows N` converts only the first N cells (smoke tests); `input_obs`
  still lists all barcodes.

## Development

```sh
uv sync          # install deps (h5py, numpy, pyarrow) + dev group (pytest)
uv run pytest    # tests: synthetic v2/v3 fixtures, round-trip, validation
```
