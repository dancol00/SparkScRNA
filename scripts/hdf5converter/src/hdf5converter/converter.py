"""Chunked conversion of a 10x HDF5 matrix to parquet.

Output layout (see docs/QC_METRICS.md, "Prerequisite: CSV -> parquet input"):

    <out>/input_cells.parquet/part-XXXXX.parquet
        cell_id: string, indices: array<int32>, values: array<double>
        one row per cell; a directory of part-files read as one table
    <out>/input_var.parquet
        gene_id: int32 (positional), feature_id: string, name: string,
        mt: bool, plus feature_type / genome when present in the h5
    <out>/input_obs.parquet
        cell_id: string (10x h5 carries no other per-cell metadata)
"""

from __future__ import annotations

import time
from pathlib import Path
from typing import Callable

import numpy as np
import pyarrow as pa
import pyarrow.parquet as pq

from .reader import TenXMatrix

INT32_MAX = 2**31 - 1

CELLS_SCHEMA = pa.schema(
    [
        pa.field("cell_id", pa.string()),
        pa.field("indices", pa.list_(pa.int32())),
        pa.field("values", pa.list_(pa.float64())),
    ]
)


def _var_table(m: TenXMatrix) -> pa.Table:
    fields = [
        pa.field("gene_id", pa.int32()),
        pa.field("feature_id", pa.string()),
        pa.field("name", pa.string()),
        pa.field("mt", pa.bool_()),
    ]
    cols = [
        pa.array(np.arange(m.n_genes, dtype=np.int32), pa.int32()),
        pa.array(m.feature_ids.astype(str), pa.string()),
        pa.array(m.gene_names.astype(str), pa.string()),
        pa.array(m.mt, pa.bool_()),
    ]
    if m.feature_types is not None:
        fields.append(pa.field("feature_type", pa.string()))
        cols.append(pa.array(m.feature_types.astype(str), pa.string()))
    if m.genomes is not None:
        fields.append(pa.field("genome", pa.string()))
        cols.append(pa.array(m.genomes.astype(str), pa.string()))
    return pa.Table.from_arrays(cols, schema=pa.schema(fields))


def convert(
    input_path: str | Path,
    out_dir: str | Path,
    group: str | None = None,
    chunk_rows: int = 16384,
    compression: str = "zstd",
    max_rows: int | None = None,
    gex_only: bool = True,
    log: Callable[[str], None] = print,
) -> dict:
    """Convert a 10x h5 matrix to parquet. Returns a small summary dict."""
    if chunk_rows < 1:
        raise ValueError("chunk_rows must be >= 1")
    out = Path(out_dir)
    cells_dir = out / "input_cells.parquet"
    cells_dir.mkdir(parents=True, exist_ok=True)

    t0 = time.monotonic()
    with TenXMatrix(input_path, group=group, gex_only=gex_only) as m:
        log(
            f"{input_path}: group={m.group_name} cells={m.n_cells} "
            f"genes={m.n_genes} (raw features={m.n_features_raw})"
        )

        pq.write_table(_var_table(m), out / "input_var.parquet", compression=compression)
        pq.write_table(
            pa.table({"cell_id": pa.array(m.barcodes.astype(str), pa.string())}),
            out / "input_obs.parquet",
            compression=compression,
        )

        total = m.n_cells if max_rows is None else min(m.n_cells, max_rows)
        if max_rows is not None:
            log(f"max_rows={max_rows}: converting only the first {total} cells")

        n_parts = 0
        n_nnz = 0
        for i0 in range(0, total, chunk_rows):
            i1 = min(i0 + chunk_rows, total)
            idx, vals, ptr = m.read_cells(i0, i1)
            counts = np.diff(ptr)
            offsets = np.empty(len(counts) + 1, dtype=np.int64)
            offsets[0] = 0
            np.cumsum(counts, out=offsets[1:])
            if offsets[-1] > INT32_MAX:
                raise ValueError(
                    f"chunk [{i0}, {i1}) has {offsets[-1]} nnz > int32 max; "
                    "decrease --chunk-rows"
                )
            off32 = pa.array(offsets.astype(np.int32), pa.int32())
            table = pa.Table.from_arrays(
                [
                    pa.array(m.barcodes[i0:i1].astype(str), pa.string()),
                    pa.ListArray.from_arrays(off32, pa.array(idx.astype(np.int32), pa.int32())),
                    pa.ListArray.from_arrays(off32, pa.array(vals.astype(np.float64), pa.float64())),
                ],
                schema=CELLS_SCHEMA,
            )
            pq.write_table(
                table,
                cells_dir / f"part-{n_parts:05d}.parquet",
                compression=compression,
                row_group_size=len(counts),
            )
            n_parts += 1
            n_nnz += int(offsets[-1])
            if n_parts % 10 == 0 or i1 == total:
                log(f"  {i1}/{total} cells, {n_nnz} nnz, {n_parts} part-files")

    summary = {
        "cells": total,
        "genes": m.n_genes,
        "nnz": n_nnz,
        "part_files": n_parts,
        "seconds": round(time.monotonic() - t0, 1),
    }
    log(f"done: {summary}")
    return summary
