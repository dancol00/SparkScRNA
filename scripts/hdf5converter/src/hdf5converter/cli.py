"""Command-line interface: hdf5converter -i input.h5 -o out_dir"""

from __future__ import annotations

import argparse
import sys

from .converter import convert


def build_parser() -> argparse.ArgumentParser:
    p = argparse.ArgumentParser(
        prog="hdf5converter",
        description="Convert a 10x Genomics HDF5 feature-barcode matrix "
        "(v2 per-genome or v3 /matrix layout) to parquet: "
        "input_cells.parquet (cell_id, indices, values), input_var.parquet, input_obs.parquet.",
    )
    p.add_argument("-i", "--input", required=True, help="input .h5 file")
    p.add_argument("-o", "--output", required=True, help="output directory for the parquet tables")
    p.add_argument(
        "--group",
        default=None,
        help="genome group to read in v2 files (e.g. mm10); required when the file has several",
    )
    p.add_argument(
        "--chunk-rows",
        type=int,
        default=16384,
        help="cells per parquet part-file (default 16384; peak memory ~ chunk nnz)",
    )
    p.add_argument("--compression", default="zstd", help="parquet compression (default zstd)")
    p.add_argument(
        "--max-rows",
        type=int,
        default=None,
        help="convert only the first N cells (smoke tests)",
    )
    p.add_argument(
        "--all-features",
        action="store_true",
        help="keep all feature types in v3 files (default: only 'Gene Expression' when "
        "a feature_type dataset is present)",
    )
    return p


def main(argv: list[str] | None = None) -> int:
    args = build_parser().parse_args(argv)
    try:
        convert(
            args.input,
            args.output,
            group=args.group,
            chunk_rows=args.chunk_rows,
            compression=args.compression,
            max_rows=args.max_rows,
            gex_only=not args.all_features,
            log=lambda msg: print(msg, file=sys.stderr),
        )
    except (ValueError, OSError) as e:
        print(f"error: {e}", file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
