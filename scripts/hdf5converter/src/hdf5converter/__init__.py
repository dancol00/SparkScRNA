"""hdf5converter: 10x Genomics HDF5 (.h5) -> parquet converter."""

from .cli import main
from .converter import convert
from .reader import TenXMatrix

__all__ = ["main", "convert", "TenXMatrix"]
