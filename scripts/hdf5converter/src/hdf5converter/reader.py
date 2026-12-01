"""Read 10x Genomics HDF5 feature-barcode matrices (v2 and v3 layouts).

v3 (Cell Ranger >= 3): a single top-level ``/matrix`` group with datasets
``barcodes, data, indices, indptr, shape`` and a ``features`` subgroup with
``id, name, feature_type, genome, ...``. The stored matrix is genes x cells
in CSC, which is byte-for-byte cells x genes in CSR.

v2 (Cell Ranger 2.x legacy): one group per genome at the root (``/mm10``,
``/hg19``, ...) with flat datasets ``barcodes, genes, gene_names, data,
indices, indptr, shape`` and no ``features`` group.

Both are normalized here to per-cell CSR row access: ``read_cells(i0, i1)``
returns the (indices, values, indptr) slices for cells ``[i0, i1)``.
"""

from __future__ import annotations

from pathlib import Path

import h5py
import numpy as np

GENE_EXPRESSION = "Gene Expression"


def _decode_strings(arr: np.ndarray) -> np.ndarray:
    """Decode an HDF5 string dataset (fixed-length or vlen) to a str array."""
    out = np.asarray(arr)
    if out.dtype.kind == "S":
        return np.char.decode(out, "utf-8")
    if out.dtype.kind == "O":
        return np.array(
            [x.decode("utf-8") if isinstance(x, bytes) else str(x) for x in out],
            dtype=object,
        )
    return out.astype(str)


class TenXMatrix:
    """A 10x HDF5 count matrix with validated, cells-as-rows access."""

    def __init__(self, path: str | Path, group: str | None = None, gex_only: bool = True):
        self.path = str(path)
        self._f = h5py.File(self.path, "r")
        self.group_name = self._locate_group(group)
        g = self._f[self.group_name]

        shape = np.asarray(g["shape"][:]).ravel()
        if shape.size != 2:
            raise ValueError(f"{self.group_name}/shape must have 2 elements, got {shape.size}")
        self.n_features_raw, self.n_cells = (int(shape[0]), int(shape[1]))

        self._indptr = g["indptr"]
        self._indices = g["indices"]
        self._data = g["data"]
        self._validate_indptr()

        self.barcodes = _decode_strings(g["barcodes"][:])
        if len(self.barcodes) != self.n_cells:
            raise ValueError(
                f"{self.group_name}/barcodes has {len(self.barcodes)} entries, "
                f"but shape says {self.n_cells} cells"
            )

        if "features" in g:  # v3
            feat = g["features"]
            self.feature_ids = _decode_strings(feat["id"][:])
            self.gene_names = _decode_strings(feat["name"][:])
            self.feature_types = (
                _decode_strings(feat["feature_type"][:]) if "feature_type" in feat else None
            )
            self.genomes = _decode_strings(feat["genome"][:]) if "genome" in feat else None
        else:  # v2
            self.feature_ids = _decode_strings(g["genes"][:])
            self.gene_names = _decode_strings(g["gene_names"][:])
            self.feature_types = None
            self.genomes = None

        if len(self.feature_ids) != self.n_features_raw or len(self.gene_names) != self.n_features_raw:
            raise ValueError(
                f"feature count mismatch in {self.group_name}: shape={self.n_features_raw}, "
                f"ids={len(self.feature_ids)}, names={len(self.gene_names)}"
            )

        # Optional feature-type filter (v3 only): remap old feature index ->
        # new compact index, -1 for dropped features.
        self._remap: np.ndarray | None = None
        if gex_only and self.feature_types is not None:
            keep = self.feature_types == GENE_EXPRESSION
            if not keep.all():
                self._remap = np.full(self.n_features_raw, -1, dtype=np.int32)
                self._remap[keep] = np.arange(int(keep.sum()), dtype=np.int32)
                self.feature_ids = self.feature_ids[keep]
                self.gene_names = self.gene_names[keep]
                if self.feature_types is not None:
                    self.feature_types = self.feature_types[keep]
                if self.genomes is not None:
                    self.genomes = self.genomes[keep]

        self.n_genes = len(self.gene_names)
        # case-insensitive: human references use "MT-", mouse (mm10) uses "mt-"
        self.mt = np.char.startswith(np.char.upper(self.gene_names.astype(str)), "MT-")

    # ------------------------------------------------------------- layout ---

    def _locate_group(self, group: str | None) -> str:
        if "matrix" in self._f:  # v3
            if group not in (None, "matrix"):
                raise ValueError(f"--group {group!r} is for v2 files; this file has a /matrix group")
            return "matrix"
        genomes = [
            k
            for k in self._f.keys()
            if isinstance(self._f[k], h5py.Group) and "indptr" in self._f[k]
        ]
        if group is not None:
            if group.lstrip("/") not in genomes:
                raise ValueError(
                    f"group {group!r} not found; available genome groups: {sorted(genomes)}"
                )
            return "/" + group.lstrip("/")
        if len(genomes) == 1:
            return "/" + genomes[0]
        raise ValueError(
            f"v2 file with multiple genome groups {sorted(genomes)}; pass --group to pick one"
        )

    def _validate_indptr(self) -> None:
        n = self.n_cells
        if self._indptr.shape[0] != n + 1:
            raise ValueError(
                f"{self.group_name}/indptr has {self._indptr.shape[0]} entries, expected {n + 1}"
            )
        ptr = self._indptr[:]
        nnz_indices = self._indices.shape[0]
        nnz_data = self._data.shape[0]
        if ptr[0] != 0 or ptr[-1] != nnz_indices or ptr[-1] != nnz_data:
            raise ValueError(
                f"inconsistent {self.group_name}: indptr[0]={ptr[0]}, indptr[-1]={ptr[-1]}, "
                f"len(indices)={nnz_indices}, len(data)={nnz_data}"
            )
        if np.any(np.diff(ptr) < 0):
            raise ValueError(f"{self.group_name}/indptr is not monotonically non-decreasing")

    # -------------------------------------------------------------- reads ---

    def read_cells(self, i0: int, i1: int) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
        """Return (indices, values, indptr) for cells [i0, i1).

        indices are bounds-checked, sorted ascending within each cell and
        remapped through the feature filter when one is active; indptr is
        re-based to 0.
        """
        if not (0 <= i0 <= i1 <= self.n_cells):
            raise ValueError(f"bad cell range [{i0}, {i1}) for {self.n_cells} cells")
        ptr = self._indptr[i0 : i1 + 1].astype(np.int64)
        start, end = int(ptr[0]), int(ptr[-1])
        idx = self._indices[start:end]
        vals = self._data[start:end]
        if idx.size and (int(idx.min()) < 0 or int(idx.max()) >= self.n_features_raw):
            raise ValueError(
                f"indices out of bounds [0, {self.n_features_raw}) in cells [{i0}, {i0 + len(ptr) - 1}]"
            )
        idx, vals = self._sort_cells(idx, vals, ptr)
        if self._remap is not None:
            idx, vals, ptr = self._apply_remap(idx, vals, ptr)
        return idx, vals, ptr - start

    @staticmethod
    def _sort_cells(
        idx: np.ndarray, vals: np.ndarray, ptr: np.ndarray
    ) -> tuple[np.ndarray, np.ndarray]:
        """Sort indices ascending within each cell (Spark's Vectors.sparse
        requires it). Some 10x v2 files store them descending; skip the sort
        when already ascending."""
        if idx.size <= 1:
            return idx, vals
        # last nnz position of each cell (no order requirement across the boundary)
        last_of_cell = np.zeros(idx.size, dtype=bool)
        last_of_cell[ptr[1:-1] - ptr[0] - 1] = True
        if not np.any((np.diff(idx) < 0) & ~last_of_cell[:-1]):
            return idx, vals
        seg = np.repeat(np.arange(len(ptr) - 1, dtype=np.int64), np.diff(ptr))
        order = np.lexsort((idx, seg))  # stable per-cell argsort
        return idx[order], vals[order]

    def _apply_remap(
        self, idx: np.ndarray, vals: np.ndarray, ptr: np.ndarray
    ) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
        new = self._remap[idx]
        keep = new >= 0
        new_idx = new[keep].astype(np.int32)
        new_vals = vals[keep]
        seg = np.repeat(np.arange(len(ptr) - 1), np.diff(ptr))[keep]
        counts = np.bincount(seg, minlength=len(ptr) - 1)
        new_ptr = np.concatenate(([0], np.cumsum(counts))).astype(np.int64)
        return new_idx, new_vals, new_ptr

    def close(self) -> None:
        self._f.close()

    def __enter__(self) -> "TenXMatrix":
        return self

    def __exit__(self, *exc) -> None:
        self.close()
