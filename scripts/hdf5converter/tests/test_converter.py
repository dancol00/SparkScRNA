"""Round-trip and validation tests for the 10x h5 -> parquet converter."""

from __future__ import annotations

import numpy as np
import pyarrow.parquet as pq
import pytest
import h5py

from hdf5converter import convert
from hdf5converter.reader import TenXMatrix


def csr_from_dense(dense: np.ndarray):
    """cells x genes dense -> (indptr, indices, data), sorted indices per cell."""
    n_cells, n_genes = dense.shape
    indptr = np.zeros(n_cells + 1, dtype=np.int64)
    indices = []
    data = []
    for i in range(n_cells):
        nz = np.flatnonzero(dense[i])
        indices.append(nz)
        data.append(dense[i, nz])
        indptr[i + 1] = indptr[i] + len(nz)
    return indptr, np.concatenate(indices).astype(np.int64), np.concatenate(data)


def write_v2(path, group, dense, barcodes, gene_ids, gene_names, data_dtype=np.int32, mode="w"):
    indptr, indices, data = csr_from_dense(dense)
    with h5py.File(path, mode) as f:
        g = f.create_group(group)
        g.create_dataset("shape", data=np.array(dense.T.shape, dtype=np.int32))
        g.create_dataset("indptr", data=indptr)
        g.create_dataset("indices", data=indices)
        g.create_dataset("data", data=data.astype(data_dtype))
        g.create_dataset("barcodes", data=np.array(barcodes, dtype="S20"))
        g.create_dataset("genes", data=np.array(gene_ids, dtype="S18"))
        g.create_dataset("gene_names", data=np.array(gene_names, dtype="S14"))


def write_v3(path, dense, barcodes, feature_ids, names, feature_types, genomes=None):
    indptr, indices, data = csr_from_dense(dense)
    with h5py.File(path, "w") as f:
        g = f.create_group("matrix")
        g.create_dataset("shape", data=np.array(dense.T.shape, dtype=np.int32))
        g.create_dataset("indptr", data=indptr)
        g.create_dataset("indices", data=indices.astype(np.int32))
        g.create_dataset("data", data=data.astype(np.float32))
        g.create_dataset("barcodes", data=np.array(barcodes, dtype="S18"))
        feat = g.create_group("features")
        feat.create_dataset("id", data=np.array(feature_ids, dtype="S18"))
        feat.create_dataset("name", data=np.array(names, dtype="S14"))
        feat.create_dataset("feature_type", data=np.array(feature_types, dtype="S24"))
        if genomes is not None:
            feat.create_dataset("genome", data=np.array(genomes, dtype="S8"))


# 5 cells x 6 genes; genes 0-1 are MT-
DENSE = np.array(
    [
        [5, 0, 3, 0, 1, 0],
        [0, 2, 0, 4, 0, 0],
        [1, 1, 1, 1, 1, 1],
        [0, 0, 0, 0, 0, 0],  # empty cell
        [7, 0, 0, 2, 0, 9],
    ],
    dtype=np.int64,
)
BARCODES = [f"CELL{i}-1" for i in range(5)]
GENE_IDS = [f"ENSG{i:05d}" for i in range(6)]
GENE_NAMES = ["MT-ND1", "MT-CO1", "GAPDH", "ACTB", "TP53", "EGFR"]


def read_cells_table(out_dir):
    return pq.read_table(out_dir / "input_cells.parquet")


def expected_rows():
    indptr, indices, data = csr_from_dense(DENSE)
    rows = []
    for i in range(len(BARCODES)):
        s, e = indptr[i], indptr[i + 1]
        rows.append((BARCODES[i], indices[s:e].tolist(), data[s:e].astype(float).tolist()))
    return rows


def test_v2_roundtrip(tmp_path):
    h5 = tmp_path / "raw.h5"
    write_v2(h5, "mm10", DENSE, BARCODES, GENE_IDS, GENE_NAMES)
    out = tmp_path / "out"
    summary = convert(h5, out, group="mm10", chunk_rows=2, log=lambda m: None)

    assert summary["cells"] == 5 and summary["genes"] == 6
    assert summary["part_files"] == 3  # ceil(5 / 2)

    t = read_cells_table(out)
    assert t.schema.field("cell_id").type == __import__("pyarrow").string()
    assert t.schema.field("indices").type == __import__("pyarrow").list_(__import__("pyarrow").int32())
    assert t.schema.field("values").type == __import__("pyarrow").list_(__import__("pyarrow").float64())
    assert t.num_rows == 5

    got = [
        (t["cell_id"][i].as_py(), t["indices"][i].as_py(), t["values"][i].as_py())
        for i in range(t.num_rows)
    ]
    assert got == expected_rows()

    var = pq.read_table(out / "input_var.parquet")
    assert var.column("gene_id").to_pylist() == list(range(6))
    assert var.column("feature_id").to_pylist() == GENE_IDS
    assert var.column("name").to_pylist() == GENE_NAMES
    assert var.column("mt").to_pylist() == [True, True, False, False, False, False]

    obs = pq.read_table(out / "input_obs.parquet")
    assert obs.column("cell_id").to_pylist() == BARCODES


def test_v2_single_genome_autodetect(tmp_path):
    h5 = tmp_path / "raw.h5"
    write_v2(h5, "hg19", DENSE, BARCODES, GENE_IDS, GENE_NAMES)
    with TenXMatrix(h5) as m:
        assert m.group_name == "/hg19"
        assert m.n_cells == 5 and m.n_genes == 6


def test_v2_multi_genome_requires_group(tmp_path):
    h5 = tmp_path / "raw_multi.h5"
    write_v2(h5, "hg19", DENSE, BARCODES, GENE_IDS, GENE_NAMES)
    write_v2(h5, "mm10", DENSE, BARCODES, GENE_IDS, GENE_NAMES, mode="a")
    with pytest.raises(ValueError, match="--group"):
        TenXMatrix(h5)
    with TenXMatrix(h5, group="mm10") as m:
        assert m.group_name == "/mm10"
    with pytest.raises(ValueError, match="not found"):
        TenXMatrix(h5, group=" GRCh38 ")


# 5 cells x 8 features: the 6 genes with 2 Antibody Capture features (CD4, CD8)
# inserted at positions 2-3, so gex_only must remap indices around them
CD = np.array([[0, 10], [3, 0], [0, 0], [0, 0], [2, 0]], dtype=np.int64)
DENSE8 = np.hstack([DENSE[:, :2], CD, DENSE[:, 2:]])
NAMES8 = ["MT-ND1", "MT-CO1", "CD4", "CD8", "GAPDH", "ACTB", "TP53", "EGFR"]
FIDS8 = GENE_IDS[:2] + ["FB0001", "FB0002"] + GENE_IDS[2:]
FTYPES8 = ["Gene Expression", "Gene Expression", "Antibody Capture", "Antibody Capture",
           "Gene Expression", "Gene Expression", "Gene Expression", "Gene Expression"]


def test_v3_roundtrip_gex_only(tmp_path):
    h5 = tmp_path / "filtered_feature_bc_matrix.h5"
    write_v3(h5, DENSE8, BARCODES, FIDS8, NAMES8, FTYPES8, genomes=["mm10"] * 8)
    out = tmp_path / "out"
    convert(h5, out, log=lambda m: None)

    # default gex_only: keeps the 6 gene-expression features, remapped to 0..5
    t = read_cells_table(out)
    var = pq.read_table(out / "input_var.parquet")
    assert var.num_rows == 6
    assert var.column("name").to_pylist() == GENE_NAMES
    assert var.column("feature_type").to_pylist() == ["Gene Expression"] * 6
    assert var.column("genome").to_pylist() == ["mm10"] * 6

    # gene columns map back to their original positions, so rows match DENSE
    got = [
        (t["cell_id"][i].as_py(), t["indices"][i].as_py(), t["values"][i].as_py())
        for i in range(t.num_rows)
    ]
    assert got == expected_rows()


def test_v3_all_features(tmp_path):
    h5 = tmp_path / "fb.h5"
    write_v3(h5, DENSE8, BARCODES, FIDS8, NAMES8, FTYPES8)
    out = tmp_path / "out"
    convert(h5, out, gex_only=False, log=lambda m: None)
    var = pq.read_table(out / "input_var.parquet")
    assert var.num_rows == 8
    t = read_cells_table(out)
    # cell 0 nonzeros in file order: features [0, 3, 4, 6] -> values [5, 10, 3, 1]
    assert t["indices"][0].as_py() == [0, 3, 4, 6]
    assert t["values"][0].as_py() == [5.0, 10.0, 3.0, 1.0]


def test_max_rows(tmp_path):
    h5 = tmp_path / "raw.h5"
    write_v2(h5, "mm10", DENSE, BARCODES, GENE_IDS, GENE_NAMES)
    out = tmp_path / "out"
    summary = convert(h5, out, max_rows=3, log=lambda m: None)
    assert summary["cells"] == 3
    assert read_cells_table(out).num_rows == 3
    # obs still describes the whole file
    assert pq.read_table(out / "input_obs.parquet").num_rows == 5


def test_bad_indptr_rejected(tmp_path):
    h5 = tmp_path / "bad.h5"
    write_v2(h5, "mm10", DENSE, BARCODES, GENE_IDS, GENE_NAMES)
    with h5py.File(h5, "r+") as f:
        ptr = f["mm10/indptr"][:]
        ptr[3] = ptr[2] - 1  # non-monotonic
        f["mm10/indptr"][:] = ptr
    with pytest.raises(ValueError, match="monotonically"):
        TenXMatrix(h5, group="mm10")


def test_out_of_bounds_indices_rejected(tmp_path):
    h5 = tmp_path / "bad2.h5"
    write_v2(h5, "mm10", DENSE, BARCODES, GENE_IDS, GENE_NAMES)
    with h5py.File(h5, "r+") as f:
        f["mm10/indices"][0] = 999
    with pytest.raises(ValueError, match="out of bounds"):
        convert(h5, tmp_path / "out", group="mm10", log=lambda m: None)


def test_unsorted_indices_sorted_on_output(tmp_path):
    # the real input.h5 stores indices descending within each cell;
    # the converter must normalize to ascending for Vectors.sparse
    h5 = tmp_path / "desc.h5"
    indptr, indices, data = csr_from_dense(DENSE)
    with h5py.File(h5, "w") as f:
        g = f.create_group("mm10")
        g.create_dataset("shape", data=np.array(DENSE.T.shape, dtype=np.int32))
        g.create_dataset("indptr", data=indptr)
        desc_idx, desc_data = [], []
        for i in range(len(BARCODES)):
            s, e = indptr[i], indptr[i + 1]
            desc_idx.append(indices[s:e][::-1])
            desc_data.append(data[s:e][::-1])
        g.create_dataset("indices", data=np.concatenate(desc_idx))
        g.create_dataset("data", data=np.concatenate(desc_data))
        g.create_dataset("barcodes", data=np.array(BARCODES, dtype="S20"))
        g.create_dataset("genes", data=np.array(GENE_IDS, dtype="S18"))
        g.create_dataset("gene_names", data=np.array(GENE_NAMES, dtype="S14"))
    out = tmp_path / "out"
    convert(h5, out, group="mm10", log=lambda m: None)
    t = read_cells_table(out)
    got = [
        (t["cell_id"][i].as_py(), t["indices"][i].as_py(), t["values"][i].as_py())
        for i in range(t.num_rows)
    ]
    assert got == expected_rows()


def test_mt_flag_case_insensitive(tmp_path):
    dense = np.array([[1, 2, 3, 4]], dtype=np.int64)
    names = ["MT-ND1", "mt-Cytb", "GAPDH", "Xkr4"]
    h5 = tmp_path / "mouse.h5"
    write_v2(h5, "mm10", dense, ["C1-1"], [f"ENSG{i}" for i in range(4)], names)
    out = tmp_path / "out"
    convert(h5, out, group="mm10", log=lambda m: None)
    var = pq.read_table(out / "input_var.parquet")
    assert var.column("mt").to_pylist() == [True, True, False, False]


def test_float32_data_cast_to_double(tmp_path):
    h5 = tmp_path / "f32.h5"
    write_v2(h5, "mm10", DENSE, BARCODES, GENE_IDS, GENE_NAMES, data_dtype=np.float32)
    out = tmp_path / "out"
    convert(h5, out, group="mm10", log=lambda m: None)
    t = read_cells_table(out)
    assert t.schema.field("values").type.value_type == __import__("pyarrow").float64()
    assert t["values"][0].as_py() == [5.0, 3.0, 1.0]
