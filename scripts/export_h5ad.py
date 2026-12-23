#!/usr/bin/env python3
"""Export gene count bridge -> h5ad (CPU serialization only; no numeric analysis).

Uses the venv python (h5py/numpy only) to write a minimal valid h5ad with:
  X : CSC matrix (cells x genes), encoding-type csc_matrix
  obs : _index, perturbation (= sample name), ncounts, ngenes
  var : _index (gene symbol/id), gene_ids
The file is consumed by 06_perturbseq_gpu/h5ad_io_bridge.py (stage1 contract).
"""
from __future__ import annotations

import argparse
import json
import time
from pathlib import Path

import h5py
import numpy as np


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--bridge", required=True)
    ap.add_argument("--out", required=True)
    args = ap.parse_args()
    t0 = time.perf_counter()
    b = Path(args.bridge)
    meta = np.load(b / "meta.npz", allow_pickle=False)
    genes = meta["genes"].astype(str)
    gene_ids = meta["gene_ids"].astype(str) if "gene_ids" in meta.files else genes
    labels = meta["labels"].astype(str)
    ncounts = meta["ncounts"].astype(np.float64)
    ngenes = meta["ngenes"].astype(np.int32)
    n_cells = int(meta["n_cells"])
    n_genes = int(meta["n_genes"])
    data = np.fromfile(b / "X_data.f32", dtype=np.float32)
    indices = np.fromfile(b / "X_indices.i32", dtype=np.int32)
    indptr = np.fromfile(b / "X_indptr.i32", dtype=np.int32)
    if len(indptr) != n_genes + 1:
        raise SystemExit(f"bad indptr len {len(indptr)} for n_genes={n_genes}")
    if int(indptr[-1]) != data.size or data.size != indices.size:
        raise SystemExit("bridge data/indices/indptr size mismatch")
    if len(labels) != n_cells or len(ncounts) != n_cells or len(ngenes) != n_cells:
        raise SystemExit("bridge obs length mismatch")
    if len(genes) != n_genes:
        raise SystemExit("bridge genes length mismatch")

    out = Path(args.out)
    out.parent.mkdir(parents=True, exist_ok=True)
    sdt = h5py.string_dtype(encoding="utf-8")
    with h5py.File(out, "w") as f:
        f.attrs["h5ad-encoding-version"] = "0.1.0"
        gx = f.create_group("X")
        gx.attrs["encoding-type"] = "csc_matrix"
        gx.attrs["encoding-version"] = "0.1.0"
        gx.attrs["shape"] = np.asarray([n_cells, n_genes], dtype=np.int64)
        gx.create_dataset("data", data=data)
        gx.create_dataset("indices", data=indices)
        gx.create_dataset("indptr", data=indptr)

        gobs = f.create_group("obs")
        gobs.attrs["encoding-type"] = "dataframe"
        gobs.attrs["encoding-version"] = "0.2.0"
        gobs.attrs["_index"] = "_index"
        gobs.attrs["column-order"] = np.asarray(["perturbation", "ncounts", "ngenes"], dtype=object)
        gobs.create_dataset("_index", data=labels.astype(object), dtype=sdt)
        gobs.create_dataset("perturbation", data=labels.astype(object), dtype=sdt)
        gobs.create_dataset("ncounts", data=ncounts)
        gobs.create_dataset("ngenes", data=ngenes)

        gvar = f.create_group("var")
        gvar.attrs["encoding-type"] = "dataframe"
        gvar.attrs["encoding-version"] = "0.2.0"
        gvar.attrs["_index"] = "_index"
        gvar.attrs["column-order"] = np.asarray(["gene_ids"], dtype=object)
        gvar.create_dataset("_index", data=genes.astype(object), dtype=sdt)
        gvar.create_dataset("gene_ids", data=gene_ids.astype(object), dtype=sdt)

        f.create_group("uns")

    print(json.dumps({"ok": True, "stage": "export_h5ad", "h5ad": str(out),
                      "n_cells": n_cells, "n_genes": n_genes, "nnz": int(data.size),
                      "wall_s": round(time.perf_counter() - t0, 3)}))


if __name__ == "__main__":
    main()
