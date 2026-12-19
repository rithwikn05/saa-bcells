"""Build one AnnData from the R-exported CSC binaries, attach sample metadata, run QC.

Input:  data/processed/bm_bin/{p,i,x}.bin, genes.txt, barcodes.txt, dim.txt (from 00_rdata_to_binary.R)
Output: data/processed/bm_raw_qc.h5ad   raw counts (int32 in float32 CSR), QC-filtered cells
        results/qc/qc_per_sample.csv
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import scanpy as sc
import scipy.sparse as sp

sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import PROC, RES, load_sample_meta  # noqa: E402

BIN = PROC / "bm_bin"
OUT_QC = RES / "qc"
OUT_QC.mkdir(parents=True, exist_ok=True)


def main():
    n_genes, n_cells = map(int, open(BIN / "dim.txt").read().split())
    genes = open(BIN / "genes.txt").read().splitlines()
    barcodes = open(BIN / "barcodes.txt").read().splitlines()
    p = np.fromfile(BIN / "p.bin", dtype=np.int32).astype(np.int64)
    i = np.fromfile(BIN / "i.bin", dtype=np.int32)
    x = np.fromfile(BIN / "x.bin", dtype=np.int32).astype(np.float32)
    print(f"genes {n_genes} cells {n_cells} nnz {len(x):,}", flush=True)
    # genes x cells CSC  ==  cells x genes CSR
    X = sp.csr_matrix((x, i, p), shape=(n_cells, n_genes))
    del x, i, p

    # barcodes are '<10x barcode>_<k>'; suffix k -> library/sample was verified by 00b_map_suffixes.py
    smap = pd.read_csv(PROC / "suffix_to_sample.csv").set_index("suffix")
    bc = pd.Series(barcodes)
    obs = pd.DataFrame({"barcode": bc.str.rsplit("_", n=1).str[0].values,
                        "suffix": bc.str.rsplit("_", n=1).str[1].astype(int).values})
    obs["library"] = obs.suffix.map(smap["library"])
    obs["sample"] = obs.suffix.map(smap["sample"])
    assert obs["sample"].notna().all()
    meta = load_sample_meta()
    missing = sorted(set(obs["sample"]) - set(meta.index))
    if missing:
        print("samples without metadata:", missing)
    obs = obs.join(meta, on="sample")
    obs.index = (obs["library"] + "_" + obs["barcode"]).values
    assert obs.index.is_unique

    adata = sc.AnnData(X=X, obs=obs, var=pd.DataFrame(index=pd.Index(genes, name="gene")))
    adata.var_names_make_unique()
    adata.var["mt"] = adata.var_names.str.startswith("MT-")
    adata.var["ribo"] = adata.var_names.str.match(r"^RP[SL]\d")
    adata.var["hb"] = adata.var_names.str.match(r"^HB[AB]\d?$|^HB[ABDEGMQZ]\d?$")
    sc.pp.calculate_qc_metrics(adata, qc_vars=["mt", "ribo", "hb"], inplace=True, percent_top=None, log1p=False)

    before = adata.obs.groupby("sample").size().rename("cells_before")
    # Per-sample adaptive thresholds (MAD on log counts) plus fixed floors. The deposited matrix
    # is already filtered by the authors, so this mostly removes low-quality tails.
    keep = np.ones(adata.n_obs, bool)
    for s, idx in adata.obs.groupby("sample").indices.items():
        o = adata.obs.iloc[idx]
        lc = np.log1p(o.total_counts)
        lo = np.median(lc) - 5 * np.median(np.abs(lc - np.median(lc)))
        ok = (lc >= lo) & (o.n_genes_by_counts >= 200) & (o.pct_counts_mt <= 20)
        keep[idx] = ok.values
    adata = adata[keep].copy()
    sc.pp.filter_genes(adata, min_cells=20)
    after = adata.obs.groupby("sample").size().rename("cells_after")
    qc = pd.concat([before, after], axis=1)
    qc["median_genes"] = adata.obs.groupby("sample").n_genes_by_counts.median()
    qc["median_umis"] = adata.obs.groupby("sample").total_counts.median()
    qc["median_pct_mt"] = adata.obs.groupby("sample").pct_counts_mt.median()
    qc.to_csv(OUT_QC / "qc_per_sample.csv")
    print(qc.to_string())
    for c in adata.obs.columns:
        if adata.obs[c].dtype == object:
            adata.obs[c] = adata.obs[c].astype(str).astype("category")
    adata.write_h5ad(PROC / "bm_raw_qc.h5ad", compression="lzf")
    print("wrote", adata.shape)


if __name__ == "__main__":
    main()
