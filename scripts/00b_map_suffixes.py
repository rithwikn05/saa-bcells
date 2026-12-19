"""Recover which sample each numeric barcode suffix (_1.._45) in the merged GEO matrix is.

Hypothesis: suffix k is the k-th BM sample in GEO series-matrix title order.
Two independent checks:
  1. cell count per suffix == Cell Ranger 'estimated number of cells' for that sample
     (Supplementary Data 4, MOESM6)
  2. bare barcodes of suffix k overlap the TCR+BCR contig barcodes of that sample far more
     than any other sample's (VDJ and GEX libraries share the GEM well)
Writes data/processed/suffix_to_sample.csv only if both checks agree for every suffix.
"""
import gzip
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import PROC, RAW, canonical_sample, library_id  # noqa: E402
from xlsx_util import read_sheet  # noqa: E402


def main():
    bcs = pd.Series(open(PROC / "bm_bin" / "barcodes.txt").read().splitlines())
    suffix = bcs.str.rsplit("_", n=1).str[1].astype(int)
    bare = bcs.str.rsplit("_", n=1).str[0]
    n_per_suffix = suffix.value_counts().sort_index()

    # GEO title order of the BM GEX samples
    with gzip.open(RAW / "GSE247531_series_matrix.txt.gz", "rt", encoding="utf8") as fh:
        for line in fh:
            if line.startswith("!Sample_title"):
                titles = [t.strip('"') for t in line.rstrip("\n").split("\t")[1:]]
    bm_titles = [t for t in titles if "_BM_" in t and not t.endswith(("_BCR", "_TCR"))]
    print(len(bm_titles), "BM GEX titles")
    hyp = pd.DataFrame({"suffix": range(1, len(bm_titles) + 1), "geo_title": bm_titles})
    hyp["sample"] = hyp.geo_title.map(canonical_sample)
    hyp["library"] = hyp.geo_title.map(library_id)

    # check 1: Supplementary Data 4 cell estimates
    s4 = read_sheet(RAW / "paper" / "MOESM6.xlsx", "Gene expression metrics")
    s4 = s4.dropna(axis=1, how="all")
    s4.columns = range(s4.shape[1])
    s4 = s4[s4[0].astype(str).str.contains("_BM_")]
    s4 = pd.DataFrame({"name": s4[0].astype(str), "est_cells": pd.to_numeric(s4[3].astype(str).str.replace(",", "").str.extract(r"^(\d+)")[0]),
                       "cells_after_filter": pd.to_numeric(s4[4].astype(str).str.replace(",", "").str.extract(r"^(\d+)")[0])})
    s4["library"] = s4.name.map(library_id)
    print("Supp Data 4 BM rows:", len(s4), "| duplicated libraries:", s4.library.duplicated().sum())
    print(s4.name.tolist())
    hyp = hyp.merge(s4[["library", "est_cells", "cells_after_filter", "name"]].drop_duplicates("library"),
                    on="library", how="left")
    hyp["n_cells_matrix"] = hyp.suffix.map(n_per_suffix)
    hyp["count_match"] = (hyp.est_cells == hyp.n_cells_matrix) | (hyp.cells_after_filter == hyp.n_cells_matrix)
    # GEO and Supplementary Data 4 disagree on which UPN4 baseline library is the 'repeat';
    # accept a count that matches another library of the same biological sample.
    s4["sample"] = s4.name.map(canonical_sample)
    same_sample_counts = s4.groupby("sample").est_cells.apply(set)
    hyp["count_match_within_sample"] = [n in same_sample_counts.get(s, set())
                                        for n, s in zip(hyp.n_cells_matrix, hyp["sample"])]
    hyp["count_match"] = hyp.count_match | hyp.count_match_within_sample

    # check 2: VDJ barcode overlap matrix (suffix x VDJ sample)
    vdj = []
    for f in ["GSE247531_TCR_filtered_contig_annotations.csv.gz", "GSE247531_BCR_filtered_contig_annotations.csv.gz"]:
        d = pd.read_csv(RAW / f, usecols=["barcode", "sampleID"])
        d["sample"] = d.sampleID.str.replace("_TCR_", "_", regex=False).str.replace("_BCR_", "_", regex=False) \
            .map(canonical_sample)
        vdj.append(d[["barcode", "sample"]])
    vdj = pd.concat(vdj).drop_duplicates()
    vdj_sets = {s: set(g.barcode) for s, g in vdj.groupby("sample")}
    rows = {}
    for k, g in bare.groupby(suffix):
        gs = set(g)
        rows[k] = {s: len(gs & v) / max(1, len(v)) for s, v in vdj_sets.items()}
    ov = pd.DataFrame(rows).T  # suffix x sample, fraction of that sample's VDJ barcodes found
    ov.to_csv(PROC / "suffix_vdj_overlap.csv")
    best = ov.idxmax(axis=1)
    srt = np.sort(ov.values, axis=1)
    hyp["vdj_best"] = hyp.suffix.map(best)
    hyp["vdj_best_frac"] = hyp.suffix.map(ov.max(axis=1))
    hyp["vdj_second_frac"] = hyp.suffix.map(pd.Series(srt[:, -2], index=ov.index))
    hyp["vdj_match"] = hyp.vdj_best == hyp["sample"]
    print(hyp.to_string())
    n_ok = (hyp.count_match & hyp.vdj_match).sum()
    print(f"both checks agree for {n_ok}/{len(hyp)} suffixes")
    hyp.to_csv(PROC / "suffix_mapping_checks.csv", index=False)
    if n_ok == len(hyp):
        hyp[["suffix", "library", "sample", "geo_title"]].to_csv(PROC / "suffix_to_sample.csv", index=False)
        print("wrote suffix_to_sample.csv")
    else:
        sys.exit("mapping not confirmed; inspect suffix_mapping_checks.csv")


if __name__ == "__main__":
    main()
