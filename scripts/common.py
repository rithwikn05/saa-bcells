"""Shared paths and the sample/patient metadata table."""
import gzip
import os
import re
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
RAW = ROOT / "data" / "raw"
SMOKE = bool(os.environ.get("SMOKE_DOWNSTREAM"))  # end-to-end test of 04+ on a small object
PROC = ROOT / "data" / ("processed_smoke" if SMOKE else "processed")
RES = ROOT / ("results_smoke" if SMOKE else "results")
FIG = ROOT / ("figures_smoke" if SMOKE else "figures")
# Scrublet's automatic threshold called almost nothing here (0.27% of cells, zero in most
# libraries) because the score histograms are not bimodal, so doublets are cut at a fixed score.
# 0.25 flags 1.2% of all cells (the 99th percentile of the score is 0.26).
DOUBLET_SCORE_MAX = 0.25
for d in (PROC, RES, FIG):
    d.mkdir(parents=True, exist_ok=True)

# Supplementary Data 1 (MOESM3): response at 3 and 6 months, relapse, clonal evolution.
CLINICAL = {
    #        diag    resp3   resp6  relapse evolution
    "UPN1": ("VSAA", "NA", "PR", "Y", "N"),
    "UPN2": ("VSAA", "CR", "CR", "Y", "N"),
    "UPN3": ("VSAA", "NR", "NR", "NA", "Y"),
    "UPN4": ("VSAA", "Off", "Off", "NA", "N"),
    "UPN5": ("VSAA", "Off", "Off", "NA", "N"),
    "UPN6": ("VSAA", "NR", "Off", "NA", "Y"),
    "UPN7": ("VSAA", "PR", "PR", "N", "N"),
    "UPN8": ("VSAA", "PR", "PR", "Y", "N"),
    "UPN9": ("VSAA", "NR", "PR", "N", "Y"),
    "UPN10": ("SAA", "PR", "PR", "NA", "Y"),
    "UPN11": ("SAA", "PR", "PR", "N", "Y"),
    "UPN12": ("SAA", "PR", "PR", "Y", "Y"),
    "UPN13": ("VSAA", "PR", "PR", "N", "N"),
    "UPN14": ("VSAA", "NR", "PR", "Y", "N"),
    "UPN15": ("SAA", "Off", "Off", "NA", "Y"),
    "UPN16": ("VSAA", "PR", "CR", "N", "N"),
    "UPN17": ("SAA", "PR", "PR", "N", "N"),
    "UPN18": ("VSAA", "PR", "CR", "N", "N"),
    "UPN19": ("SAA", "CR", "CR", "N", "N"),
    "UPN20": ("SAA", "PR", "PR", "N", "N"),
}

# Source data, Extended Data Fig. 21a: therapeutic score = change in the mean standardized
# blood-count score (ANC, platelets, reticulocytes) from baseline to 6 months.
THERAPEUTIC_SCORE = {
    "UPN1": 2.108849, "UPN2": 3.164849, "UPN3": 0.449229, "UPN7": 1.855652, "UPN8": 4.080387,
    "UPN9": 1.37666, "UPN10": 1.773547, "UPN11": 1.766747, "UPN12": 1.416949, "UPN13": 2.002861,
    "UPN14": 1.496126, "UPN16": 1.99054, "UPN17": 2.657349, "UPN18": 1.96295, "UPN19": 1.200401,
    "UPN20": 0.641395,
}
# Extended Data Fig. 11e: the authors' split at 6 months into CR / strong PR vs NR / weak PR.
GOOD_RESPONSE = {"UPN1", "UPN2", "UPN7", "UPN8", "UPN13", "UPN16", "UPN17", "UPN18", "UPN19"}
POOR_RESPONSE = {"UPN3", "UPN9", "UPN10", "UPN11", "UPN12", "UPN14", "UPN20"}

# Extended Data Fig. 11a: blood counts before and after treatment (ANC 10^9/L, PLT 10^9/L, ARC 10^9/L).
BLOOD = {
    "UPN2": (0.07, 2.91, 4, 136, 12.6, 80), "UPN3": (0.15, 0.06, 1, 12, 4.6, 20.7),
    "UPN7": (0.02, 1.33, 4, 80, 7.6, 50.9), "UPN8": (0.02, 2.98, 2, 64, 12.1, 129.8),
    "UPN9": (0.1, 0.58, 2, 40, 6.4, 47.4), "UPN10": (0.44, 1.86, 8, 37, 15.2, 64.6),
    "UPN11": (0.77, 3.2, 6, 19, 52.6, 95.4), "UPN12": (0.67, 1.29, 9, 43, 53.4, 95.5),
    "UPN13": (0.18, 1.95, 1, 53, 18.8, 68.7), "UPN14": (0.05, 0.94, 1, 29, 8.2, 52.1),
    "UPN16": (0.0, 1.14, 1, 155, 5.8, 38.8), "UPN17": (1.0, 2.94, 14, 111, 43.3, 107.3),
    "UPN18": (0.13, 1.0, 1, 106, 8.5, 53.9), "UPN19": (0.79, 1.99, 13, 198, 36.5, 31.0),
    "UPN20": (0.48, 1.76, 41, 36, 29.6, 43.4),
}


def _parse(name):
    name = re.sub(r"_(BCR|TCR)$", "", name)
    repeat = "_repeat" in name
    name = name.replace("_repeat", "")
    m = re.match(r"(UPN\d+)_.*?(baseline|baselin|pre|3M|6M|HD\d)$", name)
    if not m:
        raise ValueError(f"unrecognised sample name: {name}")
    tp = "baseline" if m.group(2) in ("pre", "baselin") else m.group(2)
    return f"{m.group(1)}_{tp}", repeat


def canonical_sample(name):
    """Map any GEO title / VDJ sampleID / metrics row onto UPN<n>_<timepoint>.
    A technical re-run ('_repeat') maps to the same biological sample."""
    return _parse(name)[0]


def library_id(name):
    """Like canonical_sample, but a re-run library keeps its own id (suffix '_rep')."""
    s, rep = _parse(name)
    return s + ("_rep" if rep else "")


def _series_matrix_bm():
    """Sex and age for each BM GEX sample from the GEO series matrix."""
    rows = {}
    with gzip.open(RAW / "GSE247531_series_matrix.txt.gz", "rt", encoding="utf8") as fh:
        for line in fh:
            if line.startswith("!Sample_title") or line.startswith("!Sample_characteristics_ch1") \
                    or line.startswith("!Sample_geo_accession"):
                key = line.split("\t")[0]
                vals = [v.strip().strip('"') for v in line.rstrip("\n").split("\t")[1:]]
                rows.setdefault(key, []).append(vals)
    titles = rows["!Sample_title"][0]
    gsm = rows["!Sample_geo_accession"][0]
    out = []
    for j, t in enumerate(titles):
        if "_BM_" not in t or t.endswith("_BCR") or t.endswith("_TCR") or "_repeat" in t:
            continue
        rec = {"gsm": gsm[j], "geo_title": t}
        for ch in rows["!Sample_characteristics_ch1"]:
            if ": " in ch[j]:
                k, v = ch[j].split(": ", 1)
                rec[k.strip()] = v.strip()
        out.append(rec)
    df = pd.DataFrame(out)
    df["sample"] = df.geo_title.map(canonical_sample)
    return df.set_index("sample")


def load_sample_meta():
    sm = _series_matrix_bm()
    meta = pd.DataFrame(index=sm.index)
    meta["gsm"] = sm["gsm"]
    meta["sex"] = sm["Sex"]
    meta["age"] = pd.to_numeric(sm["age"], errors="coerce")
    meta["patient"] = [s.split("_")[0] for s in meta.index]
    meta["timepoint"] = [s.split("_")[1] for s in meta.index]
    meta["condition"] = np.where(meta.timepoint.str.startswith("HD"), "HD", "SAA")
    meta.loc[meta.condition == "HD", "timepoint"] = "HD"
    meta["phase"] = meta.timepoint.map({"baseline": "pre", "3M": "post", "6M": "post", "HD": "HD"})
    clin = pd.DataFrame.from_dict(CLINICAL, orient="index",
                                  columns=["diagnosis", "resp_3m", "resp_6m", "relapse", "evolution"])
    meta = meta.join(clin, on="patient")
    meta["therapeutic_score"] = meta.patient.map(THERAPEUTIC_SCORE)
    meta["response_group"] = np.select(
        [meta.patient.isin(GOOD_RESPONSE), meta.patient.isin(POOR_RESPONSE)], ["good", "poor"], default="NA")
    meta.loc[meta.condition == "HD", ["diagnosis", "resp_3m", "resp_6m", "relapse", "evolution"]] = "HD"
    meta.loc[meta.condition == "HD", "response_group"] = "HD"
    meta["early_nr"] = np.where(meta.resp_3m == "NR", "NR3M",
                                np.where(meta.resp_3m.isin(["CR", "PR"]), "R3M", "NA"))
    # 'group' is the label the MrVI analysis colours by: HD, then patients by phase and response
    meta["group"] = np.where(meta.condition == "HD", "HD", meta.phase + "_" + meta.response_group)
    meta.index.name = "sample"
    return meta.sort_index()


def patient_meta():
    m = load_sample_meta()
    cols = ["patient", "sex", "age", "condition", "diagnosis", "resp_3m", "resp_6m", "relapse",
            "evolution", "therapeutic_score", "response_group", "early_nr"]
    p = m[cols].drop_duplicates("patient").set_index("patient")
    blood = pd.DataFrame.from_dict(BLOOD, orient="index",
                                   columns=["anc_pre", "anc_post", "plt_pre", "plt_post", "arc_pre", "arc_post"])
    return p.join(blood)


def hvg(adata, n_top_genes, layer="counts", batch_key="sample"):
    """seurat_v3 HVGs on counts, robust to the loess failing on small or sparse batches:
    try per-batch with the default span, then a wider span, then without batches."""
    import scanpy as sc
    for kw in ({"batch_key": batch_key}, {"batch_key": batch_key, "span": 0.6}, {}):
        try:
            sc.pp.highly_variable_genes(adata, n_top_genes=n_top_genes, flavor="seurat_v3", layer=layer,
                                        subset=False, **kw)
            print("HVG selection:", kw or "no batch key", flush=True)
            return
        except ValueError as e:
            print("HVG attempt failed", kw, e, flush=True)
    raise RuntimeError("HVG selection failed")


def pcoa(D, k=2):
    """Classical multidimensional scaling of a distance matrix; returns coordinates and the
    share of positive eigenvalue mass on each axis."""
    n = D.shape[0]
    J = np.eye(n) - 1.0 / n
    B = -0.5 * J @ (D ** 2) @ J
    w, v = np.linalg.eigh(B)
    order = np.argsort(w)[::-1][:k]
    return v[:, order] * np.sqrt(np.maximum(w[order], 0)), w[order] / w[w > 0].sum()
