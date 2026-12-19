"""Assign mature B states to Leiden clusters (resolution 1.0 on the scVI latent).

Rules are applied per cluster to features computed here from the cells themselves, so they do
not depend on cluster numbering (a rerun of 04 can renumber clusters):
  1. top CellTypist label not B and few BCRs                   -> contaminant (dropped)
  2. >= 15% T/NK labels or mean CD3E >= 1                       -> doublet, B + T/NK (dropped)
  3. >= 8% erythroid labels or mean HBB >= 5                    -> doublet, B + erythroid (dropped)
  4. low RNA (median genes < 0.75 x the median over clusters) with a low-confidence or mixed
     CellTypist call                                            -> Unresolved (kept, not interpreted)
  5. plasma programme (JCHAIN, MZB1, plasma score)              -> Plasmablast if cycling, else Plasma cell
  6. interferon score > 1                                       -> IFN-stimulated B
  7. CellTypist 'Age-associated B' or ITGAX and FCRL5 high      -> Atypical memory (ABC)
  8. MKI67 high                                                 -> Cycling B
  9. CellTypist Transitional / Naive / Memory                   -> Transitional / Naive / Memory B
Memory B cells do not separate by isotype in expression space at any resolution tried, and
calling isotype from constant-region reads mislabels unswitched cells (ambient IgA/IgG from
plasma cells), so memory is one state; its class-switched share per sample comes from VDJ.
OVERRIDES can relabel a cluster by hand, with its reason.

Output: data/processed/bmature_states.h5ad / .parquet, results/bstates/*.csv, figures/bcell_*.png
"""
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
import scanpy as sc  # noqa: E402

sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import FIG, PROC, RES  # noqa: E402

OUT = RES / "bstates"
KEY = "leiden_1.0"
OVERRIDES = {}  # cluster -> (state, reason)
DROP = {"contaminant", "doublet (B + T/NK)", "doublet (B + erythroid)"}

STATE_ORDER = ["Transitional", "Naive", "Memory B", "Atypical memory (ABC)", "IFN-stimulated B", "Cycling B",
               "Plasmablast", "Plasma cell", "Unresolved"]
DOTPLOT = {"Naive": ["IGHD", "TCL1A", "FCER2", "IL4R"], "Memory": ["CD27", "TNFRSF13B", "AIM2"],
           "Atypical": ["ITGAX", "TBX21", "FCRL5", "ZEB2"], "IFN": ["IFI44L", "MX1"],
           "Isotype": ["IGHM", "IGHG1", "IGHA1"], "Plasma": ["JCHAIN", "MZB1", "XBP1", "PRDM1"],
           "Cycling": ["MKI67", "TOP2A"], "QC": ["CD3E", "HBB", "LYZ"]}
T_NK = ("T cell", "T cells", "NK", "MAIT", "ILC")
ERY = ("erythro", "Erythro")


def cluster_features(m):
    """Per-cluster features for the rules, from the cells."""
    o = m.obs
    g = o.groupby(KEY, observed=True)
    labels = pd.crosstab(o[KEY], o["ct_low"].astype(str), normalize="index")
    tnk = labels[[c for c in labels.columns if any(k in c for k in T_NK) and "B cell" not in c]].sum(1)
    ery = labels[[c for c in labels.columns if any(k in c for k in ERY)]].sum(1)
    expr = {}
    for gene in ["CD3E", "HBB", "LYZ", "JCHAIN", "MZB1", "MKI67", "ITGAX", "FCRL5", "CD27", "IGHD", "TCL1A"]:
        if gene in m.var_names:
            v = np.asarray(m[:, gene].X.todense()).ravel()
            expr[gene] = pd.Series(v, index=m.obs_names).groupby(o[KEY], observed=True).mean()
    known = o["isotype"].isin(["IgM", "IgD", "IgG", "IgA", "IgE"])
    sw = o["isotype"].isin(["IgG", "IgA", "IgE"])
    f = pd.DataFrame({
        "n": g.size(), "n_samples": g["sample"].nunique(),
        "frac_bcr": g["has_heavy"].mean(),
        "frac_switched": sw.groupby(o[KEY], observed=True).sum() / known.groupby(o[KEY], observed=True).sum(),
        "shm": g["shm"].mean(),
        "median_genes": g["n_genes_by_counts"].median(),
        "ct_conf": g["ct_low_conf"].median(),
        "top_celltypist": labels.idxmax(axis=1), "top_ct_frac": labels.max(axis=1),
        "frac_T_NK_labels": tnk, "frac_erythroid_labels": ery,
        "score_plasma": g["score_Plasmablast/plasma"].mean(), "score_ifn": g["score_Interferon"].mean(),
        "doublet_score": g["doublet_score"].mean(),
        "frac_pre": g["phase"].apply(lambda x: (x == "pre").mean()),
        "frac_post": g["phase"].apply(lambda x: (x == "post").mean()),
        "frac_HD": g["phase"].apply(lambda x: (x == "HD").mean()),
    })
    f = f.join(pd.DataFrame(expr))
    f.index = f.index.astype(str)
    return f


def rule(r, low_genes):
    top = str(r.top_celltypist)
    b_like = any(k in top for k in ("B cell", "Plasma", "Plasmablast", "pre-B", "Pre-B", "Pro-B"))
    if not b_like and r.frac_bcr < 0.3:
        return "contaminant"
    if r.frac_T_NK_labels >= 0.15 or r.get("CD3E", 0) >= 1.0:
        return "doublet (B + T/NK)"
    if r.frac_erythroid_labels >= 0.08 or r.get("HBB", 0) >= 5.0:
        return "doublet (B + erythroid)"
    if r.median_genes < low_genes and (r.ct_conf < 0.6 or r.top_ct_frac < 0.5):
        return "Unresolved"
    if r.get("JCHAIN", 0) > 1.5 and r.get("MZB1", 0) > 1.5 and r.score_plasma > 0.5:
        return "Plasmablast" if r.get("MKI67", 0) > 0.3 else "Plasma cell"
    if r.score_ifn > 1.0:
        return "IFN-stimulated B"
    if "Age-associated" in top or (r.get("ITGAX", 0) > 0.5 and r.get("FCRL5", 0) > 0.5):
        return "Atypical memory (ABC)"
    if r.get("MKI67", 0) > 0.5:
        return "Cycling B"
    if "Transitional" in top:
        return "Transitional"
    if "Naive" in top:
        return "Naive"
    if "Memory" in top or "memory" in top:
        return "Memory B"
    if "Plasma" in top:
        return "Plasma cell"
    return "Unresolved"


def main():
    m = sc.read_h5ad(PROC / "bmature.h5ad")
    # VDJ switched flag: 1/0 only for heavy chains with an assembled constant gene
    known_iso = m.obs["isotype"].isin(["IgM", "IgD", "IgG", "IgA", "IgE"]).values
    m.obs["switched"] = np.where(known_iso, m.obs["isotype"].isin(["IgG", "IgA", "IgE"]).values.astype(float),
                                 np.nan)
    feats = cluster_features(m)
    low_genes = 0.75 * feats.median_genes.median()
    calls = {c: rule(r, low_genes) for c, r in feats.iterrows()}
    for c, (st, why) in OVERRIDES.items():
        calls[str(c)] = st
    feats["state"] = pd.Series(calls)
    feats["override_reason"] = pd.Series({str(c): why for c, (st, why) in OVERRIDES.items()})
    feats.to_csv(OUT / "cluster_to_state.csv")
    cols = ["n", "n_samples", "top_celltypist", "top_ct_frac", "ct_conf", "median_genes", "frac_T_NK_labels",
            "frac_erythroid_labels", "frac_bcr", "frac_switched", "frac_pre", "frac_post", "frac_HD", "state"]
    print(f"low-RNA threshold: {low_genes:.0f} genes")
    print(feats[cols].round(2).to_string(), flush=True)

    m.obs["state"] = m.obs[KEY].astype(str).map(calls)
    dropped = m.obs["state"].value_counts().reindex(sorted(DROP)).fillna(0).astype(int)
    pd.crosstab(m.obs["sample"], m.obs["state"]).to_csv(OUT / "state_counts_per_sample_incl_dropped.csv")
    print("dropping:", dropped.to_dict(), flush=True)
    m = m[~m.obs["state"].isin(DROP)].copy()
    present = [s for s in STATE_ORDER if s in set(m.obs["state"])] + sorted(set(m.obs["state"]) - set(STATE_ORDER))
    m.obs["state"] = pd.Categorical(m.obs["state"], categories=present)

    # tables
    counts = pd.crosstab(m.obs["sample"], m.obs["state"])
    counts.to_csv(OUT / "state_counts_per_sample.csv")
    counts.div(counts.sum(1), axis=0).to_csv(OUT / "state_fractions_per_sample.csv")
    iso = pd.crosstab(m.obs["state"], m.obs["isotype"], normalize="index")
    iso.to_csv(OUT / "state_isotype_mix.csv")
    shm = m.obs.groupby("state", observed=True)["shm"].describe()
    shm.to_csv(OUT / "state_shm.csv")
    # class-switched share of each state per sample, from VDJ
    sw = m.obs[m.obs["switched"].notna()].groupby(["sample", "state"], observed=True)["switched"] \
        .agg(["mean", "size"]).reset_index()
    sw.to_csv(OUT / "switched_share_by_state_per_sample.csv", index=False)
    n_trans = int((m.obs["ct_low"] == "Transitional B cells").sum())
    print(f"cells with a per-cell CellTypist 'Transitional B cells' label: {n_trans}")
    print(counts.sum().to_string())
    print(iso.round(2).to_string())

    m.write_h5ad(PROC / "bmature_states.h5ad", compression="lzf")
    m.obs[["sample", "barcode", "library", "state"]].to_parquet(PROC / "bmature_states.parquet")

    fig, axes = plt.subplots(1, 3, figsize=(24, 7))
    sc.pl.umap(m, color="state", ax=axes[0], show=False, frameon=False, s=4, title="mature B states")
    sc.pl.umap(m, color="isotype", ax=axes[1], show=False, frameon=False, s=4, title="BCR isotype (VDJ)")
    sc.pl.umap(m, color="group", ax=axes[2], show=False, frameon=False, s=4, title="sample group")
    fig.savefig(FIG / "bcell_states_umap.png", dpi=130, bbox_inches="tight")
    plt.close(fig)
    dp = sc.pl.dotplot(m, {k: [g for g in v if g in m.var_names] for k, v in DOTPLOT.items()}, groupby="state",
                       standard_scale="var", show=False, return_fig=True)
    dp.savefig(FIG / "bcell_states_dotplot.png", dpi=130, bbox_inches="tight")


if __name__ == "__main__":
    main()
