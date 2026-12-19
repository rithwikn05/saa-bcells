"""Do B-cell findings track the effector-memory CD8+ T-cell expansion Wu et al. described?

Per sample:
  CD8 side: CD8 TEM/TEMRA fraction of all T cells and of all cells (CellTypist majority vote),
            and TCR clonality of CD8 TEM/TEMRA cells (TRB-defined clonotypes joined to GEX)
  B side:   state fractions within mature B (05_states), BCR clonality, fraction of BCR cells in
            expanded clones, clone-level SHM of switched clones
Correlated per patient at baseline and as paired change (Spearman, bootstrap CI, BH).

Outputs: results/cd8_link/*.csv, figures/cd8_link.png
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
from common import FIG, PROC, RAW, RES, canonical_sample, load_sample_meta  # noqa: E402
from stats_utils import bh, spearman  # noqa: E402

OUT = RES / "cd8_link"
OUT.mkdir(parents=True, exist_ok=True)
sys.path.insert(0, str(Path(__file__).resolve().parent))
ccc = __import__("09_ccc")

LABELS = {"Bfrac_developing_of_B": "developing B, share of B lineage",
          "Bfrac_Naive": "naive B, share of resolved mature B + plasma",
          "Bfrac_Memory": "memory B, share of resolved mature B + plasma",
          "Bfrac_ABC": "ABC, share of resolved mature B + plasma",
          "Bfrac_Plasmablast": "plasmablasts, share of resolved mature B + plasma",
          "Bfrac_Plasma_cell": "plasma cells, share of resolved mature B + plasma",
          "BCR_clonality": "BCR clonality", "BCR_frac_cells_in_expanded": "BCR cells in clones of 2 or more",
          "BCR_shm_switched": "SHM of class-switched BCRs", "BCR_frac_switched": "class-switched share of BCRs",
          "cd8tem_frac_of_T": "CD8 TEM/TEMRA, share of T cells",
          "cd8tem_frac_of_all": "CD8 TEM/TEMRA, share of all cells",
          "cd8tem_tcr_clonality": "CD8 TEM/TEMRA TCR clonality",
          "cd8tem_frac_expanded": "CD8 TEM/TEMRA cells in expanded TCR clonotypes"}


def tcr_clonality(cells):
    sizes = cells.clonotype.value_counts().values.astype(float)
    if len(sizes) < 2:
        return np.nan, np.nan
    p = sizes / sizes.sum()
    H = -(p * np.log(p)).sum()
    return 1 - H / np.log(len(sizes)), sizes[sizes >= 2].sum() / sizes.sum()


def main():
    meta = load_sample_meta()
    marrow = sc.read_h5ad(PROC / "bm_annotated.h5ad", backed="r")
    obs = marrow.obs[["sample", "library", "barcode", "ct_low_mv", "lineage"]].copy()
    marrow.file.close()
    obs["group"] = obs.ct_low_mv.astype(str).map(ccc.coarse_type)
    n_all = obs.groupby("sample", observed=True).size()
    n_t = obs[obs.lineage.isin(["T_CD4", "T_CD8", "T_other"])].groupby("sample", observed=True).size()
    n_cd8tem = obs[obs.group == "CD8 TEM/TEMRA"].groupby("sample", observed=True).size()
    n_cd8 = obs[obs.group.isin(["CD8 TEM/TEMRA", "CD8 naive/CM"])].groupby("sample", observed=True).size()
    feat = pd.DataFrame({"cd8tem_frac_of_T": n_cd8tem / n_t, "cd8tem_frac_of_all": n_cd8tem / n_all,
                         "cd8tem_frac_of_CD8": n_cd8tem / n_cd8}).fillna(0)

    # TCR: TRB-based clonotypes (CDR3 nt + TRBV) within sample, joined to GEX barcodes
    tcr = pd.read_csv(RAW / "GSE247531_TCR_filtered_contig_annotations.csv.gz",
                      usecols=["barcode", "chain", "v_gene", "cdr3_nt", "productive", "high_confidence", "umis",
                               "sampleID"], low_memory=False)
    tcr = tcr[(tcr.chain == "TRB") & (tcr.productive.astype(str).str.lower() == "true")
              & (tcr.high_confidence.astype(str).str.lower() == "true")]
    tcr = tcr.sort_values("umis", ascending=False).drop_duplicates(["sampleID", "barcode"])
    tcr["sample"] = tcr.sampleID.map(canonical_sample)
    tcr["clonotype"] = tcr.v_gene + "|" + tcr.cdr3_nt
    obs["key"] = obs["sample"].astype(str) + "|" + obs["barcode"].astype(str)
    tcr["key"] = tcr["sample"] + "|" + tcr["barcode"]
    # UPN4's two libraries share bare barcodes; drop keys that are ambiguous
    dup = obs.key.duplicated(keep=False)
    j = tcr.merge(obs.loc[~dup, ["key", "group"]], on="key")
    rows = {}
    for s, g in j[j.group == "CD8 TEM/TEMRA"].groupby("sample"):
        if len(g) >= 50:
            c, e = tcr_clonality(g)
            rows[s] = dict(cd8tem_tcr_clonality=c, cd8tem_frac_expanded=e, n_cd8tem_tcr=len(g))
    feat = feat.join(pd.DataFrame(rows).T)

    # B-cell features
    # state shares over resolved mature B + plasma cells, as in 05b_composition.py
    comp = pd.read_csv(RES / "composition" / "composition_per_sample.csv", index_col=0)
    keep = {"Developing B, % of B lineage": "Bfrac_developing_of_B",
            "Naive, % of resolved mature B + plasma": "Bfrac_Naive",
            "Memory B, % of resolved mature B + plasma": "Bfrac_Memory",
            "Atypical memory (ABC), % of resolved mature B + plasma": "Bfrac_ABC",
            "Plasmablast, % of resolved mature B + plasma": "Bfrac_Plasmablast",
            "Plasma cell, % of resolved mature B + plasma": "Bfrac_Plasma_cell"}
    sfrac = comp[[c for c in keep if c in comp.columns]].rename(columns=keep) / 100
    bstats = pd.read_csv(RES / "bcr" / "bcr_sample_stats_gex_b.csv", index_col=0)
    bstats = bstats[bstats.n_bcr_cells >= 100][["clonality", "frac_cells_in_expanded", "shm_switched",
                                                 "frac_switched"]].add_prefix("BCR_")
    feat = feat.join(sfrac).join(bstats).join(meta)
    feat.to_csv(OUT / "per_sample_features.csv")

    b_cols = [c for c in feat.columns if c.startswith(("Bfrac_", "BCR_"))]
    t_cols = ["cd8tem_frac_of_T", "cd8tem_frac_of_all", "cd8tem_tcr_clonality", "cd8tem_frac_expanded"]
    out = []
    base = feat[feat.timepoint == "baseline"].set_index("patient")
    post = feat[feat.timepoint == "6M"].set_index("patient")
    chg = (post[b_cols + t_cols] - base[b_cols + t_cols]).dropna(how="all")
    for when, df in (("baseline", base), ("6M", post), ("change 6M-baseline", chg)):
        for b in b_cols:
            for t in t_cols:
                if b in df and t in df:
                    out.append(dict(when=when, b_feature=b, cd8_feature=t, **spearman(df[b], df[t])))
    res = pd.DataFrame(out)
    res["fdr"] = bh(res.p_spearman.values)
    res.sort_values("p_spearman").to_csv(OUT / "b_vs_cd8_correlations.csv", index=False)
    print(res.sort_values("p_spearman").head(20).round(3).to_string())

    # figure: top 3 correlations
    top = res.sort_values("p_spearman").head(3)
    fig, axes = plt.subplots(1, 3, figsize=(16, 4.8))
    for ax, (_, r) in zip(axes, top.iterrows()):
        df = {"baseline": base, "6M": post, "change 6M-baseline": chg}[r.when]
        x, y = df[r.b_feature], df[r.cd8_feature]
        ax.scatter(x, y, s=40)
        for p in df.index:
            ax.annotate(p, (x.get(p), y.get(p)), fontsize=7, alpha=.7)
        pre = "change in " if r.when.startswith("change") else ""
        ax.set_xlabel(pre + LABELS.get(r.b_feature, r.b_feature))
        ax.set_ylabel(pre + LABELS.get(r.cd8_feature, r.cd8_feature))
        ax.set_title(f"{r.when}: rho={r.rho:.2f} [{r.rho_lo:.2f}, {r.rho_hi:.2f}], FDR={r.fdr:.2f}", fontsize=9)
    fig.tight_layout()
    fig.savefig(FIG / "cd8_link.png", dpi=130)
    plt.close(fig)


if __name__ == "__main__":
    main()
