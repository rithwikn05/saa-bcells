"""Interferon programmes in B states, scored per sample.

The pseudobulk DE (06) for SAA baseline vs healthy donors is led by interferon-γ-inducible genes
(GBP2, PSMB9, PSME2, UBE2L6, HLA-B). This step tests that as a gene set at the sample level: for
each state, counts are summed per sample, converted to log CPM, each gene is z-scored across
samples, and a sample's score is the mean z over the set's genes. The score then goes through the
same contrasts as everything else (T1 to T4, bootstrap CIs).

Sets (curated, listed below): interferon-γ response (antigen processing, GBPs, STAT1/IRF1),
type I interferon (ISGs), and an immediate-early / dissociation set as a negative control for
sample handling, which differs between library batches.

Output: results/pseudobulk/gene_set_scores_per_sample.csv, gene_set_tests.csv, figures/gene_set_scores.png
"""
import sys
from pathlib import Path

import anndata as ad
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
import scipy.sparse as sp  # noqa: E402

sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import FIG, PROC, RES, load_sample_meta  # noqa: E402
from stats_utils import bh, paired, spearman, two_group  # noqa: E402

OUT = RES / "pseudobulk"
MIN_CELLS = 20
STATES = ["Naive", "Memory B", "Atypical memory (ABC)", "Plasmablast", "Plasma cell"]
SETS = {
    "IFN-gamma response": ["STAT1", "IRF1", "GBP1", "GBP2", "GBP4", "GBP5", "PSMB8", "PSMB9", "PSMB10", "PSME1",
                       "PSME2", "TAP1", "TAP2", "TAPBP", "HLA-A", "HLA-B", "HLA-C", "HLA-E", "HLA-F", "B2M",
                       "UBE2L6", "CIITA", "CD74", "IFI30", "IFI35", "SOCS1", "NLRC5", "CASP1", "CASP4", "PARP14",
                       "TRIM21", "SP110", "APOL6", "WARS", "BATF2", "ICAM1"],
    "type I IFN": ["ISG15", "MX1", "MX2", "IFI44", "IFI44L", "IFI6", "IFIT1", "IFIT2", "IFIT3", "IFIT5", "OAS1",
                   "OAS2", "OAS3", "OASL", "RSAD2", "XAF1", "HERC5", "HERC6", "EPSTI1", "CMPK2", "LY6E", "IFI27",
                   "USP18", "RTP4", "DDX58", "IFIH1", "PLSCR1", "SAMD9", "EIF2AK2", "BST2"],
    "immediate-early (handling control)": ["FOS", "FOSB", "JUN", "JUNB", "JUND", "EGR1", "EGR2", "EGR3", "IER2",
                                           "IER3", "IER5", "NR4A1", "NR4A2", "NR4A3", "DUSP1", "ATF3", "KLF2",
                                           "KLF4", "KLF6", "ZFP36", "HSPA1A", "HSPA1B", "CD69", "PPP1R15A", "RGS2"],
}


def pseudobulk_scores(m):
    counts = m.layers["counts"]
    counts = counts.tocsr() if sp.issparse(counts) else sp.csr_matrix(counts)
    rows = []
    for st in STATES:
        sel = np.flatnonzero((m.obs["state"] == st).values)
        smp = m.obs["sample"].values[sel]
        cat = pd.Categorical(smp)
        onehot = sp.csr_matrix((np.ones(len(sel)), (cat.codes, np.arange(len(sel)))),
                               shape=(len(cat.categories), len(sel)))
        pb = pd.DataFrame((onehot @ counts[sel]).toarray(), index=cat.categories, columns=m.var_names)
        ncell = pd.Series(np.asarray(onehot.sum(1)).ravel(), index=cat.categories)
        pb = pb[ncell >= MIN_CELLS]
        logcpm = np.log1p(pb.div(pb.sum(1), axis=0) * 1e6)
        logcpm = logcpm.loc[:, (pb >= 5).sum(0) >= max(3, int(0.25 * len(pb)))]
        z = (logcpm - logcpm.mean()) / logcpm.std(ddof=0).replace(0, np.nan)
        for name, genes in SETS.items():
            g = [x for x in genes if x in z.columns]
            sc = z[g].mean(axis=1)
            for s, v in sc.items():
                rows.append(dict(state=st, gene_set=name, sample=s, score=v, n_genes=len(g), n_cells=int(ncell[s])))
    return pd.DataFrame(rows)


def contrasts(df, meta):
    out = []
    df = df.merge(meta[["patient", "timepoint", "condition", "response_group", "therapeutic_score"]],
                  left_on="sample", right_index=True)
    for (st, gs), g in df.groupby(["state", "gene_set"]):
        g = g.set_index("sample")
        base = g[g.timepoint == "baseline"]
        hd = g[g.condition == "HD"]
        out.append(dict(state=st, gene_set=gs, test="T1 SAA baseline - HD", **two_group(base.score, hd.score)))
        pre = base.set_index("patient")
        post = pd.concat([g[g.timepoint == "6M"], g[(g.timepoint == "3M") & ~g.patient.isin(g.loc[g.timepoint == "6M", "patient"])]])
        post = post.set_index("patient")
        common = pre.index.intersection(post.index)
        out.append(dict(state=st, gene_set=gs, test="T2 post - pre (paired)",
                        **paired(pre.loc[common, "score"], post.loc[common, "score"])))
        chg = (post.loc[common, "score"] - pre.loc[common, "score"])
        grp = pre.loc[common, "response_group"]
        out.append(dict(state=st, gene_set=gs, test="T3 change: good - poor",
                        **two_group(chg[grp == "good"], chg[grp == "poor"])))
        out.append(dict(state=st, gene_set=gs, test="T4 baseline: good - poor",
                        **two_group(pre.score[pre.response_group == "good"], pre.score[pre.response_group == "poor"])))
        out.append(dict(state=st, gene_set=gs, test="S baseline vs therapeutic score",
                        **spearman(pre.score, pre.therapeutic_score)))
    res = pd.DataFrame(out)
    for c in ["p_mannwhitney", "p_wilcoxon", "p_spearman"]:  # a test type with too few samples leaves no column
        if c not in res.columns:
            res[c] = np.nan
    res["p"] = res["p_mannwhitney"].fillna(res["p_wilcoxon"]).fillna(res["p_spearman"])
    res["fdr"] = np.nan
    for t, idx in res.groupby("test").groups.items():
        res.loc[idx, "fdr"] = bh(res.loc[idx, "p"].values)
    return res


def plot(df, meta, path):
    df = df.merge(meta[["timepoint", "condition"]], left_on="sample", right_index=True)
    df["grp"] = np.where(df.condition == "HD", "HD", np.where(df.timepoint == "baseline", "SAA pre", "SAA post"))
    sets = list(SETS)
    fig, axes = plt.subplots(len(sets), len(STATES), figsize=(3.1 * len(STATES), 2.6 * len(sets)), sharey="row")
    order = ["HD", "SAA pre", "SAA post"]
    cols = {"HD": "#2a9d4b", "SAA pre": "#e07b39", "SAA post": "#3d6fb6"}
    for i, gs in enumerate(sets):
        for j, st in enumerate(STATES):
            ax = axes[i, j]
            g = df[(df.gene_set == gs) & (df.state == st)]
            for k, grp in enumerate(order):
                y = g[g.grp == grp].score.values
                x = k + np.random.default_rng(k).uniform(-0.15, 0.15, len(y))
                ax.scatter(x, y, s=14, color=cols[grp], edgecolor="k", linewidth=0.3)
                if len(y):
                    ax.hlines(np.median(y), k - 0.3, k + 0.3, color="k", lw=1.2)
            ax.set_xticks(range(3), order, fontsize=8)
            ax.axhline(0, color="0.8", lw=0.6, zorder=0)
            if i == 0:
                ax.set_title(st, fontsize=9)
            if j == 0:
                ax.set_ylabel(f"{gs}\n(mean z)", fontsize=8)
    fig.suptitle("Gene-set scores per sample, pseudobulk by state (bar: median)", fontsize=10)
    fig.tight_layout()
    fig.savefig(path, dpi=130)
    plt.close(fig)


def main():
    meta = load_sample_meta()
    m = ad.read_h5ad(PROC / "bmature_states.h5ad")
    df = pseudobulk_scores(m)
    df.to_csv(OUT / "gene_set_scores_per_sample.csv", index=False)
    res = contrasts(df, meta)
    res.to_csv(OUT / "gene_set_tests.csv", index=False)
    show = ["state", "gene_set", "test", "diff", "diff_lo", "diff_hi", "hedges_g", "mean_change", "change_lo",
            "change_hi", "rho", "fdr"]
    print(res[[c for c in show if c in res.columns]].round(3).to_string(index=False))
    plot(df, meta, FIG / "gene_set_scores.png")


if __name__ == "__main__":
    main()
