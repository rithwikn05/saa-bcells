"""Sample-level composition of the B lineage, with effect sizes and bootstrap 95% CIs.

Two denominators, because aplasia empties the marrow of most haematopoietic cells and so
inflates every lymphocyte's share of the total:
  - share of all QC cells in the sample
  - share within the B lineage: developing B of all B-lineage cells, and each mature state's
    share of mature B + plasma cells (states from 05_states.py, contaminant clusters removed)
Tests, the same as Milo and pseudobulk, plus one that is free of the library batch:
  T1 SAA baseline vs HD               T2 paired post - pre (post = 6M, else 3M)
  T3 post-pre change, good vs poor    T4 baseline, good vs poor
  T5 6M, good vs poor (all 6M libraries share one batch)
  S  Spearman of the post-pre change with the therapeutic score
Outputs: results/composition/composition_per_sample.csv, composition_tests.csv,
         figures/composition_states.png
"""
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import FIG, RES, load_sample_meta  # noqa: E402
from stats_utils import bh, paired, spearman, two_group  # noqa: E402

OUT = RES / "composition"
OUT.mkdir(parents=True, exist_ok=True)
MIN_MATURE = 50  # within-B shares need at least this many mature B + plasma cells in the sample
ASC = ["Plasmablast", "Plasma cell"]


def pairs_for(meta):
    rows = []
    for p, g in meta[meta.condition == "SAA"].groupby("patient"):
        tps = set(g.timepoint)
        if "baseline" in tps and ({"6M", "3M"} & tps):
            rows.append(dict(patient=p, pre=f"{p}_baseline", post=f"{p}_{'6M' if '6M' in tps else '3M'}",
                             response_group=g.response_group.iloc[0], therapeutic_score=g.therapeutic_score.iloc[0]))
    return pd.DataFrame(rows).set_index("patient")


def features(meta):
    total = pd.read_csv(RES / "annotation" / "lineage_counts_per_sample.csv", index_col=0).sum(axis=1)
    comp = pd.read_csv(RES / "bstates" / "compartment_per_sample.csv", index_col=0)
    states = pd.read_csv(RES / "bstates" / "state_counts_per_sample.csv", index_col=0)
    states = states.reindex(total.index).fillna(0)
    unres = states["Unresolved"] if "Unresolved" in states else pd.Series(0, index=states.index)
    resolved = states.drop(columns=["Unresolved"], errors="ignore")
    dev = comp["n_developing"].reindex(total.index).fillna(0)
    asc = resolved[[c for c in ASC if c in resolved.columns]].sum(1)
    mature = resolved.sum(1) - asc
    nr = resolved.sum(1)  # resolved mature B + plasma: the low-RNA 'Unresolved' group would otherwise
    # sit in every denominator, and it rises after IST, pushing every other share down
    F = pd.DataFrame(index=total.index)
    F["Developing B, % of all cells"] = 100 * dev / total
    F["Mature B (resolved, non-plasma), % of all cells"] = 100 * mature / total
    F["Plasmablasts + plasma cells, % of all cells"] = 100 * asc / total
    F["Developing B, % of B lineage"] = 100 * dev / (dev + nr)
    ok = nr >= MIN_MATURE
    for s in resolved.columns:
        F[f"{s}, % of resolved mature B + plasma"] = (100 * resolved[s] / nr).where(ok)
    F["QC: Unresolved, % of mature B + plasma"] = (100 * unres / (nr + unres)).where(nr + unres >= MIN_MATURE)
    # class-switched share (VDJ) of memory B cells and ABCs
    sw = pd.read_csv(RES / "bstates" / "switched_share_by_state_per_sample.csv")
    for st in ["Memory B", "Atypical memory (ABC)"]:
        x = sw[(sw.state == st) & (sw["size"] >= 20)].set_index("sample")["mean"]
        F[f"{st}: % class-switched (VDJ)"] = 100 * x.reindex(F.index)
    F["n_all_cells"], F["n_developing_B"], F["n_resolved_mature_B_plus_plasma"] = total, dev, nr
    F["n_unresolved"] = unres
    return F


def tests(F, meta):
    pairs = pairs_for(meta)
    base = meta.index[(meta.timepoint == "baseline")].intersection(F.index)
    hd = meta.index[meta.condition == "HD"].intersection(F.index)
    six = meta[meta.timepoint == "6M"]
    rows = []
    for f in [c for c in F.columns if "%" in c]:
        v = F[f]
        pre = pd.Series({p: v.get(r.pre, np.nan) for p, r in pairs.iterrows()})
        post = pd.Series({p: v.get(r.post, np.nan) for p, r in pairs.iterrows()})
        ch = post - pre
        good = pairs.index[pairs.response_group == "good"]
        poor = pairs.index[pairs.response_group == "poor"]
        res = {
            "T1 SAA baseline - HD": two_group(v[base], v[hd]),
            "T2 post - pre (paired)": paired(pre, post),
            "T3 change: good - poor": two_group(ch[good], ch[poor]),
            "T4 baseline: good - poor": two_group(pre[good], pre[poor]),
            "T5 6M: good - poor": two_group(v.reindex(six.index[six.response_group == "good"]),
                                            v.reindex(six.index[six.response_group == "poor"])),
            "S change vs therapeutic score": spearman(ch, pairs.therapeutic_score),
        }
        for t, r in res.items():
            rows.append(dict(feature=f, test=t, **r))
    T = pd.DataFrame(rows)
    for c in ["mean_a", "mean_b", "diff", "diff_lo", "diff_hi", "hedges_g", "p_mannwhitney", "mean_change",
              "change_lo", "change_hi", "p_wilcoxon", "rho", "rho_lo", "rho_hi", "p_spearman"]:
        if c not in T:
            T[c] = np.nan
    T["p"] = T.p_mannwhitney.fillna(T.p_wilcoxon).fillna(T.p_spearman)
    T["fdr"] = np.nan
    for t in T.test.unique():
        m = (T.test == t) & T.p.notna()
        T.loc[m, "fdr"] = bh(T.loc[m, "p"].values)
    return T


def plot(F, meta, path, cols=None, ncol=4, title="B-lineage composition per sample (lines join one patient's samples)"):
    # a requested panel is skipped when its state is absent (e.g. no plasmablast cluster in a small object)
    cols = [c for c in cols if c in F.columns] if cols else [c for c in F.columns if "%" in c]
    if not cols:
        return
    order = ["HD", "pre_good", "post_good", "pre_poor", "post_poor", "pre_NA", "post_NA"]
    colors = {"HD": "#2ca02c", "pre_good": "#9ecae1", "post_good": "#08519c", "pre_poor": "#fcbba1",
              "post_poor": "#a50f15", "pre_NA": "#d9d9d9", "post_NA": "#737373"}
    g = meta.loc[F.index, "group"].astype(str)
    nrow = int(np.ceil(len(cols) / ncol))
    fig, axes = plt.subplots(nrow, ncol, figsize=(4.3 * ncol, 3.4 * nrow), squeeze=False)
    rng = np.random.default_rng(0)
    xpos = {k: i for i, k in enumerate(order)}
    jit = pd.Series(rng.uniform(-0.15, 0.15, len(F)), index=F.index)
    for ax, c in zip(axes.ravel(), cols):
        x = g.map(xpos) + jit
        for p, sub in meta.loc[F.index][meta.loc[F.index].condition == "SAA"].groupby("patient"):
            s = [i for i in sub.index if F.loc[i, c] == F.loc[i, c]]
            if len(s) >= 2:
                s = sorted(s, key=lambda i: x[i])
                ax.plot(x[s], F.loc[s, c], color="#bbbbbb", lw=.6, zorder=1)
        ax.scatter(x, F[c], c=g.map(colors), s=18, edgecolor="k", linewidth=.3, zorder=2)
        ax.set_xticks(range(len(order)), [o.replace("_", "\n") for o in order], fontsize=7)
        ax.set_title(c, fontsize=8.5)
        ax.tick_params(axis="y", labelsize=7)
    for ax in axes.ravel()[len(cols):]:
        ax.axis("off")
    fig.suptitle(title)
    fig.tight_layout()
    fig.savefig(path, dpi=130)
    plt.close(fig)


def main():
    meta = load_sample_meta()
    F = features(meta)
    F.to_csv(OUT / "composition_per_sample.csv")
    T = tests(F, meta)
    T.to_csv(OUT / "composition_tests.csv", index=False)
    show = T[T.fdr < 0.2] if (T.fdr < 0.2).any() else T.nsmallest(10, "p")
    print(show[["feature", "test", "mean_a", "mean_b", "diff", "diff_lo", "diff_hi", "hedges_g", "mean_change",
                "change_lo", "change_hi", "rho", "p", "fdr"]].round(3).to_string())
    plot(F, meta, FIG / "composition_states.png")
    plot(F, meta, FIG / "composition_key.png", ncol=2, title="Key B-lineage shares per sample",
         cols=["Developing B, % of B lineage", "Plasmablast, % of resolved mature B + plasma",
               "Atypical memory (ABC), % of resolved mature B + plasma",
               "Memory B, % of resolved mature B + plasma"])


if __name__ == "__main__":
    main()
