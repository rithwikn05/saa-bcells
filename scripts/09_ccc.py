"""Cell-cell communication with B states included (extends Wu et al., whose CCC centred on T/NK
cells and HSPCs). LIANA consensus ranking run per sample, then per-interaction contrasts across
samples, so each interaction gets an effect size with patient-level uncertainty:
  SAA baseline vs HD, paired post vs pre, and the post-pre change in good vs poor responders.

Cell groups: B states from 05_states (mature B + plasma), developing B, and coarse non-B types
from CellTypist (majority vote): CD4 naive/CM, CD4 effector/memory, Treg, CD8 naive/CM,
CD8 effector memory (TEM/TEMRA), NK, monocytes, DCs, HSPC/progenitors. Each group is capped at
CAP cells per sample to bound compute.

Outputs: results/ccc/liana_by_sample.csv, results/ccc/ccc_contrasts.csv, figures/ccc_*.png
"""
import sys
from pathlib import Path

import liana as li
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
import scanpy as sc  # noqa: E402

sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import DOUBLET_SCORE_MAX, FIG, PROC, RES, load_sample_meta  # noqa: E402
from stats_utils import bh, paired, two_group  # noqa: E402

OUT = RES / "ccc"
OUT.mkdir(parents=True, exist_ok=True)
CAP = 400
MIN_CELLS = 10


def coarse_type(label):
    low = label.lower()
    if "regulatory t" in low or "treg" in low:
        return "Treg"
    if "helper t" in low or "follicular helper" in low:
        return "CD4 naive/CM" if ("naive" in low or "tcm" in low) else "CD4 effector/memory"
    if "cytotoxic t" in low:
        return "CD8 naive/CM" if ("naive" in low or "tcm" in low) else "CD8 TEM/TEMRA"
    if "nk" in low and "nkt" not in low:
        return "NK"
    if "monocyte" in low or "macrophage" in low:
        return "Monocyte/macrophage"
    if "dc" in low:
        return "DC"
    if any(k in low for k in ["hsc", "mpp", "cmp", "gmp", "memp", "elp", "early mk", "megakaryocyte precursor"]):
        return "HSPC"
    return None


def run_liana(states):
    marrow = sc.read_h5ad(PROC / "bm_annotated.h5ad", backed="r")
    obs = marrow.obs[["sample", "ct_low_mv", "lineage", "doublet_score"]].copy()
    obs["group"] = obs["ct_low_mv"].astype(str).map(coarse_type)
    obs.loc[obs["lineage"] == "B_developing", "group"] = "Developing B"
    obs.loc[obs["lineage"].isin(["B_mature", "Plasma"]), "group"] = None  # replaced by states below
    obs.loc[states.index.intersection(obs.index), "group"] = states["state"].reindex(
        states.index.intersection(obs.index)).astype(str).values
    # low-RNA 'Unresolved' cells and the 82-cell IFN-stimulated group are not cell types to score
    obs.loc[obs["group"].isin(["Unresolved", "IFN-stimulated B"]), "group"] = None
    obs = obs[obs["group"].notna() & (obs["doublet_score"] <= DOUBLET_SCORE_MAX)]
    rng = np.random.default_rng(0)
    keep = []
    for (s, g), idx in obs.groupby(["sample", "group"], observed=True).indices.items():
        keep.extend(obs.index[idx] if len(idx) <= CAP else obs.index[rng.choice(idx, CAP, replace=False)])
    keep = pd.Index(keep)
    pos = marrow.obs_names.get_indexer(keep)
    order = np.argsort(pos)
    ad = marrow[np.sort(pos)].to_memory()
    ad.obs["group"] = obs.loc[keep[order], "group"].values
    marrow.file.close()
    print(ad.shape, ad.obs.group.value_counts().to_dict(), flush=True)
    sc.pp.normalize_total(ad, target_sum=1e4)
    sc.pp.log1p(ad)

    li.mt.rank_aggregate.by_sample(ad, groupby="group", sample_key="sample", resource_name="consensus",
                                   expr_prop=0.1, min_cells=MIN_CELLS, use_raw=False, n_perms=None,
                                   return_all_lrs=False, verbose=False)
    res = ad.uns["liana_res"].copy()
    res.to_csv(OUT / "liana_by_sample.csv", index=False)
    print("liana rows:", len(res), flush=True)
    return res


def main():
    meta = load_sample_meta()
    states = pd.read_parquet(PROC / "bmature_states.parquet")
    if "--reuse" in sys.argv and (OUT / "liana_by_sample.csv").exists():
        res = pd.read_csv(OUT / "liana_by_sample.csv")  # redo the contrasts without rerunning LIANA
    else:
        res = run_liana(states)

    # per-interaction contrasts on the magnitude score (lr_means; higher = stronger)
    for c in ["source", "target", "ligand_complex", "receptor_complex"]:
        res[c] = res[c].astype(str)
    res["key"] = res.source + " -> " + res.target + " | " + res.ligand_complex + " - " + res.receptor_complex
    # groups LIANA scored in each sample (a group with fewer than MIN_CELLS cells is left out)
    grp = pd.concat([res[["sample", "source"]].set_axis(["sample", "group"], axis=1),
                     res[["sample", "target"]].set_axis(["sample", "group"], axis=1)]).drop_duplicates()
    present = pd.crosstab(grp["sample"], grp["group"]) > 0
    b_groups = set(states["state"].astype(str)) | {"Developing B"}
    res = res[res.source.isin(b_groups) | res.target.isin(b_groups)]
    wide = res.pivot_table(index="sample", columns="key", values="lr_means")
    wide = wide.loc[:, wide.notna().sum(0) >= 12]
    # An absent pair counts as 0 only where both of its groups were scored in that sample, i.e. it
    # failed LIANA's 10% expression filter. Where a group was too rare to score, the value stays
    # missing, so groups depleted in SAA (HSPC, developing B) are not read as weaker signalling.
    pres = present.reindex(wide.index).fillna(False)
    src = [k.split(" -> ")[0] for k in wide.columns]
    tgt = [k.split(" -> ")[1].split(" | ")[0] for k in wide.columns]
    wide = wide.mask(wide.isna() & (pres[src].values & pres[tgt].values), 0.0)
    m = meta.loc[wide.index]
    base = m.index[m.timepoint == "baseline"]
    hd = m.index[m.condition == "HD"]
    pairs = []
    for p, g in m[m.condition == "SAA"].groupby("patient"):
        tps = set(g.timepoint)
        if "baseline" in tps and ({"6M", "3M"} & tps):
            pairs.append((p, f"{p}_baseline", f"{p}_{'6M' if '6M' in tps else '3M'}", g.response_group.iloc[0]))
    rows = []
    for k in wide.columns:
        v = wide[k]
        r1 = two_group(v[base], v[hd])
        pre = pd.Series({p: v.get(a, np.nan) for p, a, b, r in pairs})
        post = pd.Series({p: v.get(b, np.nan) for p, a, b, r in pairs})
        r2 = paired(pre, post)
        ch = post - pre
        resp = pd.Series({p: r for p, a, b, r in pairs})
        r3 = two_group(ch[resp == "good"], ch[resp == "poor"])
        rows.append(dict(interaction=k, SAAvsHD_diff=r1.get("diff"), SAAvsHD_lo=r1.get("diff_lo"),
                         SAAvsHD_hi=r1.get("diff_hi"), SAAvsHD_g=r1.get("hedges_g"),
                         SAAvsHD_p=r1.get("p_mannwhitney"),
                         post_minus_pre=r2.get("mean_change"), post_lo=r2.get("change_lo"),
                         post_hi=r2.get("change_hi"), post_p=r2.get("p_wilcoxon"),
                         change_good_minus_poor=r3.get("diff"), gmp_lo=r3.get("diff_lo"), gmp_hi=r3.get("diff_hi"),
                         gmp_g=r3.get("hedges_g"), gmp_p=r3.get("p_mannwhitney"),
                         n_samples=int((wide[k] > 0).sum()), n_scored=int(wide[k].notna().sum())))
    ct = pd.DataFrame(rows)
    for p in ["SAAvsHD_p", "post_p", "gmp_p"]:
        ct[p.replace("_p", "_fdr")] = bh(ct[p].values)
    # flag pairs whose B-side gene is ambient in B droplets (06b), e.g. CD3D read as a plasma-cell receptor
    flags = RES / "pseudobulk" / "ambient_gene_flags.csv"
    if flags.exists():
        fl = pd.read_csv(flags)
        amb = set(fl.loc[fl["flag"].astype(str).str.startswith("ambient"), "gene"])

        def b_side_ambient(k):
            pair, lr = k.split(" | ")
            s, t = pair.split(" -> ")
            lig, rec = lr.split(" - ")
            genes = (lig.split("_") if s in b_groups else []) + (rec.split("_") if t in b_groups else [])
            return any(g in amb for g in genes)

        ct["b_side_ambient"] = ct.interaction.map(b_side_ambient)
        print("pairs with an ambient B-side gene:", int(ct.b_side_ambient.sum()), "of", len(ct), flush=True)
    ct.to_csv(OUT / "ccc_contrasts.csv", index=False)
    for p in ["SAAvsHD_fdr", "post_fdr", "gmp_fdr"]:
        print(p, "FDR<0.1:", (ct[p] < 0.1).sum(), flush=True)

    # focused panel: B <-> T / HSPC axes discussed in the proposal
    focus_pairs = ["CD40LG", "CD40", "ICOS", "ICOSLG", "CD80", "CD86", "CD28", "CTLA4", "IL21", "TNF",
                   "LTB", "IFNG", "FASLG", "FAS", "MIF", "CD74", "HLA-DRA", "TNFSF13B", "TNFRSF13B",
                   "TNFRSF13C", "TNFRSF17", "CXCL12", "CXCR4", "IL10", "TGFB1"]
    foc = ct[ct.interaction.str.contains("|".join(f"\\b{g}\\b" for g in focus_pairs), regex=True)]
    foc = foc.sort_values("SAAvsHD_p").head(40)
    fig, axes = plt.subplots(1, 3, figsize=(24, 12), sharey=True)
    for ax, (col, lo, hi, title) in zip(axes, [("SAAvsHD_diff", "SAAvsHD_lo", "SAAvsHD_hi", "SAA baseline - HD"),
                                              ("post_minus_pre", "post_lo", "post_hi", "post - pre (paired)"),
                                              ("change_good_minus_poor", "gmp_lo", "gmp_hi",
                                               "(post-pre): good - poor")]):
        y = np.arange(len(foc))
        ax.errorbar(foc[col], y, xerr=[foc[col] - foc[lo], foc[hi] - foc[col]], fmt="o", ms=4, color="#333")
        ax.axvline(0, color="r", lw=.6)
        ax.set_title(title)
        ax.set_yticks(y, foc.interaction, fontsize=7)
        ax.set_xlabel("difference in LR mean expression (95% bootstrap CI)")
    fig.tight_layout()
    fig.savefig(FIG / "ccc_b_interactions.png", dpi=120)
    plt.close(fig)


if __name__ == "__main__":
    main()
