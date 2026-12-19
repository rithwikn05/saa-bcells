"""BCR clonal dynamics across timepoints and links between the repertoire and outcome.

Clones are defined per patient across all timepoints (02_bcr.py). For each patient with a
baseline and a post-treatment sample, each clone is tested for a change in frequency
(Fisher's exact, BH within the pair) and classified, mirroring Wu et al.'s T-cell categories:
  expanded    frequency up after IST (FDR < 0.05)
  contracted  frequency down after IST (FDR < 0.05)
  persistent  seen at both timepoints, no significant change
  other       seen at one timepoint only, too small to test

Only droplets that hold a B-lineage cell by expression are counted: developing B cells from the
B gate (04) and the mature B and plasma cells kept by 05_states (doublet clusters dropped). Cell
Ranger 2.1.1 also calls VDJ "cells" in droplets with no B cell, whose few Ig molecules come from
ambient RNA of large plasma-cell clones (median 9 IGH UMIs against about 1,000 in a plasma cell).
Counting them inflates exactly the largest clones. results/bcr/gate_sensitivity.csv compares the
main repertoire contrasts with and without the gate.

Outputs (results/bcr/): clone_dynamics_pairs.csv, clone_calls.csv, repertoire_contrasts.csv,
repertoire_vs_outcome.csv, ighv_baseline_vs_hd.csv, shared_expanded_clones.csv,
bcr_sample_stats_gex_b.csv, gate_summary.csv, gate_sensitivity.csv
"""
import importlib
import sys
from pathlib import Path

import anndata as ad

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from scipy.stats import fisher_exact, pearsonr  # noqa: E402

sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import FIG, PROC, RES, SMOKE, load_sample_meta, patient_meta  # noqa: E402
from stats_utils import bh, paired, spearman, two_group  # noqa: E402

OUT = RES / "bcr"
FEATURES = ["clonality", "gini", "top_clone_frac", "frac_cells_in_expanded", "frac_switched", "frac_IgM",
            "frac_IgD", "frac_IgG", "frac_IgA", "shm_mean", "shm_switched", "shm_unswitched",
            "shm_switched_clonal", "shm_unswitched_clonal", "frac_switched_clonal",
            "cdr3_aa_len_mean", "frac_IGHV3-7", "frac_IGHV3-33", "frac_IGHV4-34"]
# the smoke object keeps a few percent of cells, so its thresholds only exercise the code paths
MIN_BCR_CELLS = 10 if SMOKE else 100  # samples below this are dropped from repertoire statistics
MIN_STATE_SWITCHED = 3 if SMOKE else 20  # class-switched BCRs per sample and state for an SHM mean


def pairs_table(meta):
    """(patient, baseline sample, post sample, post timepoint) for every available post sample."""
    rows = []
    for p, g in meta[meta.condition == "SAA"].groupby("patient"):
        tps = set(g.timepoint)
        if "baseline" not in tps:
            continue
        for tp in ("3M", "6M"):
            if tp in tps:
                rows.append((p, f"{p}_baseline", f"{p}_{tp}", tp))
    return pd.DataFrame(rows, columns=["patient", "pre", "post", "post_tp"])


def morisita_horn(a, b):
    keys = a.index.union(b.index)
    x = a.reindex(keys, fill_value=0).values.astype(float)
    y = b.reindex(keys, fill_value=0).values.astype(float)
    X, Y = x.sum(), y.sum()
    if X == 0 or Y == 0:
        return np.nan
    dx, dy = (x ** 2).sum() / X ** 2, (y ** 2).sum() / Y ** 2
    return 2 * (x * y).sum() / ((dx + dy) * X * Y)


def clone_dynamics(cells, pairs):
    calls, summ = [], []
    for _, r in pairs.iterrows():
        c0 = cells.loc[cells["sample"] == r.pre, "clone_id"].value_counts()
        c1 = cells.loc[cells["sample"] == r.post, "clone_id"].value_counts()
        n0, n1 = c0.sum(), c1.sum()
        if n0 < MIN_BCR_CELLS or n1 < MIN_BCR_CELLS:
            continue
        df = pd.DataFrame({"n_pre": c0, "n_post": c1}).fillna(0).astype(int)
        test = df[(df.n_pre + df.n_post) >= 3].copy()
        p = [fisher_exact([[a, n0 - a], [b, n1 - b]])[1] for a, b in zip(test.n_pre, test.n_post)]
        test["p"] = p
        test["fdr"] = bh(test.p.values)
        df = df.join(test[["p", "fdr"]])
        df["f_pre"], df["f_post"] = df.n_pre / n0, df.n_post / n1
        up = (df.fdr < 0.05) & (df.f_post > df.f_pre)
        down = (df.fdr < 0.05) & (df.f_post < df.f_pre)
        both = (df.n_pre > 0) & (df.n_post > 0)
        df["category"] = np.select([up, down, both], ["expanded", "contracted", "persistent"], default="other")
        df["new_after_ist"] = df.n_pre == 0
        df["patient"], df["pre"], df["post"], df["post_tp"] = r.patient, r.pre, r.post, r.post_tp
        calls.append(df.reset_index().rename(columns={"index": "clone_id"}))
        summ.append(dict(
            patient=r.patient, pre=r.pre, post=r.post, post_tp=r.post_tp, n_pre=n0, n_post=n1,
            n_expanded=int(up.sum()), n_contracted=int(down.sum()), n_persistent=int((both & ~up & ~down).sum()),
            n_new_expanded=int((up & (df.n_pre == 0)).sum()),
            post_frac_in_expanded=df.loc[up, "f_post"].sum(),
            post_frac_in_new_expanded=df.loc[up & (df.n_pre == 0), "f_post"].sum(),
            pre_frac_in_contracted=df.loc[down, "f_pre"].sum(),
            post_frac_persistent=df.loc[both, "f_post"].sum(),
            morisita_horn=morisita_horn(c0, c1)))
    return (pd.concat(calls, ignore_index=True) if calls else pd.DataFrame()), pd.DataFrame(summ)


def gex_b_barcodes(resolved_only=False):
    """(sample, barcode) of droplets that hold a B-lineage cell by expression. resolved_only also
    leaves out the low-RNA 'Unresolved' clusters."""
    obs = ad.read_h5ad(PROC / "bcells.h5ad", backed="r").obs
    dev = obs.loc[obs["compartment"] == "developing", ["sample", "barcode"]]
    st = pd.read_parquet(PROC / "bmature_states.parquet")
    if resolved_only:
        st = st[st["state"] != "Unresolved"]
    return pd.concat([dev, st[["sample", "barcode"]]]).astype(str).drop_duplicates()


def gate_sensitivity(cells_all, stats_gated, meta):
    """How many heavy-chain barcodes each gate keeps, and how clone expansion and the main
    repertoire contrasts move with the gate."""
    h = cells_all[cells_all.has_heavy]
    summ = h.groupby("sample").agg(n_heavy_all=("umis", "size"), n_heavy_gated=("in_gex_b", "sum"),
                                   median_igh_umis_gated=("umis", lambda u: u[h.loc[u.index, "in_gex_b"]].median()),
                                   median_igh_umis_outside=("umis", lambda u: u[~h.loc[u.index, "in_gex_b"]].median()))
    summ["frac_kept"] = summ.n_heavy_gated / summ.n_heavy_all
    summ.join(meta[["timepoint"]]).to_csv(OUT / "gate_summary.csv")
    print("heavy-chain barcodes kept by the expression gate:", int(summ.n_heavy_gated.sum()), "of",
          int(summ.n_heavy_all.sum()), "; median kept per sample %.2f" % summ.frac_kept.median())
    strict = gex_b_barcodes(resolved_only=True).assign(strict=True)
    cs = cells_all.merge(strict, on=["sample", "barcode"], how="left")
    sets = {"all VDJ barcodes": cells_all,
            "B-lineage droplets (main analysis)": cells_all[cells_all.in_gex_b],
            "resolved B and plasma states only": cs[cs.strict.fillna(False).astype(bool)]}
    stats_sets = {"all VDJ barcodes": pd.read_csv(OUT / "bcr_sample_stats.csv", index_col=0),
                  "B-lineage droplets (main analysis)": stats_gated,
                  "resolved B and plasma states only":
                      importlib.import_module("02_bcr").sample_stats(sets["resolved B and plasma states only"], meta,
                                                                     tag="_resolved")}
    rows, exp_rows = [], []
    pairs = pairs_table(meta)
    for name, cc in sets.items():
        cc = cc[cc.has_heavy & cc.clone_id.notna()]
        _, dyn = clone_dynamics(cc, pairs)
        if dyn.empty:
            exp_rows.append(dict(cells=name, n_heavy_barcodes=len(cc), n_pairs=0, n_expanded_clones=0,
                                 n_new_expanded=0, n_pairs_with_expansion=0))
        else:
            exp_rows.append(dict(cells=name, n_heavy_barcodes=len(cc), n_pairs=len(dyn),
                                 n_expanded_clones=int(dyn.n_expanded.sum()),
                                 n_new_expanded=int(dyn.n_new_expanded.sum()),
                                 n_pairs_with_expansion=int((dyn.n_expanded > 0).sum()),
                                 median_post_share_in_expanded=dyn.post_frac_in_expanded.median(),
                                 max_post_share_in_expanded=dyn.post_frac_in_expanded.max()))
        st = stats_sets[name]
        st = st[st.n_bcr_cells >= MIN_BCR_CELLS]
        pre = st[st.timepoint == "baseline"].set_index("patient")
        post = st[st.timepoint == "6M"].set_index("patient")
        common = pre.index.intersection(post.index)
        for f in ["clonality", "gini", "top_clone_frac", "frac_cells_in_expanded", "shm_switched"]:
            rows.append(dict(cells=name, feature=f, contrast="6M - baseline (paired)",
                             **paired(pre.loc[common, f], post.loc[common, f])))
        grp = post["response_group"]
        rows.append(dict(cells=name, feature="shm_switched", contrast="6M: good - poor",
                         **two_group(post.loc[grp == "good", "shm_switched"], post.loc[grp == "poor", "shm_switched"])))
    pd.DataFrame(rows).to_csv(OUT / "gate_sensitivity.csv", index=False)
    exp = pd.DataFrame(exp_rows)
    exp.to_csv(OUT / "gate_sensitivity_expansion.csv", index=False)
    print(exp.round(3).to_string(index=False))
    rt = pd.DataFrame(rows)
    print(rt[[c for c in ["cells", "feature", "contrast", "mean_change", "change_lo", "change_hi", "diff", "diff_lo",
                          "diff_hi"] if c in rt.columns]].round(3).to_string(index=False))


def plot_shm_response(per_state, t, path):
    """Baseline SHM of class-switched BCRs against the therapeutic score, per state, and the
    number of expanded clones under each droplet gate."""
    panels = [("Plasmablast", "baseline"), ("Plasma cell", "baseline"), ("Memory B", "baseline")]
    fig, axes = plt.subplots(1, 4, figsize=(20, 4.6), gridspec_kw=dict(width_ratios=[1, 1, 1, 1.1]))
    for ax, (stt, tp) in zip(axes, panels):
        g = per_state[(per_state.state == stt) & (per_state.timepoint == tp)].dropna(subset=["therapeutic_score"])
        col = g.response_group.map({"good": "#1f77b4", "poor": "#d62728"}).fillna("#7f7f7f")
        ax.scatter(g.therapeutic_score, 100 * g.shm, c=col, s=42, edgecolor="k", linewidth=0.3)
        for r in g.itertuples():
            ax.annotate(r.sample.split("_")[0], (r.therapeutic_score, 100 * r.shm), fontsize=7, alpha=0.7)
        row = t[(t.state == stt) & (t.when == tp) & (t.test == "spearman vs therapeutic score")]
        if len(row):
            r = row.iloc[0]
            ax.set_title(f"{stt} at baseline: rho {r.rho:.2f} [{r.rho_lo:.2f}, {r.rho_hi:.2f}], n = {int(r.n)}",
                         fontsize=9)
        ax.set_xlabel("therapeutic score (6M blood count change)")
        ax.set_ylabel("mean SHM, class-switched BCRs (%)")
    axes[0].legend(handles=[Line2D([], [], marker="o", ls="", color="#1f77b4", label="CR / strong PR"),
                            Line2D([], [], marker="o", ls="", color="#d62728", label="NR / weak PR")],
                   fontsize=8, loc="upper right")
    exp = pd.read_csv(OUT / "gate_sensitivity_expansion.csv")
    short = {"all VDJ barcodes": "all VDJ barcodes", "B-lineage droplets (main analysis)": "B-lineage droplets",
             "resolved B and plasma states only": "resolved B / plasma\ncells only"}
    y = np.arange(len(exp))[::-1]
    axes[3].barh(y, exp.n_expanded_clones, color="#c0392b")
    for yi, n, k in zip(y, exp.n_expanded_clones, exp.n_pairs_with_expansion):
        axes[3].text(n + 4, yi, f"{n} clones, {k} patient pairs", va="center", fontsize=8)
    axes[3].set_yticks(y, [short.get(c, c) for c in exp.cells], fontsize=9)
    axes[3].set_xlim(0, max(exp.n_expanded_clones.max(), 1) * 1.6)
    axes[3].set_xlabel("clones expanded after IST (20 baseline-post pairs)")
    axes[3].set_title("Post-IST expansion depends on which droplets are counted", fontsize=9)
    fig.tight_layout()
    fig.savefig(path, dpi=130)
    plt.close(fig)


def partial_spearman(x, y, z):
    """Spearman correlation of x and y with z partialled out (ranks residualised on z's ranks)."""
    r = pd.DataFrame({"x": np.asarray(x, float), "y": np.asarray(y, float), "z": np.asarray(z, float)}).dropna().rank()
    if len(r) < 6:
        return np.nan, np.nan
    res = lambda a, b: a - np.polyval(np.polyfit(b, a, 1), b)  # noqa: E731
    out = pearsonr(res(r.x.values, r.z.values), res(r.y.values, r.z.values))
    return float(out[0]), float(out[1])


def iso_mode(x):
    """Most common isotype subclass of a clone among cells with an assembled constant gene."""
    k = x[x != "unknown"]
    return k.mode().iat[0] if len(k) else "unknown"


def main():
    meta = load_sample_meta()
    pmeta = patient_meta()
    cells_all = pd.read_parquet(OUT / "bcr_cells.parquet")
    gate = gex_b_barcodes().assign(in_gex_b=True)
    cells_all = cells_all.merge(gate, on=["sample", "barcode"], how="left")
    cells_all["in_gex_b"] = cells_all["in_gex_b"].fillna(False).astype(bool)
    stats = importlib.import_module("02_bcr").sample_stats(cells_all[cells_all.in_gex_b], meta, tag="_gex_b")
    gate_sensitivity(cells_all, stats, meta)
    cells = cells_all[cells_all.in_gex_b & cells_all.has_heavy & cells_all.clone_id.notna()].copy()
    stats = stats[stats.n_bcr_cells >= MIN_BCR_CELLS]
    # clone-level features: each clone counted once, so a few large expansions cannot drive them
    # a clone's switched share counts only cells whose heavy chain has an assembled constant gene;
    # clones with none (about 4% of heavy chains lack one) are left out of the switched features
    cells["sw_known"] = cells["switched"].astype(float).where(cells["isotype"] != "unknown")
    cl = cells.groupby(["sample", "clone_id"]).agg(shm=("shm", "mean"), sw=("sw_known", "mean"),
                                                   v=("v_gene", "first")).reset_index()
    clk = cl[cl.sw.notna()]
    clf = pd.DataFrame({
        "shm_switched_clonal": clk[clk.sw > 0.5].groupby("sample").shm.mean(),
        "shm_unswitched_clonal": clk[clk.sw <= 0.5].groupby("sample").shm.mean(),
        "frac_switched_clonal": clk.groupby("sample").sw.apply(lambda x: (x > 0.5).mean())})
    stats = stats.join(clf)
    clonal_usage = cl.groupby("sample").v.value_counts(normalize=True).rename("freq").reset_index() \
        .rename(columns={"v": "v_gene"})
    clonal_usage.to_csv(OUT / "ighv_usage_clonal.csv", index=False)
    print("samples with >=", MIN_BCR_CELLS, "BCR cells:", len(stats))

    # ---- 1. clone tracking
    pairs = pairs_table(meta)
    calls, dyn = clone_dynamics(cells, pairs)
    dyn = dyn.join(pmeta[["resp_3m", "resp_6m", "response_group", "therapeutic_score", "relapse", "evolution"]],
                   on="patient")
    calls.to_csv(OUT / "clone_calls.csv", index=False)
    dyn.to_csv(OUT / "clone_dynamics_pairs.csv", index=False)
    print(dyn.round(3).to_string())

    # ---- 2. repertoire contrasts: SAA baseline vs HD, paired pre vs post
    rows = []
    base = stats[stats.timepoint == "baseline"]
    hd = stats[stats.condition == "HD"]
    for f in FEATURES:
        rows.append(dict(feature=f, contrast="SAA baseline - HD", **two_group(base[f], hd[f])))
    for tp in ("6M", "3M"):
        pre = base.set_index("patient")
        post = stats[stats.timepoint == tp].set_index("patient")
        common = pre.index.intersection(post.index)
        for f in FEATURES:
            rows.append(dict(feature=f, contrast=f"{tp} - baseline (paired)",
                             **paired(pre.loc[common, f], post.loc[common, f])))
    contrasts = pd.DataFrame(rows)
    contrasts.to_csv(OUT / "repertoire_contrasts.csv", index=False)

    # ---- 3. repertoire vs outcome (n = 16 patients with a therapeutic score)
    pre = base.set_index("patient")
    post6 = stats[stats.timepoint == "6M"].set_index("patient")
    dynp = dyn[dyn.post_tp == "6M"].set_index("patient")
    out = []
    for f in FEATURES:
        xb = pre[f]
        xd = (post6[f] - pre[f]).dropna()
        for label, x in (("baseline", xb), ("6M", post6[f]), ("change 6M-baseline", xd)):
            ts = pmeta["therapeutic_score"].reindex(x.index)
            grp = pmeta["response_group"].reindex(x.index)
            out.append(dict(feature=f, when=label, test="spearman vs therapeutic score", **spearman(x, ts)))
            out.append(dict(feature=f, when=label, test="good - poor responders",
                            **two_group(x[grp == "good"], x[grp == "poor"])))
    for f in ["n_expanded", "post_frac_in_expanded", "post_frac_in_new_expanded", "pre_frac_in_contracted",
              "morisita_horn"]:
        x = dynp[f]
        ts = pmeta["therapeutic_score"].reindex(x.index)
        grp = pmeta["response_group"].reindex(x.index)
        out.append(dict(feature=f, when="clone dynamics 6M", test="spearman vs therapeutic score", **spearman(x, ts)))
        out.append(dict(feature=f, when="clone dynamics 6M", test="good - poor responders",
                        **two_group(x[grp == "good"], x[grp == "poor"])))
    # early (3-month) non-response: UPN3, 6, 9, 14 vs 3-month responders, at baseline
    e = pmeta["early_nr"].reindex(pre.index)
    for f in FEATURES:
        out.append(dict(feature=f, when="baseline", test="3M non-responders - 3M responders",
                        **two_group(pre.loc[e == "NR3M", f], pre.loc[e == "R3M", f])))
    outcome = pd.DataFrame(out)
    for t in outcome.test.unique():
        msk = outcome.test == t
        pcol = "p_spearman" if "spearman" in t else "p_mannwhitney"
        outcome.loc[msk, "fdr"] = bh(outcome.loc[msk, pcol].values)
    outcome.to_csv(OUT / "repertoire_vs_outcome.csv", index=False)

    # ---- 4. IGHV usage, SAA baseline vs HD (Tonglin et al. reported IGHV3-7 and IGHV3-33)
    use = pd.read_csv(OUT / "ighv_usage_clonal.csv").pivot_table(index="sample", columns="v_gene",
                                                                  values="freq", fill_value=0)
    use = use.loc[use.index.intersection(stats.index)]
    common_v = use.columns[(use > 0.005).sum() >= 10]
    v_rows = []
    for v in common_v:
        a = use.loc[use.index.intersection(base.index), v]
        b = use.loc[use.index.intersection(hd.index), v]
        v_rows.append(dict(v_gene=v, **two_group(a, b)))
    vt = pd.DataFrame(v_rows)
    vt["fdr"] = bh(vt.p_mannwhitney.values)
    vt.sort_values("p_mannwhitney").to_csv(OUT / "ighv_baseline_vs_hd.csv", index=False)

    # ---- 4b. what do the new post-IST expansions look like? A response to horse ATG (a foreign
    # protein) would be a primary response: low SHM, IgM/IgG1, peaking early and waning by 6M.
    post_cells = cells.merge(calls[["clone_id", "post", "category", "new_after_ist"]],
                             left_on=["clone_id", "sample"], right_on=["clone_id", "post"])
    post_cells["class"] = np.select(
        [(post_cells.category == "expanded") & post_cells.new_after_ist,
         (post_cells.category == "expanded") & ~post_cells.new_after_ist,
         post_cells.category == "persistent"],
        ["expanded, new after IST", "expanded, seen at baseline", "persistent"], default="other")
    clone_level = post_cells.groupby(["sample", "class", "clone_id"]).agg(
        shm=("shm", "mean"), n=("barcode", "size"), isotype=("isotype_sub", iso_mode)).reset_index()
    feat_rows = []
    for (smp, cls), g in clone_level.groupby(["sample", "class"]):
        iso = g.isotype[g.isotype != "unknown"].value_counts(normalize=True)
        feat_rows.append(dict(sample=smp, cls=cls, n_clones=len(g), n_cells=g.n.sum(),
                              shm_clone_mean=g.shm.mean(),
                              **{f"iso_{k}": iso.get(k, 0.0) for k in ["IgM", "IgD", "IgG1", "IgG2", "IgG3",
                                                                       "IgG4", "IgA1", "IgA2"]}))
    ef = pd.DataFrame(feat_rows)
    ef.to_csv(OUT / "post_clone_class_features.csv", index=False)
    # paired comparison within sample: SHM of new expanded clones vs 'other' (small) clones
    piv = ef.pivot(index="sample", columns="cls", values="shm_clone_mean")
    shm_tests = []
    for ref in ["other", "persistent"]:  # 'other' = small clones; 'persistent' = large clones present before
        if {"expanded, new after IST", ref} <= set(piv.columns):
            pp_ = piv[["expanded, new after IST", ref]].dropna()
            r = paired(pp_[ref], pp_["expanded, new after IST"])
            shm_tests.append(dict(comparison=f"SHM: new expanded clones - {ref} clones, same post sample", **r))
            print(f"SHM new-expanded vs {ref} clones (paired by sample):",
                  {k: round(float(v), 4) if isinstance(v, (float, np.floating)) else v for k, v in r.items()})
    pd.DataFrame(shm_tests).to_csv(OUT / "new_expanded_shm_test.csv", index=False)
    iso_all = clone_level[clone_level.isotype != "unknown"].assign(w=1).pivot_table(
        index="class", columns="isotype", values="w", aggfunc="sum", fill_value=0)
    iso_all = iso_all.div(iso_all.sum(1), axis=0)
    iso_all.to_csv(OUT / "post_clone_class_isotypes.csv")
    print(iso_all.round(3).to_string())

    # ---- 4c. do the expansions last? Patients sampled at 3M and 6M: are the clones that
    # expanded by 3M still there at 6M, and were the 6M expansions already there at 3M?
    turn = []
    for p_ in sorted(set(calls.loc[calls.post_tp == "3M", "patient"]) & set(calls.loc[calls.post_tp == "6M", "patient"])):
        c3 = calls[(calls.post == f"{p_}_3M") & (calls.category == "expanded")]
        c6 = calls[(calls.post == f"{p_}_6M") & (calls.category == "expanded")]
        n3 = cells[cells["sample"] == f"{p_}_3M"].clone_id.value_counts()
        n6 = cells[cells["sample"] == f"{p_}_6M"].clone_id.value_counts()
        turn.append(dict(patient=p_, n_expanded_3M=len(c3), share_3M_in_them=c3.f_post.sum(),
                         n_detected_at_6M=int(c3.clone_id.isin(n6.index).sum()),
                         share_6M_in_3M_expansions=n6.reindex(c3.clone_id).fillna(0).sum() / n6.sum(),
                         n_expanded_6M=len(c6), share_6M_in_them=c6.f_post.sum(),
                         n_6M_expansions_seen_at_3M=int(c6.clone_id.isin(n3.index).sum())))
    if turn:
        turn = pd.DataFrame(turn)
        turn.to_csv(OUT / "expansion_turnover_3M_6M.csv", index=False)
        print(turn.round(3).to_string())

    # ---- 5. convergent expanded clones: same IGHV + identical CDR3 aa in >= 2 patients
    exp = calls[calls.category == "expanded"][["clone_id", "patient", "post_tp"]]
    ex_cells = cells.merge(exp[["clone_id"]].drop_duplicates(), on="clone_id")
    ex_cells["key"] = ex_cells.v_gene + "|" + ex_cells.cdr3
    shared = ex_cells.groupby("key").patient.nunique()
    shared = shared[shared >= 2]
    sh = ex_cells[ex_cells.key.isin(shared.index)].groupby("key").agg(
        patients=("patient", lambda x: ",".join(sorted(set(x)))), n_cells=("barcode", "size"),
        isotypes=("isotype", lambda x: ",".join(sorted(set(x)))))
    sh.to_csv(OUT / "shared_expanded_clones.csv")
    print("convergent expanded clonotypes across patients:", len(sh))

    # ---- figures
    fig, axes = plt.subplots(1, 3, figsize=(18, 5.2))
    d6 = dyn[dyn.post_tp == "6M"].copy()
    col = d6.response_group.map({"good": "#1f77b4", "poor": "#d62728"}).fillna("#7f7f7f")
    axes[0].scatter(d6.therapeutic_score, d6.post_frac_in_expanded, c=col, s=50)
    for _, r in d6.iterrows():
        axes[0].annotate(r.patient, (r.therapeutic_score, r.post_frac_in_expanded), fontsize=7, alpha=.7)
    axes[0].set_xlabel("therapeutic score (6M blood count change)")
    axes[0].set_ylabel("6M repertoire in clones expanded after IST")
    axes[0].set_title("Expanded B-cell clones vs response")
    from matplotlib.lines import Line2D
    axes[0].legend(handles=[Line2D([], [], marker="o", ls="", color="#1f77b4", label="CR / strong PR"),
                            Line2D([], [], marker="o", ls="", color="#d62728", label="NR / weak PR")],
                   fontsize=8, loc="upper right")
    allp = dyn.copy()
    allp["label"] = allp.patient + " " + allp.post_tp
    allp = allp.sort_values("post_frac_in_expanded")
    axes[1].barh(allp.label, allp.post_frac_in_expanded, color="#c0392b", label="expanded after IST")
    axes[1].barh(allp.label, -allp.pre_frac_in_contracted, color="#2980b9", label="contracted after IST")
    axes[1].axvline(0, color="k", lw=.5)
    axes[1].set_xlabel("repertoire fraction (left: baseline, contracted; right: post, expanded)")
    axes[1].legend(fontsize=8, loc="lower right")
    axes[1].tick_params(axis="y", labelsize=7)
    s = stats.copy()
    order = ["HD", "baseline", "3M", "6M"]
    jit = np.random.default_rng(0).uniform(-.12, .12, len(s))
    s["x"] = [order.index(t) for t in s.timepoint] + jit
    for p, g in s[s.condition == "SAA"].groupby("patient"):
        g = g.set_index("timepoint").reindex(order[1:]).dropna(subset=["clonality"])
        axes[2].plot(g.x, g.clonality, color="grey", lw=.6, alpha=.6, zorder=1)
    tcol = {"HD": "#2ca02c", "baseline": "#ff7f0e", "3M": "#9467bd", "6M": "#d62728"}
    axes[2].scatter(s.x, s.clonality, s=30, c=s.timepoint.map(tcol), zorder=2)
    axes[2].set_xticks(range(4), order)
    axes[2].set_ylabel("BCR clonality (1 - Pielou evenness)")
    axes[2].set_title("Repertoire clonality by timepoint")
    fig.tight_layout()
    fig.savefig(FIG / "bcr_dynamics.png", dpi=140)
    plt.close(fig)

    # ---- 6. which B states do expanded clones occupy? (needs 05_states.py output)
    st_path = PROC / "bmature_states.parquet"
    if st_path.exists():
        st = pd.read_parquet(st_path)  # columns include sample, barcode, state
        cl = cells[["sample", "barcode", "clone_id"]].merge(st[["sample", "barcode", "state"]],
                                                            on=["sample", "barcode"])
        cat = calls[["clone_id", "pre", "post", "post_tp", "category", "new_after_ist"]].copy()
        cat["class"] = np.select([(cat.category == "expanded") & cat.new_after_ist, cat.category == "expanded"],
                                 ["expanded, new after IST", "expanded, seen at baseline"], default=cat.category)
        post_cells = cl.merge(cat.drop(columns="pre"), left_on=["clone_id", "sample"], right_on=["clone_id", "post"])
        # baseline cells of each clone; where a patient has 3M and 6M, use the 6M call once
        pre_cells = cl.merge(cat.drop(columns="post"), left_on=["clone_id", "sample"], right_on=["clone_id", "pre"]) \
            .sort_values("post_tp", ascending=False).drop_duplicates(["sample", "barcode"])
        tab = pd.crosstab(post_cells["class"], post_cells.state, normalize="index")
        tab.to_csv(OUT / "post_clone_category_by_state.csv")
        pd.crosstab([post_cells["sample"], post_cells["class"]], post_cells.state) \
            .to_csv(OUT / "post_clone_category_by_state_per_sample.csv")
        tab_pre = pd.crosstab(pre_cells["class"], pre_cells.state, normalize="index")
        tab_pre.to_csv(OUT / "pre_clone_category_by_state.csv")
        print("post-IST cells by clone class (rows) and state:")
        print(tab.round(3).to_string())
        print("baseline cells by clone class (rows) and state:")
        print(tab_pre.round(3).to_string())
        # per post sample: share of antibody-secreting cells, new expanded clones vs persistent clones
        asc = {"Plasma cell", "Plasmablast"}
        post_cells["asc"] = post_cells.state.isin(asc)
        per = post_cells.groupby(["sample", "class"]).asc.agg(["mean", "size"]).reset_index()
        per = per[per["size"] >= 5].pivot(index="sample", columns="class", values="mean")
        per.to_csv(OUT / "post_asc_fraction_by_clone_class.csv")
        if {"expanded, new after IST", "persistent"} <= set(per.columns):
            pp_ = per[["expanded, new after IST", "persistent"]].dropna()
            if len(pp_) >= 3:
                r = paired(pp_["persistent"], pp_["expanded, new after IST"])
                print("ASC fraction, new expanded - persistent clones (paired):",
                      {k: round(float(v), 3) if isinstance(v, (float, np.floating)) else v for k, v in r.items()})
                pd.DataFrame([dict(comparison="ASC fraction: new expanded - persistent clones", **r)]) \
                    .to_csv(OUT / "post_asc_fraction_test.csv", index=False)

        # SHM of class-switched cells within one state, so that a shift between plasma cells and
        # memory B cells (which differ in SHM) cannot drive the responder difference in SHM
        sw = cells.loc[cells.switched, ["sample", "barcode", "shm"]].merge(
            st[["sample", "barcode", "state"]], on=["sample", "barcode"])
        per_state = sw.groupby(["sample", "state"], observed=True).agg(shm=("shm", "mean"), n=("shm", "size")) \
            .reset_index()
        per_state = per_state[per_state.n >= MIN_STATE_SWITCHED].merge(
            meta[["timepoint", "response_group", "therapeutic_score", "age"]], left_on="sample", right_index=True)
        per_state.to_csv(OUT / "shm_switched_by_state_per_sample.csv", index=False)
        rows = []
        for stt, g in per_state.groupby("state", observed=True):
            for tp in ("baseline", "6M"):
                h = g[g.timepoint == tp]
                a, b_ = h[h.response_group == "good"].shm, h[h.response_group == "poor"].shm
                if len(a) >= 3 and len(b_) >= 3:
                    rows.append(dict(state=stt, when=tp, test="good - poor responders", **two_group(a, b_)))
                hs = h.dropna(subset=["therapeutic_score"])
                if len(hs) >= 6:
                    # younger patients respond better to IST in larger cohorts and SHM accumulates
                    # with age, so the association is also given with age partialled out
                    pr, pp = partial_spearman(hs.shm, hs.therapeutic_score, hs.age)
                    rows.append(dict(state=stt, when=tp, test="spearman vs therapeutic score",
                                     **spearman(hs.shm, hs.therapeutic_score), rho_partial_age=pr, p_partial_age=pp))
        if rows:
            t = pd.DataFrame(rows)
            t = t.reindex(columns=list(t.columns) + [c for c in ["p_spearman", "p_mannwhitney", "diff", "diff_lo",
                                                                  "diff_hi", "rho", "rho_lo", "rho_hi", "n",
                                                                  "rho_partial_age"] if c not in t.columns])
            t["fdr"] = bh(t["p_spearman"].fillna(t["p_mannwhitney"]).values)
            t.to_csv(OUT / "shm_switched_by_state_vs_response.csv", index=False)
            print(t[["state", "when", "test", "diff", "diff_lo", "diff_hi", "rho", "rho_lo", "rho_hi",
                     "rho_partial_age", "fdr"]].round(3).to_string(index=False))
            plot_shm_response(per_state, t, FIG / "shm_vs_response.png")

        # the same association within one isotype, so that an IgA/IgG mix difference cannot drive it
        asc = cells[cells.isotype.isin(["IgG", "IgA"])].merge(st[["sample", "barcode", "state"]],
                                                              on=["sample", "barcode"])
        asc = asc[asc.state.isin(["Plasmablast", "Plasma cell"])]
        iso_rows = []
        for (iso, smp), g in asc.groupby(["isotype", "sample"]):
            if len(g) >= MIN_STATE_SWITCHED:
                iso_rows.append(dict(isotype=iso, sample=smp, shm=g.shm.mean(), n=len(g)))
        iso_df = pd.DataFrame(iso_rows).merge(meta[["timepoint", "response_group", "therapeutic_score"]],
                                              left_on="sample", right_index=True)
        out_iso = []
        for (iso, tp), g in iso_df.groupby(["isotype", "timepoint"]):
            if tp not in ("baseline", "6M"):
                continue
            gs = g.dropna(subset=["therapeutic_score"])
            if len(gs) >= 6:
                out_iso.append(dict(isotype=iso, when=tp, cells="plasmablasts + plasma cells",
                                    **spearman(gs.shm, gs.therapeutic_score)))
        if out_iso:
            out_iso = pd.DataFrame(out_iso)
            out_iso.to_csv(OUT / "shm_asc_by_isotype_vs_response.csv", index=False)
            print(out_iso.round(3).to_string(index=False))
            print(t.round(4).to_string())

if __name__ == "__main__":
    main()
