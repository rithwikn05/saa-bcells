"""MrVI on mature B and plasma cells.

Design (the reviewer asked us to make this explicit):
  sample_key = patient x timepoint (UPN<n>_baseline / _3M / _6M, HD1-4): 44 samples. The two UPN4
               baseline libraries are one biological sample and share a sample id.
  batch_key  = none. A nuisance covariate must be coarser than the sample. The only candidate
               (GEO/Supp Data 4 name every baseline and HD library 'GEM' and every post library
               'GEX', consistent with 10x 5' v1 vs v1.1) is perfectly confounded with timepoint,
               so declaring it as batch would erase the treatment effect we want to measure. We
               instead lean on contrasts that such a batch cannot fake: SAA baseline vs HD (same
               batch), and the post-minus-pre change compared between response groups (a batch
               shift common to every post sample cancels).
  covariates (sample level, used only after training): condition, phase, response_group, group.

Analyses
  1. counterfactual sample distances per B state and overall; hierarchical clustering; do samples
     group by disease vs control, pre vs post, response, or patient? (permutation tests)
  2. differential abundance from MrVI's per-sample aggregate posteriors, paired within patient
  3. differential expression: per-cell regression of counterfactual shifts on sample covariates
  4. the sample-unaware latent u: clusters on u vs scVI states (feeds Milo in 06)
Outputs: results/mrvi/*, figures/mrvi_*.png, data/processed/bmature_mrvi.h5ad
"""
import sys
from itertools import combinations
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
import scanpy as sc  # noqa: E402
import scvi  # noqa: E402
import seaborn as sns  # noqa: E402
import torch  # noqa: E402
from scipy.cluster.hierarchy import fcluster, linkage  # noqa: E402
from scipy.spatial.distance import squareform  # noqa: E402
from sklearn.metrics import adjusted_rand_score  # noqa: E402

sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import FIG, PROC, RES, SMOKE, load_sample_meta  # noqa: E402
from stats_utils import bh  # noqa: E402

OUT = RES / "mrvi"
OUT.mkdir(parents=True, exist_ok=True)
scvi.settings.seed = 0
torch.set_float32_matmul_precision("high")
RNG = np.random.default_rng(0)
GROUP_COLORS = {"HD": "#2ca02c", "pre_good": "#9ecae1", "post_good": "#08519c", "pre_poor": "#fcbba1",
                "post_poor": "#a50f15", "pre_NA": "#d9d9d9", "post_NA": "#737373"}


# ---------------------------------------------------------------- distance-matrix statistics
def pseudo_f(D, labels):
    """PERMANOVA pseudo-F for a square distance matrix and a label vector."""
    labels = np.asarray(labels)
    n = len(labels)
    groups = np.unique(labels)
    a = len(groups)
    D2 = D ** 2
    sst = D2[np.triu_indices(n, 1)].sum() / n
    ssw = 0.0
    for g in groups:
        idx = np.where(labels == g)[0]
        if len(idx) > 1:
            ssw += D2[np.ix_(idx, idx)][np.triu_indices(len(idx), 1)].sum() / len(idx)
    ssa = sst - ssw
    return (ssa / (a - 1)) / (ssw / (n - a)), ssa / sst


def permanova(D, labels, n_perm=199 if SMOKE else 4999, strata=None, block=None):
    """strata: permute labels only within strata (e.g. within patient for pre vs post).
    block: permute labels between blocks, keeping each block's samples together (e.g. response is
    a patient-level label, so whole patients are relabelled)."""
    f0, r2 = pseudo_f(D, labels)
    labels = np.asarray(labels)
    if block is not None:
        ub, inv = np.unique(block, return_inverse=True)
        lab_b = pd.Series(labels, index=block).groupby(level=0).first().loc[ub].values
    if strata is not None:
        strata_idx = [np.where(strata == s)[0] for s in np.unique(strata)]
    count = 0
    for _ in range(n_perm):
        perm = labels.copy()
        if strata is not None:
            for idx in strata_idx:
                perm[idx] = RNG.permutation(labels[idx])
        elif block is not None:
            perm = RNG.permutation(lab_b)[inv]
        else:
            perm = RNG.permutation(labels)
        if pseudo_f(D, perm)[0] >= f0:
            count += 1
    return dict(pseudo_F=f0, R2=r2, p_perm=(count + 1) / (n_perm + 1))


def same_patient_test(D, patients, n_perm=199 if SMOKE else 4999):
    """Are two samples from the same patient closer than two samples from different patients?"""
    patients = np.asarray(patients)
    iu = np.triu_indices(len(patients), 1)
    same = (patients[:, None] == patients[None, :])[iu]
    d = D[iu]
    if same.sum() == 0:
        return {}
    obs = d[~same].mean() - d[same].mean()
    count = 0
    for _ in range(n_perm):
        p = RNG.permutation(patients)
        s = (p[:, None] == p[None, :])[iu]
        if d[~s].mean() - d[s].mean() >= obs:
            count += 1
    return dict(mean_same_patient=d[same].mean(), mean_diff_patient=d[~same].mean(),
                diff=obs, p_perm=(count + 1) / (n_perm + 1))


def distance_tests(D, info):
    out = {}
    # disease vs control, baseline only (same technical batch)
    m = info.timepoint.isin(["baseline", "HD"]).values
    out["SAA_baseline_vs_HD"] = permanova(D[np.ix_(m, m)], info.condition.values[m])
    # pre vs post, patients with both, labels permuted within patient
    pts = info[info.condition == "SAA"].groupby("patient").phase.nunique()
    pts = pts[pts == 2].index
    m = (info.patient.isin(pts) & ((info.timepoint == "baseline") | (info.timepoint == "6M")
                                   | ((info.timepoint == "3M") & ~info.patient.isin(
                                       info.loc[info.timepoint == "6M", "patient"])))).values
    out["pre_vs_post_within_patient"] = permanova(D[np.ix_(m, m)], info.phase.values[m],
                                                  strata=info.patient.values[m])
    # response group at baseline, at post, and of the shift, whole patients permuted
    for ph in ("pre", "post"):
        m = ((info.phase == ph) & info.response_group.isin(["good", "poor"])).values
        if ph == "post":  # one post sample per patient: 6M
            m &= (info.timepoint == "6M").values
        out[f"response_at_{ph}"] = permanova(D[np.ix_(m, m)], info.response_group.values[m],
                                             block=info.patient.values[m])
    # patient identity among SAA samples
    m = (info.condition == "SAA").values
    out["same_patient"] = same_patient_test(D[np.ix_(m, m)], info.patient.values[m])
    return out


def cluster_agreement(D, info, k_values=(2, 3, 4)):
    Z = linkage(squareform(D, checks=False), method="average")
    rows = []
    for k in k_values:
        cl = fcluster(Z, k, criterion="maxclust")
        for col in ["condition", "phase", "response_group", "group", "patient"]:
            rows.append(dict(k=k, label=col, ARI=adjusted_rand_score(info[col].astype(str), cl)))
    return pd.DataFrame(rows), Z


def plot_distance(D, info, title, path):
    df = pd.DataFrame(D, index=info.index, columns=info.index)
    colors = pd.DataFrame({"group": info.group.map(GROUP_COLORS).fillna("#ffffff")})
    pal = sns.color_palette("husl", info.patient.nunique())
    pcol = dict(zip(sorted(info.patient.unique()), pal))
    colors["patient"] = info.patient.map(pcol)
    g = sns.clustermap(df, row_colors=colors, col_colors=colors, cmap="viridis_r", method="average",
                       xticklabels=True, yticklabels=True, figsize=(13, 12), dendrogram_ratio=0.12)
    g.ax_heatmap.tick_params(labelsize=6)
    g.fig.suptitle(title, y=1.01)
    for lbl, c in GROUP_COLORS.items():
        g.ax_col_dendrogram.bar(0, 0, color=c, label=lbl, linewidth=0)
    g.ax_col_dendrogram.legend(ncol=4, loc="center", fontsize=7, frameon=False)
    g.savefig(path, dpi=130, bbox_inches="tight")
    plt.close("all")


def pcoa(D, k=2):
    """Classical multidimensional scaling of a distance matrix; returns coordinates and the
    share of positive eigenvalue mass on each axis."""
    n = D.shape[0]
    J = np.eye(n) - 1.0 / n
    B = -0.5 * J @ (D ** 2) @ J
    w, v = np.linalg.eigh(B)
    order = np.argsort(w)[::-1][:k]
    return v[:, order] * np.sqrt(np.maximum(w[order], 0)), w[order] / w[w > 0].sum()


def plot_pcoa_grid(Ds, info, path):
    """One panel per distance matrix: samples in PCoA space, coloured by group, each patient's
    baseline joined to its post-treatment sample(s)."""
    markers = {"baseline": "o", "3M": "^", "6M": "s", "HD": "D"}
    n = len(Ds)
    ncol = min(3, n)
    nrow = int(np.ceil(n / ncol))
    fig, axes = plt.subplots(nrow, ncol, figsize=(5.2 * ncol, 4.8 * nrow), squeeze=False)
    for ax, (name, D) in zip(axes.ravel(), Ds.items()):
        xy, frac = pcoa(D)
        pos = {s: xy[i] for i, s in enumerate(info.index)}
        for p, g in info[info.condition == "SAA"].groupby("patient"):
            if "baseline" not in set(g.timepoint):
                continue
            a = pos[f"{p}_baseline"]
            for tp in ("3M", "6M"):
                if f"{p}_{tp}" in pos:
                    b = pos[f"{p}_{tp}"]
                    ax.annotate("", xy=b, xytext=a, arrowprops=dict(arrowstyle="->", color="#999999", lw=.7))
        for s, r in info.iterrows():
            ax.scatter(*pos[s], color=GROUP_COLORS.get(r.group, "#cccccc"), marker=markers.get(r.timepoint, "o"),
                       s=40, edgecolor="k", linewidth=.4, zorder=3)
            ax.text(pos[s][0], pos[s][1], " " + r.patient.replace("UPN", ""), fontsize=5.5, zorder=4)
        ax.set_title(name, fontsize=10)
        ax.set_xlabel(f"PCoA 1 ({frac[0]:.0%})")
        ax.set_ylabel(f"PCoA 2 ({frac[1]:.0%})")
        ax.tick_params(labelsize=7)
    for ax in axes.ravel()[n:]:
        ax.axis("off")
    from matplotlib.lines import Line2D
    handles = [Line2D([], [], color=c, marker="o", linestyle="", label=g) for g, c in GROUP_COLORS.items()] + \
        [Line2D([], [], color="k", marker=m, linestyle="", markerfacecolor="w", label=t) for t, m in markers.items()]
    fig.legend(handles=handles, loc="lower center", ncol=11, fontsize=7, frameon=False)
    fig.suptitle("MrVI counterfactual sample distances, PCoA (arrows: baseline to post-IST, same patient)")
    fig.tight_layout(rect=(0, 0.04, 1, 0.97))
    fig.savefig(path, dpi=130)
    plt.close(fig)


# ---------------------------------------------------------------- main
def main():
    adata = sc.read_h5ad(PROC / "bmature_states.h5ad")
    meta = load_sample_meta()
    hv = adata[:, adata.var.highly_variable].copy()
    hv.X = hv.layers["counts"]
    print(hv, flush=True)

    model_dir = PROC / "mrvi_bmature"
    scvi.external.MRVI.setup_anndata(hv, layer="counts", sample_key="sample", batch_key=None)
    if (model_dir / "model.pt").exists():
        model = scvi.external.MRVI.load(str(model_dir), adata=hv)
    else:
        model = scvi.external.MRVI(hv)
        model.train(max_epochs=3 if SMOKE else 300, batch_size=256, early_stopping=True, accelerator="gpu", devices=1,
                    plan_kwargs={"lr": 2e-3})
        model.save(str(model_dir), overwrite=True)
        hist = model.history
        pd.concat([v for v in hist.values() if isinstance(v, pd.DataFrame)], axis=1) \
            .to_csv(OUT / "training_history.csv")
    hv.obsm["X_mrvi_u"] = model.get_latent_representation(give_z=False)
    hv.obsm["X_mrvi_z"] = model.get_latent_representation(give_z=True)

    # sample info in the model's order
    samples = list(model.sample_order) if hasattr(model, "sample_order") else \
        list(hv.obs["sample"].cat.categories)
    info = meta.loc[samples].copy()
    info["group"] = info["group"].astype(str)
    info.to_csv(OUT / "sample_info.csv")

    # ---- 1. counterfactual sample distances
    hv.obs["all_cells"] = "all"
    hv.obs["all_cells"] = hv.obs["all_cells"].astype("category")
    dists = model.get_local_sample_distances(hv, keep_cell=False, groupby=["state", "all_cells"],
                                             batch_size=256)
    test_rows, agree_rows, all_D = [], [], {}
    for key, groupcol in (("all_cells", "all_cells_name"), ("state", "state_name")):
        arr = dists[key]
        dim = [d for d in arr.dims if d not in ("sample_x", "sample_y")][0]
        for gname in arr[dim].values:
            D = arr.sel({dim: gname}).values
            sx = list(arr.coords["sample_x"].values)
            D = pd.DataFrame(D, index=sx, columns=sx).loc[samples, samples].values
            np.save(OUT / f"dist_{key}_{str(gname).replace('/', '-').replace(' ', '_')}.npy", D)
            all_D["all B-lineage cells" if key == "all_cells" else str(gname)] = D
            res = distance_tests(D, info)
            for test, r in res.items():
                test_rows.append(dict(group_by=key, group=str(gname), test=test, **r))
            ag, _ = cluster_agreement(D, info)
            ag["group"] = str(gname)
            agree_rows.append(ag)
            plot_distance(D, info, f"MrVI counterfactual sample distances: {gname}",
                          FIG / f"mrvi_dist_{key}_{str(gname).replace('/', '-').replace(' ', '_')}.png")
    plot_pcoa_grid(all_D, info, FIG / "mrvi_dist_pcoa.png")
    tests = pd.DataFrame(test_rows)
    tests["fdr_within_test"] = np.nan
    for t in tests.test.unique():
        msk = (tests.test == t) & (tests.group_by == "state")
        tests.loc[msk, "fdr_within_test"] = bh(tests.loc[msk, "p_perm"].values)
    tests.to_csv(OUT / "distance_tests.csv", index=False)
    pd.concat(agree_rows).to_csv(OUT / "cluster_agreement.csv", index=False)
    print(tests.round(4).to_string(), flush=True)

    # ---- 2. differential abundance, paired within patient
    da = model.differential_abundance(hv, sample_cov_keys=None, batch_size=256)
    lp = pd.DataFrame(da["log_probs"].values, index=hv.obs_names, columns=list(da["sample"].values))
    pairs = []
    for p, g in info[info.condition == "SAA"].groupby("patient"):
        if "baseline" in set(g.timepoint):
            post = "6M" if "6M" in set(g.timepoint) else ("3M" if "3M" in set(g.timepoint) else None)
            if post:
                pairs.append((p, f"{p}_baseline", f"{p}_{post}", g.response_group.iloc[0]))
    shift = pd.DataFrame({p: lp[post] - lp[pre] for p, pre, post, _ in pairs})  # cells x patients
    resp = pd.Series({p: r for p, _, _, r in pairs})
    hv.obs["da_post_vs_pre"] = shift.mean(1).values
    good, poor = resp.index[resp == "good"], resp.index[resp == "poor"]
    hv.obs["da_good_minus_poor_shift"] = (shift[good].mean(1) - shift[poor].mean(1)).values
    base = [s for s in info.index if info.loc[s, "timepoint"] == "baseline"]
    hds = [s for s in info.index if info.loc[s, "condition"] == "HD"]
    from scipy.special import logsumexp
    hv.obs["da_SAA_vs_HD"] = (logsumexp(lp[base].values, 1) - np.log(len(base))
                              - logsumexp(lp[hds].values, 1) + np.log(len(hds)))
    # per-state summaries with patient-level uncertainty: average each patient's shift within
    # the state, then bootstrap over patients
    rows = []
    for st, idx in hv.obs.groupby("state", observed=True).indices.items():
        ps = shift.iloc[idx].mean(0)
        boot = [ps.iloc[RNG.integers(0, len(ps), len(ps))].mean() for _ in range(2000)]
        dg = ps[good].mean() - ps[poor].mean()
        bdg = [ps[good].iloc[RNG.integers(0, len(good), len(good))].mean()
               - ps[poor].iloc[RNG.integers(0, len(poor), len(poor))].mean() for _ in range(2000)]
        # permutation of response labels across patients
        both = list(good) + list(poor)
        cnt = 0
        for _ in range(2000):
            pr = RNG.permutation(both)
            if abs(ps[pr[:len(good)]].mean() - ps[pr[len(good):]].mean()) >= abs(dg):
                cnt += 1
        rows.append(dict(state=st, n_cells=len(idx),
                         mean_logratio_post_vs_pre=ps.mean(), lo=np.percentile(boot, 2.5),
                         hi=np.percentile(boot, 97.5), frac_patients_up=(ps > 0).mean(),
                         good_minus_poor=dg, gmp_lo=np.percentile(bdg, 2.5), gmp_hi=np.percentile(bdg, 97.5),
                         p_perm_response=(cnt + 1) / 2001,
                         SAA_vs_HD_mean=hv.obs["da_SAA_vs_HD"].iloc[idx].mean()))
    da_tab = pd.DataFrame(rows)
    da_tab["fdr_response"] = bh(da_tab.p_perm_response.values)
    da_tab.to_csv(OUT / "da_by_state.csv", index=False)
    shift.groupby(hv.obs["state"].values).mean().to_csv(OUT / "da_shift_state_by_patient.csv")
    print(da_tab.round(3).to_string(), flush=True)

    # ---- 3. differential expression from counterfactual shifts
    covs = info.copy()
    covs["SAA"] = (covs.condition == "SAA").astype(float)
    covs["post"] = (covs.phase == "post").astype(float)
    covs["good"] = (covs.response_group == "good").astype(float)
    covs["post_x_good"] = covs.post * covs.good
    for c in ["SAA", "post", "good", "post_x_good"]:
        hv.obs[c] = hv.obs["sample"].map(covs[c]).astype(float)
    model.update_sample_info(hv)
    # subsample cells per state for the gene-level LFCs (memory)
    sub_idx = np.concatenate([RNG.choice(ix, min(len(ix), 1500), replace=False)
                              for ix in hv.obs.groupby("state", observed=True).indices.values()])
    sub = hv[np.sort(sub_idx)].copy()
    de_specs = {
        "SAA_vs_HD": (["SAA"], [s for s in info.index if info.loc[s, "timepoint"] in ("baseline", "HD")]),
        "post_x_response": (["post", "good", "post_x_good"],
                            [s for p, pre, post, r in pairs if r in ("good", "poor") for s in (pre, post)]),
    }
    for name, (keys, subset) in de_specs.items():
        res = model.differential_expression(sub, sample_cov_keys=keys, sample_subset=subset, store_lfc=True,
                                            batch_size=128, delta=0.3)
        eff = pd.DataFrame(res["effect_size"].values, index=sub.obs_names,
                           columns=[str(c) for c in res["effect_size"].coords["covariate"].values])
        eff["state"] = sub.obs["state"].values
        eff.groupby("state").agg(["mean", "median"]).to_csv(OUT / f"de_effect_size_by_state_{name}.csv")
        lfc = res["lfc"]
        cov_target = keys[-1]
        cov_dim = [d for d in lfc.dims if d not in ("cell_name", "gene")][0]
        names = [str(c) for c in lfc.coords[cov_dim].values]
        tgt = [c for c in names if c.startswith(cov_target)][0]
        L = lfc.sel({cov_dim: tgt}).values  # cells x genes
        genes = list(lfc.coords["gene"].values)
        rows = []
        for st, ix in sub.obs.groupby("state", observed=True).indices.items():
            m = L[ix].mean(0)
            frac_pos = (L[ix] > 0).mean(0)
            df = pd.DataFrame({"gene": genes, "mean_lfc": m, "frac_cells_lfc_pos": frac_pos})
            df["state"] = st
            rows.append(df)
        pd.concat(rows).to_csv(OUT / f"de_lfc_by_state_{name}_{cov_target}.csv", index=False)
        del res, L

    # ---- 4. clusters on the sample-unaware latent u vs scVI-based states
    sc.pp.neighbors(hv, use_rep="X_mrvi_u", n_neighbors=20, key_added="u", random_state=0)
    sc.tl.leiden(hv, resolution=1.0, neighbors_key="u", key_added="leiden_u", flavor="igraph",
                 n_iterations=2, random_state=0)
    sc.tl.umap(hv, neighbors_key="u", random_state=0)
    hv.obsm["X_umap_u"] = hv.obsm["X_umap"]
    ari = adjusted_rand_score(hv.obs["state"], hv.obs["leiden_u"])
    ct = pd.crosstab(hv.obs["leiden_u"], hv.obs["state"], normalize="index")
    ct.to_csv(OUT / "u_clusters_vs_states.csv")
    pd.Series({"ARI_leiden_u_vs_scVI_states": ari}).to_csv(OUT / "u_vs_scvi_ari.csv")
    print("ARI u-clusters vs scVI states:", round(ari, 3))

    fig, axes = plt.subplots(1, 4, figsize=(28, 6.5))
    sc.pl.embedding(hv, "X_umap_u", color="state", ax=axes[0], show=False, frameon=False, s=3,
                    title="MrVI u (sample-unaware): scVI states")
    sc.pl.embedding(hv, "X_umap_u", color="leiden_u", ax=axes[1], show=False, frameon=False, s=3,
                    legend_loc="on data", title="Leiden on u")
    sc.pl.embedding(hv, "X_umap_u", color="da_good_minus_poor_shift", ax=axes[2], show=False, frameon=False,
                    s=3, cmap="RdBu_r", vcenter=0, title="DA: (post-pre) good - poor responders")
    sc.pl.embedding(hv, "X_umap_u", color="da_SAA_vs_HD", ax=axes[3], show=False, frameon=False, s=3,
                    cmap="RdBu_r", vcenter=0, title="DA: SAA baseline vs HD (log ratio)")
    fig.savefig(FIG / "mrvi_u_umap.png", dpi=120, bbox_inches="tight")
    plt.close(fig)

    keep_obs = ["leiden_u", "da_post_vs_pre", "da_good_minus_poor_shift", "da_SAA_vs_HD"]
    out = adata.copy()
    for k in keep_obs:
        out.obs[k] = hv.obs[k].values
    for k in ["X_mrvi_u", "X_mrvi_z", "X_umap_u"]:
        out.obsm[k] = hv.obsm[k]
    out.write_h5ad(PROC / "bmature_mrvi.h5ad", compression="lzf")
    print("done")


if __name__ == "__main__":
    main()
