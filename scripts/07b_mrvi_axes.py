"""Reading the MrVI sample distances that 07_mrvi.py saved, for the instructor's three questions:
do the counterfactual sample profiles cluster by pre- vs post-treatment, disease vs control, or
response?

  1. Ward clustering (k = 2..4) of each distance matrix, compared with each label by ARI. The
     average linkage in 07 only splits off single outlying samples here, so its ARIs are all ~0.
  2. The first two PCoA axes of the all-cells distances, correlated (Spearman) with sample
     features, to say what each axis follows.
  3. Each patient's distance from their own baseline to their post sample (6M, else 3M),
     compared between good and poor responders and against the therapeutic score. Both groups
     cross the same baseline-to-post library change, so the comparison is batch-safe.

Output: results/mrvi/ward_cluster_agreement.csv, pcoa_axes.csv, pcoa_axis_correlations.csv,
        patient_shift_distance.csv, patient_shift_tests.csv
"""
import sys
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
from scipy.cluster.hierarchy import fcluster, linkage
from scipy.spatial.distance import squareform
from sklearn.metrics import adjusted_rand_score

sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import PROC, RES  # noqa: E402
from stats_utils import bh, spearman, two_group  # noqa: E402

OUT = RES / "mrvi"
LABELS = ["condition", "phase", "response_group", "patient"]


def pcoa(D, k=2):
    n = len(D)
    J = np.eye(n) - 1.0 / n
    B = -0.5 * J @ (D ** 2) @ J
    w, V = np.linalg.eigh(B)
    o = np.argsort(w)[::-1]
    w, V = w[o], V[:, o]
    return V[:, :k] * np.sqrt(np.maximum(w[:k], 0)), w[:k] / w[w > 0].sum()


def sample_features(info):
    obs = ad.read_h5ad(PROC / "bmature_states.h5ad", backed="r").obs
    g = obs.groupby("sample", observed=True)
    f = pd.DataFrame({"median genes per cell": g["n_genes_by_counts"].median(),
                      "median UMIs per cell": g["total_counts"].median(),
                      "Unresolved share": g["state"].apply(lambda s: (s == "Unresolved").mean())})
    bcr = pd.read_csv(RES / "bcr" / "bcr_sample_stats_gex_b.csv", index_col=0)
    f["BCR clonality"] = bcr["clonality"]
    f["BCR cells in clones of 2 or more"] = bcr["frac_cells_in_expanded"]
    comp = pd.read_csv(RES / "composition" / "composition_per_sample.csv", index_col=0)
    for c, name in [("Developing B, % of B lineage", "developing B share"),
                    ("Plasma cell, % of resolved mature B + plasma", "plasma cell share"),
                    ("Plasmablast, % of resolved mature B + plasma", "plasmablast share"),
                    ("Memory B, % of resolved mature B + plasma", "memory B share")]:
        if c in comp.columns:  # a state can be absent from a small test object
            f[name] = comp[c]
    return f.reindex(info.index)


def main():
    info = pd.read_csv(OUT / "sample_info.csv", index_col=0)
    rows = []
    for path in sorted(OUT.glob("dist_*.npy")):
        name = path.stem.replace("dist_", "").replace("state_", "").replace("all_cells_all", "all cells")
        D = np.load(path)
        Z = linkage(squareform(D, checks=False), method="ward")
        for k in (2, 3, 4):
            cl = fcluster(Z, k, criterion="maxclust")
            sizes = sorted(pd.Series(cl).value_counts().tolist(), reverse=True)
            for lab in LABELS:
                ok = info[lab].notna().values & (info[lab].astype(str) != "NA").values
                rows.append(dict(distances=name, k=k, cluster_sizes=str(sizes), label=lab,
                                 ARI=adjusted_rand_score(info[lab].astype(str).values[ok], cl[ok])))
            if name == "all cells" and k == 2:
                minority = pd.Series(cl).value_counts().idxmin()
                print("Ward k=2 smaller cluster:", list(info.index[cl == minority]))
    ward = pd.DataFrame(rows)
    ward.to_csv(OUT / "ward_cluster_agreement.csv", index=False)
    print(ward[ward.distances == "all cells"].pivot_table(index="k", columns="label", values="ARI").round(3))

    D = np.load(OUT / "dist_all_cells_all.npy")
    pc, frac = pcoa(D)
    axes = info[["group", "timepoint"]].copy()
    axes["PCoA1"], axes["PCoA2"] = pc[:, 0], pc[:, 1]
    feats = sample_features(info)
    axes.join(feats).to_csv(OUT / "pcoa_axes.csv")
    cor = []
    for ax_name in ["PCoA1", "PCoA2"]:
        for c in feats.columns:
            cor.append(dict(axis=ax_name, variance_explained=frac[int(ax_name[-1]) - 1], feature=c,
                            **spearman(axes[ax_name], feats[c])))
    # the binary post-treatment label (which is also the library type) as a two-group contrast
    post = (info["phase"] == "post").values
    for ax_name in ["PCoA1", "PCoA2"]:
        r = two_group(axes.loc[post, ax_name], axes.loc[~post, ax_name])
        cor.append(dict(axis=ax_name, variance_explained=frac[int(ax_name[-1]) - 1],
                        feature="post-treatment minus baseline and HD (difference in axis score)",
                        n=r["n_a"] + r["n_b"], rho=r.get("diff"), rho_lo=r.get("diff_lo"), rho_hi=r.get("diff_hi"),
                        p_spearman=r.get("p_mannwhitney")))
    cor = pd.DataFrame(cor)
    cor["fdr"] = bh(cor.p_spearman.values)
    cor.to_csv(OUT / "pcoa_axis_correlations.csv", index=False)
    print(cor[["axis", "feature", "n", "rho", "rho_lo", "rho_hi", "fdr"]].round(3).to_string(index=False))

    # each patient's own baseline-to-post distance
    idx = {s: i for i, s in enumerate(info.index)}
    shift = []
    for pt, g in info[info.condition == "SAA"].groupby("patient"):
        base = g.index[g.timepoint == "baseline"]
        post = g.index[g.timepoint == "6M"] if (g.timepoint == "6M").any() else g.index[g.timepoint == "3M"]
        if len(base) and len(post):
            shift.append(dict(patient=pt, post_sample=post[0], distance=D[idx[base[0]], idx[post[0]]],
                              response_group=g.response_group.iat[0],
                              therapeutic_score=g.therapeutic_score.iat[0]))
    shift = pd.DataFrame(shift)
    shift.to_csv(OUT / "patient_shift_distance.csv", index=False)
    s6 = shift[shift.post_sample.str.endswith("6M")]
    tests = [dict(test="baseline-to-6M distance, good - poor",
                  **two_group(s6.distance[s6.response_group == "good"], s6.distance[s6.response_group == "poor"])),
             dict(test="baseline-to-6M distance vs therapeutic score", **spearman(s6.distance, s6.therapeutic_score))]
    off = D[np.triu_indices(len(D), 1)]
    tests.append(dict(test="reference: median distance between any two samples", mean_a=float(np.median(off))))
    pd.DataFrame(tests).to_csv(OUT / "patient_shift_tests.csv", index=False)
    print(shift.round(3).to_string(index=False))
    print(pd.DataFrame(tests).round(3).to_string(index=False))


if __name__ == "__main__":
    main()
