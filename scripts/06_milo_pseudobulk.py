"""Aim 1/2 abundance and expression tests on mature B states.

Milo (neighbourhood differential abundance) is run on two latent spaces, as the reviewer
suggested: the scVI latent and MrVI's sample-unaware latent u. Pseudobulk DESeq2 per state.
The same four designs are used throughout:
  T1 SAA baseline vs HD                         ~ SAA                          (24 samples)
  T2 post vs pre, paired                        ~ patient + post               (18 patients)
  T3 post-pre change, good vs poor responders   ~ patient + post + post:good   (16 patients)
  T4 baseline, good vs poor responders          ~ good                         (16 samples)
Post = 6M where available, else 3M (UPN6, UPN15). T2's main effect may carry a library-batch
shift (see 07_mrvi.py); T1 and T3 cannot be produced by it.

Outputs: results/milo/*.csv, results/pseudobulk/*.csv, figures/milo_*.png
"""
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
import scanpy as sc  # noqa: E402
import scipy.sparse as sp  # noqa: E402
from pydeseq2.dds import DeseqDataSet  # noqa: E402
from pydeseq2.ds import DeseqStats  # noqa: E402

sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import FIG, PROC, RES, load_sample_meta  # noqa: E402
from milo import annotate_nhoods, count_nhoods, make_nhoods, spatial_fdr, test_nhoods  # noqa: E402

OUT_M = RES / "milo"
OUT_P = RES / "pseudobulk"
for d in (OUT_M, OUT_P):
    d.mkdir(parents=True, exist_ok=True)
MIN_CELLS_PB = 10
# low-RNA cells of mixed identity, and an 82-cell state with too few cells per sample
SKIP_PB = {"Unresolved", "IFN-stimulated B"}


def designs(meta, present):
    """Design matrices (samples x columns, with 'Intercept') and the tested column, per test."""
    m = meta.loc[[s for s in meta.index if s in present]]
    out = {}
    t1 = m[m.timepoint.isin(["baseline", "HD"])]
    out["T1_SAA_vs_HD"] = (pd.DataFrame({"Intercept": 1.0, "SAA": (t1.condition == "SAA").astype(float)}), "SAA")
    pairs = []
    for p, g in m[m.condition == "SAA"].groupby("patient"):
        tps = set(g.timepoint)
        if "baseline" in tps and ({"6M", "3M"} & tps):
            post = "6M" if "6M" in tps else "3M"
            pairs.append((p, f"{p}_baseline", f"{p}_{post}", g.response_group.iloc[0]))

    def paired_design(prs, interaction):
        if len(prs) < 3:
            return None
        rows = []
        for p, pre, post, r in prs:
            for s, is_post in ((pre, 0.0), (post, 1.0)):
                rows.append(dict(sample=s, patient=p, post=is_post, good=float(r == "good")))
        d = pd.DataFrame(rows).set_index("sample")
        X = pd.get_dummies(d.patient, prefix="pt", drop_first=True).astype(float)
        X.insert(0, "Intercept", 1.0)
        X["post"] = d.post
        if interaction:
            X["post_x_good"] = d.post * d.good
        return X

    out["T2_post_vs_pre"] = (paired_design(pairs, False), "post")
    resp_pairs = [x for x in pairs if x[3] in ("good", "poor")]
    if sum(r == "good" for *_, r in resp_pairs) >= 2 and sum(r == "poor" for *_, r in resp_pairs) >= 2:
        out["T3_change_good_vs_poor"] = (paired_design(resp_pairs, True), "post_x_good")
    t4 = m[(m.timepoint == "baseline") & m.response_group.isin(["good", "poor"])]
    out["T4_baseline_good_vs_poor"] = (pd.DataFrame({"Intercept": 1.0,
                                                      "good": (t4.response_group == "good").astype(float)}), "good")
    return {k: v for k, v in out.items() if v[0] is not None}


def run_milo(adata, rep, meta, tag):
    latent = adata.obsm[rep]
    nh, index_cells, kth = make_nhoods(latent, k=30, prop=0.1, seed=0)
    counts = count_nhoods(nh, adata.obs["sample"].astype(str).values)
    ann = annotate_nhoods(nh, adata.obs["state"].astype(str).values)
    print(f"[{tag}] {nh.shape[0]} neighbourhoods, median size {np.median(np.asarray(nh.sum(1)).ravel())}",
          flush=True)
    results = {}
    for name, (X, coef) in designs(meta, set(counts.columns)).items():
        res = test_nhoods(counts, X, coef)
        res["SpatialFDR"] = spatial_fdr(res.PValue.values, kth)
        res = pd.concat([res, ann], axis=1)
        res["index_cell"] = adata.obs_names[index_cells]
        res.to_csv(OUT_M / f"{tag}_{name}.csv", index=False)
        results[name] = res
    summ = []
    for name, res in results.items():
        for st, g in res.groupby("nhood_label"):
            summ.append(dict(latent=tag, test=name, state=st, n_nhoods=len(g), median_logFC=g.logFC.median(),
                             frac_sig_up=((g.SpatialFDR < 0.1) & (g.logFC > 0)).mean(),
                             frac_sig_down=((g.SpatialFDR < 0.1) & (g.logFC < 0)).mean(),
                             min_spatialFDR=g.SpatialFDR.min()))
    return results, pd.DataFrame(summ)


def plot_milo(results, tag):
    fig, axes = plt.subplots(1, len(results), figsize=(6 * len(results), 6), sharey=True)
    states = sorted(set().union(*[set(r.nhood_label) for r in results.values()]))
    for ax, (name, res) in zip(axes, results.items()):
        for k, st in enumerate(states):
            g = res[res.nhood_label == st]
            sig = g.SpatialFDR < 0.1
            y = np.full(len(g), k) + np.random.default_rng(k).uniform(-0.3, 0.3, len(g))
            ax.scatter(g.logFC[~sig], y[~sig], s=3, color="#bbbbbb")
            ax.scatter(g.logFC[sig], y[sig], s=5, c=np.where(g.logFC[sig] > 0, "#c0392b", "#2471a3"))
        ax.axvline(0, color="k", lw=.5)
        ax.set_yticks(range(len(states)), states)
        ax.set_title(name.replace("_", " "))
        ax.set_xlabel("log2 fold change (neighbourhood)")
    fig.suptitle(f"Milo on {tag} latent (coloured: spatial FDR < 0.1)")
    fig.tight_layout()
    fig.savefig(FIG / f"milo_{tag}.png", dpi=130)
    plt.close(fig)


def pseudobulk(adata, meta):
    counts = adata.layers["counts"]
    if not sp.issparse(counts):
        counts = sp.csr_matrix(counts)
    keys = adata.obs["sample"].astype(str) + "||" + adata.obs["state"].astype(str)
    cat = pd.Categorical(keys)
    onehot = sp.csr_matrix((np.ones(len(cat)), (cat.codes, np.arange(len(cat)))),
                           shape=(len(cat.categories), len(cat)))
    pb = pd.DataFrame((onehot @ counts).toarray(), index=cat.categories, columns=adata.var_names)
    ncell = pd.Series(np.asarray(onehot.sum(1)).ravel(), index=cat.categories)
    info = pd.DataFrame([k.split("||") for k in pb.index], index=pb.index, columns=["sample", "state"])
    info["n_cells"] = ncell
    info.to_csv(OUT_P / "pseudobulk_n_cells.csv")
    rows = []
    for st in sorted(info.state.unique()):
        if st in SKIP_PB:
            continue
        sel = info[(info.state == st) & (info.n_cells >= MIN_CELLS_PB)]
        C = pb.loc[sel.index]
        C.index = sel["sample"].values
        C = C.loc[:, (C >= 5).sum(0) >= max(3, int(0.25 * len(C)))]
        for name, (X, coef) in designs(meta, set(C.index)).items():
            X = X.loc[[s for s in X.index if s in C.index]]
            if name.startswith(("T2", "T3")):  # keep complete pairs only
                pts = [c for c in X.columns if c.startswith("pt_")]
                pair_ok = X.index.to_series().str.split("_").str[0].value_counts()
                X = X[X.index.str.split("_").str[0].isin(pair_ok[pair_ok == 2].index)]
                keep = [c for c in X.columns if not c.startswith("pt_") or X[c].sum() > 0]
                X = X[keep]
            n_test = X[coef].sum() if coef != "post_x_good" else X.loc[X.post == 1, coef].sum()
            if len(X) < 6 or n_test < 3 or (len(X) - X[coef].sum()) < 3:
                continue
            try:
                dds = DeseqDataSet(counts=C.loc[X.index].astype(int), metadata=X, design=X, quiet=True,
                                   refit_cooks=True)
                dds.deseq2()
                contrast = np.array([1.0 if c == coef else 0.0 for c in X.columns])
                ds = DeseqStats(dds, contrast=contrast, quiet=True)
                ds.summary()
                r = ds.results_df.copy()
            except Exception as e:  # small or degenerate designs
                print(f"pseudobulk {st} {name} failed: {e}", flush=True)
                continue
            r["state"], r["test"], r["n_samples"] = st, name, len(X)
            r.index.name = "gene"
            rows.append(r.reset_index())
            print(f"pseudobulk {st:28s} {name:28s} n={len(X):2d} padj<0.05: {(r.padj < 0.05).sum()}", flush=True)
    res = pd.concat(rows, ignore_index=True)
    res.to_csv(OUT_P / "pseudobulk_deseq2_all.csv", index=False)
    summ = res.assign(sig=res.padj < 0.05).groupby(["test", "state"]).agg(
        n_samples=("n_samples", "first"), n_sig=("sig", "sum"),
        top_up=("gene", lambda g: ""), top_down=("gene", lambda g: ""))
    for (t, s), g in res.groupby(["test", "state"]):
        g = g.dropna(subset=["padj"]).sort_values("padj")
        summ.loc[(t, s), "top_up"] = ", ".join(g[g.log2FoldChange > 0].gene.head(12))
        summ.loc[(t, s), "top_down"] = ", ".join(g[g.log2FoldChange < 0].gene.head(12))
    summ.to_csv(OUT_P / "pseudobulk_summary.csv")
    print(summ[["n_samples", "n_sig"]].to_string())


def main():
    adata = sc.read_h5ad(PROC / "bmature_mrvi.h5ad")
    meta = load_sample_meta()
    all_summ = []
    for rep, tag in (("X_scVI", "scVI"), ("X_mrvi_u", "MrVI_u")):
        results, summ = run_milo(adata, rep, meta, tag)
        plot_milo(results, tag)
        all_summ.append(summ)
    s = pd.concat(all_summ)
    s.to_csv(OUT_M / "milo_summary_by_state.csv", index=False)
    print(s.round(3).to_string(), flush=True)
    pseudobulk(adata, meta)


if __name__ == "__main__":
    main()
