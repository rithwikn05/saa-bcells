"""B-lineage compartment: gate, separate developing from mature B, integrate mature B + plasma
cells with scVI, subcluster and annotate states with markers + CellTypist + BCR isotype.

Input:  data/processed/bm_annotated.h5ad, results/bcr/bcr_cells.parquet
Output: data/processed/bcells.h5ad          (all B-lineage cells, counts in X, labels)
        data/processed/bmature.h5ad         (mature B + plasma, scVI latent, states)
        results/bstates/*.csv, figures/bcell_*.png
"""
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
import scanpy as sc  # noqa: E402
import scvi  # noqa: E402
import torch  # noqa: E402

sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import DOUBLET_SCORE_MAX, FIG, PROC, RES, hvg  # noqa: E402

OUT = RES / "bstates"
OUT.mkdir(parents=True, exist_ok=True)
scvi.settings.seed = 0
torch.set_float32_matmul_precision("high")

B_LINEAGES = {"B_developing", "B_mature", "Plasma"}
DEV_LABELS = {"Pre-pro-B cells", "Pro-B cells", "Large pre-B cells", "Small pre-B cells"}

MARKERS = {
    "Pro-B": ["CD34", "DNTT", "IGLL1", "VPREB1", "SOX4"],
    "Pre-B": ["MKI67", "TOP2A", "RAG1", "RAG2", "CD9"],
    "Transitional": ["MME", "CD38", "CD24", "VPREB3", "PLD4", "TCL1A"],
    "Naive": ["IGHD", "TCL1A", "FCER2", "IL4R", "BACH2", "YBX3"],
    "Memory": ["CD27", "TNFRSF13B", "AIM2", "CD80", "SCIMP"],
    "Atypical (ABC)": ["ITGAX", "TBX21", "FCRL5", "FCRL3", "ZEB2", "FGR", "SOX5"],
    "Plasmablast/plasma": ["JCHAIN", "MZB1", "XBP1", "PRDM1", "SDC1", "TNFRSF17"],
    "Cycling": ["MKI67", "TOP2A", "STMN1"],
    "Interferon": ["IFI44L", "ISG15", "MX1", "IFIT3"],
}
QC_MARKERS = ["CD79A", "MS4A1", "CD19", "JCHAIN", "MZB1", "CD3E", "LYZ", "HBB", "PPBP", "GNLY"]


def is_ig_variable(names):
    s = pd.Series(names)
    return (s.str.match(r"^IG[HKL]V") | s.str.match(r"^IG[KL]J")).values


def main():
    adata = sc.read_h5ad(PROC / "bm_annotated.h5ad")
    bcr = pd.read_parquet(RES / "bcr" / "bcr_cells.parquet")
    bcr.index = bcr["sample"] + "_" + bcr["barcode"]

    # --- gate: cluster-level B-lineage vote, or a productive BCR in a cell whose own label is B
    gate = adata.obs["lineage"].isin(B_LINEAGES) | (adata.obs["has_bcr"] & adata.obs["lineage_cell"].isin(B_LINEAGES))
    n_before = int(gate.sum())
    gate &= adata.obs["doublet_score"] <= DOUBLET_SCORE_MAX
    print(f"B gate before doublet cut: {n_before}; doublet score > {DOUBLET_SCORE_MAX}: "
          f"{n_before - int(gate.sum())} removed", flush=True)
    b = adata[gate].copy()
    del adata
    sc.pp.calculate_qc_metrics(b, inplace=True, percent_top=None, log1p=False)
    ln = b.copy()
    sc.pp.normalize_total(ln, target_sum=1e4)
    sc.pp.log1p(ln)
    expr = lambda g: np.asarray(ln[:, g].X.todense()).ravel() if g in ln.var_names else np.zeros(ln.n_obs)  # noqa: E731
    # Drop a cell only on positive evidence of another lineage (T: CD3E, myeloid: LYZ, platelet:
    # PPBP) together with no BCR and no B or plasma markers. HBB is not used: ambient haemoglobin
    # RNA from lysed red cells reaches every droplet of a marrow aspirate, so an HBB-high test
    # removes real B cells, and only BCR-negative ones, which biases the state mix.
    has_bcr = b.obs["has_bcr"].values
    other = (expr("CD3E") > 1.0) | (expr("LYZ") > 2.0) | (expr("PPBP") > 2.0)
    b_like = (expr("CD79A") > 1.0) | (expr("MS4A1") > 1.0) | (expr("JCHAIN") > 2.0) | (expr("MZB1") > 2.0)
    contam = other & ~b_like & ~has_bcr
    brk = {g: int((expr(g) > t).sum()) for g, t in [("CD3E", 1.0), ("LYZ", 2.0), ("PPBP", 2.0), ("HBB", 3.0)]}
    print(f"B gate: {b.n_obs} cells; marker-high counts {brk}; other-lineage marker high: {int(other.sum())}, "
          f"of which B-marker low and BCR-negative (removed): {int(contam.sum())}", flush=True)
    b = b[~contam].copy()
    ln = ln[~contam].copy()

    # --- developing vs mature, by the per-cell CellTypist label inside the gate
    b.obs["compartment"] = np.where(b.obs["ct_low"].isin(DEV_LABELS), "developing",
                                    np.where(b.obs["ct_low"].astype(str).str.contains("Plasma"), "plasma", "mature"))
    # cluster-level vote wins where the cluster is a clear developing-B cluster
    b.obs.loc[b.obs["ct_low_mv"].isin(DEV_LABELS), "compartment"] = "developing"
    b.obs["compartment"] = b.obs["compartment"].astype("category")
    b.write_h5ad(PROC / "bcells.h5ad", compression="lzf")

    # per-sample fractions among all QC cells (aplasia shrinks every lineage, so report both
    # per-total and within-B fractions)
    total = pd.read_csv(RES / "annotation" / "lineage_counts_per_sample.csv", index_col=0).sum(axis=1)
    comp = pd.crosstab(b.obs["sample"], b.obs["compartment"])
    frac = comp.div(total.reindex(comp.index), axis=0).add_prefix("frac_of_all_")
    within = comp.div(comp.sum(axis=1), axis=0).add_prefix("frac_of_B_")
    pd.concat([comp.add_prefix("n_"), frac, within], axis=1).to_csv(OUT / "compartment_per_sample.csv")

    # --- mature B + plasma: scVI integration and subclustering
    m = b[b.obs["compartment"].isin(["mature", "plasma"])].copy()
    lm = ln[m.obs_names].copy()
    m.layers["counts"] = m.X.copy()
    m.X = lm.X
    keep_genes = ~is_ig_variable(m.var_names)
    tmp = m[:, keep_genes].copy()
    hvg(tmp, 2500, layer="counts", batch_key="sample")
    hvg_genes = tmp.var_names[tmp.var.highly_variable]
    m.var["highly_variable"] = m.var_names.isin(hvg_genes)
    hv = m[:, m.var.highly_variable].copy()
    scvi.model.SCVI.setup_anndata(hv, layer="counts", batch_key="sample")
    model = scvi.model.SCVI(hv, n_latent=20, n_layers=2, gene_likelihood="nb")
    model.train(max_epochs=200, early_stopping=True, batch_size=512, accelerator="gpu", devices=1)
    model.save(PROC / "scvi_bmature", overwrite=True)
    m.obsm["X_scVI"] = model.get_latent_representation()
    sc.pp.neighbors(m, use_rep="X_scVI", n_neighbors=20, random_state=0)
    sc.tl.umap(m, random_state=0)
    for r in (0.6, 1.0, 1.5):
        sc.tl.leiden(m, resolution=r, key_added=f"leiden_{r}", flavor="igraph", n_iterations=2, random_state=0)

    # attach BCR features
    m.obs = m.obs.join(bcr[["isotype", "isotype_sub", "switched", "shm", "clone_id", "v_gene", "has_heavy"]],
                       how="left")
    m.obs["isotype"] = m.obs["isotype"].fillna("none").astype("category")
    # switched = 1/0 only where a heavy chain with an assembled constant gene was found; light-only
    # cells and heavy chains without a c_gene are NaN, not "unswitched"
    known_iso = m.obs["isotype"].isin(["IgM", "IgD", "IgG", "IgA", "IgE"]).values
    m.obs["switched"] = np.where(known_iso, m.obs["isotype"].isin(["IgG", "IgA", "IgE"]).values.astype(float),
                                 np.nan)
    m.obs["has_heavy"] = m.obs["has_heavy"].astype("boolean").fillna(False).astype(bool)
    for c in ["isotype_sub", "clone_id", "v_gene"]:
        m.obs[c] = m.obs[c].fillna("none").astype(str).astype("category")

    # cluster summaries for annotation at resolution 1.0
    key = "leiden_1.0"
    for name, genes in MARKERS.items():
        genes = [g for g in genes if g in m.var_names]
        sc.tl.score_genes(m, genes, score_name=f"score_{name}", random_state=0)
    scores = m.obs.groupby(key, observed=True)[[f"score_{n}" for n in MARKERS]].mean()
    ctl = pd.crosstab(m.obs[key], m.obs["ct_low"], normalize="index")
    top_ct = ctl.idxmax(axis=1)
    top_ct_frac = ctl.max(axis=1)
    bcr_summ = m.obs.groupby(key, observed=True).agg(
        n=("sample", "size"), frac_bcr=("has_heavy", "mean"),
        frac_switched=("switched", lambda x: np.nanmean(x.astype(float)) if x.notna().any() else np.nan),
        frac_IgD=("isotype", lambda x: (x == "IgD").mean()), shm=("shm", "mean"),
        n_samples=("sample", "nunique"))
    gene_means = {}
    for g in ["MS4A1", "CD27", "IGHD", "IGHM", "TCL1A", "FCER2", "ITGAX", "TBX21", "FCRL5", "CD24", "CD38",
              "MME", "JCHAIN", "MZB1", "MKI67", "CR2", "ZEB2", "CD3E", "LYZ"]:
        if g in m.var_names:
            gene_means[g] = pd.Series(np.asarray(m[:, g].X.todense()).ravel(), index=m.obs_names) \
                .groupby(m.obs[key], observed=True).mean()
    summary = pd.concat([bcr_summ, top_ct.rename("top_celltypist"), top_ct_frac.rename("top_ct_frac"),
                         scores.round(3), pd.DataFrame(gene_means).round(2)], axis=1)
    summary.to_csv(OUT / "cluster_summary_leiden1.0.csv")
    print(summary.to_string(), flush=True)

    m.write_h5ad(PROC / "bmature.h5ad", compression="lzf")
    fig, axes = plt.subplots(2, 3, figsize=(21, 13))
    for ax, c in zip(axes.ravel(), [key, "ct_low", "isotype", "phase", "condition", "score_Atypical (ABC)"]):
        sc.pl.umap(m, color=c, ax=ax, show=False, frameon=False, s=4, legend_loc="on data" if c == key else "right margin")
    fig.savefig(FIG / "bcell_umap_raw_clusters.png", dpi=120, bbox_inches="tight")
    plt.close(fig)
    print("done", m.shape)


if __name__ == "__main__":
    main()
