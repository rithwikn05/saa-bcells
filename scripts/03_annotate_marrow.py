"""Whole-marrow annotation: doublets, CellTypist reference mapping, scVI integration,
clustering, cluster-level majority vote to a coarse lineage, B-lineage gate with BCR.

Input:  data/processed/bm_raw_qc.h5ad, results/bcr/bcr_cells.parquet
Output: data/processed/bm_annotated.h5ad   (counts in X, scVI latent, UMAP, labels)
        results/annotation/*.csv, figures/marrow_*.png
"""
import os
import sys
from pathlib import Path

import celltypist
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
import scanpy as sc  # noqa: E402
import scvi  # noqa: E402
import torch  # noqa: E402

sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import FIG, PROC, RES, hvg  # noqa: E402

OUT = RES / ("annotation_smoke" if os.environ.get("SMOKE") else "annotation")
OUT.mkdir(parents=True, exist_ok=True)
scvi.settings.seed = 0
torch.set_float32_matmul_precision("high")

LINEAGE_RULES = [  # first match wins, on the lower-cased CellTypist Immune_All_Low label
    ("B_developing", ["pro-b", "pre-b", "large pre-b", "small pre-b"]),
    ("Plasma", ["plasma", "plasmablast"]),
    ("B_mature", ["b cell", "germinal center b", "age-associated b"]),
    ("T_CD8", ["cytotoxic t", "cd8a", "mait"]),
    ("T_CD4", ["helper t", "regulatory t", "treg", "follicular helper"]),
    ("T_other", ["gamma-delta", "t cell", "thymocyte", "cycling t"]),
    ("NK_ILC", ["nk", "ilc"]),
    ("HSPC", ["hsc", "mpp", "cmp", "gmp", "memp", "elp", "early mk", "megakaryocyte precursor"]),
    ("Erythroid", ["erythro"]),
    ("Megakaryocyte", ["megakaryocyte", "platelet"]),
    ("Myeloid", ["monocyte", "macrophage", "dc", "neutrophil", "myelocyte", "promyelocyte", "mast",
                 "granulocyte", "kupffer", "erythrophagocytic"]),
]


def lineage_of(label):
    low = label.lower()
    for lin, keys in LINEAGE_RULES:
        if any(k in low for k in keys):
            return lin
    return "Other"


def main():
    adata = sc.read_h5ad(PROC / "bm_raw_qc.h5ad")
    smoke = os.environ.get("SMOKE")
    if smoke:  # quick end-to-end test on a subsample, written to separate files
        adata = adata[np.random.default_rng(0).choice(adata.n_obs, int(smoke), replace=False)].copy()
    tag = "_smoke" if smoke else ""
    print(adata, flush=True)

    # 1. doublets, per sample
    print("scrublet", flush=True)
    sc.pp.scrublet(adata, batch_key="library", n_prin_comps=30, random_state=0)

    # 2. CellTypist per sample (keeps the normalized copy small)
    print("celltypist", flush=True)
    celltypist.models.download_models(model=["Immune_All_Low.pkl", "Immune_All_High.pkl"], force_update=False)
    low_m = celltypist.models.Model.load("Immune_All_Low.pkl")
    high_m = celltypist.models.Model.load("Immune_All_High.pkl")
    lab_low = pd.Series(index=adata.obs_names, dtype=object)
    conf_low = pd.Series(index=adata.obs_names, dtype=float)
    lab_high = pd.Series(index=adata.obs_names, dtype=object)
    for s, idx in adata.obs.groupby("sample", observed=True).indices.items():
        sub = adata[idx].copy()
        sc.pp.normalize_total(sub, target_sum=1e4)
        sc.pp.log1p(sub)
        pl = celltypist.annotate(sub, model=low_m, majority_voting=False)
        ph = celltypist.annotate(sub, model=high_m, majority_voting=False)
        lab_low.iloc[idx] = pl.predicted_labels["predicted_labels"].values
        conf_low.iloc[idx] = pl.probability_matrix.max(axis=1).values
        lab_high.iloc[idx] = ph.predicted_labels["predicted_labels"].values
    adata.obs["ct_low"] = lab_low.values
    adata.obs["ct_low_conf"] = conf_low.values
    adata.obs["ct_high"] = lab_high.values

    # 3. scVI on all cells
    print("scvi", flush=True)
    adata.layers["counts"] = adata.X
    hvg(adata, 3000, layer="counts", batch_key="sample")
    hv = adata[:, adata.var.highly_variable].copy()
    scvi.model.SCVI.setup_anndata(hv, layer="counts", batch_key="sample")
    model = scvi.model.SCVI(hv, n_latent=30, n_layers=2, gene_likelihood="nb")
    model.train(max_epochs=2 if smoke else 30, batch_size=1024, early_stopping=True,
                plan_kwargs={"lr": 2e-3}, accelerator="gpu", devices=1)
    model.save(PROC / f"scvi_marrow{tag}", overwrite=True)
    adata.obsm["X_scVI"] = model.get_latent_representation(batch_size=4096)
    del hv, model
    del adata.layers["counts"]

    # 4. graph, clusters, UMAP
    print("neighbors", flush=True)
    sc.pp.neighbors(adata, use_rep="X_scVI", n_neighbors=15, random_state=0)
    sc.tl.leiden(adata, resolution=3.0, key_added="leiden_fine", flavor="igraph", n_iterations=2, random_state=0)
    print("umap", flush=True)
    sc.tl.umap(adata, random_state=0, min_dist=0.3)

    # 5. majority vote of the CellTypist label inside each fine cluster
    adata.obs["lineage_cell"] = [lineage_of(lbl) for lbl in adata.obs["ct_low"]]
    tab = pd.crosstab(adata.obs["leiden_fine"], adata.obs["ct_low"])
    vote = tab.idxmax(axis=1)
    purity = tab.max(axis=1) / tab.sum(axis=1)
    adata.obs["ct_low_mv"] = adata.obs["leiden_fine"].map(vote).astype(str)
    adata.obs["lineage"] = [lineage_of(lbl) for lbl in adata.obs["ct_low_mv"]]
    summ = pd.DataFrame({"vote": vote, "purity": purity, "n": tab.sum(axis=1),
                         "doublet_frac": adata.obs.groupby("leiden_fine", observed=True)["predicted_doublet"].mean()})
    summ["lineage"] = summ.vote.map(lineage_of)
    summ.sort_values("lineage").to_csv(OUT / "fine_cluster_votes.csv")

    # 6. BCR presence per cell
    bcr = pd.read_parquet(RES / "bcr" / "bcr_cells.parquet")
    bcr.index = bcr["sample"] + "_" + bcr["barcode"]
    adata.obs["has_bcr"] = adata.obs_names.isin(bcr.index)
    adata.obs["has_igh"] = adata.obs_names.isin(bcr.index[bcr.has_heavy])
    lin_bcr = adata.obs.groupby("lineage", observed=True)["has_bcr"].agg(["mean", "sum", "size"])
    lin_bcr.to_csv(OUT / "bcr_rate_by_lineage.csv")
    print(lin_bcr, flush=True)

    for c in ["ct_low", "ct_high", "ct_low_mv", "lineage", "lineage_cell"]:
        adata.obs[c] = adata.obs[c].astype(str).astype("category")
    adata.obs["predicted_doublet"] = adata.obs["predicted_doublet"].astype(bool)

    comp = pd.crosstab(adata.obs["sample"], adata.obs["lineage"])
    comp.to_csv(OUT / "lineage_counts_per_sample.csv")
    pd.crosstab(adata.obs["sample"], adata.obs["ct_low_mv"]).to_csv(OUT / "celltype_counts_per_sample.csv")

    adata.write_h5ad(PROC / f"bm_annotated{tag}.h5ad", compression="lzf")
    print("written", adata.shape, flush=True)

    # figures
    try:
        rng = np.random.default_rng(0)
        sub = adata[rng.choice(adata.n_obs, min(200_000, adata.n_obs), replace=False)].copy()
        sub.obs["BCR detected"] = sub.obs["has_bcr"].map({True: "yes", False: "no"}).astype("category")
        fig, axes = plt.subplots(1, 3, figsize=(24, 7))
        sc.pl.umap(sub, color="lineage", ax=axes[0], show=False, frameon=False, s=1)
        sc.pl.umap(sub, color="phase", ax=axes[1], show=False, frameon=False, s=1)
        sc.pl.umap(sub, color="BCR detected", ax=axes[2], show=False, frameon=False, s=1,
                   palette={"no": "#dddddd", "yes": "#c0392b"})
        fig.savefig(FIG / f"marrow_umap{tag}.png", dpi=130, bbox_inches="tight")
        plt.close(fig)
    except Exception as e:  # a plotting failure must not cost the computed object
        print("figure failed:", e, flush=True)
    print("done", flush=True)


if __name__ == "__main__":
    main()
