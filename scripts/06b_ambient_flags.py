"""Flag genes in B-cell differential expression that do not report on B-cell programmes.

Marrow droplets carry free mRNA from the cells around them: haemoglobins from erythroid cells,
granule proteins (MPO, AZU1, DEFA3) from myeloid precursors, GNLY and NKG7 from T and NK cells.
Its amount tracks the marrow's composition, which differs between SAA and healthy marrow and
changes as the marrow recovers, so it shows up as "differential expression" in B cells.

A gene is flagged when any of these holds:
  ambient (ratio)   its mean in some non-B lineage is >= 10x its mean in both mature B and plasma
                    cells (CP10k, up to 3,000 cells per lineage, doublets excluded)
  ambient (family)  it belongs to a family made by other marrow cells. Granulocyte precursors are
                    barely captured as cells in 10x data, so their granule transcripts exist here
                    mostly as background and the ratio rule cannot see them (DEFA3 is 5.0 CP10k
                    in myeloid cells and 1.9 in naive B cells)
  mitochondrial     MT- genes, which follow cell quality
  immunoglobulin    IG heavy and light chain genes, which follow isotype and V-gene usage (studied
                    from VDJ in 02 and 08) and ambient plasma-cell Ig
The flags are joined to the pseudobulk (06) and MrVI (07) results, and the top genes are listed
again with flagged genes left out.

Output: results/pseudobulk/ambient_gene_flags.csv, pseudobulk_summary_b_intrinsic.csv,
        results/mrvi/de_top_genes_b_intrinsic.csv
"""
import sys
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
import scipy.sparse as sp

sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import DOUBLET_SCORE_MAX, PROC, RES  # noqa: E402

RATIO = 10.0
PER_LINEAGE = 3000
MIN_LINEAGE_CELLS = 20  # a lineage with fewer cells (none in a small test object) is left out
B_LIN = ["B_mature", "Plasma"]
OTHER = ["Myeloid", "Erythroid", "T_CD4", "T_CD8", "NK_ILC", "HSPC", "Megakaryocyte"]
RNG = np.random.default_rng(0)
FAMILIES = {
    "haemoglobin": r"^HB[ABDEGMQZ]\d?$",
    "neutrophil granule": r"^(MPO|ELANE|AZU1|PRTN3|CTSG|DEFA1B?|DEFA[34]|LCN2|LTF|CAMP|MMP[89]|S100A(8|9|12)|CEACAM8"
                          r"|BPI|RNASE[23]|CRISP3|OLFM4|CHI3L1|ORM1|ARG1|MS4A3|CLC)$",
    "platelet": r"^(PPBP|PF4|PF4V1|GP9|ITGA2B|GP1BB|TUBB1)$",
    "T/NK": r"^(CD3[DEG]|TRAC|TRBC[12]|TRDC|TRGC[12]|CD8[AB]|CD2|IL32|GNLY|NKG7|GZM[ABHKM]|PRF1|CCL5|CST7"
            r"|KLRD1|KLRB1|CTSW)$",
}


def lineage_means():
    a = ad.read_h5ad(PROC / "bm_annotated.h5ad", backed="r")
    obs = a.obs
    ok = (obs["doublet_score"] <= DOUBLET_SCORE_MAX).values
    means = {}
    for lin in B_LIN + OTHER:
        ix = np.flatnonzero(ok & (obs["lineage"] == lin).values)
        if len(ix) < MIN_LINEAGE_CELLS:
            print(f"{lin}: {len(ix)} cells, left out", flush=True)
            continue
        ix = np.sort(RNG.choice(ix, min(len(ix), PER_LINEAGE), replace=False))
        X = a.X[ix]
        X = sp.csr_matrix(X) if not sp.issparse(X) else X.tocsr()
        lib = np.asarray(X.sum(1)).ravel()
        X = sp.diags(1e4 / np.maximum(lib, 1)) @ X
        means[lin] = np.asarray(X.mean(0)).ravel()
        print(f"{lin}: {len(ix)} cells", flush=True)
    return pd.DataFrame(means, index=a.var_names)


def top_genes(g, n=12):
    g = g.dropna(subset=["padj"]).sort_values("padj")
    g = g[g.padj < 0.05]
    return (", ".join(g[g.log2FoldChange > 0].gene.head(n)), ", ".join(g[g.log2FoldChange < 0].gene.head(n)))


def main():
    M = lineage_means()
    flags = pd.DataFrame({"B_mature_cp10k": M["B_mature"], "plasma_cp10k": M["Plasma"]})
    other = [lin for lin in OTHER if lin in M.columns]
    flags["top_other_lineage"] = M[other].idxmax(axis=1)
    flags["other_cp10k"] = M[other].max(axis=1)
    flags["ratio_other_to_B"] = (flags.other_cp10k + 0.01) / (M[B_LIN].max(axis=1) + 0.01)
    genes = flags.index.to_series()
    flags["flag"] = ""
    flags.loc[flags.ratio_other_to_B >= RATIO, "flag"] = "ambient (ratio)"
    for fam, pat in FAMILIES.items():
        hit = genes.str.match(pat) & (flags.flag == "")
        flags.loc[hit, "flag"] = f"ambient (family: {fam})"
    flags.loc[genes.str.startswith("MT-") & (flags.flag == ""), "flag"] = "mitochondrial"
    flags.loc[genes.str.match(r"^IG[HKL][VDJC]|^IGH[MDGAE]") & (flags.flag == ""), "flag"] = "immunoglobulin"
    flags["ambient_flag"] = flags.flag != ""
    flags.index.name = "gene"
    flags.to_csv(RES / "pseudobulk" / "ambient_gene_flags.csv")
    print(f"flagged {int(flags.ambient_flag.sum())} of {len(flags)} genes;",
          flags[flags.ambient_flag].flag.value_counts().to_dict())
    for g in ["HBB", "HBG2", "MPO", "AZU1", "DEFA3", "S100A8", "LYZ", "GNLY", "NKG7", "IL32", "TRBC1",
              "CD3E", "FOS", "JCHAIN", "MS4A1", "TAP1", "STAT1", "XBP1"]:
        if g in flags.index:
            r = flags.loc[g]
            print(f"  {g:7s} ratio {r.ratio_other_to_B:8.1f} ({r.top_other_lineage}) flag={r.flag or '-'}")

    pb_path = RES / "pseudobulk" / "pseudobulk_deseq2_all.csv"
    if pb_path.exists():
        pseudobulk_summary(pb_path, flags)
    mrvi_summary(flags)


def pseudobulk_summary(pb_path, flags):
    pb = pd.read_csv(pb_path)
    pb = pb.merge(flags[["ambient_flag", "top_other_lineage", "ratio_other_to_B"]], left_on="gene",
                  right_index=True, how="left")
    pb["ambient_flag"] = pb["ambient_flag"].fillna(False).astype(bool)
    rows = []
    for (t, s), g in pb.groupby(["test", "state"]):
        sig = g[g.padj < 0.05]
        up, down = top_genes(g[~g.ambient_flag])
        rows.append(dict(test=t, state=s, n_samples=g.n_samples.iat[0], n_sig=len(sig),
                         n_sig_ambient=int(sig.ambient_flag.sum()), n_sig_b_intrinsic=int((~sig.ambient_flag).sum()),
                         top_up_b_intrinsic=up, top_down_b_intrinsic=down))
    summ = pd.DataFrame(rows)
    summ.to_csv(RES / "pseudobulk" / "pseudobulk_summary_b_intrinsic.csv", index=False)
    print(summ[["test", "state", "n_samples", "n_sig", "n_sig_ambient", "n_sig_b_intrinsic"]].to_string(index=False))


def mrvi_summary(flags):
    out = []
    for f in sorted((RES / "mrvi").glob("de_lfc_by_state_*.csv")):
        d = pd.read_csv(f).merge(flags[["ambient_flag"]], left_on="gene", right_index=True, how="left")
        d["ambient_flag"] = d["ambient_flag"].fillna(False).astype(bool)
        for st, g in d.groupby("state"):
            top_all = g.reindex(g.mean_lfc.abs().sort_values(ascending=False).index).head(20)
            gi = g[~g.ambient_flag].sort_values("mean_lfc")
            out.append(dict(test=f.stem.replace("de_lfc_by_state_", ""), state=st,
                            frac_top20_abs_lfc_ambient=top_all.ambient_flag.mean(),
                            top_up_b_intrinsic=", ".join(f"{r.gene} {r.mean_lfc:.2f}" for r in gi.tail(10)[::-1].itertuples()),
                            top_down_b_intrinsic=", ".join(f"{r.gene} {r.mean_lfc:.2f}" for r in gi.head(10).itertuples())))
    out = pd.DataFrame(out)
    out.to_csv(RES / "mrvi" / "de_top_genes_b_intrinsic.csv", index=False)
    print(out[["test", "state", "frac_top20_abs_lfc_ambient"]].round(2).to_string(index=False))


if __name__ == "__main__":
    main()
