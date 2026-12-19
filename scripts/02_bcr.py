"""BCR repertoire: one row per B cell, clones defined across timepoints per patient,
somatic hypermutation against IMGT germlines, per-sample repertoire summaries.

Outputs (results/bcr/):
  bcr_cells.parquet     one row per cell: sample, patient, barcode, heavy/light chain calls,
                        isotype, SHM, patient-level clone id
  bcr_sample_stats.csv  per-sample diversity, clonality, isotype mix, SHM, CDR3 length
  ighv_usage.csv        per-sample IGHV gene frequencies
"""
import re
import sys
from pathlib import Path

import edlib
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
RAW = ROOT / "data" / "raw"
sys.path.insert(0, str(ROOT / "scripts"))
from common import RES, canonical_sample, load_sample_meta  # noqa: E402

# RES follows SMOKE_DOWNSTREAM, so 08's calls to sample_stats() in a smoke run stay out of results/
OUT = RES / "bcr"
OUT.mkdir(parents=True, exist_ok=True)


def read_fasta(path):
    seqs, name = {}, None
    for line in open(path):
        line = line.strip()
        if line.startswith(">"):
            name = line[1:].split("|")[1]
            seqs[name] = []
        elif name:
            seqs[name].append(line.replace(".", "").upper())
    return {k: "".join(v) for k, v in seqs.items()}


def germline_index():
    idx = {}
    for g in ["IGHV", "IGKV", "IGLV"]:
        for allele, seq in read_fasta(ROOT / "data" / "ref" / f"{g}.fasta").items():
            idx.setdefault(allele.split("*")[0], []).append(seq)
    return idx


def mutation_freq(v_nt, v_gene, idx):
    """Fraction of V-region (FWR1..FWR3) positions differing from the closest germline allele.
    Infix alignment so a 5'-truncated read is not charged for missing germline."""
    alleles = idx.get(v_gene)
    if not alleles or not isinstance(v_nt, str) or len(v_nt) < 150:
        return np.nan
    best = min(edlib.align(v_nt, a, mode="HW", task="distance")["editDistance"] for a in alleles)
    return best / len(v_nt)


def define_clones(heavy):
    """Clones per patient: same IGHV, IGHJ, CDR3 nt length, single-linkage at >=85% CDR3 nt
    identity (Hamming). Cells from every timepoint of a patient share one clone space."""
    clone = pd.Series(index=heavy.index, dtype=object)
    for key, grp in heavy.groupby(["patient", "v_gene", "j_gene", "cdr3_len"], sort=False):
        seqs = grp["cdr3_nt"].tolist()
        n = len(seqs)
        parent = list(range(n))

        def find(a):
            while parent[a] != a:
                parent[a] = parent[parent[a]]
                a = parent[a]
            return a

        uniq = {}
        for k, s in enumerate(seqs):  # identical CDR3s merge first, cheaply
            if s in uniq:
                parent[find(k)] = find(uniq[s])
            else:
                uniq[s] = k
        reps = list(uniq.items())
        L = key[3]
        maxd = int(np.floor(0.15 * L))
        if len(reps) > 1 and maxd > 0:
            arr = np.frombuffer("".join(s for s, _ in reps).encode(), dtype=np.uint8).reshape(len(reps), L)
            for a in range(len(reps)):
                d = (arr[a + 1:] != arr[a]).sum(1)
                for b in np.nonzero(d <= maxd)[0]:
                    ra, rb = find(reps[a][1]), find(reps[a + 1 + b][1])
                    if ra != rb:
                        parent[ra] = rb
        roots = [find(k) for k in range(n)]
        base = "|".join(map(str, key))
        clone.loc[grp.index] = [f"{base}|{r}" for r in roots]
    codes, _ = pd.factorize(clone)
    return pd.Series([f"{p}_c{c}" for p, c in zip(heavy["patient"], codes)], index=heavy.index)


def diversity(sizes):
    sizes = np.asarray(sizes, float)
    p = sizes / sizes.sum()
    H = -(p * np.log(p)).sum()
    S = len(sizes)
    pielou = H / np.log(S) if S > 1 else 0.0
    srt = np.sort(sizes)
    gini = (2 * np.arange(1, S + 1) - S - 1).dot(srt) / (S * srt.sum()) if S > 1 else 0.0
    return dict(n_clones=S, shannon=H, clonality=1 - pielou, gini=gini,
                simpson=(p ** 2).sum(), top_clone_frac=p.max())


def sample_stats(cells, meta, tag=""):
    """Per-sample repertoire summaries on heavy-chain cells. Isotype shares and the switched
    fraction use only cells whose constant gene was assembled: a contig without a c_gene
    ('unknown', about one in six) is neither switched nor unswitched."""
    rows, usage = [], []
    for s, g in cells[cells.has_heavy].groupby("sample"):
        sizes = g.clone_id.value_counts()
        known = g.isotype != "unknown"
        r = dict(sample=s, n_bcr_cells=len(g), **diversity(sizes.values))
        r["frac_cells_in_expanded"] = sizes[sizes >= 2].sum() / len(g)
        r["frac_isotype_unknown"] = 1 - known.mean()
        for k in ["IgM", "IgD", "IgG", "IgA"]:
            r[f"frac_{k}"] = (g.isotype[known] == k).mean() if known.any() else np.nan
        r["frac_switched"] = g.switched[known].mean() if known.any() else np.nan
        r["shm_mean"] = g.shm.mean()
        r["shm_switched"] = g.loc[g.switched, "shm"].mean()
        r["shm_unswitched"] = g.loc[g.isotype.isin(["IgM", "IgD"]), "shm"].mean()
        r["cdr3_aa_len_mean"] = g.cdr3_aa_len.mean()
        r["frac_IGHV3-7"] = (g.v_gene == "IGHV3-7").mean()
        r["frac_IGHV3-33"] = (g.v_gene == "IGHV3-33").mean()
        r["frac_IGHV4-34"] = (g.v_gene == "IGHV4-34").mean()
        rows.append(r)
        u = g.v_gene.value_counts(normalize=True).rename("freq").reset_index()
        u["sample"] = s
        usage.append(u)
    stats = pd.DataFrame(rows).set_index("sample").join(meta)
    stats.to_csv(OUT / f"bcr_sample_stats{tag}.csv")
    pd.concat(usage).to_csv(OUT / f"ighv_usage{tag}.csv", index=False)
    print(stats[["n_bcr_cells", "n_clones", "clonality", "frac_switched", "frac_isotype_unknown", "shm_mean"]]
          .round(3).to_string())
    return stats


def main():
    meta = load_sample_meta()
    df = pd.read_csv(RAW / "GSE247531_BCR_filtered_contig_annotations.csv.gz", low_memory=False)
    for c in ["is_cell", "high_confidence", "productive", "full_length"]:
        df[c] = df[c].astype(str).str.lower() == "true"
    df = df[df.is_cell & df.high_confidence & df.productive & df.chain.isin(["IGH", "IGK", "IGL"])]
    df["sample"] = df.sampleID.map(canonical_sample)
    df = df[df["sample"].isin(meta.index)]

    # per cell: the highest-UMI heavy and light contig; count extra heavies to flag doublets
    df = df.sort_values("umis", ascending=False)
    heavy = df[df.chain == "IGH"].groupby(["sample", "barcode"], sort=False)
    n_heavy = heavy.size().rename("n_igh")
    heavy = heavy.head(1).set_index(["sample", "barcode"])
    light = df[df.chain != "IGH"].groupby(["sample", "barcode"], sort=False).head(1).set_index(["sample", "barcode"])

    cells = heavy[["v_gene", "d_gene", "j_gene", "c_gene", "cdr3", "cdr3_nt", "umis",
                   "fwr1_nt", "cdr1_nt", "fwr2_nt", "cdr2_nt", "fwr3_nt"]].copy()
    cells = cells.join(n_heavy)
    cells = cells.join(light[["chain", "v_gene", "j_gene", "cdr3"]].add_prefix("light_"), how="outer")
    cells = cells.reset_index()
    cells["patient"] = cells["sample"].map(meta["patient"])
    cells["has_heavy"] = cells.v_gene.notna()

    iso = cells.c_gene.fillna("")
    cells["isotype"] = np.select(
        [iso.str.startswith("IGHM"), iso.str.startswith("IGHD"), iso.str.startswith("IGHG"),
         iso.str.startswith("IGHA"), iso.str.startswith("IGHE")],
        ["IgM", "IgD", "IgG", "IgA", "IgE"], default="unknown")
    cells["isotype_sub"] = iso.str.replace("IGH", "Ig", regex=False).replace("", "unknown")
    cells["switched"] = cells.isotype.isin(["IgG", "IgA", "IgE"])

    print("computing SHM for", cells.has_heavy.sum(), "heavy chains", flush=True)
    idx = germline_index()
    vnt = cells[["fwr1_nt", "cdr1_nt", "fwr2_nt", "cdr2_nt", "fwr3_nt"]].fillna("").sum(axis=1)
    cells["shm"] = [mutation_freq(s, g, idx) if h else np.nan
                    for s, g, h in zip(vnt, cells.v_gene, cells.has_heavy)]
    cells = cells.drop(columns=["fwr1_nt", "cdr1_nt", "fwr2_nt", "cdr2_nt", "fwr3_nt"])

    h = cells[cells.has_heavy & cells.cdr3_nt.notna()].copy()
    h["cdr3_len"] = h.cdr3_nt.str.len()
    cells.loc[h.index, "clone_id"] = define_clones(h)
    cells["cdr3_aa_len"] = cells.cdr3.str.len()
    cells.to_parquet(OUT / "bcr_cells.parquet")

    sample_stats(cells, meta)

if __name__ == "__main__":
    if "--stats-only" in sys.argv:  # recompute the summaries from the saved cell table
        sample_stats(pd.read_parquet(OUT / "bcr_cells.parquet"), load_sample_meta())
    else:
        main()
