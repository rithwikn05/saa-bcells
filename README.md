# B-cell states in severe aplastic anemia before and after immunosuppressive therapy

Analysis code for a UC Berkeley CompSci 294 final project by Hans Capener, Achyut Chebiyam,
Thera Mulvania and Rithwik Nukala (equal contribution): a reanalysis of GEO **GSE247531**
(Wu et al., *Nat Commun* 2025) testing whether disease-associated mature B-cell states persist
after immunosuppressive therapy (IST) in severe aplastic anemia (SAA) and mark poor response.

This repository holds the code only. Every number, table and figure it produces is reported in
the write-up; results and figures are written to `results/` and `figures/` when you run the
pipeline and are deliberately not committed, so a clone stays small and nothing can drift out of
step with the text. Follow the steps below to regenerate all of it from the public data.

## 1. Data

The cohort is 20 SAA patients sampled before hATG, cyclosporine and eltrombopag, 4 of them again
at 3 months and 16 at 6 months, plus 4 healthy donors: 44 samples from 45 bone marrow libraries
(10x 5′ scRNA-seq with paired BCR and TCR). Download these into `data/raw/` (none are
redistributed here):

| File | Source | Notes |
|---|---|---|
| `GSE247531_BMcounts.Rdata.gz` (1.8 GB) | GEO supplementary | **double-gzipped**; one `dgCMatrix` `counts`, 33,694 genes (hg19) × 768,617 cells, 45 BM libraries |
| `GSE247531_BCR_filtered_contig_annotations.csv.gz` | GEO | Cell Ranger contigs with `sampleID` |
| `GSE247531_TCR_filtered_contig_annotations.csv.gz` | GEO | same, TCR |
| `GSE247531_series_matrix.txt.gz` | GEO | sex, age, sample titles |
| `MOESM3` (Supp. Data 1) | paper | 3- and 6-month response, relapse, clonal evolution |
| `MOESM6` (Supp. Data 4) | paper | per-library cell counts (used to verify the barcode map) |
| `MOESM9` (Source Data) | paper | therapeutic score (ED Fig. 21a), CR/strong-PR vs NR/weak-PR split (ED Fig. 11e), blood counts |
| IMGT V-QUEST human IGHV / IGKV / IGLV | imgt.org | germlines for somatic hypermutation; save as `data/ref/{IGHV,IGKV,IGLV}.fasta` |

The `.Rdata.gz` is gzipped twice — `gunzip` once before step 00.

**Barcode → sample.** The merged matrix tags cells only with a numeric suffix (`…-1_1` … `_45`).
`00b_map_suffixes.py` shows that suffix *k* is the *k*-th BM GEX sample in GEO title order, using
two independent checks: the cell count of every suffix equals Cell Ranger's estimate in Supp.
Data 4, and each suffix's bare barcodes recover 7.6–98% of the matching sample's TCR+BCR
barcodes, against ≤4.6% for any other sample. Both hold for all 45. UPN4 baseline was sequenced
twice: library ids keep the two runs apart, and the sample id merges them.

## 2. Environment

Python 3.11.8 and R 4.6.2 (R is needed only for the one conversion step). A CUDA GPU is strongly
recommended — scVI and MrVI were trained on an NVIDIA RTX 4080; CPU works but is far slower.

```bash
python3.11 -m venv .venv
.venv/Scripts/activate              # Windows;  source .venv/bin/activate elsewhere

pip install torch==2.6.0 --index-url https://download.pytorch.org/whl/cu124
pip install numpy==2.4.6 scipy==1.16.3 pandas==2.3.3 statsmodels==0.15.0 \
            scikit-learn==1.7.2 pynndescent==0.5.13 umap-learn==0.5.7 \
            scanpy==1.11.5 anndata==0.12.19 leidenalg==0.12.0 scvi-tools==1.4.2 \
            celltypist==1.7.1 pydeseq2==0.5.4 liana==1.10.0 edlib==1.3.9.post1 \
            matplotlib==3.11.2 seaborn openpyxl==3.1.5 markdown pillow
```

The `scikit-learn`, `pynndescent` and `umap-learn` pins matter: newer versions return scipy
*sparse arrays*, which scanpy 1.11 cannot read, and neighbour graphs then fail at run time rather
than at import. R needs only the `Matrix` package.

## 3. Run the pipeline

In this order. Steps 00–03 are the expensive ones (several hours on a GPU, and step 01 wants a
lot of RAM); everything after that runs on the B-cell subset and is much lighter.

```bash
gunzip -c data/raw/GSE247531_BMcounts.Rdata.gz > data/processed/BMcounts.Rdata
Rscript scripts/00_rdata_to_binary.R data/processed/BMcounts.Rdata data/processed/bm_bin

python scripts/00b_map_suffixes.py    # verify suffix -> sample
python scripts/01_build_anndata.py    # AnnData + per-sample QC  (768,617 -> 737,920 cells)
python scripts/02_bcr.py              # cell-level BCR calls, clones across timepoints, SHM
python scripts/03_annotate_marrow.py  # scrublet, CellTypist (Immune_All_Low), scVI, 66 Leiden clusters, majority vote
python scripts/04_bcells.py           # B gate (95,357 cells), developing vs mature, scVI on mature B, subclusters
python scripts/05_states.py           # rule-based state calls; doublet clusters removed (63,088 cells left)
python scripts/05b_composition.py     # per-sample B-lineage composition, effect sizes and CIs
python scripts/07_mrvi.py             # MrVI: sample distances, DA, DE, u-space clusters
python scripts/06_milo_pseudobulk.py  # Milo on scVI and MrVI-u latents; DESeq2 pseudobulk
python scripts/06b_ambient_flags.py   # flag genes that reach B droplets as ambient RNA
python scripts/06c_gene_sets.py       # IFN-gamma, type I IFN and handling-control gene-set scores
python scripts/08_bcr_dynamics.py     # clones in B-lineage droplets, gate sensitivity, SHM vs outcome
python scripts/07b_mrvi_axes.py       # what the MrVI distance axes follow; Ward clusters
python scripts/09_ccc.py              # LIANA per sample, B-cell interactions (--reuse skips LIANA)
python scripts/10_cd8_link.py         # B features vs CD8 TEM/TEMRA expansion and TCR clonality
python scripts/11_design_figure.py    # study design figure and sample inventory
```

Steps 04 to 10 are wrapped:

```bash
bash scripts/run_downstream.sh        # runs them in the order above, stops at the first failure
bash scripts/run_downstream.sh 07     # resume at MrVI
SMOKE_DOWNSTREAM=1 bash scripts/run_downstream.sh   # quick end-to-end test on a subsample
```

The smoke run reads `data/processed_smoke` and writes to `results_smoke/` and `figures_smoke/`,
so it never overwrites a real run.

### What you get

`results/` gains one subdirectory per analysis (`qc/`, `annotation/`, `bstates/`, `bcr/`,
`composition/`, `milo/`, `mrvi/`, `pseudobulk/`, `ccc/`, `cd8_link/`) holding the table behind
every number in the write-up, and `figures/` gains every figure. Logs go to `logs/`. All three
are gitignored.

## 4. Design decisions

**Samples, batch and contrasts.** Each marrow aspirate (patient × timepoint, 44 levels) is one
sample and the unit of every test; it is MrVI's `sample_key`, and there is no `batch_key`. GEO
and Supplementary Data 4 name every baseline and healthy-donor library `GEM` and every
post-treatment library `GEX`, which looks like a 10x chemistry change. It coincides exactly with
timepoint, so declaring it as batch would erase the treatment effect. The post-versus-pre effect
on its own may therefore carry a technical shift, and the contrasts within one library type carry
the weight:

| Test | Comparison | Batch-safe |
|---|---|---|
| T1 | SAA baseline vs healthy donors (19 or 20 vs 4) | yes, same library type |
| T2 | post vs pre, paired within patient (6 months, else 3 months; 18 patients) | no |
| T3 | post-minus-pre change, good vs poor responders (9 vs 7) | yes, a shared shift cancels |
| T4 | baseline, good vs poor | yes |
| T5 | 6 months, good vs poor | yes, all 6-month libraries share one type |

**Response.** Only one patient is a non-responder at 6 months, so responder vs non-responder is not
testable. We use the authors' own split (their Extended Data Fig. 11e): complete or strong partial
response (good, n = 9) against no or weak partial response (poor, n = 7), plus the continuous
therapeutic score (Extended Data Fig. 21a, n = 16). Non-response at 3 months (n = 4) is a
secondary outcome.

**QC.** GEO holds the authors' already-filtered matrix. `01_build_anndata.py` adds one per-sample
pass, removing cells with fewer than 200 genes, more than 20% mitochondrial counts, or a log total
count more than five median absolute deviations below the sample's median, and dropping genes seen
in fewer than 20 cells. That removes 30,697 of 768,617 cells (4.0%).

**Doublets and the B gate.** Scrublet's automatic threshold called only 0.27% of cells, because the
score histograms have no second mode, so cells scoring above a fixed 0.25 (1.2%) are dropped
(`DOUBLET_SCORE_MAX` in `common.py`). The B gate takes B-lineage clusters plus BCR-positive cells
whose own label is B, minus 860 cells with T, myeloid or platelet markers and no B markers or BCR:
95,357 cells, 12,057 of them developing B. Among the 83,300 mature B and plasma cells,
`05_states.py` removes two kinds of doublet cluster by rule, B + T/NK (16,871 cells) and
B + erythroid (3,341), leaving 63,088.

**VDJ barcodes.** Cell Ranger 2.1.1 calls VDJ cells in droplets with no B-cell expression profile,
and identical plasma-cell IG sequences in such droplets look like expanded clones. Clonal and
repertoire analyses keep only barcodes in B-lineage droplets; `08_bcr_dynamics.py` also reports
every VDJ barcode and resolved states only, for comparison.

**Clones and SHM.** Clones are defined within each patient, with every timepoint in one clone
space: same IGHV, IGHJ and CDR3 length, linked at 85% or more CDR3 nucleotide identity. A clone is
expanded after IST when Fisher's exact test on its baseline and post-treatment repertoire shares
gives FDR < 0.05 and its share went up. SHM is the fraction of IGHV positions in FWR1 to FWR3
that differ from the closest IMGT germline allele, by edlib infix alignment (so a 5′-truncated
read is not charged for germline it does not cover), over cells with at least 150 nucleotides of
V sequence. V, D and J calls, isotype and FWR sequences are the authors' Cell Ranger 2.1.1
annotations as deposited; nothing is re-annotated.

**Ambient RNA and gene sets.** GEO has only filtered matrices, so ambient RNA cannot be removed
(CellBender and SoupX need the empty droplets). `06b_ambient_flags.py` flags a gene when another
lineage expresses it at least 10 times more than B and plasma cells do, or when it belongs to a
contaminant family (hemoglobin, neutrophil-granule, T/NK). That flags 868 of 22,297 genes, and
immunoglobulin (231) and mitochondrial (13) genes are set aside too; reported gene counts exclude
all of them. The gene sets in `06c_gene_sets.py` (36 IFN-γ-response genes, 30 type I
interferon-stimulated genes, and 25 immediate-early genes that track sample handling) were curated
for this study, so each stays small enough to inspect and every gene can be checked against the
ambient flags.

**Statistics.** Every contrast is reported as an effect size with a percentile bootstrap 95% CI
(5,000 resamples; 2,000 for Spearman correlations), resampling cases within group for unpaired
contrasts and the within-patient differences for paired ones. P-values are secondary: two-sided
Mann–Whitney U for T1, T3, T4 and T5, Wilcoxon signed-rank for T2, and the asymptotic p of
Spearman's ρ against the therapeutic score, FDR-corrected (Benjamini–Hochberg) within each family
of tests.

`milo.py` is our own numpy implementation of Milo (refined neighbourhood sampling on the kNN
graph, a negative-binomial GLM per neighbourhood with an empirical-Bayes-shrunk dispersion, and
k-distance-weighted spatial FDR), checked against simulated data for calibration.
`make_report_pdf.py` typesets `REPORT.md` as a PDF; it reads the markdown and never edits it, and
needs Chrome, which does the printing.
