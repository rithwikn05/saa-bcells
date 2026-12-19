# B-cell states in severe aplastic anemia before and after IST

Analysis code for the class project *B-Cell States in Severe Aplastic Anemia Before and After
Immunosuppressive Therapy* (Capener, Chebiyam, Mulvania, Nukala), a reanalysis of GEO
**GSE247531** (Wu et al., *Nat Commun* 2025).

This repository holds the code only. Every number, table and figure it produces is reported in
the write-up; results and figures are written to `results/` and `figures/` when you run the
pipeline and are deliberately not committed, so a clone stays small and nothing can drift out of
step with the text. Follow the steps below to regenerate all of it from the public data.

## 1. Data

Download these into `data/raw/` (none are redistributed here):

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

Python 3.11 and R 4.6 (R is needed only for the one conversion step). A CUDA GPU is strongly
recommended — scVI and MrVI were trained on an RTX 4080; CPU works but is far slower.

```bash
python3.11 -m venv .venv
.venv/Scripts/activate              # Windows;  source .venv/bin/activate elsewhere

pip install torch==2.6.0 --index-url https://download.pytorch.org/whl/cu124
pip install scvi-tools==1.4.2 scanpy==1.11.5 anndata==0.12.19 \
            scikit-learn==1.7.2 pynndescent==0.5.13 umap-learn==0.5.7 \
            leidenalg==0.12.0 celltypist==1.7.1 pydeseq2==0.5.4 liana==1.10.0 \
            edlib==1.3.9.post1 statsmodels==0.15.0 matplotlib==3.11.2 seaborn \
            openpyxl==3.1.5 markdown pillow
```

The three pins in the second line matter: newer `scikit-learn`, `pynndescent` and `umap-learn`
return scipy *sparse arrays*, which scanpy 1.11 cannot read, and neighbour graphs then fail at
run time rather than at import. R needs only the `Matrix` package.

## 3. Run the pipeline

In this order. Steps 00–03 are the expensive ones (several hours on a GPU, and step 01 wants a
lot of RAM); everything after that runs on the B-cell subset and is much lighter.

```bash
gunzip -c data/raw/GSE247531_BMcounts.Rdata.gz > data/processed/BMcounts.Rdata
Rscript scripts/00_rdata_to_binary.R data/processed/BMcounts.Rdata data/processed/bm_bin

python scripts/00b_map_suffixes.py    # verify suffix -> sample
python scripts/01_build_anndata.py    # AnnData + per-sample MAD QC  (768,617 -> 737,920 cells)
python scripts/02_bcr.py              # cell-level BCR calls, clones across timepoints, SHM
python scripts/03_annotate_marrow.py  # scrublet, CellTypist (Immune_All_Low), scVI, Leiden, majority vote
python scripts/04_bcells.py           # B gate, developing vs mature, scVI on mature B, subclusters
python scripts/05_states.py           # rule-based cluster -> state calls, doublet clusters removed
python scripts/05b_composition.py     # per-sample B-lineage composition, effect sizes and CIs
python scripts/07_mrvi.py             # MrVI: sample distances, DA, DE, u-space clusters
python scripts/06_milo_pseudobulk.py  # Milo on scVI and MrVI-u latents; DESeq2 pseudobulk
python scripts/06b_ambient_flags.py   # flag genes that reach B droplets as ambient RNA
python scripts/06c_gene_sets.py       # IFN-gamma, type I IFN and handling-control gene-set scores
python scripts/08_bcr_dynamics.py     # clones in B-lineage droplets, gate sensitivity, SHM vs outcome
python scripts/07b_mrvi_axes.py       # what the MrVI distance axes follow; Ward clusters
python scripts/09_ccc.py              # LIANA per sample, B-cell interactions (--reuse skips LIANA)
python scripts/10_cd8_link.py         # B features vs CD8 TEM expansion and TCR clonality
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

- **Sample vs batch.** MrVI's `sample_key` is patient × timepoint (44 samples). No `batch_key`:
  a nuisance key must be coarser than the sample, and the only candidate (every baseline and HD
  library is named `GEM`, every post-treatment library `GEX`, consistent with 10x 5′ v1 vs v1.1)
  is perfectly confounded with timepoint. We therefore treat the main pre-vs-post effect as
  possibly batch-affected and put the weight on two contrasts such a batch cannot produce:
  SAA baseline vs HD (same batch), and the post-minus-pre change in good vs poor responders.
- **Response.** Only one patient is a non-responder at 6 months, so responder vs non-responder is
  not testable. We use the authors' own split (ED Fig. 11e): CR / strong PR (n = 9) vs NR / weak
  PR (n = 7), and the continuous therapeutic score (n = 16). 3-month non-response (n = 4) is
  secondary.
- **Doublets.** Scrublet ran per library, but its automatic threshold called only 0.27% of cells
  (none in most libraries) because the score histograms have no second mode. Cells with a doublet
  score above 0.25 (1.2% of cells) are dropped from the B gate and from the CCC input
  (`DOUBLET_SCORE_MAX` in `common.py`). Subclusters mixing B with T/NK or erythroid programmes
  are called by rule in `05_states.py` and removed (20,212 cells).
- **VDJ barcodes.** Cell Ranger 2.1.1 calls VDJ cells in droplets with no B-cell expression
  profile, and identical plasma-cell IG sequences in such droplets look like expanded clones.
  Clonal and repertoire analyses keep only barcodes in B-lineage droplets; `08_bcr_dynamics.py`
  also reports every VDJ barcode and resolved states only, for comparison.
- **Ambient RNA.** GEO has only filtered matrices, so ambient RNA cannot be removed.
  `06b_ambient_flags.py` flags genes that reach B droplets from other lineages, and DE results
  are read without them.
- **Small n.** Every contrast is reported as an effect size with a bootstrap 95% CI; p-values are
  secondary and FDR-corrected within each family.

`milo.py` is a small numpy re-implementation of Milo (refined sampling, NB GLM with shrunken
dispersions, LRT, weighted spatial FDR), checked against simulated data for calibration.
`make_report_pdf.py` typesets `REPORT.md` into a submission-ready PDF; it reads the markdown and
never edits it, and needs Chrome, which does the printing.
