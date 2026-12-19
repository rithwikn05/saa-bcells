# B-cell states in severe aplastic anemia before and after immunosuppressive therapy

Rithwik Nukala, Hans Capener, Achyut Chebiyam, Thera Mulvania

University of California, Berkeley

All authors contributed equally to this work.

- Severe aplastic anemia (SAA) is an immune-mediated marrow failure treated with immunosuppressive
  therapy (IST). We reanalysed 737,920 bone marrow cells from 20 SAA patients before and after IST
  and 4 healthy donors (GEO GSE247531), resolving 95,357 B-lineage cells into six mature B and
  plasma states.
- The hypothesis that a disease-associated mature B-cell state persists after treatment and marks
  poor response finds little support: atypical memory B cells are neither expanded in SAA marrow
  nor different by response, and the clones that expand after treatment are unrelated to response.
- The B compartment does change. B lymphopoiesis has nearly stopped at diagnosis and returns in
  good and poor responders alike, the plasmablast excess contracts mostly in the poor responders
  who started with the most, and B cells carry an interferon-γ response programme with no type I
  signal.
- One feature at diagnosis tracks response: mean somatic hypermutation of class-switched BCRs in
  plasmablasts falls as the therapeutic score rises (Spearman ρ = −0.92, 95% CI −0.99 to −0.69, n
  = 13), a result that followed a weaker whole-repertoire test and needs replication.
- MrVI's counterfactual sample distances do not cluster by disease, treatment, or response, and no
  ligand-receptor interaction involving B cells survives FDR correction. Three analysis artifacts
  would each have changed these conclusions: VDJ barcodes counted outside B-lineage droplets,
  ambient RNA, and absent cell groups scored as zero signalling.

## Data and design

![Bone marrow samples, BCR coverage and response](figures/study_design.png)

- Bone marrow scRNA-seq (10x 5′) with paired BCR and TCR sequencing<sup>1</sup>: 20 SAA patients before horse
  ATG, cyclosporine, and eltrombopag<sup>2</sup>, 4 of them again at 3 months and 16 at 6 months, plus 4
  healthy donors. The 44 samples come from 45 libraries (UPN4 baseline was sequenced twice) and
  hold 737,920 cells after QC (Fig. 1).
- Only one patient is a non-responder at 6 months, so response uses the original study's own split
  (ref. 1, Extended Data Fig. 11e): CR or strong PR ("good", n = 9) against NR or weak PR ("poor",
  n = 7), plus the continuous therapeutic score (ref. 1, Extended Data Fig. 21a; n = 16).
  Non-response at 3 months (n = 4) is a secondary outcome.
- Every contrast is reported as an effect size with a bootstrap 95% CI. P-values are secondary and
  FDR-corrected (Benjamini-Hochberg<sup>3</sup>) within each family of tests.

### Sample and batch keys

| Role | What we used | Why |
|---|---|---|
| Sample (`sample_key` in MrVI, the unit of every test) | patient × timepoint, 44 levels | Each marrow aspirate is one sample. |
| Batch (`batch_key`) | none | GEO and Supplementary Data 4 of ref. 1 name every baseline and healthy-donor library `GEM` and every post-treatment library `GEX`, which looks like a 10x chemistry change. It coincides exactly with timepoint, so declaring it as batch would erase the treatment effect. |
| Sample-level covariates (used after training) | disease (SAA or HD), phase (pre or post), response group, therapeutic score | These are the questions asked of the counterfactuals. |

Because of that possible batch, the post-versus-pre effect on its own may contain a technical
shift. Contrasts within one library type cannot be produced by it, so they carry the weight (Table
2):

Table: The five contrasts, and which are safe against the library-type confound

| Test | Comparison | Batch-safe |
|---|---|---|
| T1 | SAA baseline vs healthy donors (19 or 20 vs 4) | yes, same library type |
| T2 | post vs pre, paired within patient (6 months, else 3 months; 18 patients) | no |
| T3 | post-minus-pre change, good vs poor responders (9 vs 7) | yes, a shared shift cancels |
| T4 | baseline, good vs poor | yes |
| T5 | 6 months, good vs poor | yes, all 6-month libraries share one type |

## Annotation and BCR detection define the B-cell gate

![CellTypist labels and BCR detection across the whole marrow](figures/marrow_umap.png)

- CellTypist<sup>4</sup> (Immune_All_Low) labelled every cell, scVI<sup>5,6</sup> integrated the 44 samples, and each of
  66 Leiden<sup>7</sup> clusters took the majority label (Fig. 2). BCR detection gives an independent check
  of the labels: 97% of cells in plasma-cell clusters and 49% in mature-B clusters carry a
  productive BCR, against at most 1.2% in T and NK clusters.
- Scrublet<sup>8</sup>'s automatic threshold called only 0.27% of cells doublets, because the score
  histograms have no second mode. We cut at a fixed score of 0.25 instead (1.2% of cells).
- The B gate takes B-lineage clusters plus BCR-positive cells whose own label is B: 95,357 cells
  after removing 860 cells that express T, myeloid, or platelet markers with no B markers and no
  BCR. Developing B cells (pre-pro-B, pro-B, and pre-B) are separated by their CellTypist labels:
  12,057 cells. The remaining 83,300 mature B and plasma cells were integrated again with scVI and
  clustered.
- Two kinds of cluster in that set are doublets and were removed. 16,871 cells combine B and T/NK
  programmes (mean CD3E 1.4 to 1.8, a quarter to half of the cells carrying T or NK labels, more
  genes per cell). The worst samples are UPN19 and UPN14 at baseline, the two most heavily loaded
  lanes (32,777 and 26,174 cells estimated by Cell Ranger<sup>9</sup>), which the original study cut to
  20,000 cells (ref. 1, Supplementary Data 4). 3,341 cells combine B and erythroid programmes, and
  their share per sample tracks the sample's erythroid share (Spearman ρ = 0.77).

## Six mature B and plasma states resolve, plus a low-RNA group

![Mature B and plasma states, their BCR isotypes, and sample groups](figures/bcell_states_umap.png)

![Marker expression defines each B state](figures/bcell_states_dotplot.png)

| State | Cells | Defining markers | Isotype (VDJ, cells with a heavy chain) | Mean SHM |
|---|---|---|---|---|
| Naive | 22,161 | IGHD, TCL1A, FCER2, IL4R | IgM/IgD | 0.4% |
| Memory B | 16,294 | CD27, TNFRSF13B, AIM2 | 27% class-switched | 4.6% |
| Atypical memory (ABC) | 2,929 | ITGAX, TBX21, FCRL5, ZEB2; CR2 low | 29% class-switched | 3.4% |
| IFN-stimulated B | 82 | IFI44L, MX1 | mixed | 3.2% |
| Plasmablast | 3,207 | JCHAIN, MZB1, XBP1, MKI67 | IgA 55%, IgG 31% | 7.3% |
| Plasma cell | 11,098 | MZB1, XBP1, IGHG1 or IGHA1 | IgG 49%, IgA 39% | 9.2% |
| Unresolved | 7,317 | none; about 600 genes per cell against 952 in a typical cluster | 56% switched in one cluster, 90% in the other | 7.5% |

- States come from rules applied to cluster-level features (BCR rate, isotype mix, marker means,
  CellTypist label mix, and genes per cell), so a rerun that renumbers the clusters gets the same
  calls (Figs. 3 and 4, Table 3).
- Transitional B cells do not form a cluster: MME (CD10) is near zero across the mature
  compartment and only 139 cells carry a per-cell transitional label.
- Memory B cells did not separate by isotype in expression space. Calling isotype from
  constant-region reads labels 13% of VDJ-confirmed unswitched cells as switched, because plasma
  cells shed IgA and IgG transcripts into every droplet. Memory therefore stays one state, and its
  class-switched share per sample comes from VDJ.
- The Unresolved group stays in the data and is left uninterpreted. Its share rises after
  treatment (by 10.6 points of mature B + plasma), so all within-B shares below are computed over
  resolved cells. Its larger cluster (4,265 cells) is 76% BCR-positive and 90% class-switched yet
  carries only about 85 IGH UMIs per cell, against about 1,000 in plasma cells. It holds most
  cells of the clones that expand after treatment (see the BCR section).

## Marrow B-cell production collapses at diagnosis and recovers

![B lymphopoiesis and plasmablast shares move with treatment](figures/composition_key.png)

- B lymphopoiesis is almost absent at diagnosis and returns after treatment. Developing B cells
  are 0.43% of marrow cells in SAA at baseline against 5.1% in healthy donors (difference −4.7
  points, 95% CI −7.0 to −2.7, Hedges g = −3.4, FDR 0.009), and 5.4% against 35.3% of the B
  lineage. With treatment they rise by 2.4 points of all cells (0.9 to 4.3) and by 24.4 points of
  the B lineage (13.8 to 36.0), FDR < 0.001 for both (Fig. 5). The recovery is seen in good and
  poor responders alike (T3: +2.7 points, −0.1 to 6.3).
- Plasmablasts are expanded at diagnosis and contract after treatment: 7.3% of resolved mature B +
  plasma cells against 0.9% in healthy donors (+6.4 points, 3.6 to 9.8, g = 0.94, FDR 0.10), then
  −4.7 points after treatment (−8.1 to −1.8, FDR 0.010). Most of the drop is in poor responders,
  who started higher (11.0% against 5.2%) and lose 9.1 points against 0.8 in good responders
  (difference 8.3, 2.1 to 15.4, FDR 0.22). At 6 months good responders have slightly more
  plasmablasts (4.4% against 1.9%; +2.5, −0.4 to 5.5).
- Atypical memory B cells (ABCs) are not expanded in SAA marrow (4.7% against 5.8% in healthy
  donors, −1.1 points, −4.3 to 2.3). Their change with treatment differs by response: good
  responders lose 1.6 points and poor responders gain 1.5 (difference −3.1, −4.5 to −1.8, g =
  −2.0, FDR 0.025). The 6-month levels do not differ (3.4% against 4.1%, −0.7, −2.9 to 1.6); the
  change differs because good responders started higher (5.0% against 2.6%, +2.4, 0.4 to 4.7).
  This does not support the idea that ABCs persist in poor responders after treatment.
- Memory B cells fall by 8.0 points of resolved mature B + plasma after treatment (−15.1 to −0.8,
  FDR 0.066) and naive B cells rise by 7.7 (0.7 to 14.4, FDR 0.072). New B cells arriving from the
  recovering marrow would produce this shift, but both are T2 contrasts and could carry the
  library batch.

## Neighbourhood tests confirm the plasmablast and plasma-cell shifts

![Neighbourhood differential abundance on the scVI latent](figures/milo_scVI.png)

Milo<sup>10</sup> tests the same contrasts on small overlapping neighbourhoods of similar cells, so it can
find a shift confined to part of a state. Each neighbourhood takes the state of most of its cells.
Table 4 gives the share of each state's neighbourhoods that change at spatial FDR < 0.1 on the
scVI latent (Fig. 6). In T3 and T4, "up" means higher in good responders.

Table: Share of each state's neighbourhoods that change, by contrast

| State | T1 SAA vs HD | T2 post vs pre | T3 change, good vs poor | T4 baseline, good vs poor |
|---|---|---|---|---|
| Naive | 4.1% down, 0.4% up | 11.6% up, 2.9% down | 1.0% up, 0.6% down | 0.1% up |
| Memory B | 1.2% down, 1.1% up | 10.0% down, 2.6% up | 1.1% up, 0.8% down | 0.2% down |
| ABC | 0.9% down | 11.2% down, 4.5% up | 0.9% down, 0.4% up | 0.4% up |
| Plasmablast | 7.1% up | 46.4% down, 1.1% up | 5.6% up | 1.1% down |
| Plasma cell | 0.6% down, 0.5% up | 7.1% down, 6.0% up | 9.2% down, 4.2% up | 0.5% up |
| Unresolved | 26.6% down | 36.7% up, 5.1% down | 5.5% down, 3.0% up | none |

- Milo agrees with the per-sample shares. Plasmablast neighbourhoods are enriched in SAA and lose
  density after treatment, and naive neighbourhoods gain it.
- The clearest response signal is in plasma cells. In 9.2% of plasma-cell neighbourhoods the
  change with treatment is lower in good responders than in poor responders, and 4.2% go the other
  way.
- The ABC response difference in per-sample shares (−3.1 points, FDR 0.025) reaches significance
  in only 0.9% of ABC neighbourhoods. A per-sample share pools all of a sample's ABCs into one
  number, which gives it more power than 224 neighbourhoods tested one by one.
- On MrVI's<sup>11</sup> sample-unaware latent u (described below) the directions are the same with fewer
  hits: the plasmablast loss after treatment covers 30.8% of neighbourhoods instead of 46.4%, and
  the plasma-cell response shift 1.4% instead of 9.2%.
- Fold changes are left out of the table. For plasmablasts in T1 the fitted log fold change is
  about 23.6, because some neighbourhoods hold no healthy-donor cells at all.

## B cells in SAA carry an interferon-γ response programme

Counts of each state were summed per sample (samples with at least 10 cells of the state) and
tested with DESeq2<sup>12</sup> for T1 to T4. Marrow droplets also carry free RNA from other cells (ambient
RNA), so a B-cell pseudobulk picks up haemoglobin, neutrophil-granule, and T/NK genes in
proportion to the sample's make-up. A gene is flagged as ambient when another lineage expresses it
at least 10 times more than B and plasma cells do, or when it belongs to one of those contaminant
families. The rule flags 868 of 22,297 genes, and immunoglobulin (231) and mitochondrial (13)
genes are set aside as well. The counts below exclude all of them.

Table: Genes at adjusted p < 0.05 per state and test

| Test | Naive | Memory B | ABC | Plasmablast | Plasma cell |
|---|---|---|---|---|---|
| T1 SAA vs HD | 213 | 226 | 46 | too few HD samples | 44 |
| T2 post vs pre | 174 | 143 | 23 | 1 | 26 |
| T3 change, good vs poor | 13 | 5 | 0 | 5 | 38 |
| T4 baseline, good vs poor | 0 | 0 | 0 | 0 | 2 |


![Interferon and handling gene-set scores per sample](figures/gene_set_scores.png)

- Many of the top genes up in SAA at diagnosis are interferon-γ-inducible: GBP2, CASP4, UBE2L6,
  RARRES3, FBXO6, and HLA-B in naive B cells, the immunoproteasome subunit PSMB9 in ABCs, and
  PSME2 in plasma cells.
- A gene-set test confirms it at the sample level (Fig. 7). Each sample's score is the mean
  z-score of 36 IFN-γ-response genes (none flagged as ambient) in that state's pseudobulk. Against
  healthy donors the score is higher in naive B (+0.46, 0.09 to 0.78), memory B (+0.41, −0.04 to
  0.84), ABCs (+0.56, 0.12 to 0.98), and plasma cells (+0.61, 0.28 to 0.93), FDR 0.10 to 0.11
  among the 12 T1 tests. Plasmablasts cannot be tested, because only one donor has 20 or more.
- Two controls make a technical cause unlikely. A type I interferon set (30 ISGs) does not differ
  (−0.11 to +0.21, every CI spans zero), and an immediate-early set that tracks sample handling
  moves the other way (−0.48 to −0.76). IFN-γ-producing T cells are thought to drive the disease,
  and the B cells in the same marrow carry the response.
- In the T2 contrast, naive, memory, and ABC pseudobulks up-regulate immediate-early genes (FOS,
  JUN, NR4A1, AREG, SGK1, CD69), and the handling score rises in every state (+0.45 to +0.80).
  This pattern usually reflects sample handling, and here it coincides with the library type, so
  we do not read it as biology. The IFN-γ score falls by 0.14 to 0.35, with a CI that excludes
  zero only in ABCs.
- For response, the T3 genes in plasma cells lead with ribosomal and oxidative-phosphorylation
  genes (RPL26, RPS10, COX6A1, NDUFA13) that also appear in other states, a sign of cell quality.
  The IFN-γ score falls more in good than in poor responders (−0.47 to −0.89), but the handling
  score does the same (−0.86 to −1.09 in four of five states), so it does not count as a response
  signal.
- MrVI's counterfactual differential expression is dominated by ambient genes: 45% to 90% of the
  top 20 genes per comparison are flagged, mostly haemoglobins and neutrophil-granule genes.

## MrVI sample distances do not group by disease, treatment, or response

![MrVI counterfactual sample distances do not separate the labels](figures/mrvi_dist_pcoa.png)

MrVI was trained on the 63,088 mature B and plasma cells left after doublet removal (2,500
variable genes), with patient × timepoint as the sample key and no batch key. It stopped early at
epoch 107. For every pair of samples it measures how differently the same cell would look in one
sample versus the other, averaged over cells. The result is a 44 × 44 distance matrix for all
cells and one per state.

Table: The questions asked of the MrVI counterfactual distances

| Question | Test | Result |
|---|---|---|
| Disease vs control? | PERMANOVA<sup>13</sup>, SAA baseline vs healthy donors | R² = 0.10, p = 0.010. Healthy donors sit inside the SAA cloud. |
| Pre vs post? | PERMANOVA, labels permuted within patient | R² = 0.072, p = 0.0004. This is the strongest effect, and it coincides with library type. |
| Response? | PERMANOVA, good vs poor | Baseline R² = 0.096, p = 0.085; 6 months R² = 0.089, p = 0.16 |
| Response, as change? | Each patient's baseline-to-6M distance, good − poor | −0.05 (95% CI −0.23 to 0.10); Spearman ρ with the therapeutic score −0.12 (−0.69 to 0.45) |
| Patient identity? | Distance between a patient's own samples vs between patients | 0.46 vs 0.50, p = 0.035 |

- The answer to all three is mostly no: none of the labels forms a cluster (Fig. 8, Table 6). Ward
  clustering (k = 2 to 4) agrees with pre/post at ARI ≤ 0.10, with response at ≤ 0.02, and with
  disease not at all (ARI < 0). Treatment moves a patient's B compartment almost as far as the
  typical distance between two different people (0.42 to 0.47 against 0.49), and about equally far
  in good and poor responders.
- The first split separates six post-treatment samples from the other 38: UPN9 3M, UPN14 3M and
  6M, UPN15 3M, UPN16 6M, and UPN20 6M. They define the first PCoA axis (19% of the variance),
  which follows the share of Unresolved low-RNA cells (ρ = 0.58, 0.32 to 0.76), more weakly BCR
  clonality (ρ = 0.29, 0.02 to 0.53), and genes per cell hardly at all (ρ = −0.22, −0.49 to 0.09).
  Five of the six are among the eight samples with the highest Unresolved share (25% to 47% of
  their mature B and plasma cells). Four are poor responders' samples, but among 6-month samples
  alone the split is 2 of 7 poor against 1 of 9 good.
- The second axis (also 19%) follows the developing-B share of the marrow (ρ = −0.50, −0.72 to
  −0.21), although developing B cells were not part of the MrVI input. Healthy donors (median
  −0.08) and post-treatment samples (−0.03) sit lower on it than baseline SAA samples (0.07). So
  mature B cells differ between marrow that is making new B cells and marrow that is not.
- Cell-level differential abundance agrees with the composition tests. Plasmablast regions of the
  latent space lose density after treatment (mean log density ratio −9.5, −17.0 to −2.4) and are
  denser in SAA than in healthy donors (+18.2). The one response-dependent shift is in plasma-cell
  regions: their density falls after treatment in good responders relative to poor responders
  (good − poor −9.5, −16.1 to −3.7, permutation p = 0.010, FDR = 0.070). Milo finds the same shift
  in 9.2% of plasma-cell neighbourhoods.

### The sample-unaware latent space recovers the same states

We repeated the composition and abundance analyses on MrVI's sample-unaware latent space u. Leiden
clustering on u (18 clusters) recovers the scVI-based states: 91% of cells fall in a u cluster
whose majority is their own state, and 13 of 18 u clusters are at least 89% one state (Fig. 9).
The ARI of 0.36 is low only because u splits naive and memory B cells into several clusters each.
The 82 IFN-stimulated cells do not form a u cluster. Milo on u found the same directions as on the
scVI latent, with fewer significant neighbourhoods.

![The sample-unaware latent space u recovers the states](figures/mrvi_u_umap.png)

## Clones that expand after treatment are few, mutated, and short-lived

![SHM of antibody-secreting cells against response, and expansion by droplet gate](figures/shm_vs_response.png)

Clones are defined within each patient: same IGHV, IGHJ, and CDR3 length, linked at 85% or more
CDR3 nucleotide identity, with every timepoint of the patient in one clone space. A clone is
expanded after IST when Fisher's exact test on its share of the baseline and post-treatment
repertoires gives FDR < 0.05 and its share went up. SHM is the fraction of IGHV positions (FWR1 to
FWR3) that differ from the closest IMGT<sup>14</sup> germline allele.

### Most post-treatment expansion is a droplet artifact

Cell Ranger 2.1.1 calls a VDJ "cell" in any droplet with enough IG reads, including droplets with
no B-cell expression profile. Plasma cells release large amounts of IG mRNA, so one plasma-cell
sequence can land in many such droplets and look like an expanded clone. Of the 11,470 barcodes in
clones newly expanded after IST, 7,270 have no expression profile after QC (median 9 IGH UMIs),
3,458 are labelled myeloid (27 UMIs), and 559 are plasma lineage (60 UMIs). Real plasma cells have
about 1,000 IGH UMIs. The main analysis therefore keeps only VDJ barcodes in droplets gated as B
lineage. The median share of a sample's heavy-chain barcodes that pass is 25% at 3 months and 57%
to 68% at the other timepoints.

Table: Clonal expansion after treatment under three droplet gates

| Cells counted | Heavy-chain barcodes | Clones expanded after IST | Patients with any | Post-IST repertoire in expanded clones, median (max) | Clonality, 6M − baseline (95% CI) |
|---|---|---|---|---|---|
| Every VDJ barcode | 70,013 | 322 | 18 of 20 | 25.8% (81.5%) | +0.053 (0.021 to 0.088) |
| B-lineage droplets (main analysis) | 35,601 | 96 | 13 of 20 | 3.7% (29.1%) | +0.016 (0.002 to 0.034) |
| Cells with a resolved B or plasma state | 31,290 | 21 | 6 of 19 | 0% (10.4%) | −0.003 (−0.006 to 0.001) |

- Within B-lineage droplets, 85% of the cells in newly expanded clones belong to the Unresolved
  group and 13% are plasma cells. Their isotypes are IgA1 48%, IgG1 24%, IgA2 11%, IgG2 8%, and
  IgM 6%. Their SHM is close to that of persistent clones in the same sample (−0.2 points, −2.3 to
  2.4, n = 13 patients) and above that of other clones (+2.8 points, 0.7 to 5.1).
- IgA-dominant, highly mutated expansions look like recall of existing memory or plasma cells. A
  primary response to horse ATG would start as IgM with little mutation, and none is visible.
- Expansions are short-lived. UPN14 and UPN9 had 18 and 17 clones expanded at 3 months, and none
  of them was detected at 6 months.
- Expansion is unrelated to response. The number of expanded clones against the therapeutic score
  gives ρ = −0.19 (−0.62 to 0.36), and the post-treatment share in expanded clones differs by −1.4
  points between good and poor responders (−11.8 to 8.6).

### SHM of antibody-secreting cells tracks response

Across 143 tests of repertoire features against response, nothing passes FDR < 0.1. The strongest
is SHM of class-switched BCRs at 6 months, lower in good responders (−1.3 points, −2.3 to −0.4,
Hedges g = −1.1, FDR 0.16). Split by state, the signal sits in antibody-secreting cells at
diagnosis (Fig. 10, Table 8). Each value below is a per-sample mean over class-switched BCRs, in
samples with at least 20 of them.

Table: Somatic hypermutation against response, by state and timepoint

| Cells | Good − poor, SHM points (95% CI) | FDR, difference | ρ with therapeutic score (95% CI) | ρ adjusted for age | n | FDR, ρ |
|---|---|---|---|---|---|---|
| Plasmablasts, diagnosis | −2.6 (−3.8 to −1.6) | 0.009 | −0.92 (−0.99 to −0.69) | −0.93 | 13 | < 0.001 |
| Plasma cells, diagnosis | −1.6 (−2.4 to −0.7) | 0.011 | −0.62 (−0.82 to −0.22) | −0.62 | 16 | 0.025 |
| Plasma cells, 6 months | −1.4 (−2.3 to −0.6) | 0.041 | −0.29 (−0.71 to 0.26) | −0.26 | 15 | 0.41 |
| Memory B, diagnosis | −0.4 (−1.2 to 0.5) | 0.41 | 0.18 (−0.51 to 0.69) | 0.18 | 10 | 0.68 |

FDR is computed within this table's 12 tests, which also include the Unresolved group.

- Poor responders' plasmablasts carry 8.2% to 10.9% mean SHM and good responders' 4.6% to 8.0%, so
  the groups do not overlap.
- The link holds within isotype (plasmablasts and plasma cells together: IgA ρ = −0.74, −0.90 to
  −0.36; IgG ρ = −0.65, −0.83 to −0.28; n = 15) and after adjusting for age, which is itself
  unrelated to the therapeutic score (ρ = −0.11).
- The link is absent in memory B cells (ρ = 0.18), so it is confined to antibody-secreting cells.
- This analysis followed up the weaker whole-repertoire result, and its FDR corrects only within
  the table, so it is a lead for a replication cohort. One reading is that poor responders'
  antibody-secreting cells descend from memory B cells that were re-stimulated more often, as in a
  longer-running antigen-driven response. The data hold no measure of disease duration to test it.

### The repertoire at diagnosis is short of new naive B cells

- Against healthy donors, SAA repertoires at diagnosis have shorter CDR3s (−0.49 amino acids,
  −0.92 to −0.13), more mutated unswitched BCRs (2.7% against 1.1% SHM; +1.6 points, 0.7 to 2.6),
  and more IgA (28% against 15%; +12 points, 4 to 20). All three fit a repertoire short of new
  naive B cells. With four donors, none passes FDR correction (uncorrected p 0.04 to 0.07).
- No IGHV gene differs at FDR < 0.1 (lowest: IGHV1-18, 4.0% against 5.9%, FDR 0.11), and no
  expanded clone is shared between patients.

## No ligand-receptor interaction with B cells survives correction

The original study's communication analysis centred on T/NK cells and stem cells<sup>1</sup>. Here LIANA<sup>15</sup>
(consensus resource and ranking) ran on each sample separately, on up to 400 cells per group, with
14 groups: the 5 resolved mature B and plasma states, developing B cells, and 8 non-B groups (CD4
naive/central memory, CD4 effector/memory, CD8 naive/central memory, CD8 TEM/TEMRA, NK,
monocytes/macrophages, dendritic cells, and HSPCs). Each ligand-receptor pair's magnitude score
(the mean expression of ligand and receptor) then went through the T1 to T3 contrasts, for 8,883
pairs that involve a B group and were detected in at least 12 samples.

![Ligand-receptor interactions involving B states](figures/ccc_b_interactions.png)

- No pair passes FDR < 0.1 in any contrast (Fig. 11). The lowest FDR is 0.40 for SAA against
  healthy donors, 0.16 for after against before treatment, and 0.37 for the response difference.
- Some B-activating signals are higher in SAA below that threshold. From dendritic cells to ABCs,
  the score of TNFSF13 (APRIL) with TNFRSF14 is higher by 0.37 (0.22 to 0.48) and that of TNFSF13B
  (BAFF) with TNFRSF13B (TACI) by 0.21 (0.04 to 0.42). CD40LG–CD40 from naive and central-memory
  CD4 T cells to ABCs is higher by 0.18 (0.01 to 0.35).
- IFNG cannot be scored. It reaches LIANA's threshold (expression in 10% of a group's cells) in
  one group of one sample, so the IFN-γ programme in B cells cannot be traced to a sender here.
- 815 pairs rely on a B-side gene flagged as ambient, such as CD3D counted as a receptor on plasma
  cells. The results table marks them.
- A pair missing from a sample counts as zero only when both of its groups were scored there. An
  earlier version also counted pairs as zero when a group was too rare to score. It found 2,532
  "after treatment" pairs at FDR < 0.1, driven by groups that shrink or appear with treatment
  (plasmablasts, HSPCs, and developing B cells), and none of them survives the correction.

## The CD8 effector-memory expansion is unrelated to the B compartment

![Strongest correlations between B-cell and CD8 features](figures/cd8_link.png)

We asked whether B-cell changes track the expansion of effector-memory CD8 T cells (TEM/TEMRA)
reported in the original study<sup>1</sup>. Ten B features (six composition shares and four repertoire
features) were correlated with four CD8 features (TEM/TEMRA share of T cells and of all cells, TCR
clonality, and the share of TEM/TEMRA cells in expanded clonotypes) at diagnosis, at 6 months, and
as the change between them, 120 Spearman tests in all.

- None passes FDR < 0.1 (lowest 0.18) (Fig. 12).
- The strongest pairs the recovery of B lymphopoiesis with a falling CD8 TEM/TEMRA share of marrow
  cells (change against change, ρ = −0.72, −0.93 to −0.31, n = 16). Both changes are part of the
  marrow recovering after ATG, so this does not point to B and CD8 T cells acting on each other.

## Summary of the analyses and what each showed

| Question | Analysis | Result |
|---|---|---|
| Do the composition and abundance results hold on a sample-unaware latent? | Clustered and ran Milo on u alongside scVI | u recovers the states (91% of cells); Milo on u gives the same directions with fewer hits |
| Does any ligand-receptor interaction involve B cells? | Per-sample LIANA with B states as senders and receivers, contrasts at the patient level | No interaction passes FDR |
| Is sample confounded with batch? | Sample = patient × timepoint; no batch key, because the GEM/GEX library type coincides with timepoint | Batch-safe contrasts carry the conclusions |
| Do the counterfactuals cluster by pre/post, disease, or response? | PERMANOVA, Ward clustering, and the PCoA axes of the MrVI distances | Mostly no; pre/post is the largest effect (R² 0.07) |
| Is there an effector B-cell response in the clonal dynamics? | Expanded clones under three droplet gates, with isotype, SHM, and turnover | Few real expansions, IgA-dominant, highly mutated, and short-lived |
| Does the BCR repertoire associate with outcome? | 143 repertoire tests, then SHM by state | Higher SHM in poor responders' antibody-secreting cells at diagnosis |

## Limits

- Sixteen patients have a response label and four healthy donors anchor every disease contrast, so
  the CIs are wide and a single donor can move a healthy-donor mean.
- Library type (GEM or GEX) coincides with timepoint. Every after-versus-before effect may include
  a technical shift, and the immediate-early genes that rise after treatment are the likely
  example.
- Ambient RNA is flagged by rule and left in the counts. Removing it (CellBender<sup>16</sup>, SoupX<sup>17</sup>) needs
  the empty droplets, and GEO has only the filtered matrix.
- 7,317 low-RNA cells (12% of mature B and plasma cells) have no state. Their share rises after
  treatment, and they hold most cells of the clones that expand.
- Doublet clusters (20,212 cells) were removed, but single droplets carrying a smaller share of
  another cell's RNA remain. They are one source of the T-cell genes seen in plasma cells.
- Marrow aspirates carry a varying amount of blood, which dilutes marrow-resident cells such as
  plasma cells.

## Data and code availability

The data analysed here are the public GEO series GSE247531, deposited by the original study<sup>1</sup>. The
analysis code, the per-analysis result tables behind every number reported above, and the scripts
that produce every figure are at https://github.com/rithwikn05/saa-bcells.

## References

1. Wu, Z. et al. Human autoimmunity at single cell resolution in aplastic anemia before and after effective immunotherapy. *Nat. Commun.* **16**, 5048 (2025).
2. Townsley, D. M. et al. Eltrombopag added to standard immunosuppression for aplastic anemia. *N. Engl. J. Med.* **376**, 1540-1550 (2017).
3. Benjamini, Y. & Hochberg, Y. Controlling the false discovery rate: a practical and powerful approach to multiple testing. *J. R. Stat. Soc. B* **57**, 289-300 (1995).
4. Dominguez Conde, C. et al. Cross-tissue immune cell analysis reveals tissue-specific features in humans. *Science* **376**, eabl5197 (2022).
5. Lopez, R., Regier, J., Cole, M. B., Jordan, M. I. & Yosef, N. Deep generative modeling for single-cell transcriptomics. *Nat. Methods* **15**, 1053-1058 (2018).
6. Gayoso, A. et al. A Python library for probabilistic analysis of single-cell omics data. *Nat. Biotechnol.* **40**, 163-166 (2022).
7. Traag, V. A., Waltman, L. & van Eck, N. J. From Louvain to Leiden: guaranteeing well-connected communities. *Sci. Rep.* **9**, 5233 (2019).
8. Wolock, S. L., Lopez, R. & Klein, A. M. Scrublet: computational identification of cell doublets in single-cell transcriptomic data. *Cell Syst.* **8**, 281-291.e9 (2019).
9. Zheng, G. X. Y. et al. Massively parallel digital transcriptional profiling of single cells. *Nat. Commun.* **8**, 14049 (2017).
10. Dann, E., Henderson, N. C., Teichmann, S. A., Morgan, M. D. & Marioni, J. C. Differential abundance testing on single-cell data using k-nearest neighbor graphs. *Nat. Biotechnol.* **40**, 245-253 (2022).
11. Boyeau, P. et al. Deep generative modeling of sample-level heterogeneity in single-cell genomics. *Nat. Methods* **22**, 2264-2274 (2025).
12. Love, M. I., Huber, W. & Anders, S. Moderated estimation of fold change and dispersion for RNA-seq data with DESeq2. *Genome Biol.* **15**, 550 (2014).
13. Anderson, M. J. A new method for non-parametric multivariate analysis of variance. *Austral Ecol.* **26**, 32-46 (2001).
14. Lefranc, M.-P. et al. IMGT, the international ImMunoGeneTics information system 25 years on. *Nucleic Acids Res.* **43**, D413-D422 (2015).
15. Dimitrov, D. et al. Comparison of methods and resources for cell-cell communication inference from single-cell RNA-Seq data. *Nat. Commun.* **13**, 3224 (2022).
16. Fleming, S. J. et al. Unsupervised removal of systematic background noise from droplet-based single-cell experiments using CellBender. *Nat. Methods* **20**, 1323-1335 (2023).
17. Young, M. D. & Behjati, S. SoupX removes ambient RNA contamination from droplet-based single-cell RNA sequencing data. *Gigascience* **9**, giaa151 (2020).
