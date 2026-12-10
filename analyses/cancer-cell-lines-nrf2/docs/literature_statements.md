# Statements from the literature used by the NRF2 pipeline

Statements about the data, the cell lines and the methods of the original
studies that the notebooks rely on, quoted from the papers (full texts from
PubMed Central, `data/raw/cancer-cell-lines/literature/`, local only). The
"Used in" column names the notebook that relies on a statement; add rows as
the pipeline grows.

- **[S]** Shorthouse D, et al. (2022) Heterogeneity of the cancer cell line
  metabolic landscape. *Mol Syst Biol* 18:e11006. PMC9627668.
- **[C]** Cherkaoui S, et al. (2022) A functional analysis of 180 cancer cell
  lines reveals conserved intrinsic metabolic programs. *Mol Syst Biol*
  18:e11033. PMC9627673.
- **[V]** MetaProViz vignette "Standard metabolomics", section
  Pre-processing (`vignettes/pkgdown/standard-metabolomics.Rmd`, branch
  `devel`, commit 746508c), <https://saezlab.github.io/MetaProViz/>.

## Data and processing (Shorthouse et al.)

| # | Quote | Source | Used in |
|---|---|---|---|
| S1 | "We used primary data published simultaneously in Cherkaoui et al (2022)." | [S] Methods, Processing and data normalization | 01 |
| S2 | "We performed three biological and two technical replicates of each cell line (Dataset EV1)." | [S] Results | 01, 03 |
| S3 | "To normalize for injection sequence artefacts, we applied Lowess smoothing to each ion independently (Appendix Fig S1 C), normalizing the sum of the ion intensities in each injection." | [S] Methods | 01 |
| S4 | "We also removed injections with low ion intensities (defined as those with a log2 (sum of ion intensity) of < 25). This resulted in the total removal of 112 injections." | [S] Methods | 01 |
| S5 | "We also normalized for the confluences of the plate. [...] We applied Lowess smoothing to correct for confluency correlation (Appendix Fig S1 D)." | [S] Methods | 01 |
| S6 | "To remove metabolites that had a significant correlation with the batch or plate in each experiment, we calculated the P-value using ANOVA for a plate and batch effect for each metabolite (Appendix Fig S1 E). The best AUC improvement was found with the removal of 127 peaks." | [S] Methods | 01, 03 |
| S7 | "We further found a bias induced by the high number of repeats of MCF-7 cell lines (but not MDAMB231) – identified by principal component analysis and TSNE (not shown), and as such, MCF-7 cells were also removed from the analysis." | [S] Methods | 01, 02 |
| S8 | "The resultant final dataset contains 173 cell lines, with 1,234 total injections, and 1,099 total peaks." | [S] Methods | 01 |
| S9 | "Data were then averaged (mean) over the biological repeats before analysis was performed." | [S] Methods | (sample selection) |
| S10 | "Metabolites were assigned to peaks using HMDB v3.019, considering [M-H+], resulting in 3,474 potential metabolites for the entire data (Dataset EV2)." | [S] Results | 01 |
| S11 | "Whilst overall the clustering does not separate the cell lines by tissue type, we do find specific instances where cell lines of the same tissue cluster together, similar to previous reports (Li et al, 2019)." | [S] Results | 06 |

## Experiment (Cherkaoui et al.)

| # | Quote | Source | Used in |
|---|---|---|---|
| C1 | "Sample generation were organized in seven major batches, with two cell lines (MCF7 and MDBADM231) included in all batches." | [C] Results | 03 |
| C2 | "The fundament of the reproducibility analysis was the inclusion of the two cell lines as quality controls (QC): MCF7 and MDAMB321 in each of the seven growth batches." | [C] Methods | 01, 02 |
| C3 | "The seven batches were analyzed sequentially. Within each batch, the injection sequence was randomized." | [C] Methods | 03 |
| C4 | "We found the right cluster, named type 1, was associated with batch no. 6 (Fig 3). It must be noted that batch no. 6 included all cell lines that were grown in suspension. All other batches dealt with adherent cells." | [C] Results | 03 |
| C5 | "Out of the 1,387 injections, 68 exhibited abnormal TIC and were removed. These included all six replicates of PC14PE6 and NCIH446." | [C] Methods | (note: both lines are in the Shorthouse data) |
| C6 | "Starting from the HMDB v3.0 database (Wishart et al , 2013 ), we generated a list of expected ions including deprotonated, fluorinated, and all major adducts found under these conditions. All formulas matching the measured mass within a mass tolerance of 0.001 Da were enumerated." | [C] Methods, Metabolomics | 08, 11 |
| C7 | "As this method does not employ chromatographic separation or in‐depth MS2 characterization, it is not possible to distinguish between compounds with identical molecular formula." | [C] Methods, Metabolomics | 08, 11 |
| C8 | "The confidence of annotation reflects Level 4 but—in practice—in the case of intermediates of primary metabolism, it is higher because they are the most abundant metabolites in cells." | [C] Methods, Metabolomics | 11 |

The cell line names in C1 and C2 ("MDBADM231", "MDAMB321") are typos in the
paper for MDA-MB-231.

## Methods (MetaProViz documentation)

| # | Quote | Source | Used in |
|---|---|---|---|
| V1 | "Since our example data contains pool samples, we will do `pool_estimation()` before applying the `processing()` function. This is important, since one should remove the features (=metabolites) that are too variable prior to performing any data transformations such as tic as part of the `processing()` function." | [V] Pre-processing | 05 |
| V2 | "It is worth mentioning that the Coefficient of variation (CV) is calculated by dividing the standard deviation (SD) by the mean. Hence CV depends on the SD, which in turn works for normally distributed data." | [V] Pre-processing | 05 |
| V3 | "pool = mixture of all experimental samples measured several times during the LC-MS run" | [V] Pre-processing | 05 |
| V4 | "The parameter `mvi` refers to Missing Value Imputation (mvi) and if `mvi = TRUE` half minimum (HM) missing value imputation is performed per feature (= per metabolite). Here it is important to mention that HM has been shown to perform well for missing values that are missing not at random (MNAR) [@Wei2018]." | [V] Pre-processing | 07 |
