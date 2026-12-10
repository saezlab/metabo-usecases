# Claims to back up for the paper

Statements and assumptions of the NRF2 pipeline that rest on knowledge
outside the data and must be backed by a source (paper, database
documentation such as DepMap's, a classification such as Oncotree or the
Cancer Gene Census) before the paper is written, or stated as a hypothesis
or limitation. Statements quoted from Shorthouse et al. and Cherkaoui et
al. are in `literature_statements.md` and are not repeated here.

Status:

- **to back:** needs a source; none recorded yet.
- **backed:** source recorded in the last column.
- **data:** shown by the data in the named step; a source is optional.
- **hypothesis:** our reading; stated as such in the notebook, to be
  stated as an assumption or limitation in the paper.

Add a row when a notebook makes a new claim; fill in the source when it is
found.

## Genes and NRF2

| # | Claim | Used in | Status | Source |
|---|---|---|---|---|
| G1 | KEAP1 loss of function activates NRF2 (KEAP1 targets NRF2 for degradation). | 04, README, config | to back | |
| G2 | NFE2L2 gain-of-function variants activate NRF2. | 04, README, config | to back | |
| G3 | Gene roles: KEAP1, STK11 and TP53 are tumour suppressors; NFE2L2 and KRAS are oncogenes (e.g. Cancer Gene Census, OncoKB). | 04, config | to back | |
| G4 | DepMap gene-level absolute copy number 0 means a homozygous deletion (method of the copy-number estimate). | 04 | to back | DepMap 24Q4 documentation |
| G5 | Meaning of DepMap's variant flags used as "likely driver": Hotspot, LikelyLoF, HessDriver, OncogeneHighImpact, TumorSuppressorHighImpact. | 04 | to back | DepMap 24Q4 README / documentation |
| G6 | Lines with a very high mutation burden carry many passenger variants, so a variant in such a line is weaker evidence for an altered gene. | 04 | to back | |
| G7 | DepMap's somatic variant calls for cell lines (no matched normal tissue): how germline variants are removed. | 04 | to back | DepMap documentation |
| G8 | An allele fraction near 1 means that the variant is on all copies of the gene (e.g. loss of the other allele). Used when reading the KEAP1 variants. | 04 (reading), reports | to back | |
| G9 | Meaning of the AlphaMissense classes (likely benign, ambiguous, likely pathogenic). | 04 | to back | Cheng et al. 2023, Science |
| G10 | Rule D19: any protein-changing variant of a tumour suppressor counts as altered; for KEAP1, most missense variants in lung cancer are loss of function. | 04, config | to back | |
| G11 | KRAS, STK11 and TP53 are relevant co-mutations of KEAP1/NFE2L2 in lung cancer (candidate covariates). | 04, config | to back | |
| G12 | NRF2 pathway alterations are frequent in lung cancer (in our data: 25 of 28 altered lines are lung). | 04 | data (04); literature to back | |
| G13 | A missense variant that AlphaMissense classes as likely benign and DepMap does not flag as a likely driver is not sufficient evidence for NRF2 activation; such lines are in neither group. | 06 | our choice; to back with G9 | |
| G14 | KEAP1 and STK11 mutations co-occur in lung adenocarcinoma (STK11 as a possible confounder of the NRF2 contrast). | 09 | to back | candidate: Skoulidis et al. 2015, Cancer Discov, PMID 26069186 (KRAS-mutant subsets; KEAP1 enriched in the KRAS/STK11 subset) |
| G15 | NRF2 induces the serine synthesis enzymes (PHGDH, PSAT1, SHMT2) through ATF4, not directly. | 12 | to back | candidate: DeNicola et al. 2015, Nat Genet, PMID 26482881 |
| G16 | NRF2 targets of glutathione synthesis (GCLC, GCLM, GSS), cystine import (SLC7A11) and NADPH production (G6PD, PGD); KEAP1 loss or NFE2L2 gain keeps NRF2 active. | 12, chat | to back | candidates: Hayes & Dinkova-Kostova 2014, Trends Biochem Sci, PMID 24647116; Singh et al. 2006, PLoS Med, PMID 17020408; targets also in CollecTRI (data, 12) |

## Cell lines

| # | Claim | Used in | Status | Source |
|---|---|---|---|---|
| L1 | The Cellosaurus accession is the RRID; DepMap's `RRID` column holds Cellosaurus accessions. | 02 | to back | Cellosaurus / DepMap documentation |
| L2 | Names with a letter suffix (CORL88A/B, MDAMB231/MDAMB231B, NCIH441/NCIH441B) are repeat cultures of one cell line. | 01, 02 | data (02: shared accession) + hypothesis (what the suffix means) | |
| L3 | NCIH460DNP53 is an engineered derivative of NCI-H460 with a dominant-negative TP53, so the parental genotype does not apply. | 02, config | to back | |
| L4 | SR8714 is the cell line SR (CVCL_1711); mapping of the original pipeline, not confirmed by EV1. | 02, config | hypothesis | |
| L5 | 184A1 is a non-malignant mammary epithelial line, not a cancer line. | (sample selection) | to back | Cellosaurus entry |
| L6 | DepMap classifies its models with Oncotree; our grouping of lung lines into five histologies is our choice. | 02 | to back (Oncotree); the grouping is ours | |
| L7 | Lung histology can go together with genotype and with metabolism (reason to record it). | 02, 04 | hypothesis; to back if used as covariate | |
| L8 | MDA-MB-231 is a breast cancer line used as a quality control line in every batch. | 03 | backed | Cherkaoui et al., C1/C2 |

## Data structure and methods

| # | Claim | Used in | Status | Source |
|---|---|---|---|---|
| M1 | In the injection mapping, the number at the end of `sName` is the biological replicate, the letters `a`/`b` of `dsUser4` the two technical replicates. | 03 | hypothesis (field values agree with S2) | |
| M2 | The letter in batch labels (e.g. `Batch4A`) marks a sub-batch; not documented. | 03, README | hypothesis; accepted limitation | |
| M3 | Biological replicates of a line are not independent observations of a genotype contrast (pseudoreplication); limma's `duplicateCorrelation` with the cell line as block accounts for this. | README (decision) | to back | Smyth, Michaud & Scott 2005, Bioinformatics; limma user's guide |
| M4 | Adjusted R² corrects for the number of groups; a grouping without effect has a plain R² of about (k − 1)/(n − 1). | 03 | to back (textbook) | |
| M5 | `stat_ellipse` draws a 95 % ellipse of a multivariate t distribution. | 03 | to back | ggplot2 documentation |
| M6 | Results of step 02 do not depend on the Cellosaurus release (53.0 vs 57.0). | 02, data README | data (02) | |
| M7 | A biological replicate has low agreement if its median correlation with the other biological replicates of its line (same batch) is below the median correlation between different lines. Only replicates that also are T² outliers (M8) are proposed for exclusion. | 05 | our choice; threshold from the data (05) | |
| M8 | Outlier samples: Hotelling's T² on the principal components up to the knee of the scree plot, 99 % confidence, first round (MetaProViz `outlier_detection()`). The test assumes one multivariate normal group; our samples are many different lines, so it also flags lines that truly differ. | 05 | to back | Hotelling 1931 (cited by MetaProViz); MetaProViz |
| M9 | A coefficient of variation above 30 % over quality control samples marks an unreliable ion (default of MetaProViz `pool_estimation()`). Here the MDA-MB-231 samples are separate cultures in all batches, not pooled QC samples, so their CV also contains biological and batch variation. | 05 | to back (e.g. Broadhurst et al. 2018, Metabolomics) | |
| M10 | Values of zero or below come from the corrections of Shorthouse et al. for injection order and confluency (S3, S5), which shifted low intensities. | 07 | hypothesis | |
| M11 | Values of zero or below: a floor at 2 % of the median of an ion, instead of half-minimum imputation, which creates extreme values here. A floor relative to the median is not a standard method; the closest standard is a replacement relative to the lowest positive value (half-minimum; MetaboAnalyst: 1/5 of it, as a detection limit). | 07 | data (07); the 2 % is our choice (decision 2026-12-10) | MetaboAnalyst Statistical Analysis Module vignette |
| M12 | limma uses one consensus correlation for all ions. For ions whose own correlation is higher, the biological replicates are treated as more independent than they are (standard errors somewhat too small); for ions with a lower correlation, the reverse. | 06, 09 | to back | Smyth, Michaud & Scott 2005, Bioinformatics (why a consensus is used) |
