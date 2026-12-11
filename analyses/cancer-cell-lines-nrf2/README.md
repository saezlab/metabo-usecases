# cancer-cell-lines-nrf2

Does NRF2 activation (KEAP1 loss of function or NFE2L2 gain of function)
change the metabolome of cancer cell lines, and which of the changed
metabolites does OmniPath Metabo connect to NRF2? Data: the metabolomics of
Shorthouse et al. (2022), a reanalysis of the 180 cancer cell lines of
Cherkaoui et al. (2022) (173 lines in their final data set), with genotypes from
DepMap 24Q4. A sequence of R Markdown steps, each readable on its own;
the plan is in `docs/IMPLEMENTATION_PLAN.md` (Phase 4).

The exploratory analysis of the same data stays in
`analyses/cancer-cell-lines/`.

**Status (2026-12-10):** steps 01–12 run. A full run of 01–12 in a fresh clone on beauty (commit `8bb9742`, derived files deleted first, 17 min) reproduced all outputs: 01–08 byte-identical, 10–12 the same rows and hits with floating-point differences below 1e-12 (relative), from R on Windows against R on beauty. Steps 08 and 12 read the release and run on beauty only. Steps 01–04 ran on beauty (5–30 s each; step 04
downloads about 600 MB of DepMap files on its first run). Step 05
(MetaProViz 5.1.0 from devel, commit 746508c, about 80 s) and steps 06–07 were last run on a laptop. Step 08 runs on beauty only (it reads the release; about 5 s, with
`OMNIPATH_DATA_ROOT` set). Next: the model choice (09), informed by the
replicate-model audit (`audit_replicate_model.Rmd`).

**Licence note.** The batch labels of the injections come from the
GitHub repository of Shorthouse et al.
(<https://github.com/shorthouse-mrc/CellLine_Metabolomics>), which has no
licence. The maintainer decided (2026-12-04) to use them and to note this;
the files stay local and are not committed
(`data/raw/cancer-cell-lines/README.md`).

## Decisions

- **2026-12-04, replicates:** technical replicates (the two injections of a
  sample) are averaged; biological replicates are kept. The model is limma
  with the major batch as covariate and `duplicateCorrelation()` blocked by
  cell line, so that the replicates of a line are not counted as
  independent lines. Reasons: the replicates of a line correlate clearly
  but not fully (first estimate: consensus 0.66, per ion 0.40–0.87 for the
  10th–90th percentile; three replicates count as about 1.3 independent
  samples); lines have 2 to 36 samples, which the block correlation weights
  without letting one line dominate; and each replicate keeps its own
  batch, so lines measured in two batches need no rule. This departs from
  Shorthouse et al., who averaged per line (S9). Step 06 shows the
  estimate for the selected lung lines (consensus 0.72).
  *Replaced on 2026-12-10, see below.*

- **2026-12-10, one value per cell line:** the NRF2 comparison (step 10)
  uses the mean of the biological replicates of each DepMap model, as
  Shorthouse et al. did (S9), instead of the blocked model above. The
  replicate-model audit showed that the blocked model gives too many false
  positives under permuted NRF2 labels (49 % of permutations with an ion at
  5 % FDR), line means do not (3.5 %). A model with replicates in two
  batches gets the batch with most of them (only NCI-H441).
- **2026-12-04, batch:** the major batch (1–7, as in Cherkaoui et al., C1)
  is the batch covariate. The letter suffixes (sub-batches such as 4A)
  differ visibly in MDA-MB-231 (step 03) but are not documented; this is an
  accepted limitation.
- **2026-12-08, excluded biological replicates:** a biological replicate is
  excluded if it is a Hotelling T² outlier and also agrees poorly with its own
  line (step 05); T² alone would also remove lines that are merely unusual.
  This excludes NCIH2135 replicates 2 and 3, HCC1187 replicate 2 (batch 5A)
  and NCIH1755 replicate 3. NCIH2135 replicate 1 is excluded by judgement,
  because no valid replicate is left to confirm it. The list is in
  `config.yml`.
- **2026-12-08, lung lines only** (DepMap lineage): 25 of the 28 NRF2 lines
  are lung, two of the three others have weak evidence, and the histology
  groups exist for lung only. It is not because lung lines differ in general:
  only 11 of 912 ions do (step 06).
- **2026-12-08, uncertain NRF2 status:** a line whose only evidence is a
  likely benign variant (AlphaMissense) without a DepMap driver flag is in
  neither group. This affects NCIH661 (KEAP1 V168I) and VMCUB1 (KEAP1 E307Q,
  not lung).
- **2026-12-10, values of zero or below:** every value below 2 % of the
  ion's median is raised to that floor before the log2 (step 07). The
  common half-minimum imputation puts the replaced values far below the
  rest of an ion, because the lowest positive values are close to zero here,
  and clearly increases the spread of the affected ions. The 2 % floor changes
  191 positive values (0.03 % of all values) and keeps the spread close to
  before. The fraction is our choice; 1 % and 5 % were compared.

- **2026-12-10, metabolite annotation:** the HMDB candidates of Shorthouse
  et al. are kept as they are: none is removed, ranked or added (no search
  by mass). Step 08 only retrieves information from OmniPath Metabo:
  identifiers, structure groups, and HMDB status and exclusion class as
  checks.

- **2026-12-10, model terms:** besides the NRF2 group, the model contains
  batch and STK11 status (step 09). Batch changes many ions; STK11 has many
  weak effects and occurs more often in NRF2 lines (9 of 21 vs 14 of 62), so
  it could confound the NRF2 contrast. Histology (not associated with NRF2),
  KRAS and TP53 (no detectable effect) are left out. The NRF2 effect is
  therefore estimated within the same batch and STK11 status.

- **2026-12-10, changed ions:** an ion is changed if its FDR in step 10 is
  below 0.05; no fold-change cutoff (step 11). Ions are reported with all
  their candidates, since the annotation is by mass only (level 4).

- **2026-12-10, NRF2 targets:** step 12 uses CollecTRI (205 NFE2L2 targets)
  as the main source and marks targets only in CollecTRI2 (1,132 targets)
  as additions. The exclusion list marks metabolites but removes none
  (glutathione is on it).

## Steps

| Step | Notebook | Writes to `data/derived/cancer-cell-lines-nrf2/` |
|---|---|---|
| 01 | `01_import.Rmd`: reads EV1–EV3 unchanged; one row per injection and per ion, candidate annotations, intensity matrix | `01_injections.tsv`, `01_ions.tsv`, `01_ion_annotations.tsv`, `01_intensities.rds` (not in git) |
| 02 | `02_cell_lines.Rmd`: Cellosaurus accession per line (EV1 RRID, EV1 name, or by hand), tissue of Shorthouse et al., DepMap model, lung histology | `02_cell_lines.tsv` (not in git: carries the authors' tissue labels) |
| 03 | `03_batch.Rmd`: batch, sub-batch, biological and technical replicate and plate per injection; lines in several batches; variance explained by batch in MDA-MB-231 | `03_injection_samples.tsv` (not in git: the authors' labels) |
| 04 | `04_genotypes.Rmd`: DepMap 24Q4 status of KEAP1, NFE2L2 and the candidate co-mutation genes KRAS, STK11, TP53 (variants, homozygous deletions), mutation burden, NRF2 group | `04_gene_status.tsv`, `04_gene_variants.tsv` |
| 05 | `05_qc.Rmd`: flags (no removals): injection totals, technical and biological replicate agreement, outliers and MDA-MB-231 CV per ion (both with MetaProViz), exclusion candidates (outlier and low agreement), non-positive values per ion | `05_ion_flags.tsv`; `05_sample_flags.tsv`, `05_line_flags.tsv` (not in git: the authors' sample labels) |
| 06 | `06_sample_selection.Rmd`: excluded biological replicates, lines without batch or genotype, uncertain NRF2 status, lung lines, balance of the NRF2 group, `duplicateCorrelation()` | `06_sample_selection.tsv` (not in git: the authors' labels) |
| 07 | `07_transform.Rmd`: values of zero or below, floor at 2 % of the ion's median, compared with half-minimum, log2, mean of the technical replicates | `07_ion_floor.tsv`; `07_log2_values.rds` (not in git) |
| 08 | `08_metabolite_annotation.Rmd`: the HMDB candidates of each ion in OmniPath Metabo (release 2026.11.27, `omnipath.client`): entity, InChIKey, ChEBI, KEGG; structure groups (shared InChIKey first block); HMDB status and exclusion class as columns (the annotations stay unchanged); MetaProViz `compare_pk()` UpSet plot of the identifiers per ion before and after | `08_ion_candidates.tsv`, `08_ion_summary.tsv`, `08_omnipath_release.json` |
| 09 | `09_model_choice.Rmd`: candidate model terms besides NRF2 (batch, histology, KRAS, STK11, TP53), one value per DepMap model: association with NRF2 (Fisher), effect on the ions (limma F-test, share of ions with an effect), VIF of NRF2; decision: batch and STK11 | none (report only) |
| 10 | `10_differential_nrf2.Rmd`: limma on one value per DepMap model (mean of its biological replicates), `~ NRF2 + batch + STK11`; checks (variance against intensity, p-value histogram); MetaProViz volcano plot | `10_nrf2_results.tsv` |
| 11 | `11_changed_metabolites.Rmd`: changed ions (FDR < 0.05, no fold-change cutoff) with all candidates, annotation ambiguity, HMDB status and exclusion class | `11_changed_ions.tsv` |
| 12 | `12_nrf2_metabolites.Rmd`: NFE2L2 targets (CollecTRI; CollecTRI2 additions marked) → human reactions they enable → metabolites → measured ions by structure (release 2026.11.27, beauty only); enrichment of changed ions; plot of targets and changed ions; MetSigDB over-representation over all human pathway sets, NRF2 and glutathione sets marked (`config$metsigdb_nrf2_sets`) | `12_nrf2_ion_links.tsv`, `12_metsigdb_ora.tsv`, `12_omnipath_release.json` |
| 13 | `13_metsigdb_ora.Rmd`: over-representation of changed ions in MetSigDB sets (KEGG, Reactome, WikiPathways human; MACdb; ClassyFire), read with `op_metsigdb()`, ions and atoms excluded; `MetaProViz::standard_ora()` per resource with ions as features and all measured ions as background; check against step 12 (release 2026.11.27, beauty only) | `13_metsigdb_ora.tsv`, `13_omnipath_release.json` |
| 14 | `14_prior_knowledge.Rmd`: prior knowledge in the release on the changed ions and the NRF2-linked ones: relations by kind of partner and resource, MACdb disease associations (release 2026.11.27, beauty only) | `14_ion_knowledge.tsv`, `14_nrf2_ion_resources.tsv`, `14_nrf2_ion_diseases.tsv`, `14_omnipath_release.json` |

Audits (side analyses that inform a decision; not steps, run only by name):

| Audit | Notebook | Informs |
|---|---|---|
| `replicate-model` | `audit_replicate_model.Rmd`: blocked model (all biological replicates, `duplicateCorrelation()`) against line means; permutation test of the p-values, agreement on the real NRF2 labels, ions whose spread the floor increased | model choice (09) |
| `nrf2-activity` | `audit_nrf2_activity.Rmd`: NFE2L2 activity from DepMap 24Q4 expression (CollecTRI, decoupleR ULM) in NRF2-altered against comparison lines; lines that do not fit; single target genes | NRF2 group (04, 06) |
| `pk-networks` | `explore_pk_networks.Rmd`: exploration, not a step; MetaProViz network plots of the changed ions with NFE2L2 targets, pathway sets, proteins and MACdb lung diseases, and the over-represented sets clustered by shared ions; writes nothing to `data/derived/` | 08, 11, 12, 13, release |

## Inputs

- `data/raw/cancer-cell-lines/msb202211006-sup-000{2,3,4}-datasetev{1,2,3}.xlsx`
  (Shorthouse et al. 2022, Datasets EV1–EV3)
- `data/raw/cancer-cell-lines/shorthouse_github/Cellline_mappings_shorthouse.csv`
  (tissue and batch per injection; local only, no licence)
- `data/raw/cancer-cell-lines/cellosaurus.txt` (Cellosaurus 53.0, local only)
- `data/raw/cancer-cell-lines/depmap_24Q4/` (DepMap 24Q4 Public, local only)
- `config/config.yml`: paths, file names, the two accessions assigned by hand

## Run

From the repository root (on beauty: inside `nix-shell -p pandoc`, with
`R_LIBS=$PWD/.Rlib`):

```sh
Rscript analyses/cancer-cell-lines-nrf2/run_pipeline.R          # all steps
Rscript analyses/cancer-cell-lines-nrf2/run_pipeline.R 01       # one step
Rscript analyses/cancer-cell-lines-nrf2/run_pipeline.R replicate-model   # an audit
```

Reports go to `analyses/cancer-cell-lines-nrf2/output/` (gitignored).

Statements quoted from the two papers and used by the notebooks:
`docs/literature_statements.md`. Statements and assumptions that still
need a source (or are stated as hypotheses): `docs/claims_to_support.md`.
