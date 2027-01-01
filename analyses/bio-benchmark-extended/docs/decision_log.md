# Changes and decisions

What was done and decided for the extended benchmark, newest last. Decisions
D1 to D19 of `analyses/bio-benchmark/docs/decision_log.md` still hold.

**Proposed** means: in use, but not yet confirmed one by one by the maintainer.
Replaced decisions stay in the list: X5 by X14, X22 and X23 by X30, X25 by X29,
the second composite of X31 by X32, the 13 plots of X32 by X34 and X35.
Every plot is described in [`figures.md`](figures.md).

## Decisions

| # | Date | Decision | Reason | Evidence |
|---|---|---|---|---|
| X1 | 2027-01-01 | The choice of datasets also weighs relevance, size and how well known they are (citations) | Asked for by the maintainer of the analysis. Citations help to choose datasets; they are not used to judge coverage (D2) | `dataset_candidates.md` |
| X2 | 2027-01-01 | The new work is kept apart: own analysis, raw data, results and figures. Nothing in `analyses/bio-benchmark/`, its results or its two figures changes | Asked for by the maintainer of the analysis | README, "What is shared" |
| X3 | 2027-01-01 | First six added: MITE, PubChem Transformations, MIBiG, CMNPD, mouse brain atlas, COMA | They add context that was missing, and no licence has to be cleared first | `config/datasets.yml` |
| X4 | 2027-01-01 | Coverage by structure for every dataset, then a split by the category of context | Asked for by the maintainer of the analysis | `config/categories.tsv`, step 01 |
| X5 | 2027-01-01 | Four figures, with a map of chemical space after the DreaMS paper as the fourth | The map shows where the covered and the missing compounds are | `analysis_plan.md` |
| X6 | 2027-01-01 | The mouse brain atlas counts as "brain", not as ten regions | All 985,439 values of the 1,547 features are above zero, so the regions do not tell compounds apart. The reader stops if that changes | `brainatlas()` in `prepare_new_datasets.py` |
| X7 | 2027-01-01 | CMNPD counts as "marine" without organisms | The downloads do not name the organisms; only the web pages do | `cmnpd()` |
| X8 | 2027-01-01 | **Open to change:** a COMA compound is detected in an organ if at least half of the samples are above zero | Without a threshold nearly every compound is in every organ. With it, 396 of 851 features are in all 16 | `detected_share` in `config/config.yml` |
| X9 | 2027-01-01 | MIBiG: active entries only. The group of an organism comes from NCBI Taxonomy, by the taxon id that MIBiG gives | 1,149 compounds of retired or pending entries are left out. The taxonomy adds no origin | `mibig()`, `lineage()` |
| X10 | 2027-01-01 | Reactions agree if both compounds take part in one reaction of OP, by skeleton and in any direction. Baseline: substrates with the products of other pairs | Names of reaction types differ too much to compare | Step 03 |
| X11 | 2027-01-01 | **Not reviewed:** the map of COMA, brain atlas and MIBiG terms to OP terms, and the groups of biological systems | Written by hand | `config/context_map.tsv`, `config/biosystem_groups.tsv` |
| X12 | 2027-01-01 | The map uses structural fingerprints (Morgan, radius 2, no stereochemistry), TMAP for compounds and UMAP for studies and species, in an environment of its own | We have structures, not spectra. TMAP has no build for Python above 3.10 | `chemical_space.py` |
| X13 | 2027-01-01 | `openpyxl` is added for the run only (`uv run --with`), not to `python/pyproject.toml` | Keeps the shared environment unchanged | README |
| X14 | 2027-01-01 | The two existing figures are extended instead of drawing new coverage and context figures (replaces figures 1 to 3 of X5). The new versions have folders of their own next to the old ones | Asked for by the maintainer of the analysis. The old figures stay as they are | `figures/dataset-coverage-extended/`, `figures/dataset-knowledge-extended/` |
| X15 | 2027-01-01 | Workbench and MoTrPAC stay out of all extended figures, for now | Asked for by the maintainer. Their structures come from RefMet, which is in OP | step 04 |
| X16 | 2027-01-01 | No further datasets on organisms (Natural Products Atlas, StreptomeDB, CMAUP, YMDB, WormJam) | Asked for by the maintainer: 71 to 94% of the larger ones is in LOTUS already | `dataset_candidates.md` |
| X17 | 2027-01-01 | **The panel "coverage per study" is removed in this iteration.** It can be brought back, see "Removed panel" below | It does not measure coverage: Workbench names get their structure from RefMet, which is in OP | `figures/dataset-coverage/build.R` |
| X18 | 2027-01-01 | The control (GNPS Synthesis) is left out of the chemical space, for now | Asked for by the maintainer. In the first test its 83,000 synthetic compounds formed a large island that is missing on purpose. To bring it back: `figure_datasets` in `config/config.yml` | `config/config.yml` |
| X19 | 2027-01-01 | The map holds every OP compound with a structure, not a sample | Asked for by the maintainer | `space_compounds.tsv` |
| X20 | 2027-01-01 | Height of the landscape: number of **published datasets** that contain a compound, as the mean of all compounds of a cell. Compounds only in OP count as 0. A second version with the number of OP resources is a test | Asked for by the maintainer | `landscape-datasets`, `landscape-resources` |
| X21 | 2027-01-01 | **Proposed:** the map counts how often each substructure occurs (this answers X-O1) | With all lipids of OP on the map, plain fingerprints put very many compounds on one point | `features()` in `map_chemical_space.py` |
| X22 | 2027-01-01 | **Proposed:** in the coverage by origin, LOTUS animals are split into mammals and other animals | The added datasets are about rat, mouse and other mammals. So the LOTUS numbers of "other animals" and "other or unspecified" differ from the first figure | step 04 |
| X23 | 2027-01-01 | **Proposed:** in the plot of species, every dataset keeps its own points. MIBiG adds 15 species; five datasets on one species have a row of their own | Keeps the identity of each compound: nothing is pooled over datasets | `species_coverage.tsv` |
| X24 | 2027-01-01 | **Proposed:** the overlap plot has one column per dataset for what only it has, then the ten largest shared combinations | Among the largest combinations alone, MITE, COMA and the brain atlas would not appear | `selection.yaml` |
| X25 | 2027-01-01 | **Open:** knowledge as columns or as heatmaps. Both versions are built | To be chosen by the maintainer | `dataset-knowledge-extended-columns`, `-heatmap` |
| X26 | 2027-01-01 | **Proposed:** all maps use one colour scale, the share of a cell's dataset compounds that OP has | The first version coloured a cell by its rarest kind of compound, so areas where OP has half of the compounds looked empty | `share_fill()` in `figures/chemical-space/build.R` |
| X27 | 2027-01-01 | **Proposed:** the distance of missing compounds uses all of them and the counted substructures of the map | Replaces the test with 400 per dataset and plain fingerprints. COMA has only 15 missing compounds with a structure | `space_distance.tsv` |
| X28 | 2027-01-01 | **The extended figures and the map use six datasets:** MassBank Human, Blood Exposome, MassSpecGym, LOTUS, CMNPD, MSnLib. Out: MIBiG, MITE, PubChem Transformations, mouse brain atlas, COMA, and the control | Asked for by the maintainer: too many datasets, and the added ones have few compounds (837 to 8,771). To change: `figure_datasets` in `config/config.yml` | steps 04, 05, `map_chemical_space.py` |
| X29 | 2027-01-01 | The plot `species-knowledge` is removed, and knowledge is shown as columns only (settles X25) | Asked for by the maintainer. The code of the removed plots is not kept; the numbers behind the heatmaps are those of the columns | `figures/dataset-knowledge-extended/` |
| X30 | 2027-01-01 | LOTUS animals are one group again, and the plot of species is that of the first figure (replaces X22 and X23) | The reasons for both were the datasets on rat and mouse and MIBiG, which are out. Only LOTUS names single species | step 04, `species` |
| X31 | 2027-01-01 | **Proposed:** the areas of the maps are named after their most frequent chemical class and kind of database, and a second composite shows the UMAP by superclass, database and organism. | Asked for by the maintainer: show what the clusters stand for, as the DreaMS figures do. Everything is counted, nothing is named by hand | `describe()` in `map_chemical_space.py`, `space_labels.tsv` |
| X32 | 2027-01-01 | **Fixed set of 13 plots in three main figures; the other 8 go to one supplementary figure each.** Coverage: match level, organism, species, overlap. Knowledge: classes, resources, kinds, protein links. Chemical space: tree, distance, landscape, UMAP by class and by organism | Asked for by the maintainer: a set number of plots, wide enough to show the database, that does not change when datasets do. Each plot answers another question; the supplement holds summaries, second views and technical plots. Replaces the separate figure of X31 | the three `build.R` |
| X33 | 2027-01-01 | The datasets are listed in one place, with their names and stated organisms; sizes of the plots follow their number | Datasets will change in further iterations. Tested by adding MIBiG to the list only: steps 04 and 05 and both figures built with seven datasets. Not tested for the map | `figure_datasets` in `config/config.yml`, README "Change the datasets" |
| X34 | 2027-01-01 | The plot of distances (similarity of the missing compounds to the closest one in OP) is deleted, so 12 main plots remain. The tree map has a legend that explains its colours in words | Asked for by the maintainer: the plot describes the datasets, not the database, and the colours of the tree were not explained. The results stay in `space_distance*.tsv`; no figure uses them, and the step `distance` is optional | `figures/chemical-space/build.R` |
| X35 | 2027-01-01 | The map of species and sample sets is deleted with its calculation and table. The tree per dataset is a supplementary figure of its own, larger and with a legend in words; the other views are a second one. So 12 main and 7 supplementary plots | Asked for by the maintainer: the species map shows LOTUS and MassBank Human, not the database, and the small trees were not explained. Two figures keep each on one page | `figures/chemical-space/build.R` |
| X36 | 2027-01-01 | Candidates were searched by seven independent agents; every resource is listed, also if only one found it. CMMC-KB is left out. Exposome-Explorer and MODOMICS wait for a licence | Asked for by the maintainer (list, CMMC-KB); no data without a clear licence | `dataset_candidates.md` |
| X37 | 2027-01-01 | The tree and the UMAP use the same 15 closest neighbours of each compound, found approximately (LSH forest) | Both maps show one result, and an exact search over 2.6 million compounds is not feasible. Checked, see "Checks". UMAP runs in parallel, so positions differ between runs and all exported tables belong to one run | `map_chemical_space.py` |
| X38 | 2027-01-01 | **Proposed:** rules for the names of areas. Only the largest area of a class, if the class makes up at least 40% of its classified compounds and 200 compounds, and not at the frame. A compound in both kinds of database counts as a lipid. In the map of organisms, compounds of several groups are left out | Few names that hold for their area; `space_labels.tsv` has all of them with their shares | `describe()`, `area_labels()` in `figures/chemical-space/build.R` |
| X39 | 2027-01-01 | Groups of fewer than 20 compounds are not drawn, and columns below 1% have no number | A share of very few compounds says little; the rule of D11 | `selection.yaml`, `source_data/` |
| X40 | 2027-01-01 | Exception to the rule on source data: the maps have no CSV of their own | Their values are the large tables `space_tree_*`, `space_umap_*`, which are tracked already | `figures/chemical-space/README.md` |
| X41 | 2027-01-01 | The main figure 3 is one figure of 180 x 276 mm, with the tree map about as large as the landscape | Size asked for by the maintainer. It fits on an A4 page without its caption; splitting it is still possible | `figures/chemical-space/build.R` |
| X42 | 2027-01-02 | Crystallography Open Database and ECBD are not used | Maintainer: mainly synthetic, outside the scope of OP | `docs/structural_dataset_candidates.md` |
| X43 | 2027-01-02 | Step 06 matches in levels: exact, same skeleton, without salt or charge, tautomer. Steps 01 to 05 and the figures keep the first block | Approved by the maintainer; results are to be seen before any figure changes | `06_extended_matching.Rmd`, `normalise_structures.py` |
| X44 | 2027-01-02 | Ignoring bond orders, and matching by name or identifier, are not used | In a test, 65 to 90% of the extra pairs without bond orders had other formulas; PubChem ids found 0.1% of the FDA compounds missed by structure | step 06 |
| X45 | 2027-01-02 | The unit of step 06 is the compound, so a drug and its salts count once | Counted per registered structure, salts weigh a drug several times | step 06 |
| X46 | 2027-01-02 | Proposed: salt partners and solvents are a fixed list, made from the most common ones in the FDA registry | The largest part is not always the compound (pamoates) | `config/salt_partners.tsv` |
| X47 | 2027-01-02 | Proposed: COCONUT without compounds that only vendors or general collections list | No organism or source documented for most; 291,206 of 738,793 records | `config/coconut_general_collections.txt` |
| X48 | 2027-01-02 | Proposed: reports are counted in groups of datasets that share sources | COCONUT contains LOTUS and CMNPD | `group` in `figure_datasets`, `config/config.yml` |
| X49 | 2027-01-02 | The check of step 01 allows for OP keys that are not in the skeleton column | One COCONUT compound matches the second key of an entry | `01_structure_coverage.Rmd` |
| X50 | 2027-01-02 | **The figures and the map show nine datasets:** the six of X28, COCONUT, the FDA registry and the PDB small molecules | Chosen by the maintainer. The set of plots stays as it is (X32) | `figure_datasets` in `config/config.yml` |
| X51 | 2027-01-02 | **All figures use the extended matching and count compounds** (replaces the last part of X43). Knowledge of a compound: all its entries, with stereoisomers and salts; entries of a tautomer only if there is no other | Chosen by the maintainer, so that figures and report give the same numbers. Against the first benchmark, shares change by up to 0.4 points (bacteria: 1.6), and salts are now entries of a compound (up to 5.2) | `compounds.parquet`, `members.parquet` of step 06, steps 04 and 05, the map |
| X52 | 2027-01-02 | COCONUT is its own group in the plot by organism: "organism named, group not given" | Chosen by the maintainer: it names organisms without saying what they are, and nothing is looked up elsewhere | step 04 |
| X53 | 2027-01-02 | The map takes the structure of a compound from the datasets first, then from OP | The structure text of a few thousand entries of OP cannot be read; 3,608 more compounds found in both get a place | `prepare()` in `map_chemical_space.py` |
| X54 | 2027-01-02 | Layout for nine datasets: vertical names in the heatmap of classes, five datasets per line in the kinds of knowledge. Figure 1 is 277 mm high, so its caption does not fit on the same A4 page | The set of plots stays (X32) | the `build.R` of both figures |

### Removed panel: coverage per study

- **What it showed:** one thin column per study, sorted by the share found, in
  four groups (Workbench human, mouse, other; MassBank Human). Colours: found in
  OP, structure known but not in OP, name without a structure.
- **Why it was removed:** of the Workbench names with a structure, about 100%
  are in OP, by construction. The share found only follows the share of names
  that have a structure (correlation 1.00 over 2,935 studies). Only the part
  for MassBank Human (58 datasets, median 93%) is a result on coverage.
- **What stays:** the code (`figures/dataset-coverage/build.R`, section
  "Coverage per study"), its caption (`caption-full.tex`, panel c), its values
  (`source_data/studies.csv`), step 09 of `analyses/bio-benchmark` and its table
  `coverage_by_study.tsv`. The definition of a study is decision D14.
- **To bring it back:** copy that section into
  `figures/dataset-coverage-extended/build.R`, read the table from
  `data/derived/bio-benchmark/`, and add the panel to the composite and caption.

## First results

Shares are of compounds (first InChIKey blocks), release `2026.12.01`.

| Dataset | Compounds | In OP | Same stereochemistry |
|---|---|---|---|
| CMNPD | 27,233 | 34% | 27% |
| MIBiG | 3,599 | 75% | 63% |
| Mouse brain atlas | 1,399 | 80% | 53% |
| COMA | 837 | 81% | 40% |
| MITE | 1,122 | 45% | 27% |
| PubChem Transformations | 8,771 | 53% | 49% |

- **Organism (MIBiG):** OP states "bacterial metabolite" for 10% of the matched
  compounds of bacteria (baseline 1%) and "fungal metabolite" for 18% of those
  of fungi (0.5%).
- **Tissue (COMA):** OP states the same organ for 1 to 15% of the compounds
  found there. The differences from the baseline are small.
- **Sample type (COMA):** faeces 52% (baseline 20%), blood 55% (42%).
- **Reactions:** if OP has both compounds of a pair, it links them to one
  reaction for 58% of the MITE pairs (144 of 249) and 33% of the PubChem pairs
  (1,380 of 4,165). Shuffled pairs: 0 and 0.1%.
- **Distance, test with up to 400 compounds per dataset:** the closest OP
  compound of a missing one has a median similarity of 0.54 (MSnLib) to 0.66
  (MIBiG), 0.75 for MassBank Human and 1.0 for the brain atlas. Between OP's own
  compounds it is 0.85. So the brain atlas lacks variants of known lipids, while
  MSnLib and CMNPD hold chemistry that is further away.

### Results of the extended figures (six datasets)

- **Coverage:** MassBank Human 82% of 2,571 compounds, Blood Exposome 66% of
  52,842, MassSpecGym 58% of 28,923, LOTUS 41% of 151,885, CMNPD 34% of 27,233,
  MSnLib 24% of 46,907.
- **Overlap:** the more datasets share a compound, the more likely OP has it:
  33% of the 212,411 compounds in one dataset, 55% in two, 92% in three, 98% in four.
- **Organisms:** bacteria 81% and fungi 79% in LOTUS, other animals 34%, marine
  organisms (CMNPD) 34%, plants 28%.
- **Knowledge:** 14 to 26% of the matched compounds have none of the ten kinds
  in MassBank Human, Blood Exposome, MassSpecGym and MSnLib; 64% in LOTUS, 83% in CMNPD.
- **Chemical space:** the map has 2,605,517 compounds: 2,353,240 only in OP, 94,650
  in both, 157,627 only in the datasets.
- **Distance of the missing compounds:** median similarity to the closest OP
  compound 0.56 (MSnLib), 0.62 (CMNPD), 0.65 (MassSpecGym), 0.66 (Blood Exposome),
  0.68 (LOTUS), 0.73 (MassBank Human); within OP 0.87.
- **What the areas are:** two large parts, compounds of bioactivity databases and
  of lipid databases, and between them the natural products. Share that OP has of
  the dataset compounds in some areas of the UMAP: prenol lipids 30%, steroids
  34%, diazinanes 21%, fatty acyls 52%, flavonoids 53%, peptidomimetics 71%.
- **How well a colour describes its cell:** 79% of the classified compounds have
  the superclass of their cell, 94% its kind of database, 81% its organism group.
  A superclass is known for 91% of the dataset compounds but only 12% of those
  that only OP has (D9), so names in the grey parts rest on few compounds.

The version with eleven datasets had nearly the same overlap (32, 56, 92, 98%)
and the same similarities.

## Results of the extended matching (step 06)

- **The rules change little:** every dataset gains less than one point, the FDA
  registry 3.3 (38.0 to 41.3%). The misses are not caused by the matching.
- **Rare compounds are missing:** compounds that two other groups of datasets have
  are 92 to 94% in OP, with three 97 to 100%; those in no other group 7 to 60%.
  In LOTUS 37% for one organism, 98% for more than 100.
- **Reasons:** 7 to 21% of the missing compounds are in ChEMBL 36 but not imported
  (potency limit, pChEMBL above 5); most others are in no other group of datasets.
- **Without ChEMBL and BindingDB** the PDB small molecules fall from 55 to 37%.
- **Controls:** FooDB 99.99% and ChEBI 99.8% found; altered compounds seen as the
  same in at most 0.3%.
- **Pairs checked:** 100 at random from the two new levels; formulas agree for 88 of
  the 90 that could be compared, the other two differ in charge only.

## Checks

- Matching of the first eight datasets: all counts in `match_levels.tsv` are
  identical to the first benchmark.
- Context of the first datasets: all counts of `context_agreement.tsv` are
  identical.
- The first blocks found agree with a count on another column of the release.
- Sizes of the added datasets agree with the counts of the search, except where
  retired entries are now left out (MITE, MIBiG) and where the given key, not
  the SMILES, is used (brain atlas, 1,399 instead of 1,409).
- Steps 04 and 05: origins, species, kinds of knowledge, protein links, resources,
  entries and classes of the first datasets are identical to the first benchmark (species before X30; now they are read from it).
- Six datasets: the results were identical before and after the datasets moved to
  one list, and after the test with MIBiG.
- Map: the similarity equals RDKit's own count Tanimoto. For 40 random compounds
  an exact search found the same closest neighbour quality (median 0.841
  against 0.840; within 0.02 for 88%). On the UMAP the ten closest compounds are
  0.02 away (median), random ones 10.7.
- Not done: reading the 20 matched and 20 missed compounds per dataset by hand
  (`output/01_for_review.tsv`).

## What changed in the repository

| Change | Where |
|---|---|
| New analysis | `analyses/bio-benchmark-extended/` |
| Three new figures; the old ones are unchanged | `figures/dataset-coverage-extended/`, `figures/dataset-knowledge-extended/`, `figures/chemical-space/` |
| Two new functions in the R package, `benchmark_datasets_extended()` and `plot_landscape()`, with help pages and a test | `R/`, `man/`, `NAMESPACE`, `tests/testthat/test-dataset-benchmark.R` |
| New results | `data/derived/bio-benchmark-extended/` |
| New raw data, not committed except the README | `data/raw/bio-benchmark-extended/` |
| Raw data ignored by git | `.gitignore` |
| Ranking of all datasets, corrected after reading the files: brain atlas from rank 3 to 14, CMNPD from 10 to 18 | `docs/dataset_candidates.md` |

## Open

| # | Question | Note |
|---|---|---|
| X-O1 | Fingerprints of lipids (see X21) | Solved by X21 (proposed). Lipids that differ only in chain length have the same fingerprint (72% of the missing brain atlas compounds are "identical" to one in OP). Counted fingerprints would separate them |
| X-O2 | COMA in the map | It gives keys, no structures, so only 15 of its missing compounds could be placed |
| X-O3 | EAWAG-BBD | 72% of its pairs are in one OP reaction, far above the other sources. OP does not list it as a source, but its reaction databases may contain it |
| X-O4 | Chemical classes of the added datasets | Depends on D9 |
| X-O5 | Map of studies | Solved: Workbench is left out (X15) |

## Results of the figures with nine datasets (2027-01-02)

Release `2026.12.01`, counted per compound. Every plot is described in
[`figures.md`](figures.md), the matching in [`matching_report.md`](matching_report.md).

- **Coverage:** MassBank Human 82%, Blood Exposome 67%, MassSpecGym 58%, PDB small
  molecules 55%, FDA registry 41%, LOTUS 41%, COCONUT 40%, CMNPD 35%, MSnLib 24%.
- **Organisms:** human 67 to 99%, bacteria 82%, fungi 79%, marine organisms and other
  animals 35%, plants 28%; COCONUT compounds with a named organism 38%.
- **Overlap:** 59% of the compounds are in one dataset only, and OP has 30% of these. OP
  has 90% of those in four datasets and 99% of those in five or more. COCONUT contains
  LOTUS and CMNPD, so two datasets are not always two reports.
- **Knowledge of the matched compounds:** links to proteins or genes are the most
  frequent kind, except in COCONUT (foods, 36%); highest in the PDB small molecules (89%).
  None of the ten kinds: 8 to 26% for six datasets, 39% COCONUT, 64% LOTUS, 83% CMNPD.
- **Chemical space:** 2.7 million compounds: 2.24 million only in OP, 176,000 in both,
  312,000 only in the datasets. The gaps are prenol lipids, steroids and flavonoids.
- **Distance of the missing compounds to the closest one in OP** (median similarity; no
  figure uses it): from 0.56 (MSnLib) to 0.74 (MassBank Human). 13% of the missing
  compounds of COCONUT have nothing similar in OP (below 0.4), the highest share.
- **Limit:** two thirds of the PDB small molecules and 29% of the FDA registry have no
  chemical class in the table of Giné et al.
- **Still proposed:** X46 to X48.
