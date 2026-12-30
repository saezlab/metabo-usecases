# Analysis plan: matching published datasets to OmniPath Metabo

How each dataset is matched to OmniPath Metabo (OP) by structure and by
biological context, and where the work goes in this repository.

**Status (2026-12-30): steps 03 to 10 are built and run.** The class source of
step 07 is open to change (D9). Step 09, coverage by organism, sample type and
study, was added after the first results (D11). Numbers marked *pilot* come
from a quick check that ranked the datasets; the results of the steps replace
them. Decisions are in `decision_log.md`.
First drafts of the figures are in `figures/dataset-coverage/` and
`figures/dataset-knowledge/`; each has a main version with
few panels and a full version (D12).

## 1. Questions

1. How much of each dataset does OP hold, and at which level of structural
   detail?
2. For the compounds it holds, how much does OP know about them (fig. 1b)?
3. How many OP entities stand behind one matched compound, given
   stereochemistry (fig. 1c)?
4. Which chemical classes are shared, only in OP, or only in the dataset?
5. Where a dataset states an organism, tissue or sample type, does OP state
   the same one?

Questions 1 to 4 follow the planned analyses and figures, modelled on Giné
et al. 2026 (doi:10.64898/2026.12.05.771150). Question 5 adds the prior
knowledge that this branch is about.

## 2. Rules

- One result per dataset. Datasets are never added together.
- Datasets are used as published: no salt stripping, no change of charge or
  tautomer. Oddities are counted, not repaired.
- A missing link in OP means "not recorded", not "wrong". The analysis
  reports agreement and gaps, not errors.
- Every share is given with its numerator and denominator.
- One pinned release for all steps: `2026.12.01`, checked by sha256
  (`config/config.yml`). `docs/DB_ACCESS.md` still names `2026.11.27`.

## 3. The datasets

### 3.1 First set: matched by structure

| Dataset | Tests | Structure given | Work needed for an InChIKey | Context it states | Pilot: first blocks in OP |
|---|---|---|---|---|---|
| **MassBank Human** (76 mzTab-M files) | Human metabolites measured in samples | InChI | InChI to InChIKey | Species, sample type | 82% of 2,571 |
| **LOTUS** (2026-04-13) | Natural products | Full InChIKey, InChI, SMILES | None | Organism with NCBI id and lineage | 41% of 151,895 |
| **Blood Exposome** (v2, 2023) | Blood, drugs, environmental chemicals | Full InChIKey, SMILES | None | Found in blood (the whole dataset) | 66% of 52,842 |
| **MSnLib** (v8, MassSpecGym layout) | Bioactive compounds | Full InChIKey, SMILES | None | None | 11% of 133,473 (Giné); the published file has 47,658 structures, see D6 |
| **MassSpecGym** (fetched 2026-11-14) | Standard benchmark for identifying compounds from spectra | First block only, SMILES | SMILES to InChIKey for blocks 2 and 3 | None | 58% of 28,929 |
| **GNPS Synthesis** (filtered partitions) | Control: should be mostly absent | Full InChIKey, InChI, SMILES | None | None | 2.6% of 82,999 |

Points to handle per dataset:

- **MassBank Human:** keep human samples for the main result, as in the
  earlier benchmark. Only 4% of its structures carry stereochemistry, so it
  says little at the full-key level. Licence CC BY-NC-SA: tables derived
  from its structures carry the same licence, so compound-level tables stay
  out of git.
- **LOTUS:** one row is a structure, an organism and a reference. Structures
  are counted once; organisms are kept for step 08. Its build code gathers
  FooDB and Phenol-Explorer, which are also in OP. The published file does
  not say which source a pair came from, so agreement on food plants is
  reported apart and called partly circular.
- **Blood Exposome:** its "literature only" compounds were not necessarily
  measured. Results are split by its own detection groups. Paper counts are
  not used.
- **MSnLib:** the conversion dropped records that failed its checks. The
  number of compounds is compared with Giné's 133,473 first blocks.
- **MassSpecGym:** built from public libraries, so not independent of the
  others: 50% of its first blocks are also in MSnLib, and 7,747 (27%) are in
  none of MSnLib, MassBank, GNPS Synthesis and LOTUS. Its SMILES carry
  stereocentres for 26% of first blocks. The first block computed from the
  SMILES is checked against the one given. Licence MIT.
- **GNPS Synthesis:** its licence is not stated, so nothing at compound
  level is committed. Our copy (82,999) is smaller than Giné's (144,675)
  because it holds the filtered partitions; the version is stated wherever
  it appears.

### 3.2 Second set: matched for context

These give names, not structures. The structure comes from RefMet, and
RefMet is a resource in OP. **Their structure coverage is therefore not
reported as a result; only the context comparison is.**

| Dataset | Tests | Route to an InChIKey | Context it states | Pilot: names to structures |
|---|---|---|---|---|
| **Metabolomics Workbench** | Organism, tissue, biofluid | RefMet name, then the InChIKey in the RefMet table | Species, sample source, disease per study | 13,587 names, 12,320 in RefMet, 6,392 InChIKeys (132 studies) |
| **MoTrPAC** (rat) | Tissue | RefMet name | 19 tissues | 2,489 names, 511 in RefMet, 435 InChIKeys |

- **Workbench:** 4,817 studies are in its index. Species, source and disease
  belong to the study. If a study lists several sources, its metabolites
  cannot be assigned to one of them, so it is left out of the tissue
  comparison. Disease is the study topic, not a finding, so it is described
  but not compared.
- **MoTrPAC:** first find out why only 511 names match (lipid notation is
  the likely reason). Data are CC BY 4.0.
- **Mouse ageing atlas** (22 tissues, 2,873 names, 922 in RefMet): a later
  addition. Its repository has no licence, so ask the authors first.

### 3.3 Later

GNPS Drug Library, Spectraverse, DreaMS and Enveda-180 have
been read before in the earlier benchmark, so they are cheap to add once the
steps work. MetabDB and CTD (disease), and MIDAS and LiP-SMap (protein),
need their own identifier routes and a separate short plan.

## 4. From dataset to InChIKey (steps 03 and 04)

**Step 03, characterise, nothing altered.** For each dataset as published:

- records, and distinct structures as written;
- share of records with a name, SMILES, InChI, InChIKey, database id;
- for InChIKeys: only the first block given, or all three; second block with
  or without stereochemistry;
- organisms, sample types and tissues, with counts;
- oddities: empty fields, malformed keys, several components (`.` in the
  SMILES), charged forms.

**Step 04, translate.** One rule for every dataset, in this order:

1. A valid full InChIKey is kept as given.
2. Else InChI to InChIKey (RDKit).
3. Else SMILES to InChI to InChIKey (RDKit).
4. Else name to RefMet to InChIKey (second set only).
5. Else no key, with the reason.

Each record keeps the route it took. Reported per dataset: records in,
records with a key, distinct keys, distinct first blocks, and failures by
reason. Where both a key and a SMILES are given, the two are compared and
mismatches counted.

What an InChIKey can tell us (`AAAAAAAAAAAAAA-BBBBBBBBBB-C`):

| Part | Holds | Used as |
|---|---|---|
| First block (14 letters) | Atoms and connections | The compound skeleton: main counting unit |
| Second block (10) | Stereochemistry and isotopes (`UHFFFAOY` = neither) | Stereo-specific match |
| Third block (1) | Protonation | Exact match |

## 5. Matching to OP (step 05)

OP stores one chemical entity per InChIKey (3,041,240 keys on 3,041,235
entities), so a lookup is unambiguous. It runs through `omnipath.client` in
one query per dataset:

1. Join on the **first block** (`entity.group_connectivity`). No hit: *not
   in OP*.
2. Among the hits, look for the same **first two blocks**.
3. Among those, look for the same **full key**.

Each dataset structure gets the best level it reaches, plus a reason when it
stops at the first block:

| Outcome | Meaning |
|---|---|
| Exact | All three blocks agree |
| Same stereochemistry | Blocks one and two agree; only protonation differs |
| Skeleton only: dataset is flat | The dataset gives no stereochemistry, OP does. **Not a gap in OP** |
| Skeleton only: OP is flat | The dataset gives stereochemistry, OP does not |
| Skeleton only: other stereoisomer | Both give it, and they differ |
| Not in OP | No entity with this first block |

Isotopes also sit in the second block. A difference caused only by isotopes
is flagged, so it is not read as stereochemistry.

**What this cannot match.** 593,051 chemical entities in OP have no
structure. Most are lipids named by notation (270,249, such as
`TG 20:4/20:0/24:5`) or RaMP entries (182,079). InChIKey matching cannot
reach them, so lipidomics data look less covered than they are. The share
of dataset names without a structure is reported as its own number. Matching
lipids by notation is a possible extension, not part of this plan.

## 6. Results on the matched compounds

**Step 06, knowledge (fig. 1b) and stereochemistry (fig. 1c).**

- Attach the context kinds of step 02 (`config/context_rules.tsv`) to every
  matched first block: pathway, reaction, organism role, tissue,
  biospecimen, cell type, subcellular location, disease, food, gene product.
- Count kinds per compound (0, 1, 2, 3-4, 5+), and the share per kind.
- Give two versions: from the exact entity only, and from all entities of
  the same first block. The difference shows how much is borrowed from other
  stereoisomers.
- Give pathways with and without the RaMP one-per-lipid templates. How to
  present them stays open, as agreed.
- For fig. 1c: OP entities per matched first block, split into flat and
  stereo-specific, and by whether the dataset gave stereochemistry.

**Step 07, classes and the three-way split.**

- Three sets per dataset: OP only, shared, dataset only, by first block.
- ClassyFire superclass and class for each set, all from **one** source, so
  that the sets can be compared (decision D9, open to change). Compounds without a class are
  shown as "unclassified", never dropped.
- OP is about 1,000 times larger than MassBank Human, so the Venn diagram
  uses fixed circles with counts, next to a bar chart of class shares.

**Step 08, does the context agree?** For datasets that state a context:

| Dataset states | Compared with, in OP | Mapping |
|---|---|---|
| LOTUS organism | ChEBI species roles (35 terms) | By lineage: every plant to "plant metabolite", *E. coli* to its own role and to "bacterial metabolite" |
| LOTUS food plant | FooDB food | By NCBI id or species name; partly circular |
| MassBank sample type; Workbench source; MoTrPAC plasma | Biospecimen terms (14) | By UBERON id |
| MoTrPAC and Workbench tissue | Tissue terms (32, all from HMDB) | By UBERON id |
| Blood Exposome | Blood | Fixed |

The mapping is a hand-written table, `config/context_map.tsv`. It was
reviewed on 2026-12-30 (D10). HMDB's "All Tissues" is counted on its own.

Each matched compound falls into one group: OP has the **same** term, OP has
**another** term of that kind, or OP has **nothing** of that kind.

A common metabolite may be linked to most tissues, so agreement can arise by
chance. Each share is therefore shown next to a baseline: how often OP gives
the same term to the dataset's compounds that were *not* reported there.

**Step 09, coverage by term and study** (added, D11, D13, D14). The share of
step 05 split by organism, sample type and study, as the dataset states them.

**Step 10, resources and links** (added, D17 to D19). For the matched compounds:
the number of resources that contain them, the types of their links to
proteins, and the areas of disease, tissue and pathway.

## 7. Where it goes in the repository

```
data/raw/bio-benchmark/<dataset>/     files as downloaded + README (source,
                                      version, checksum, licence); large
                                      files gitignored
analyses/bio-benchmark/
  run_analysis.R                      runs steps 01-10 (extended)
  prepare_datasets.py                 readers and RDKit conversion
  config/datasets.yml                 url, checksum, version, licence, columns
  config/context_map.tsv              dataset term -> OP term
  03_dataset_characterization.Rmd
  04_inchikey_translation.Rmd
  05_structure_matching.Rmd
  06_knowledge_and_stereo.Rmd
  07_chemical_classes.Rmd
  08_context_agreement.Rmd
  09_coverage_by_term.Rmd
  10_resources_and_links.Rmd
build/bio-benchmark/                  compound-level tables (gitignored)
data/derived/bio-benchmark/           summary tables, one row per dataset
                                      and group + manifest per step
figures/dataset-coverage/             figure: build.R, caption.tex, README,
                                      source_data/
figures/dataset-knowledge/            the same, for what OP knows about the matches
```

- **Analysis and figure stay apart.** Notebooks count and decide; `build.R`
  only draws from `data/derived/bio-benchmark/`.
- **R for the analysis, Python only for reading and converting.** RDKit is
  the one new dependency, added to `python/pyproject.toml`. The
  implementation plan already expects it there for `ramp-comparison`.
- **Compound-level tables stay out of git** because of their size and the
  licences in section 3. Every one can be rebuilt with the entry script.
- **The figure gets no number yet.** It is added to `manuscript.yaml` when
  its place in the manuscript is decided. Until then
  `rebuild.sh` builds it after the numbered figures and tables.
- `prepare_datasets.py` can take over the readers of the earlier benchmark
  (`saezlab/feature_focused_processing`, commit `f0339eb`) for MassBank
  Human, Blood Exposome and the synthetic library. LOTUS, MSnLib, Workbench
  and MoTrPAC need new ones.

| Summary table | Step | Feeds |
|---|---|---|
| `dataset_overview.tsv` | 03 | Fig. 1a (optional) |
| `translation.tsv` | 04 | Supplement |
| `match_levels.tsv` | 05 | Coverage panel |
| `knowledge_per_compound.tsv`, `knowledge_by_kind.tsv` | 06 | Fig. 1b |
| `entities_per_skeleton.tsv` | 06 | Fig. 1c |
| `set_sizes.tsv`, `class_by_set.tsv` | 07 | Venn and class panels |
| `context_agreement.tsv` | 08 | Context panel |

## 8. Checks

- Checksums of all downloads, and the release sha256, before any step runs.
- Groups add up to the total in every table; the notebook stops if not.
- Matching repeated with an independent SQL query for one dataset.
- MassBank Human and Blood Exposome compared with the earlier benchmark
  (82% of first blocks, and 72% of structures, on release `2026.11.19`).
  Differences are explained by the release or fixed.
- The control stays low. A high value means the matching is too loose.
- Twenty matched and twenty missed compounds per dataset read by hand.
- Five known compounds (glucose, glutamine, cholesterol, metformin, PFOS)
  followed through every step.

## 9. Source of the ClassyFire classes

Decided for now, open to change (D9): the table of Giné et al. (Zenodo 24780280, CC BY 4.0)
for all three sets, with the limits below. The earlier rule was "classes from
OP only".

### Test of the classes (2026-12-29)

*Does recomputing give the same table?* Nearly, not exactly.

- ClassyFire's own server, 39 random first blocks that are in both OP and
  Giné's table: same superclass 38, same class 37. These are results stored
  on the server. New submissions failed (HTTP 500), so fresh computation
  could not be tested.
- Classes already in OP (mostly from HMDB) against Giné's table, 119,217
  shared first blocks: the superclass is among OP's classes for 95.5%, the
  class for 92.3%, the direct parent for 66.3%. Both come from ClassyFire,
  so this shows consistency, not correctness.

*Limits of Giné's table.*

- It has a class for 381,159 of OP's 2,467,584 first blocks (15.4%). Of the
  2,086,425 without one, 73% are only in ChEMBL, BindingDB or STITCH.
  Coverage is 95 to 97% for HMDB, RaMP, ChEBI, LIPID MAPS and FooDB, but 6%
  for ChEMBL, 3% for BindingDB and 7% for SwissLipids.
- By dataset: LOTUS 99%, MassSpecGym 97%, MSnLib 87%, GNPS Synthesis 7%.
- 12,403 compounds with a carbon-carbon bond carry the superclass
  "Homogeneous non-metal compounds" (alkaloids and CoA esters, for example).
  That is wrong, so step 07 counts them as unclassified and reports them.
- ClassyFire's server holds results for 22 of 40 sampled first blocks that
  Giné's table lacks. It asks for at most 12 submissions a minute and also
  throttles lookups, so filling in 2.1 million one by one is not practical.

*Consequence for step 07.* Shared and dataset-only compounds are compared by
class. The OP-only set is shown by source, with classes only for its
classified part, and the unclassified share is stated.

## 10. Order of work

1. Settle the final source of the classes (D9; step 07 uses the table of Giné et al. for now).
2. Steps 03 to 05 for MassBank Human alone, then review: small, known, and
   comparable with the earlier result.
3. Steps 03 to 05 for the other five datasets of the first set.
4. Steps 06 and 07, then the first draft of the figure.
5. Review `config/context_map.tsv`, then step 08 for LOTUS, MassBank Human
   and Blood Exposome.
6. Workbench and MoTrPAC through steps 03, 04 and 08.
