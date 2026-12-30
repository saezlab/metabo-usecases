# bio-benchmark

Which areas of biology OmniPath Metabo covers, and which it leaves out,
measured against published datasets. It continues the coverage benchmark of
`saezlab/feature_focused_processing` (branch `largescale_database_coverage`),
which matched eight datasets by structure. This analysis adds the other
prior knowledge of the release: pathway, organism, tissue, disease and more.

**Status (2026-12-30):** steps 01 to 10 run on beauty against release
`2026.12.01` through `omnipath.client`. The source of the chemical classes in
step 07 and the groupings of step 10 are open to change (decisions D9, D17,
D18). The results are drawn in `figures/dataset-coverage/` and
`figures/dataset-knowledge/`. The plan is in
[`docs/analysis_plan.md`](docs/analysis_plan.md), the decisions in
[`docs/decision_log.md`](docs/decision_log.md).

## Steps

| Step | Notebook | Writes to `data/derived/bio-benchmark/` |
|---|---|---|
| 01 | `01_database_content.Rmd`: entities, chemicals, identifiers, relations | `release_identity.json`, `entity_types.tsv`, `chemical_summary.tsv`, `chemical_resources.tsv`, `identifiers.tsv`, `relation_matrix.tsv` |
| 02 | `02_entity_context.Rmd`: the context each entity type carries, its sources and its terms | `context_by_type.tsv`, `context_chemicals.tsv`, `kinds_per_chemical.tsv`, `context_by_resource.tsv`, `context_hmdb_status.tsv`, `context_terms.tsv`, `pathway_sources.tsv`, `pathway_templates.tsv`, `metabolites_without_context.tsv`, `relation_qualifiers.tsv` |
| 03 | `03_dataset_characterization.Rmd`: the datasets as published | `dataset_*.tsv` |
| 04 | `04_inchikey_translation.Rmd`: from the published structure to an InChIKey | `translation*.tsv` |
| 05 | `05_structure_matching.Rmd`: which structures OP holds, and at which level | `match_*.tsv` |
| 06 | `06_knowledge_and_stereo.Rmd`: what OP knows about them, entities per compound | `knowledge_*.tsv`, `entities_*.tsv`, `entries_*.tsv` |
| 07 | `07_chemical_classes.Rmd`: shared, dataset only, OP only, and their ClassyFire classes (source open to change); overlap of the datasets | `set_sizes.tsv`, `class_*.tsv`, `dataset_overlap.tsv` |
| 08 | `08_context_agreement.Rmd`: do organism, biofluid and tissue agree? | `context_agreement.tsv`, `context_groups.tsv`, `context_mapped.tsv`, `context_blood_evidence.tsv`, `context_food*.tsv` |
| 09 | `09_coverage_by_term.Rmd`: structure coverage by organism, sample type and study | `coverage_*.tsv` |
| 10 | `10_resources_and_links.Rmd`: resources per compound, types of protein links, areas of disease, tissue and pathway | `resources_*.tsv`, `resource_coverage.tsv`, `protein_link_types.tsv`, `knowledge_areas.tsv`, `pathway_grouped.tsv` |

Steps 01 and 02 stand alone. Steps 03 to 10 read the tables of
`prepare_datasets.py`; 06 to 10 also need step 05, and 09 and 10 need 06. Chemical class, structural
specificity and metabolic domain are computed in `analyses/database-content/`
(release `2026.11.27`) and not repeated here.

## Settings

- `config/config.yml`: release, its sha256, DuckDB settings.
- `config/context_rules.tsv`: which partner of an entity counts as which
  context kind. Change this table to change what is counted.
- `config/biospecimens.tsv`: the UBERON terms counted as biospecimen and
  not as tissue.
- `config/datasets.yml`: the datasets, their versions, licences and checksums.
- `config/context_map.tsv`: dataset term to OP term, written by hand.
- `config/protein_link_types.tsv`: resource to type of protein link.
- `config/disease_groups.tsv`: name patterns of disease areas, written by hand;
  the first match counts.
- `config/sample_types.tsv`: spellings of one sample type in MassBank Human.

## Reading the numbers

- Links are stored in either direction (a disease can be the subject or the
  object). Step 02 reads both ends; a query on one side misses most of them.
- `relation.taxon` on a chemical-protein relation is the organism of the
  protein, not of the chemical.
- `family_domain` for a chemical is the family of its target.
- Shares over all chemicals are dominated by ChEMBL, BindingDB and
  SwissLipids. Use the metabolite strata for metabolomics data.

## Release

`2026.12.01` is newer than the release named in `docs/DB_ACCESS.md`
(`2026.11.27`). Its serving database was completed on 2026-12-04, after that
document was checked.

## Run

First the datasets, from the repository root. Raw files go to
`data/raw/bio-benchmark/` (see its README), the tables to
`build/bio-benchmark/` (gitignored, compound level):

```sh
uv run --project python python analyses/bio-benchmark/prepare_datasets.py fetch
uv run --project python python analyses/bio-benchmark/prepare_datasets.py convert
```

On beauty, from the repository root:

```sh
export OMNIPATH_DATA_ROOT=/scratch/instances/metsig1/data-2026.11.19
export R_LIBS=$HOME/dev/metabo-usecases-main/.Rlib   # has omnipath.client
nix-shell -p pandoc --run "Rscript analyses/bio-benchmark/run_analysis.R"
```

Reports and figures go to `analyses/bio-benchmark/output/` (gitignored).
