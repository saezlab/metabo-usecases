# bio-benchmark

Which areas of biology OmniPath Metabo covers, and which it leaves out,
measured against published datasets. It continues the coverage benchmark of
`saezlab/feature_focused_processing` (branch `largescale_database_coverage`),
which matched eight datasets by structure. This analysis adds the other
prior knowledge of the release: pathway, organism, tissue, disease and more.

**Status (2026-12-29):** steps 01 and 02 run on beauty against release
`2026.12.01` through `omnipath.client`. They describe the release only; no
dataset is matched yet. Their notebooks, settings and results are not
committed yet. The next steps are in
[`docs/analysis_plan.md`](docs/analysis_plan.md), the decisions in
[`docs/decision_log.md`](docs/decision_log.md).

## Steps

| Step | Notebook | Writes to `data/derived/bio-benchmark/` |
|---|---|---|
| 01 | `01_database_content.Rmd`: entities, chemicals, identifiers, relations | `release_identity.json`, `entity_types.tsv`, `chemical_summary.tsv`, `chemical_resources.tsv`, `identifiers.tsv`, `relation_matrix.tsv` |
| 02 | `02_entity_context.Rmd`: the context each entity type carries, its sources and its terms | `context_by_type.tsv`, `context_chemicals.tsv`, `kinds_per_chemical.tsv`, `context_by_resource.tsv`, `context_hmdb_status.tsv`, `context_terms.tsv`, `pathway_sources.tsv`, `pathway_templates.tsv`, `metabolites_without_context.tsv`, `relation_qualifiers.tsv` |

The two steps do not depend on each other. Chemical class, structural
specificity and metabolic domain are computed in `analyses/database-content/`
(release `2026.11.27`) and not repeated here.

## Settings

- `config/config.yml`: release, its sha256, DuckDB settings.
- `config/context_rules.tsv`: which partner of an entity counts as which
  context kind. Change this table to change what is counted.
- `config/biospecimens.tsv`: the UBERON terms counted as biospecimen and
  not as tissue.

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

On beauty, from the repository root:

```sh
export OMNIPATH_DATA_ROOT=/scratch/instances/metsig1/data-2026.11.19
export R_LIBS=$HOME/dev/metabo-usecases-main/.Rlib   # has omnipath.client
nix-shell -p pandoc --run "Rscript analyses/bio-benchmark/run_analysis.R"
```

Reports and figures go to `analyses/bio-benchmark/output/` (gitignored).
