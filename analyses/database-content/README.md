# database-content

What the OmniPath Metabo release contains, computed from the Parquet
release for the database-content figure (`figures/database-content/`):
resources, entity types, relation classes, and the three chemical
groupings the figure uses (chemical class, structural specificity,
metabolic domain). The release does not carry these groupings, so the
analysis computes them with the rules of the Postgres build, cited in each
notebook.

**Status (2026-12-04):** steps 01–04 run on beauty against release
`2026.11.27` through `omnipath.client` (monorepo `4fb3624a1`), in about
1.5 minutes. The figure's own panels (records per resource, overlaps,
participant × interaction matrix, coverage profile) are not ported yet,
and `figures/database-content/build.R` still reads dev5.

Open decisions:

- **Structural specificity:** 20,044 chemicals carry SMILES of different
  levels; they get the level `mixed`, which the old build did not have
  (step 03). Keep it, or use the least specific level?
- **Metabolic domain:** with the build's keyword rule, 68 % of all chemicals
  and about 76 % of the metabolites stay `other`; `cofactor_vitamin` has 59
  chemicals (step 04). Use it as it is, improve the rule (and report it to
  the build team), or leave the domain out of the figure?

## Steps

| Step | Notebook | Writes to `data/derived/database-content/` |
|---|---|---|
| 01 | `01_release.Rmd`: opens the release, checks its identity, lists tables, resources, entity types, relation classes | `release_identity.json`, `resources.tsv`, `entity_types.tsv`, `relation_classes.tsv` |
| 02 | `02_chemical_class.Rmd`: drug, food, lipid, metabolite by contributing resource | `chemical_class.parquet`, `chemical_class_counts.tsv` |
| 03 | `03_structural_specificity.Rmd`: specificity level from the SMILES | `structural_specificity.parquet`, `structural_specificity_counts.tsv` |
| 04 | `04_metabolic_domain.Rmd`: lipid, nucleotide, amino acid, carbohydrate, cofactor/vitamin | `metabolic_domain.parquet`, `metabolic_domain_counts.tsv` |

The `.parquet` files hold one row per chemical entity (`entity_n` of this
release) and are not in git (about 15 MB each); the counts and the release
identity are.

## Inputs

- OmniPath Metabo release `2026.11.27` (`docs/DB_ACCESS.md`); data root
  from the environment variable `OMNIPATH_DATA_ROOT`.
- `config/config.yml`: release, its sha256, DuckDB memory limit and spill
  directory.

## Run

On beauty, from the repository root:

```sh
export OMNIPATH_DATA_ROOT=/scratch/instances/metsig1/data-2026.11.19
export R_LIBS=$PWD/.Rlib          # omnipath.client and the other packages
nix-shell -p pandoc --run "Rscript analyses/database-content/run_analysis.R"
```

Reports go to `analyses/database-content/output/` (gitignored).
