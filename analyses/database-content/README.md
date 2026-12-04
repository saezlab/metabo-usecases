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

Decisions (2026-12-04):

- **Structural specificity:** chemicals whose SMILES disagree (20,044, mostly
  BindingDB or ChEMBL stereo variants merged into a compound the other
  resources describe without stereo, e.g. ibuprofen) keep the level
  `mixed` (step 03). The old build kept the alphabetically last SMILES,
  which made their level arbitrary.
- **Chemical class and metabolic domain:** used as the Postgres build
  defines them today (step 02, 04). Most "metabolites" without a domain
  come from BindingDB (on the rule's metabolite list) and from the default
  class for unclassified chemicals (e.g. BRENDA ligands). Whether the
  build's rule changes is open with the build team; if it does, rerun the
  analysis. The rules are not changed here.

Open: SMILES with the ChemAxon flag `|r|` (relative or racemic stereo)
count as stereospecific, as in the old build.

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
