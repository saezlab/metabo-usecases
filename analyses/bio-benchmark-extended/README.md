# bio-benchmark-extended

More datasets and a split by biological context for the comparison of
OmniPath Metabo (OP) with published datasets. It builds on
`analyses/bio-benchmark/` and is **kept apart from it**: nothing here writes to
that analysis, its results, or the figures `dataset-coverage` and
`dataset-knowledge`.

**Status (2027-01-02):** all steps and the map of chemical space run on beauty against
release `2026.12.01`. The settings X46 to X48 are proposed. Steps 04 and 05 and the map
count the compounds of step 06 and feed the figures
`dataset-coverage-extended`, `dataset-knowledge-extended` and `chemical-space`.
Not reviewed: `config/context_map.tsv`, `config/biosystem_groups.tsv`. The plan is in
[`docs/analysis_plan.md`](docs/analysis_plan.md), changes and decisions in
[`docs/decision_log.md`](docs/decision_log.md). Every plot, and how to change its
sources, is described in [`docs/figures.md`](docs/figures.md). Why many compounds are
not found is in [`docs/matching_report.md`](docs/matching_report.md).

## Steps

| Step | Script | Writes to `data/derived/bio-benchmark-extended/` |
|---|---|---|
| 0 | `prepare_new_datasets.py`: the nine added datasets as uniform tables | (only `build/`) |
| 01 | `01_structure_coverage.Rmd`: all 17 datasets by category | `translation.tsv`, `match_levels.tsv`, `match_coverage.tsv`, `only_here.tsv`, `release_identity.json` |
| 02 | `02_context_by_category.Rmd`: organism, sample type, tissue | `context_by_category.tsv` |
| 03 | `03_reactions.Rmd`: substrate and product pairs | `reaction_pairs.tsv`, `reaction_baseline.tsv` |
| 04 | `04_origins_overlap.Rmd`: level of the match, organisms, species, overlap | `compound_levels.tsv`, `origin_coverage.tsv`, `species_coverage.tsv`, `dataset_overlap.tsv`, `overlap_by_number.tsv` |
| 05 | `05_classes_and_knowledge.Rmd`: classes and knowledge of the shared compounds | `class_coverage.tsv`, `knowledge_by_kind.tsv`, `protein_link_types.tsv`, `resources_per_compound.tsv`, `entries_per_compound.tsv` |
| forms | `normalise_structures.py forms`, `controls`: the compound behind every structure, on both sides | (only `build/`) |
| 06 | `06_extended_matching.Rmd`: matching in levels, reasons for misses, how widely a compound is reported. Runs before 04 and 05 | `matching_*.tsv`; in `build/`: `compounds.parquet`, `members.parquet` |
| map | `map_chemical_space.py`: all compounds of OP and the datasets as a tree and a UMAP, the distance of the missing ones, and names for the areas | `space_*` |
| test | `chemical_space.py`: the first test, with a sample of OP; the map step uses two of its functions | `distance_to_op.tsv` |

Steps 01 to 03 cover all 17 datasets; COCONUT, the FDA registry and the PDB small
molecules were added last. Steps 04 to 06 and the map use the nine datasets of the
figures, `figure_datasets` in `config/config.yml`.

Steps 01 and 02 stop if the datasets of the first benchmark do not give exactly its
results. Steps 04 and 05 count compounds instead of first InChIKey blocks, and stop if
the results differ by more than that explains.

## Change the datasets

1. Edit `figure_datasets` in `config/config.yml`: id, name in the plots, the
   organisms that the dataset states, and its group of sources. A dataset that is not one of the 17 first
   needs a reader and an entry in `config/datasets.yml` and `config/categories.tsv`,
   and a run of step 01.
2. Run `normalise_structures.py forms` (two minutes) and steps 06, 04 and 05 (seconds), then build `dataset-coverage-extended` and
   `dataset-knowledge-extended`.
3. Run the map again, all steps (about 25 minutes on beauty), and build `chemical-space`.
   Until then its plots do not fit the list, and the build stops or shows the old set.
4. Check the captions: they describe the plots, and name a dataset only where its
   organisms are explained.

Limits: the plot of species and the UMAP by organism use LOTUS, the only dataset
that names many species. Chemical classes exist for compounds in the table of Giné
et al. (D9). With more than nine datasets the columns and the overlap get crowded.

## What is shared with `analyses/bio-benchmark`

Read, never changed: its R functions (`R/release.R`, `R/datasets.R`), the rule
from structure to InChIKey (`prepare_datasets.py`), the release, the context
rules, its context map, and its tables in `build/bio-benchmark/`.
`create_match_table()` in `R/setup.R` repeats the matching of its step 05, which
is written inside that notebook.

## Run

From the repository root. Raw files go to `data/raw/bio-benchmark-extended/`.
Reading `.xlsx` needs `openpyxl`, added for the run only:

```sh
alias prepare='uv run --project python --with openpyxl python analyses/bio-benchmark-extended/prepare_new_datasets.py'
prepare fetch
prepare lineage     # taxonomy of MIBiG, from NCBI
prepare convert
```

On beauty, with the tables of both analyses in `build/`:

```sh
nix-shell -p pandoc --run 'Rscript analyses/bio-benchmark-extended/run_analysis.R'
```

Before step 06, in the environment of the map (below):

```sh
python analyses/bio-benchmark-extended/normalise_structures.py forms --jobs 36
python analyses/bio-benchmark-extended/normalise_structures.py controls
```

The map has its own environment, because TMAP has no build for Python above 3.10:

```sh
uv venv --python 3.10 ~/dev/envs/chemical-space && . ~/dev/envs/chemical-space/bin/activate
uv pip install umap-learn==0.6.1 tmap-viz==1.0.16 rdkit==2026.9.2 pandas pyarrow duckdb pyyaml matplotlib
map() { python analyses/bio-benchmark-extended/map_chemical_space.py "$@"; }
map prepare --jobs 28                                   # needs step 06; about 30 GB of memory
map tree & map umap --jobs 20 & wait
map distance --jobs 20                                  # before export; not used by a figure
map describe                                            # needs the classes of Giné et al.
map export
```

UMAP runs in parallel, so a new run gives a slightly different map. The exported
tables belong to one run.
