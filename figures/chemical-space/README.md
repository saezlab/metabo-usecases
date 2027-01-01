# chemical-space

Which parts of chemical space does OmniPath Metabo (OP) cover, and where are the
compounds of the published datasets that it lacks? After figures 5 and 6 of the
DreaMS paper (doi:10.1038/s41587-025-02663-3), with compounds placed by their
structure instead of spectra.

**Status (2027-01-02): draft, builds** with nine datasets, counted per compound (X50, X51). No number in `manuscript.yaml` yet.

## Panels

Each plot is saved on its own in `out/` (PDF, PNG, SVG). Main figure:
`out/chemical-space.*` (180 x 276 mm). Supplementary figures:
`out/chemical-space-supplement-datasets.*` (180 x 225 mm for nine datasets) and
`out/chemical-space-supplement-views.*` (180 x 202 mm). Inputs are in `data/derived/bio-benchmark-extended/`. The
datasets are those of the last run of `map_chemical_space.py`.

| Panel | File | Shows | Input |
|---|---|---|---|
| A | `tree` | all compounds as a tree map, with the share that OP has and the names of the areas | `space_tree_1400.tsv.gz`, `space_labels.tsv` |
| B | `landscape-datasets` | UMAP as a landscape; height: mean number of published datasets | `space_umap_110.tsv.gz`, `space_labels.tsv` |
| C, D | `umap-superclass`, `umap-origin` | the same UMAP by chemical superclass and by organism | `space_umap_descriptors.tsv.gz` |
| Supplement, datasets | `tree-datasets` | the tree for each dataset | `space_tree_1400.tsv.gz` |
| Supplement, views A | `umap` | the UMAP, flat, with the names of the areas | `space_umap_700.tsv.gz`, `space_labels.tsv` |
| Supplement, views B | `umap-source` | the UMAP by kind of database | `space_umap_descriptors.tsv.gz` |
| Supplement, views C | `landscape-resources` | height is the mean number of OP resources | `space_umap_110.tsv.gz` |

The maps have no files in `source_data/`: their values are the large tables named
above. The reasons are in `analyses/bio-benchmark-extended/docs/decision_log.md`.

## Reading the maps

- All maps use one colour scale: the share of the dataset compounds of a cell
  that OP has; grey where only OP has compounds. An earlier version coloured a
  cell by its rarest kind of compound, which made half-covered areas look empty.
- Only the height of the landscape shows an amount; the maps show where
  compounds are, not how many.
- Positions come from `map_chemical_space.py`. UMAP runs in parallel, so a new
  run gives a slightly different map.
- What puts compounds next to each other is shared substructures, nothing else.
  The names, classes, databases and organisms describe the areas afterwards.
- A name stands at the densest part of the largest area in which a class is the
  most frequent one. Only classes that make up at least 40% of the classified
  compounds of their area are named (`space_labels.tsv` has all, with the shares).
- Lipids that differ only in the position of a double bond can still fall on
  one point.

What each plot asks, shows and explains, and how to change its sources:
`analyses/bio-benchmark-extended/docs/figures.md`.

## Run

```bash
Rscript -e 'pkgload::load_all(".", export_all = FALSE, quiet = TRUE); source("figures/chemical-space/build.R")'
```

No database is needed. The captioned PDFs need `xelatex` with the class
`standalone` (`shell.nix`); without it those files are skipped with a message.

## Changes since the preprint

New figure.
