# dataset-knowledge-extended

What does OmniPath Metabo know about the compounds it shares with the
published datasets? The figure `dataset-knowledge` with more datasets and the
extended matching.

**Status (2027-01-02): draft, builds** with nine datasets, counted per compound (X50, X51). The older figure stays in `figures/dataset-knowledge/`. The
classes come from Giné et al. 2026, a source that is open to change (D9).

## Panels

Each plot is saved on its own in `out/` (PDF, PNG, SVG) with its values in
`source_data/`. Main figure: `out/dataset-knowledge-extended.*` (180 x 257 mm for
nine datasets); supplementary figure: `out/dataset-knowledge-extended-supplement.*`.
Inputs are in `data/derived/bio-benchmark-extended/`. The datasets are those listed
as `figure_datasets` in `analyses/bio-benchmark-extended/config/config.yml`; sizes
and rows of the plots follow that list.

| Panel | File | Shows | Input |
|---|---|---|---|
| A | `classes` | coverage per chemical superclass | `class_coverage.tsv` |
| B | `resources-per-compound` | how many resources contain a compound | `resources_per_compound.tsv` |
| C | `knowledge-kinds` | share of the matched compounds with each kind of knowledge | `knowledge_by_kind.tsv` |
| D | `protein-links` | types of links to proteins and genes | `protein_link_types.tsv` |
| Supplement A | `class-composition` | superclasses of the compounds found and not found | `class_coverage.tsv` |
| Supplement B | `entries` | entries per matched compound | `entries_per_compound.tsv` |

The supplementary plots of `dataset-knowledge` (links per compound, areas,
reasons for several entries) are not repeated here.

What each plot asks, shows and explains, and how to change its sources:
`analyses/bio-benchmark-extended/docs/figures.md`.

## Run

```bash
Rscript -e 'pkgload::load_all(".", export_all = FALSE, quiet = TRUE); source("figures/dataset-knowledge-extended/build.R")'
```

No database is needed. The captioned PDFs need `xelatex` with the class
`standalone` (`shell.nix`); without it those files are skipped with a message.

## Changes since the preprint

New figure; the first preprint has no comparison with published datasets.
