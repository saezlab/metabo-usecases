# dataset-coverage-extended

How much of the published datasets does OmniPath Metabo hold? The figure
`dataset-coverage` with CMNPD added and the panel on single studies removed.

**Status (2027-01-01): draft, builds.** The older figure stays in
`figures/dataset-coverage/`. No number in `manuscript.yaml` yet.

## Panels

Each plot is saved on its own in `out/` (PDF, PNG, SVG) with its values in
`source_data/`. Main figure: `out/dataset-coverage-extended.*` (180 x 226 mm for
six datasets); supplementary figure: `out/dataset-coverage-extended-supplement.*`.
Inputs are in `data/derived/bio-benchmark-extended/`. The datasets are those listed
as `figure_datasets` in `analyses/bio-benchmark-extended/config/config.yml`; sizes
and rows of the plots follow that list.

| Panel | File | Shows | Input |
|---|---|---|---|
| A | `coverage` | share of each dataset in OmniPath Metabo, by level of the match | `match_levels.tsv` |
| B | `origin` | coverage by the organisms that the dataset names; none are looked up elsewhere | `origin_coverage.tsv` |
| C | `species` | coverage per species of LOTUS | `../bio-benchmark/coverage_by_term.tsv` |
| D | `overlap` | compounds that only one dataset has, and the largest shared combinations | `dataset_overlap.tsv` |
| Supplement | `overlap-number` | coverage by the number of datasets that share a compound | `overlap_by_number.tsv` |

`selection.yaml` holds the labelled species and what is shown. The reasons are
in `analyses/bio-benchmark-extended/docs/decision_log.md` (X14 to X33).

## Changes against `dataset-coverage`

- CMNPD (marine natural products) is added; GNPS Synthesis, the control, is out.
- The panel with one column per study is removed (X17; the log says how to
  bring it back).
- B: marine organisms (CMNPD) are a group of their own.
- D: one column per dataset for what only it has (X24).

What each plot asks, shows and explains, and how to change its sources:
`analyses/bio-benchmark-extended/docs/figures.md`.

## Run

```bash
Rscript -e 'pkgload::load_all(".", export_all = FALSE, quiet = TRUE); source("figures/dataset-coverage-extended/build.R")'
```

No database is needed. The captioned PDFs need `xelatex` with the class
`standalone` (`shell.nix`); without it those files are skipped with a message.

## Changes since the preprint

New figure; the first preprint has no comparison with published datasets.
