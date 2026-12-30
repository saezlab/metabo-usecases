# dataset-coverage

How much of the published compound collections does OmniPath Metabo hold, and
which species and studies are missing?

**Status (2026-12-30): draft, builds.** The choice of panels for the
main version is provisional (decision D12), so the figure has no number in
`manuscript.yaml`; `rebuild.R` builds it after the numbered ones.

## Panels

Each plot is saved on its own in `out/` (PDF, PNG, SVG) with its values in
`source_data/`. There are two composites:

- `out/dataset-coverage.*`: the main version with few panels (180 x 152 mm, `caption.tex`).
- `out/dataset-coverage-full.*`: all panels considered for it (180 x 228 mm, `caption-full.tex`).

| Main | Full | File | Shows | Input (`data/derived/bio-benchmark/`) |
|---|---|---|---|---|
| A | A | `coverage` | share of each dataset in OmniPath Metabo, by level of the match | `match_levels.tsv` |
| - | B | `origin` | coverage by the organisms that the dataset names; none are looked up elsewhere | `coverage_by_origin.tsv` |
| B | C | `studies` | every Metabolomics Workbench study and MassBank Human dataset as one column: found, not found, name only | `coverage_by_study.tsv` |
| - | D | `species` | coverage per LOTUS species, and of each organism group as a whole | `coverage_by_term.tsv` |
| C | E | `overlap` | UpSet plot of the compounds that the datasets share | `dataset_overlap.tsv` |
| - | - | `terms` | lollipops: phyla, largest species, sample types and evidence on one axis | `coverage_by_term.tsv` |
| - | - | `usable-names` | names of Workbench and MoTrPAC that lead to a structure | `coverage_usable_names.tsv` |

`selection.yaml` holds the labelled species, the number of combinations and
lollipops, and the smallest number of compounds shown. Workbench and MoTrPAC are not in
`coverage`, `origin` and `overlap`: their structures come from RefMet, which is in OmniPath
Metabo.

## Run

```bash
Rscript -e 'pkgload::load_all(".", export_all = FALSE, quiet = TRUE); source("figures/dataset-coverage/build.R")'
```

No database is needed. The captioned PDFs need `xelatex` with the class
`standalone` (`shell.nix`); without it those files are skipped with a message.
Where the Helvetica fonts are missing (beauty), labels fall back to another
font; build the final PDFs where they are installed.

## Changes since the preprint

New figure; the first preprint has no comparison with published datasets.
