# dataset-knowledge

Which chemical classes of the published datasets does OmniPath Metabo hold, and
what does it know about the compounds?

**Status (2026-12-30): draft, builds.** The choice of panels for the
main version is provisional (decision D12), so the figure has no number in
`manuscript.yaml`; `rebuild.R` builds it after the numbered ones. `classes` and `class-composition` use the ClassyFire
classes of Giné et al. 2026, a source that is **open to change** (decision D9 in
`analyses/bio-benchmark/docs/decision_log.md`).

## Panels

Each plot is saved on its own in `out/` (PDF, PNG, SVG) with its values in
`source_data/`. There are two composites:

- `out/dataset-knowledge.*`: the main version with few panels (180 x 212 mm, `caption.tex`).
- `out/dataset-knowledge-full.*`: all panels considered for it (180 x 230 mm, `caption-full.tex`).

| Main | Full | File | Shows | Input (`data/derived/bio-benchmark/`) |
|---|---|---|---|---|
| A | A | `classes` | coverage per chemical superclass | `class_coverage.tsv` |
| - | B | `class-composition` | superclasses of the compounds found and not found | `class_by_set.tsv` |
| C | C | `knowledge-kinds` | one group of columns per dataset: share of the matched compounds with each kind (numbers of compounds in the source data) | `knowledge_by_kind.tsv`, `knowledge_per_compound.tsv` |
| D | D | `protein-links` | types of links to proteins and genes | `protein_link_types.tsv` |
| B | E | `resources-per-compound` | how many resources contain a compound | `resources_per_compound.tsv`, `resources_summary.tsv` |
| - | F | `entries` | entries per matched compound; the separate plot adds lactic acid as an example | `entries_per_compound.tsv`, `entries_example.tsv` |
| - | - | `entry-reasons` | why a compound has several entries | `entries_reasons.tsv` |
| - | - | `links-per-compound` | number of links per compound and kind, median and quartiles | `knowledge_partners.tsv` |
| - | - | `knowledge-areas` | which diseases, tissues and pathways, among the compounds that have such a link | `knowledge_areas.tsv` |

`selection.yaml` holds the number of superclasses and areas and the smallest number of
compounds shown. The agreement on organism, biospecimen and tissue (step 08) is
not drawn; its results are in `context_agreement.tsv`.

## Run

```bash
Rscript -e 'pkgload::load_all(".", export_all = FALSE, quiet = TRUE); source("figures/dataset-knowledge/build.R")'
```

No database is needed. The captioned PDFs need `xelatex` with the class
`standalone` (`shell.nix`); without it those files are skipped with a message.
Where the Helvetica fonts are missing (beauty), labels fall back to another
font; build the final PDFs where they are installed.

## Changes since the preprint

New figure; the first preprint has no comparison with published datasets.
