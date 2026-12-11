# Figure style

Rules for every figure and table of the manuscript. Copied from the
saezverse repository (saezlab/saezverse), where they are spread over the
figures specification and the iteration notes:

- `specifications/omnipath-metabo-figures/specs/001-figures-pipeline/spec.md`
  (commit `29584bc`): requirements FR-016 to FR-024, SC-008 and the
  clarification sessions.
- `plans/omnipath-metabo-figure-iterations.md` (commit `70ca50c`): review
  notes on the first builds.

The style module of the package implements them; figure scripts use it and
do not set their own sizes, fonts or colours. If a rule here and the
saezverse sources differ, the saezverse sources win; update this file.

## Size and type

| Rule | Value | In the package |
|---|---|---|
| Figure width | 89 mm (single column) or 180 mm (double column), at most | `panel_widths_mm()` |
| Typeface | sans-serif, Arial/Helvetica-compatible (preferred: Helvetica Neue LT Std Condensed) | `theme_bw_metabo()` |
| Axis labels, panel titles, legend text, body text | at least 6 pt | `font_sizes()` |
| Tick labels | at least 5 pt | `font_sizes()` |
| Check | the build fails if text is below these sizes at print width | `readability_check()` |

Text drawn with `geom_text()`/`geom_label()` takes its size in mm:
6 pt = 6 / `ggplot2::.pt` ≈ 2.1 mm. Use this as the floor for labels in a
plot.

## Theme and layout

- `theme_bw` with few or no grid lines (`theme_bw_metabo()`); no minor grid.
- Panel labels are capital letters (A, B, C), bold.
- Axis widths, label sizes and bar widths are the same in every panel;
  panels that share a y variable share its limits.
- Composites are assembled by script (patchwork), never in a GUI editor.
- Panels of a composite start on a shared baseline grid: every row of
  panels starts at the same height. Panel width follows the number of
  items (a 3-bar plot is narrow, a 15-bar plot wide); up to three panels
  per row; a crowded panel may span two rows.
- Each panel is also saved on its own, with its plotted values in
  `source_data/` (see `AGENTS.md`).

## Colour

- **Lead palette**, in this order (`palette_lead()`):
  `#006384` teal, `#9F0162` magenta, `#FEAF16` amber, `#BBCC33` lime,
  `#EA6572` coral, `#009E73` green, `#99DDFF` sky, `#D03293` pink,
  `#BEBEBE` grey. For N ≤ 8 categories take the first N in order.
- **Grey `#BEBEBE` means "none / unknown / NA"** and is used for that role
  whenever one category is null-like. If a plot needs only one colour, it
  is this grey.
- Beyond the lead palette: the `rwth` palette (`palette_rwth()`); no other
  ad-hoc palettes.
- At most 10–12 distinct colours in one legend; group small categories
  into "Other" or use an ordered scale instead.
- A category (a resource, an interaction type) has the same colour in
  every figure: mappings are registered once (`register_category_colours()`,
  `category_colour()`).
- Palette files from saezlab/graphics are copied into
  `inst/extdata/palettes/` (sources in `SOURCES.md` there).

## Text in figures and tables

- Resource names with their proper spelling, not lowercase slugs: ChEMBL,
  SwissLipids, PubChem, UniProt, MetaNetX, SMILES, CV term.
- Tick labels and facet labels capitalised; every axis has a title.
- Tables: booktabs rules, alternating grey and white rows, sans-serif
  font, captions above the table at body size; the total row in bold with
  a rule above it.

## Exceptions

An exception to these rules is written as a comment in the script that
makes it, with the reason.
