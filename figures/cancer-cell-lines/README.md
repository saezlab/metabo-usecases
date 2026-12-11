# cancer-cell-lines

Figure of the cancer cell lines use case: lung cancer lines with NRF2
pathway alterations against other lung lines, in the metabolomics data of
Shorthouse et al. / Cherkaoui et al. 2022.

**Status (2026-12-11):** draft. `build.R` runs (locally with
`pkgload::load_all(".")`; SVG only where `svglite` is installed). Five
panels in the style of `docs/FIGURE_STYLE.md` (lead palette, text at least
6 pt, 180 × 245 mm); caption in `caption.tex`. Provenance sidecar and the
number in `manuscript.yaml` are still open; `manuscript.yaml` lists the
figure as `null`, so `rebuild.R` skips it.

## Panels

Each panel is saved on its own in `out/` (PDF, SVG, PNG preview) and with
its plotted values in `source_data/`; `out/cancer-cell-lines.*` is the
composite (patchwork, as in `figures/database-content/`).

| Panel | File | Shows | Input |
|---|---|---|---|
| A | `identifiers` | identifiers per ion: published (HMDB, KEGG) and added by OmniPath Metabo (InChIKey, ChEBI, KEGG), as UpSet bars | `08_ion_candidates.tsv` |
| B | `volcano` | log2 fold change and adjusted p-value per ion; changed ions coloured, ions reached by CollecTRI targets and the four largest fold changes labelled (`*`: ambiguous ion) | `10_nrf2_results.tsv`, `11_changed_ions.tsv`, `12_nrf2_ion_links.tsv` |
| C | `targets-to-ions` | NFE2L2 targets (CollecTRI bold and solid; CollecTRI2 additions plain and dashed) that reach a changed ion through a reaction | `11_changed_ions.tsv`, `12_nrf2_ion_links.tsv` |
| D | `ora` | pathway sets (KEGG, Reactome, WikiPathways) over-represented among changed ions, and the glutathione and NRF2 sets of the config | `13_metsigdb_ora.tsv` |
| E | `knowledge-bars` | relations in the release per changed ion (log scale) and their share per category of partner; NRF2-linked ions on top | `14_ion_knowledge.tsv` |
| – | `knowledge` | the same as a heatmap per kind of partner; saved on its own, not in the composite | `14_ion_knowledge.tsv` |

## Inputs

`data/derived/cancer-cell-lines-nrf2/`, written by
`analyses/cancer-cell-lines-nrf2/` (steps 08, 10–14). The figure
draws only; all counting and decisions are in the analysis.

## Run

```bash
Rscript -e 'pkgload::load_all(".", export_all = FALSE, quiet = TRUE); source("figures/cancer-cell-lines/build.R")'
```

## Changes since the preprint

The preprint figure (tag `preprint_v0`: KRAS/EGFR volcanos, azelate
evidence, COSMOS PKN panels) came from the exploratory
`analyses/cancer-cell-lines/` and was removed in the 2026-11 cleanup
(`RESTRUCTURING.md`). This figure replaces it with the NRF2 comparison of
`analyses/cancer-cell-lines-nrf2/`: a different contrast (NRF2 instead of
KRAS/EGFR), lung lines only, one value per cell line with batch and STK11
as covariates, and the link to NRF2 targets through OmniPath Metabo
release 2026.11.27 instead of the COSMOS PKN. The preprint's azelate panels
(prior knowledge on one metabolite) become panel E (prior knowledge on all
changed ions), and MetSigDB over-representation (panel D) is new.
