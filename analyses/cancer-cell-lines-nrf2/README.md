# cancer-cell-lines-nrf2

Does NRF2 activation (KEAP1 loss of function or NFE2L2 gain of function)
change the metabolome of cancer cell lines, and which of the changed
metabolites does OmniPath Metabo connect to NRF2? Data: the metabolomics of
Shorthouse et al. (2022), a reanalysis of the 180 cancer cell lines of
Cherkaoui et al. (2022) (173 lines in their final data set), with genotypes from
DepMap 24Q4. A sequence of R Markdown steps, each readable on its own;
the plan is in `docs/IMPLEMENTATION_PLAN.md` (Phase 4).

The exploratory analysis of the same data stays in
`analyses/cancer-cell-lines/`.

**Status (2026-12-04):** steps 01–03 run (on beauty, about 5 s each).
Next: genotypes and NRF2 group (04), QC and sample selection
(checkpoint for the maintainer).

**Licence note.** The batch labels of the injections come from the
GitHub repository of Shorthouse et al.
(<https://github.com/shorthouse-mrc/CellLine_Metabolomics>), which has no
licence. The maintainer decided (2026-12-04) to use them and to note this;
the files stay local and are not committed
(`data/raw/cancer-cell-lines/README.md`).

## Steps

| Step | Notebook | Writes to `data/derived/cancer-cell-lines-nrf2/` |
|---|---|---|
| 01 | `01_import.Rmd`: reads EV1–EV3 unchanged; one row per injection and per ion, candidate annotations, intensity matrix | `01_injections.tsv`, `01_ions.tsv`, `01_ion_annotations.tsv`, `01_intensities.rds` (not in git) |
| 02 | `02_cell_lines.Rmd`: Cellosaurus accession per line (EV1 RRID, EV1 name, or by hand), tissue of Shorthouse et al., DepMap model, lung histology | `02_cell_lines.tsv` (not in git: carries the authors' tissue labels) |
| 03 | `03_batch.Rmd`: batch, sub-batch, biological and technical replicate and plate per injection; lines in several batches; variance explained by batch in MDA-MB-231 | `03_injection_samples.tsv` (not in git: the authors' labels) |

## Inputs

- `data/raw/cancer-cell-lines/msb202211006-sup-000{2,3,4}-datasetev{1,2,3}.xlsx`
  (Shorthouse et al. 2022, Datasets EV1–EV3)
- `data/raw/cancer-cell-lines/shorthouse_github/Cellline_mappings_shorthouse.csv`
  (tissue and batch per injection; local only, no licence)
- `data/raw/cancer-cell-lines/cellosaurus.txt` (Cellosaurus 53.0, local only)
- `data/raw/cancer-cell-lines/depmap_24Q4/` (DepMap 24Q4 Public, local only)
- `config/config.yml`: paths, file names, the two accessions assigned by hand

## Run

From the repository root (on beauty: inside `nix-shell -p pandoc`, with
`R_LIBS=$PWD/.Rlib`):

```sh
Rscript analyses/cancer-cell-lines-nrf2/run_pipeline.R          # all steps
Rscript analyses/cancer-cell-lines-nrf2/run_pipeline.R 01       # one step
```

Reports go to `analyses/cancer-cell-lines-nrf2/output/` (gitignored).

Statements quoted from the two papers and used by the notebooks:
`docs/literature_statements.md`.
