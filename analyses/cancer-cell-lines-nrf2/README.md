# cancer-cell-lines-nrf2

Does NRF2 activation (KEAP1 loss of function or NFE2L2 gain of function)
change the metabolome of cancer cell lines, and which of the changed
metabolites does OmniPath Metabo connect to NRF2? Data: the metabolomics of
Shorthouse et al. (2022) for 180 cancer cell lines, with genotypes from
DepMap 24Q4. A sequence of R Markdown steps, each readable on its own;
the plan is in `docs/IMPLEMENTATION_PLAN.md` (Phase 4).

The exploratory analysis of the same data stays in
`analyses/cancer-cell-lines/`.

**Status (2026-12-04):** step 01 runs (on beauty, about 5 s). Next: sample
metadata (incl. batch), QC, sample selection (checkpoint for the
maintainer).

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

## Inputs

- `data/raw/cancer-cell-lines/msb202211006-sup-000{2,3,4}-datasetev{1,2,3}.xlsx`
  (Shorthouse et al. 2022, Datasets EV1–EV3)
- `config/config.yml`: paths and file names

## Run

From the repository root (on beauty: inside `nix-shell -p pandoc`, with
`R_LIBS=$PWD/.Rlib`):

```sh
Rscript analyses/cancer-cell-lines-nrf2/run_pipeline.R          # all steps
Rscript analyses/cancer-cell-lines-nrf2/run_pipeline.R 01       # one step
```

Reports go to `analyses/cancer-cell-lines-nrf2/output/` (gitignored).
