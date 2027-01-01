# bio-benchmark-extended: raw data

Datasets that `analyses/bio-benchmark-extended/` adds to the benchmark. Files
are kept as downloaded and not committed. Versions, URLs and checksums are in
`analyses/bio-benchmark-extended/config/datasets.yml`; every run checks them.

**Status (2027-01-01):** all complete.

| Folder | Source | Licence | How to get it |
|---|---|---|---|
| `mite/` | <https://github.com/mite-standard/mite_data>, release 1.33 | CC0 1.0 | `fetch` |
| `transformations/` | <https://zenodo.org/records/19150892> | CC BY 4.0 | `fetch` |
| `mibig/` | <https://dl.secondarymetabolites.org/mibig/>, 5.0 | CC BY 4.0 | `fetch`; `ncbi_lineage.tsv` with `lineage` (NCBI Taxonomy, 2027-01-01) |
| `cmnpd/` | <https://docs.cmnpd.org/downloads>, 1.0 | CC BY-NC-SA 4.0 | `fetch` |
| `brainatlas/` | <https://doi.org/10.1038/s41467-021-26310-y>, supplementary file 5 | CC BY 4.0 | `fetch` |
| `coma/` | <https://coma.metabolomics.fgu.cas.cz/download> | CC BY 4.0 (article) | `fetch`; the site may update the file, then the checksum fails |

`fetch` and `lineage` are commands of `prepare_new_datasets.py`.
