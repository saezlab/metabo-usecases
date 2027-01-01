# bio-benchmark-extended: raw data

Datasets that `analyses/bio-benchmark-extended/` adds to the benchmark. Files
are kept as downloaded and not committed. Versions, URLs and checksums are in
`analyses/bio-benchmark-extended/config/datasets.yml`; every run checks them.

**Status (2027-01-02):** all complete.

| Folder | Source | Licence | How to get it |
|---|---|---|---|
| `mite/` | <https://github.com/mite-standard/mite_data>, release 1.33 | CC0 1.0 | `fetch` |
| `transformations/` | <https://zenodo.org/records/19150892> | CC BY 4.0 | `fetch` |
| `mibig/` | <https://dl.secondarymetabolites.org/mibig/>, 5.0 | CC BY 4.0 | `fetch`; `ncbi_lineage.tsv` with `lineage` (NCBI Taxonomy, 2027-01-01) |
| `cmnpd/` | <https://docs.cmnpd.org/downloads>, 1.0 | CC BY-NC-SA 4.0 | `fetch` |
| `brainatlas/` | <https://doi.org/10.1038/s41467-021-26310-y>, supplementary file 5 | CC BY 4.0 | `fetch` |
| `coma/` | <https://coma.metabolomics.fgu.cas.cz/download> | CC BY 4.0 (article) | `fetch`; the site may update the file, then the checksum fails |
| `coconut/` | <https://coconut.naturalproducts.net/download>, January 2027 | CC0 1.0 | `fetch` |
| `unii/` | <https://precision.fda.gov/uniisearch/archive>, 4 August 2026 | not stated in the file | `fetch`; the URL gives the latest file, then the checksum fails |
| `pdbligands/` | <https://www.wwpdb.org/data/ccd>, 26 December 2026 | CC0 1.0 | `fetch`; updated weekly, then the checksum fails |
| `chembl/` | <https://ftp.ebi.ac.uk/pub/databases/chembl/ChEMBLdb/releases/chembl_36/>, `chembl_36_chemreps.txt.gz` | CC BY-SA 3.0 | by hand; not a dataset: shows what OP leaves out of ChEMBL (step 06) |

`fetch` and `lineage` are commands of `prepare_new_datasets.py`.
