# bio-benchmark: raw data

Published datasets that `analyses/bio-benchmark/` matches to OmniPath Metabo.
Files are kept as downloaded. None is committed: they are large, and some have
no licence or one that does not allow it. Versions, URLs and checksums are in
`analyses/bio-benchmark/config/datasets.yml`, and every run checks them.

**Status (2026-12-30):** all complete.

| Folder | Source | Licence | How to get it |
|---|---|---|---|
| `lotus/` | <https://zenodo.org/records/19360665> | CC BY 4.0 | `fetch` |
| `bloodexposome/` | <https://zenodo.org/records/8146024> | CC BY 4.0 | `fetch` |
| `msnlib/` | <https://zenodo.org/records/23494858> | CC BY 4.0 | `fetch` |
| `massspecgym/` | <https://huggingface.co/datasets/roman-bushuiev/MassSpecGym> | MIT | `fetch` |
| `gnpssynthesis/` | <https://external.gnps2.org/processed_gnps_library/> | not stated | `fetch` |
| `motrpac/` | <https://github.com/MoTrPAC/MotrpacRatTraining6moData> | CC BY 4.0 | `fetch` |
| `refmet/` | <https://www.metabolomicsworkbench.org/databases/refmet/> | not stated | `fetch`; the table grows, so a new download fails the checksum |
| `gine2026/` | <https://zenodo.org/records/24780280> (ClassyFire classes, step 07) | CC BY 4.0 | `fetch` |
| `massbankhuman/` | <https://github.com/Shin-MassBank/MassBank-Human>, commit `34f740e` | CC BY-NC-SA 4.0 | by hand: folder `mzTab-M`, one subfolder `HSA*` per dataset |
| `workbench/` | <https://www.metabolomicsworkbench.org/rest/> | per study | by hand, see below |

`fetch` is `prepare_datasets.py fetch` in `analyses/bio-benchmark/`.

**Workbench.** `lists/species.json` and `lists/source.json` are
`study/study_id/ST/species` and `.../source`. `studies/<id>_metabolites.json`
is `study/study_id/<id>/metabolites`, for the 3,611 studies that name
metabolites (`number_of_metabolites.json` there is an overview and is not read). Fetched 2026-11-14 to 2026-11-17 by
`saezlab/feature_focused_processing`.
