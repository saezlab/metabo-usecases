# Decision log

Every design decision of the bio-benchmark, with date, rationale and where
the evidence is. Newest last. Sections refer to `analysis_plan.md`.

| # | Date | Decision | Rationale | Evidence |
|---|---|---|---|---|
| D1 | 2026-12-27 | All steps use release `2026.12.01`, pinned by sha256 | One fixed database for every number | `config/config.yml`, section 2 |
| D2 | 2026-12-27 | One result per dataset; datasets are never added together, and coverage is not judged by publication counts | The datasets overlap and test different parts of the database | Section 2 |
| D3 | 2026-12-29 | First set, matched by structure: MassBank Human, LOTUS, Blood Exposome, MSnLib, MassSpecGym, and GNPS Synthesis as control | Together they cover measured human metabolites, natural products, exposure and bioactive compounds. MassSpecGym is a standard benchmark, but 50% of its first blocks are also in MSnLib | Section 3.1 |
| D4 | 2026-12-29 | RDKit added to the Python environment | MassBank Human (InChI) and GNPS Synthesis (SMILES) give no InChIKey | `python/pyproject.toml`, section 4 |
| D5 | 2026-12-29 | The first InChIKey block is the main counting unit; full-key matches are given next to it | Full-key matches are a subset of first-block matches, and many datasets carry little stereochemistry | Section 5 |
| D6 | 2026-12-30 | MSnLib is counted from its published file (47,658 structures), not from the 133,473 first blocks of Giné et al. | Only the published file can be read and checked; the two counts give different coverage (24% and 11%) | Steps 03, 05 |
| D7 | 2026-12-30 | GNPS Synthesis is matched by the InChIKeys that its files give | They exist and agree with the SMILES in every case, so D4 matters for MassBank Human and MassSpecGym only | Step 04 |
| D8 | 2026-12-30 | MoTrPAC lipid names are brought into RefMet's notation before the lookup; labelled internal standards are left out | `PC(38:4)_lp_c` and `PC 38:4` are the same name; the rule adds 58 first blocks | `lipid_notation()` in `prepare_datasets.py` |
| D9 | 2026-12-30 | **Open to change:** the ClassyFire classes of step 07 come from the table of Giné et al. 2026 (Zenodo 24780280). OP-only compounds are also shown by source, with the unclassified share stated | It classifies 95% of the shared skeletons of LOTUS and MassBank Human, but 15% of OP. Organic compounds that it calls inorganic (13,124) count as unclassified | `class_source` in `config/config.yml`; another table with the same columns can replace it |
| D10 | 2026-12-30 | The map of dataset terms to OP terms is accepted | Reviewed by the maintainer of the analysis | `config/context_map.tsv` |
| D11 | 2026-12-30 | Structure coverage is also split by organism, sample type and study, for terms with at least 20 compounds | One share per dataset hides large differences. For studies, the share of all names is given next to the share of structures, because names without a structure cannot match | Step 09 |

## Open

| # | Question | Proposal | Evidence |
|---|---|---|---|
| O2 | How to present pathways that RaMP gives as one template per lipid | Results with and without them | Section 6 |
