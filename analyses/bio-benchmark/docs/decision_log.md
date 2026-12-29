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

## Open

| # | Question | Proposal | Evidence |
|---|---|---|---|
| O1 | Source of the ClassyFire classes (needed for step 07 only) | Table of Giné et al. 2026 for shared and dataset-only compounds; OP-only compounds shown by source, with the unclassified share stated | Section 9 |
| O2 | How to present pathways that RaMP gives as one template per lipid | Results with and without them | Section 6 |
