# Implementation plan (December 2026)

What has to happen before the next preprint, in order, with the decisions
taken so far. Agreed with the maintainer of the cancer cell lines use case
on 2026-12-03. Tick items off and add the commit when done.

## Principles

- **Parquet first.** Every database-backed analysis reads release
  `2026.11.27` through `omnipath.client` / `omnipath_client` in local mode
  (`docs/DB_ACCESS.md`). Postgres (dev5 for now; later the instance built
  from the release) only where the release lacks the data, with the reason
  stated in the analysis.
- **Analysis → derived → figure.** Counting and decisions go into
  `analyses/<name>/` (notebook with evidence), results into
  `data/derived/<name>/`, and `figures|tables/<name>/build.R` only draws.
- **Provenance = release identity.** Each step records `release`,
  `built_at`, `sha256` and `code_version` from `op_database_info()` and
  stops if they change (the database lives in a build-team sandbox).
- No changes to colleagues' work: `analyses/ramp-ambiguity/` (Jonathan),
  the branches `UseCase2` and `corneto` (Yunfan).
- `analyses/cancer-cell-lines/` stays as it is (exploratory, dev5).

## Phase 0: access (done 2026-12-03)

- [x] Client with in-place release access (monorepo `4fb3624a1`), installed
  into `.Rlib` of the beauty checkout; database identity and MetSigDB in
  local mode work.
- [x] `docs/DB_ACCESS.md`, `AGENTS.md` point to `2026.11.27` and the client.
- [ ] Tell toby that analyses depend on `serving/2026.11.27.duckdb` (user).

## Phase 1: shared infrastructure in the package

1. **Release connection** (`R/data-release.R`): open the release with
   `op_connect(database = OMNIPATH_DATA_ROOT, release = <config>)`, a spill
   directory under `build/`, and a memory limit from the configuration
   (the default 2 GB runs out on large joins). Release name in
   `inst/extdata` connection template / `docs/CONFIGURATION.md`.
2. **Provenance:** replace `R/provenance-manifest.R` (reads the old
   `build_manifest` table and classifies builds as utils/main/metabo) with
   a function that returns `op_database_info()`. Adapt
   `R/provenance-sidecar.R` to record the release instead of deployments;
   update the JSON schema in `inst/extdata`.
3. **Remove the deployment router** `R/utils-deployment.R` (per-panel
   routing to dev3/dev4/dev5/prod; dev3/dev4 are gone). Keep a reduced
   `R/data-postgres.R` (`pg_connect()` / `pg_query()` with query hashes) for
   the remaining Postgres uses. Update `rebuild.R`, tests and `man/`.
4. Record the removals in `RESTRUCTURING.md`.

## Phase 2: figures and tables on the release

Each item: a new `analyses/<name>/` (Rmd with the counts and decisions),
outputs in `data/derived/<name>/`, a thin `build.R`, README status line.

| Item | Source in the release | Open points |
|---|---|---|
| **database-content** (OmniPath Metabo general content) | `entity` (type, resources, counts), `entity_identifier`, `entity_evidence`, `relation`, `relation_resource`, `relation_facet` (replaces the facet bitmaps) | Chemical classes and structural specificity are not in the release (`entityFacetHints` empty; no fill planned). Panels: compute structural specificity from InChI/SMILES in the analysis, use ChemOnt / `metabolite_class` for classes, or drop those panels; decide with the maintainer. |
| **architecture** statistics digest | same tables | Redraw the diagram's "omnipath-utils" column for the monorepo layout. |
| **tables/id-resolving** | `entity_identifier`, `resources` | Restrict to metabolite resources; "resolved vs unresolved" needs a new definition (every published entity is resolved); caption still says dev3. |
| **tables/record-coverage** | `entity`, `relation_facet` | Rows use the old vocabulary (`Gene:MI:0250`, ...); map to the release's `entity_type` / `category`. |
| **tables/ramp-comparison** | `entity_identifier` (`ramp` 635 k ids, `inchikey`, `inchi`, `smiles`) | New `analyses/ramp-comparison/` in Python with RDKit (add to `python/`): stereo/specificity from InChIKey blocks, tautomer/similar with RDKit. Replaces `metabo_ramp_inchikey_conflict`. |
| **metalinks-versions** | — (until MetaLinksDB is a subset; now dev5/prod) | Layout fixes (x-axis labels overlap, legend cut off). |

## Phase 3: subsets figure (waits for the build team)

Replaces `figures/cosmos-pkn/`: COSMOS, MetaLinksDB and MetSigDB as subsets
of the release, each compared with its old version.

- Waits until COSMOS and MetaLinksDB are Parquet subsets.
- Old versions: MetaLinksDB 1.0 from `metalinks_v1_snapshot()`; old COSMOS
  PKN pinned to the vendored `data/vendored/cosmos/meta_network.RData`
  (cosmosR 1.18.1) instead of cosmosR from GitHub HEAD (known issue; check
  with Denes, it may change the old figure's numbers).
- Remove the `omnipath_metabo.datasets` references in `build.R`.

## Phase 4: NRF2 cancer cell lines pipeline

New `analyses/cancer-cell-lines-nrf2/`, outputs in
`data/derived/cancer-cell-lines-nrf2/`. Sequential Rmds, no `R/` helpers,
MetaProViz where it fits, checkpoints for the maintainer.

**Blocked on:** licence or permission of the Shorthouse et al. GitHub
repository (batch labels); the maintainer asked the authors.

Steps (checkpoint ✋):

1. `01_import`: EV1–EV3 as downloaded.
2. `02_sample_metadata`: identity, tissue, histology, batch (Shorthouse's
   own labels), DepMap 24Q4 genotypes, NRF2 group (KEAP1 any
   protein-changing variant or deletion, NFE2L2 likely driver).
3. `03_qc` ✋: flags, not removals.
4. `04_sample_selection` ✋: one decision table for every sample (184A1,
   MCF7, merges, lines without DepMap, lung subset with the DepMap lineage
   evidence), one universal rule set.
5. `05_transform` ✋: line means, half-minimum imputation, log2.
6. `06_metabolite_annotation`: via the client.
7. `07_model_choice` ✋: batch covariate justified by Shorthouse's Methods
   (no value-level batch correction) and the residual batch effect (median
   29 % of variance within MDAMB231); histology and co-mutation covariates.
8. `08_differential_nrf2`: limma.
9. `09_changed_metabolites`.
10. `10_nrf2_metabolites` ✋: CollecTRI/OmniPath NFE2L2 targets → enzymes →
    reactions → metabolites, Reactome NRF2 and glutathione sets; overlap
    with measured ions, then with significant ions; literature check by the
    maintainer.

Audits (separate from the pipeline): NRF2 activity from DepMap expression
(CollecTRI, decoupleR); model comparison; switch to the Cherkaoui et al.
data (kept for the reviewer question, not used unless convincing).

Check before step 10: the client gives 882 distinct NFE2L2 → target
(expression) objects from `collectri2` on 2026.11.27; the earlier estimate
of about 353 targets came from a different filter. Count by gene symbol and
by source and document the definition.

## Not planned now

Docker reference environment, database deposit for publication, failing
package tests, large files in git: see `RESTRUCTURING.md`, Planned work.
