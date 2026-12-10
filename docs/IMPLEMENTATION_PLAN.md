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
- **Readable notebooks.** Rmds flow linearly and logically, one topic per
  file (split rather than grow convoluted). Every code chunk has a comment
  saying what it does and is followed by a look at its output (table,
  counts, plot) and a short interpretation. Small functions are fine;
  duplicated code is acceptable; no "run everything in all permutations"
  wrapper that hides the work in nested helpers.
- No changes to colleagues' work: `analyses/ramp-ambiguity/` (Jonathan),
  the branches `UseCase2` and `corneto` (Yunfan).
- `analyses/cancer-cell-lines/` stays as it is (exploratory, dev5).

## Phase 0: access (done 2026-12-03)

- [x] Client with in-place release access (monorepo `4fb3624a1`), installed
  into `.Rlib` of the beauty checkout; database identity and MetSigDB in
  local mode work.
- [x] `docs/DB_ACCESS.md`, `AGENTS.md` point to `2026.11.27` and the client.
- [x] Told toby that analyses depend on `serving/2026.11.27.duckdb`.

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
Every regenerated figure or table also gets:

- **source data**: `figures/<name>/source_data/<plot>.csv`, one per plot,
  named like the plot file, with only what the plot shows (AGENTS.md);
- **a comparison with the first preprint** in its README: what changed
  against the `preprint_v0` output and why. The reference is the
  preprint's own build output (2026-06-15, dev5 build `fca549e16f3c`, which
  no longer exists): PDF and SVG files and provenance sidecars on beauty in
  `~/dev/metabo-usecases/{figures,tables}/*/out/` (a checkout at
  `preprint_v0`, not versioned). Only the tables have CSVs; for figures the
  numbers come from the SVG labels or from reading the plots. Decided
  (2026-12-04): the outputs stay on beauty and are not copied into the
  repository; do not delete or rebuild that checkout.

| Item | Source in the release | Open points |
|---|---|---|
| **database-content** (OmniPath Metabo general content) | `entity` (type, resources, counts), `entity_identifier`, `entity_evidence`, `relation`, `relation_resource`, `relation_facet` (replaces the facet bitmaps) | The three chemical facets are not in the release (`entityFacetHints` empty; no fill planned), so the analysis computes them with the old build's rules (see below). |
| **architecture** statistics digest | same tables | Redraw the diagram's "omnipath-utils" column for the monorepo layout. |
| **tables/id-resolving** | `entity_identifier`, `resources` | Restrict to metabolite resources; "resolved vs unresolved" needs a new definition (every published entity is resolved); caption still says dev3. |
| **tables/record-coverage** | `entity`, `relation_facet` | Rows use the old vocabulary (`Gene:MI:0250`, ...); map to the release's `entity_type` / `category`. |
| **tables/ramp-comparison** | `entity_identifier` (`ramp` 635 k ids, `inchikey`, `inchi`, `smiles`) | New `analyses/ramp-comparison/` in Python with RDKit (add to `python/`): stereo/specificity from InChIKey blocks, tautomer/similar with RDKit. Replaces `metabo_ramp_inchikey_conflict`. |

**Chemical facets for database-content**, ported from the old Postgres
build (rules cited with their source in the analysis):

- *Chemical class* (xenobiotic, drug, food, lipid, metabolite, other): by
  contributing resource, most specific wins
  (`classify/chemical_class.yaml`: lipidmaps/swisslipids → lipid;
  drugcentral/drugbank/chembl → drug; foodb/phenol_explorer/ptfi → food;
  hmdb, refmet, recon3d, metatlas, chebi, kegg, rhea, ... → metabolite).
  From `entity.resources`; small.
- *Metabolic domain* (lipid, nucleotide, amino acid, carbohydrate,
  cofactor/vitamin, other): keyword rules on HMDB's ClassyFire superclass and
  class, then KEGG pathway, then Recon3D subsystem
  (`classify/metabolic_domain.yaml`). ClassyFire is in the release: the
  ChemOnt ontology (4,825 classes with their hierarchy) and
  chemical → ChemOnt class associations from HMDB (725 k), RaMP (180 k) and
  FooDB (8 k). Moderate.
- *Structural specificity* (variable constitution, stereospecific,
  cis/trans only, constitution only, unknown constitution, no structure):
  string rules on the SMILES (`*`, `@`, `/` or `\`), else InChIKey present
  or not (`omnipath_metabo/postbuild/_chem_layer.py`). The old build used
  RDKit-canonical SMILES; the release has source SMILES (3.7 M), so check
  entities with several SMILES. Small.

## Phase 3: subsets figure (waits for the build team)

Replaces `figures/cosmos-pkn/` and `figures/metalinks-versions/`: COSMOS,
MetaLinksDB and MetSigDB as subsets of the release, each compared with its
old version. There is no separate MetaLinksDB figure any more; the
metalinks-versions code that stays becomes part of this figure (its layout
problems are fixed there).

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

**Licence note:** the batch labels come from the Shorthouse et al. GitHub
repository, which has no licence. The maintainer decided (2026-12-04) to
proceed and to note this; the files stay local and uncommitted
(`data/raw/cancer-cell-lines/README.md`).

Steps (checkpoint ✋):

1. `01_import`: EV1–EV3 as downloaded. (done)
2. `02_cell_lines`: identity, tissue, DepMap model, histology. (done)
3. `03_batch`: batch and replicate labels (Shorthouse's own). (done)
4. `04_genotypes`: DepMap 24Q4 genotypes, NRF2 group (KEAP1 any
   protein-changing variant or deletion, NFE2L2 likely driver). (done)
5. `05_qc` ✋: flags, not removals. (done)
6. `06_sample_selection` ✋: one table for every biological replicate, one
   universal rule set. (done)
7. `07_transform` ✋: non-positive values, log2, technical replicates
   averaged; biological replicates are kept (decision 2026-12-04); floor at 2 % of the ion median (decision 2026-12-10). (done)
8. `08_metabolite_annotation`: via the client. (done 2026-12-10: HMDB candidates kept unchanged; identifiers, structure groups, HMDB status and exclusion class retrieved; no mass search, by decision)
9. `09_model_choice` ✋: batch covariate justified by Shorthouse's Methods
   (no value-level batch correction) and the residual batch effect (median
   29 % of variance within MDAMB231); histology and co-mutation covariates.
10. `10_differential_nrf2`: limma.
11. `11_changed_metabolites`.
12. `12_nrf2_metabolites` ✋: CollecTRI/OmniPath NFE2L2 targets → enzymes →
    reactions → metabolites, Reactome NRF2 and glutathione sets; overlap
    with measured ions, then with significant ions; literature check by the
    maintainer.

Audits (separate from the pipeline): NRF2 activity from DepMap expression
(CollecTRI, decoupleR); model comparison (`audit_replicate_model.Rmd`,
built 2026-12-10: blocked model vs line means); switch to the Cherkaoui et al.
data (kept for the reviewer question, not used unless convincing).

NFE2L2 targets on 2026.11.27 (`op_relations(con, "NFE2L2", predicates =
"biolink:affects", object_aspect_qualifier = "expression")`, NFE2L2 as
subject, human): 1,172 distinct targets over all sources; collectri2 882,
pathwaycommons 391, collectri 70, signor 29, spike 16, transmir 16,
dorothea 13, trrust 13. An earlier figure of about 353 was an artefact of a
`LIMIT 400` in an exploratory query (it stopped alphabetically at FBXO30).
Step 12 decides which sources count as evidence.

## Not planned now

Docker reference environment, database deposit for publication, failing
package tests, large files in git: see `RESTRUCTURING.md`, Planned work.
