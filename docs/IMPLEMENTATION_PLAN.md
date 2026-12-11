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
9. `09_model_choice` ✋: (done 2026-12-10: batch and STK11 as covariates;
   histology, KRAS, TP53 left out)
10. `10_differential_nrf2`: limma on one value per cell line (decision
    2026-12-10, after the replicate-model audit). (done: 29 ions at FDR 5 %)
11. `11_changed_metabolites`: FDR < 0.05, no fold-change cutoff; ions with
    all candidates (annotation level 4). (done)
12. `12_nrf2_metabolites` ✋: NFE2L2 targets (CollecTRI; CollecTRI2
    additions marked) → human reactions → metabolites → ions by structure;
    (done: glutathione synthesis via GCLC/GSS. Its MetSigDB
    over-representation check was removed on 2026-12-11; step 13 replaces it.)
13. `13_metsigdb_ora`: over-representation of changed ions in MetSigDB
    (KEGG, Reactome, WikiPathways, MACdb, ClassyFire) with
    `MetaProViz::standard_ora()`; ions and atoms excluded. (done
    2026-12-11; reviewed 2026-12-11. Open: minimum set size 5 or 3.)
14. `14_prior_knowledge`: what the release knows about the changed ions,
    per kind and category of partner. (done 2026-12-11; in review)

Audits (separate from the pipeline, run by name): model comparison
(`audit_replicate_model.Rmd`, done 2026-12-10: line means calibrated, the
blocked model is not); NRF2 activity from DepMap expression
(`audit_nrf2_activity.Rmd`, done 2026-12-10: NRF2-altered lines have higher
NFE2L2 activity); switch to the Cherkaoui et al. data (not needed for now).

NFE2L2 targets on 2026.11.27 (step 12, human): CollecTRI 205, CollecTRI2
1,132, 171 in both. (An earlier count over all sources and predicates is
superseded.)

Exploration (run by name, not a step): MetaProViz network plots of the
changed ions (`explore_pk_networks.Rmd`, 2026-12-11).

To-dos from the review (2026-12-11):

- [x] No mentions of other projects (e.g. the SmartCare analysis) in the
  notebooks: removed from step 13; a search of all tracked Rmd and
  README files on 2026-12-11 found no others. Check new notebooks too.
- [ ] Exclusion list: CE(18:1(11Z)) is in the `ions` class because HMDB
  cross-references it to CHEBI:37136 (barium(2+)), a correct seed of
  MetaProViz's ion list. Similar cases: "Vitamin B12" (CHEBI:49415),
  "glycochenodeoxycholic acid 7-sulfate" (CHEBI:15858). Proposed: change
  the build (pypath `exclusion_metabolites`) so that seeds match only
  identifiers that the namespace's own resource assigns (ChEBI IDs from
  ChEBI, KEGG IDs from KEGG); then a new release.
- [x] The wrong KEGG seed C00162 ("fatty acid") is removed from the ion
  seeds in MetaProViz (`f3873e86`, devel) and pypath (`d25b981f6`,
  monorepo), 2026-12-11. On release 2026.11.27 this removes exactly the 4
  fatty acid entities from the `ions` class; it takes effect with the next
  release.

Next: literature backing of `docs/claims_to_support.md` (in progress),
full reproducibility run of steps 01–12 in a fresh clone, the figure
`figures/cancer-cell-lines/` (draft built 2026-12-10).

## Not planned now

Docker reference environment, database deposit for publication, failing
package tests, large files in git: see `RESTRUCTURING.md`, Planned work.
