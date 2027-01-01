# Plan: figures on what OmniPath Metabo covers

**Status (2027-01-01):** three figures are built as drafts. They replace the
four figures planned first (decision X14): the two existing figures are
extended, and chemical space is added.

| Figure (folder in `figures/`) | Shows | Steps |
|---|---|---|
| `dataset-coverage-extended` | coverage of six datasets, by level of the match, organism, species and overlap | 01, 04 |
| `dataset-knowledge-extended` | chemical classes and knowledge of the shared compounds | 05 |
| `chemical-space` | where the covered and the missing compounds are, and what the areas of the map are | `map_chemical_space.py` |

The old versions, `dataset-coverage` and `dataset-knowledge`, and
`analyses/bio-benchmark/` stay as they are. Which version goes into the paper is
decided later. Changes and decisions are in `decision_log.md`.

The set of plots is fixed: 12 in the main figures, 7 in supplementary ones (X32, X34, X35).
The datasets can change (X33); now there are six: MassBank Human, Blood Exposome, MassSpecGym, LOTUS,
CMNPD and MSnLib (decision X28). Steps 01 to 03 keep the results of all 14.

## 1. Datasets by category

Structure coverage is measured for every dataset. The category is the kind of
context that a dataset states; a dataset with several appears in each of them.

| Category | Home | Also |
|---|---|---|
| Organism | LOTUS, CMNPD (only "marine"), MIBiG | |
| Sample type | MassBank Human, Workbench * | COMA, Blood Exposome, MoTrPAC * |
| Tissue | Mouse brain atlas (only "brain"), COMA, MoTrPAC * | MassBank Human, Workbench * |
| Enzyme and reaction | MITE, PubChem Transformations | |
| Exposure | Blood Exposome | |
| Structure only | MSnLib, MassSpecGym | |
| Control | GNPS Synthesis | |

\* Structures come from RefMet, a source of OP. Their structure coverage is
drawn paler and is not a result.

Planned next: the bile acid library and OzFAD (exact isomers), MSMLS (control
that should be present). Waiting for a licence: Exposome-Explorer, MODOMICS.
The ranking of all candidates is in `dataset_candidates.md`.

## 2. Results without a figure

Context by category (step 02) and reactions (step 03) have results and working
plots in `output/figures/`, but no panel. Possible uses: a supplementary figure,
or a panel in `dataset-knowledge-extended`.

## 3. Rules

Those of the first benchmark (one result per dataset, datasets as published, a
missing link means "not recorded", every share with its numbers), and:

- The first eight datasets must give the same numbers as before; steps 01 and
  02 stop if not.
- A context is used only as the dataset states it. Taxonomy only adds the group
  of an organism that the dataset names.
- Agreement is always shown next to its baseline.

## 4. Next

1. Review `config/context_map.tsv` and `config/biosystem_groups.tsv`.
2. Set the numbers in `manuscript.yaml`.
3. Later: the isomer sets and the MSMLS control.
