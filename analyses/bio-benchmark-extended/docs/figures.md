# The figures, plot by plot

What each plot of the benchmark asks, how to read it, what it shows now, and what
happens when a source changes. OP is OmniPath Metabo.

**Status (2027-01-01):** drafts; 12 main and 7 supplementary plots. Numbers are
for release `2026.12.01` and the nine datasets of decision X50. They change with
the sources; the plots and the questions do not.

- [What all plots share](#what-all-plots-share)
- [Figure 1: coverage](#figure-1-how-much-is-covered)
- [Figure 2: knowledge](#figure-2-what-does-op-know-about-the-matched-compounds)
- [Figure 3: chemical space](#figure-3-where-are-the-covered-and-the-missing-compounds)
- [Changing a source](#changing-a-source)

## What all plots share

- **One compound** is a molecular skeleton without salt partners, charge and
  stereochemistry, so a drug and its salts count once (X45, X51).
- **A compound is in OP** if a chemical entry of the release has that skeleton, also as
  a salt, in another charge, or as another tautomer. Why others are missing:
  [`matching_report.md`](matching_report.md).
- **Every dataset stays separate.** Shares of several datasets are never averaged
  or added (D2). Where datasets are looked at together, every compound counts once.
- **Missing knowledge means "not recorded in OP"**, not that it does not exist.
- **Shares of fewer than 20 compounds are not shown** in the plots by organism,
  species and class.
- Colours: teal for what OP has, grey for what it lacks or for "only OP". The maps
  use coral (none) over amber (half) to teal (all).

## Figure 1: how much is covered?

Folder `figures/dataset-coverage-extended/`.

### A. Match level (`coverage`)

- **Question:** which part of each dataset does OP have, and how exact is the match?
- **Reading:** one bar per dataset, 100% is all of its compounds. Teal: the
  stereochemistry agrees too. Light blue, lime and amber: only the skeleton
  agrees, because the dataset or OP gives no stereochemistry, or the two differ. Purple: found
  only as another salt, charge or tautomer. Grey: not in OP. On the right: the total share and the size of the dataset.
- **Now:** from 82% (MassBank Human) to 24% (MSnLib). Most matches include the
  stereochemistry. In MassBank Human 25% of the compounds match by skeleton only,
  because the dataset gives no stereochemistry, not because OP lacks it.
- **Explains:** whether a low share comes from missing compounds or from less
  exact structures.

### B. Organism group (`origin`)

- **Question:** for compounds of which organisms is OP strong or weak?
- **Reading:** one block per group of organisms, one bar per dataset that names it.
  A compound counts in every group for which the dataset reports it.
- **Now:** human compounds 67 to 99%, bacteria 82%, fungi 79%, marine organisms and
  other animals 35%, plants 28%. COCONUT names organisms for 185,962 compounds, without
  their group: 38%.
- **Explains:** the largest gap is in plants, both in share and in number (98,845
  compounds). Organisms come only from the dataset itself (D13); datasets that
  name none stand under "Not given in the dataset".

### C. Species (`species`)

- **Question:** is a group covered evenly, or do a few species decide the result?
- **Reading:** one point per species with at least 20 compounds; the box gives the
  median and quartiles; the diamond is the share of all compounds of the group,
  each counted once.
- **Now:** of a typical species OP has 84% of the compounds for bacteria, 83% for
  fungi, 67% for plants and 38% for animals. For plants the diamond (28%) is far below
  the box.
- **Explains:** common plant compounds are in OP, those known from few species
  mostly are not. The two numbers for plants do not contradict each other.

### D. Overlap (`overlap`)

- **Question:** do the datasets test the same compounds, and which of them does OP have?
- **Reading:** an UpSet plot. The dots below a column say in exactly which datasets
  its compounds are. First one column per dataset for what only it has, then the
  ten largest shared combinations. The row in the middle gives the share in OP.
- **Now:** 59% of the compounds are in one dataset only. OP has 36% of those found only
  in COCONUT and 4% of those found only in MSnLib, but 68 to 92% of the combinations
  with the Blood Exposome that are shown. LOTUS and CMNPD have few compounds of their
  own, because COCONUT contains both.
- **Explains:** what each dataset adds to the benchmark, and that OP has the
  compounds that several sources agree on.

### Supplement: number of datasets (`overlap-number`)

- **Question:** the same as D, in one line: is a widely reported compound in OP?
- **Now:** 30% of the compounds in one dataset, 37% in two, 64% in three, 90% in four,
  99% in five or more. Two are often COCONUT and LOTUS, which is one report; counted in
  independent groups, the rise is steeper (`matching_report.md`).

## Figure 2: what does OP know about the matched compounds?

Folder `figures/dataset-knowledge-extended/`. A and the first supplementary plot
use all compounds of a dataset, the others only those that OP has.

### A. Chemical class (`classes`)

- **Question:** which chemistry does OP cover in each dataset?
- **Reading:** rows are ClassyFire superclasses, columns are datasets, the number is
  the share in OP in per cent. Darker is more. Next to each name: the size of the dataset.
- **Now:** the same class is covered differently: lipids 84% in the Blood Exposome,
  but 29% in LOTUS and 23% in CMNPD, where they include many terpenoids and steroids
  of plants and marine organisms.
- **Explains:** gaps follow the origin of the compounds, not only their class.
  The classes are from Giné et al. 2026, a source that is open to change (D9).
- **Limit:** two thirds of the PDB small molecules and 29% of the FDA registry have no
  class there, so their columns rest on the better-known compounds.

### B. Resources per compound (`resources-per-compound`)

- **Question:** how many of the resources behind OP support a compound?
- **Reading:** each bar splits the matched compounds by the number of resources; on
  the right the mean. The last bar is all of OP, as a reference.
- **Now:** 8.5 resources for MassBank Human, 1.6 for CMNPD and for all of OP.
- **Explains:** why combining resources pays off, and which matches rest on one source.

### C. Kinds of knowledge (`knowledge-kinds`)

- **Question:** once a compound is found, what does OP say about it?
- **Reading:** one group of columns per dataset, one colour per kind: proteins and
  genes, biospecimens, diseases, cell compartments, reactions, pathways, foods,
  organisms, tissues, cell types. Grey: none of these. A compound can have several
  kinds, so the columns do not add up to 100%.
- **Now:** links to proteins are the most frequent kind in every dataset but COCONUT
  (foods, 36%), highest in the PDB small molecules (89%). None of the ten kinds: 8 to 26%
  for six datasets, 39% for COCONUT, 64% for LOTUS, 83% for CMNPD.
- **Explains:** being in OP is not the same as being described by it. For natural
  products OP often has the structure only.

### D. Protein links (`protein-links`)

- **Question:** what does "linked to a protein" mean?
- **Reading:** as C, for five types of links: enzyme regulators, transporters,
  receptors and signalling, drug targets and assays, networks and others.
- **Now:** enzyme regulators lead in MassBank Human (41%), drug targets and assays
  in the other eight (67% in MSnLib, 66% in the PDB small molecules).
- **Explains:** whether the knowledge is about metabolism or about drug testing.

### Supplement A: class composition (`class-composition`)

- **Question:** do the missing compounds differ from the found ones?
- **Reading:** two bars per dataset, "In" and "Not in" OP, each split by superclass.
- **Now:** in LOTUS and CMNPD lipids make up a larger part of the missing compounds
  than of the found ones, in COCONUT a smaller one. Missing compounds of the Blood
  Exposome, the FDA registry and the PDB often have no class.

### Supplement B: entries per compound (`entries`)

- **Question:** how many separate entries of OP does one compound have?
- **Now:** two or more for 59% of MassBank Human and 20% of all of OP. They are
  stereoisomers, isotopes, salts and charge states.
- **Explains:** knowledge can be spread over several entries, which matters to
  anyone who looks up a single one.

## Figure 3: where are the covered and the missing compounds?

Folder `figures/chemical-space/`. Compounds lie close together if they share
substructures; nothing else decides the position. Directions, areas and distances
between far parts have no meaning. The map has 2.7 million compounds: 2.24
million only in OP, 176,000 in both, 312,000 only in the datasets.

### A. Tree map (`tree`)

- **Question:** in which chemistry does OP have the compounds of the datasets, and
  where are its gaps?
- **Reading:** a tree that links each compound to its most similar ones (TMAP).
  Each point is a small group of similar compounds. Its colour: of the compounds
  there that come from the datasets, the share that OP has. Grey: only OP has
  compounds here. White: no compounds. Names give the main chemical class of an
  area, capitals the main kind of database. The line at the top holds small
  groups without a link to the main tree.
- **Now:** the gaps gather in a few areas: prenol lipids, steroids and flavonoids.
  The lipids in the centre are only in OP or, for
  glycerolipids, also in COCONUT.

### B. Landscape (`landscape-datasets`)

- **Question:** which areas do many datasets cover, and does OP have them?
- **Reading:** the same compounds on a UMAP, seen from the side. Height: in how many
  datasets a compound is, as the mean over all compounds of the cell; compounds
  only in OP count as 0. Colours as in A. A high coral bar is a part of chemistry
  that the datasets cover and OP lacks.
- **Explains:** size and gap in one view. It is the only map in which an amount is drawn.

### C. UMAP by chemical class (`umap-superclass`)

- **Question:** what do the areas of B stand for?
- **Reading:** each cell has the colour of the most frequent superclass among its
  classified compounds; light grey: none classified.
- **Now:** lipids, peptides and heterocyclic compounds form areas of their own. 78%
  of the classified compounds have the superclass of their cell.
- **Limit:** a class is known for 81% of the dataset compounds, but for 10% of those
  that only OP has.

### D. UMAP by organism (`umap-origin`)

- **Question:** which organisms do the compounds of an area come from?
- **Reading:** as C, with the groups that LOTUS reports. Compounds of several groups
  are left out, because they do not tell areas apart.
- **Now:** plants dominate the natural products, bacteria the peptide areas. 81% of
  the compounds have the group of their cell.

### Supplement, datasets: one tree per dataset (`tree-datasets`)

- **Question:** which part of chemical space does each dataset test?
- **Reading:** the tree of A once per dataset. Colour: the share of the compounds of
  this dataset that OP has. Light grey: no compound of this dataset.
- **Now:** LOTUS, COCONUT and CMNPD fill the same few areas. MSnLib, the FDA registry
  and the PDB small molecules are spread over the area of synthetic compounds. MassBank
  Human covers a small part.

### Supplement, views: three more maps

- **A. Flat UMAP (`umap`):** B without the height, with more names.
- **B. By kind of database (`umap-source`):** whether a cell comes from lipid
  databases, bioactivity databases or other sources of OP. 94% of the compounds
  have the kind of their cell.
- **C. Landscape by resources (`landscape-resources`):** height is the number of OP
  resources per compound. It shows where the knowledge of OP rests on one source.

## Changing a source

The plots are fixed, the sources are not. What to change for each of them:

| Source | Where | Then run | Plots that change |
|---|---|---|---|
| **Datasets**, among the 17 prepared ones | `figure_datasets` in `config/config.yml`: id, name, organisms, group | `normalise_structures.py forms`, steps 06, 04 and 05, the map, the three builds | all except 1C and the UMAP by organism |
| **A new dataset** | a reader in `prepare_new_datasets.py`, an entry in `config/datasets.yml` and `config/categories.tsv` | `prepare`, step 01, then as above | the same |
| **Release of OP** | `release` and `release_sha256` in `analyses/bio-benchmark/config/config.yml` | both analyses, the map, the builds | all |
| **Chemical classes** | the table `classes/gine2026.parquet` in `build/bio-benchmark/`, read in step 05 and in `describe` of the map | step 05, `describe`, `export`, the builds | 2A, class composition, UMAP by class, names on the maps |
| **Species and organisms on the maps** (LOTUS) | fixed in `figures/dataset-coverage-extended/build.R` and in `describe` of the map; a change of code | `describe`, `export`, the builds | 1C, UMAP by organism |
| **Labelled species, number of combinations, number of classes** | `selection.yaml` of the figure | the build | 1C, 1D, 2A |

What follows by itself: rows, columns, colours, legends, numbers and the height of
the figure. What does not: captions and the "Now" lines of this page.

**What was tested:** MIBiG was added to the list with one line. Steps 04 and 05 and
figures 1 and 2 came out complete with seven datasets, and the results for six were
the same again after removing it. Since then all three figures were built with nine
datasets; the map took about 25 minutes. Not tested: a change of release or classes.

**Limits:**

- Nine datasets fit; with more, 1D, 2A and 2C get crowded.
- A dataset without organisms appears in 1B only as "Not given in the dataset".
- A dataset without structures or InChIKeys cannot be used; one with keys only
  (COMA) is missing from figure 3.
- After a new release, the steps stop where the first benchmark has not been run
  again, because they compare their results with it. This is on purpose.

## The earlier figures

`figures/dataset-coverage/` and `figures/dataset-knowledge/` are the first versions,
with the datasets of `analyses/bio-benchmark/`. They stay unchanged (X2, X14);
their READMEs describe the panels.
