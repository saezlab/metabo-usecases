# Candidate datasets: results of the search

**Status (2027-01-01): six datasets were added (decision X3 in `decision_log.md`); the rest is open.** Every resource that any
search agent named is listed, also when only one named it.

How it was made: three agents searched on their own with the same prompt (A, B,
C), without knowing the datasets in use. Two more filled the gaps (D: biological
context, E: structures). Two checkers tried to disprove the claims about the
strongest candidates. Searches used Consensus, PubMed, bioRxiv, the web and
data repositories.

**Columns**

- *Found by*: capital letter = ranked as usable, small letter = mentioned, but
  rejected or kept in reserve. D and E were told what A to C had found, so they
  were not expected to name those again.
- *Skeletons*: distinct first InChIKey blocks. *In OP*: share of them in release
  `2026.12.01`. *New*: share that none of the datasets in use has (control left
  out). Quick test on the downloaded files, not the full analysis. Empty: no
  structures in the file, or not tested.
- *Checked*: yes = a checker opened it; partly = some claims only; no = the
  word of one or more agents.

## Overall ranking: datasets in use and new ones together

Every dataset whose structures could be measured, scored by the same eight
rules. Datasets in use are bold. Highest possible: 42.

| Points | Context (x3) | Relevance (x2) | Known (x2) | Structure (x2) | Independent (x2) | Size (x1) | New (x1) | Usable (x1) |
|---|---|---|---|---|---|---|---|---|
| 3 | many terms per compound, and OP has this kind of knowledge for at least 40% of the matches | metabolites in humans, mammals or their food, blood and gut | 500 citations or more | at least 75% of chiral structures fully defined, or isomers told apart on purpose | own data | 20,000 skeletons or more | over 45% of skeletons in no other dataset in use | open licence, file ready |
| 2 | many terms, but OP knows less | metabolites of other organisms, their reactions, or general metabolite references | 150 to 499 | 40 to 75% | partly shared | 2,000 to 19,999 | 20 to 45% | share-alike, non-commercial, or names to convert |
| 1 | one fixed or narrow context | special set, or mostly not metabolites | 30 to 149 | below 40%, or structures found by name | mostly in LOTUS, or structures from RefMet or HMDB | 500 to 1,999 | 5 to 20% | no licence stated |
| 0 | none | none | below 30, or no paper found | no structures | a source of OP | below 500 | below 5% | all rights reserved |

Context, relevance, independence and use are judgements; the rest is measured
(structure by key share where only keys are given). *OP has the same kind* is
the share of matched compounds for which OP has, for example, any tissue.

*Cited* is the most cited paper of the resource in OpenAlex (2027-01-01), with
the citations of 2025 and 2026 in brackets. Papers of several versions are not
added up. Limits: new resources had little time to be cited (MITE, COMA, bile
acids, GNPS Drug Library); MassBank is counted as a whole, not its human part;
MoTrPAC, the brain atlas and the gut microbe library are cited as studies, not
only for their data; PubChem Transformations is counted by the NORMAN list
exchange, not by PubChem. Citations only help to choose datasets. They are not
used to judge coverage.

| Rank | Dataset | Score | Context | Relevance | Known | Structure | Indep. | Size | New | Usable | Cited (2025-26) | Skeletons | In OP | New % | OP has the same kind | Tests |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 1 | **LOTUS** (in use) | 37 | 2 | 3 | 3 | 3 | 2 | 3 | 3 | 3 | [580](https://doi.org/10.7554/elife.70780) (360) | 151,885 | 41% | 90% | organism role 9% | Organisms |
| 2 | **MassBank Human** (in use) | 35 | 3 | 3 | 3 | 1 | 3 | 2 | 2 | 2 | [2,903](https://doi.org/10.1002/jms.1777) (688) | 2,571 | 82% | 25% | biospecimen 53% | Human sample types |
| 3 | MIBiG 5.0 (active entries) | 31 | 2 | 2 | 3 | 2 | 2 | 2 | 2 | 3 | [993](https://doi.org/10.1038/nchembio.1890) (188) | 3,599 | 75% | 24% | organism role 13% | Gene clusters, producers |
| 4 | Exposome-Explorer | 31 | 3 | 3 | 2 | 2 | 3 | 1 | 1 | 0 | [154](https://doi.org/10.1093/nar/gkw980) (26) | 1,024 | 83% | 15% | biospecimen 83% | Fluids, diet, pollutants |
| 5 | PubChem Transformations | 30 | 2 | 2 | 2 | 2 | 2 | 2 | 3 | 3 | [208](https://doi.org/10.1186/s12302-022-00680-6) (116) | 8,771 | 53% | 53% | reaction 37% | Parent and product, enzyme |
| 6 | MITE | 30 | 3 | 2 | 0 | 2 | 3 | 1 | 3 | 3 | [17](https://doi.org/10.1093/nar/gkaf969) (17) | 1,142 | 45% | 61% | reaction 58% | Enzymes and reactions |
| 7 | Phenol-Explorer | 29 | 3 | 3 | 3 | 2 | 0 | 1 | 1 | 2 | [1,713](https://doi.org/10.1093/database/bap024) (263) | 683 | 99% | 11% | food 72% | Foods |
| 8 | Gut microbe library | 29 | 3 | 3 | 2 | 1 | 3 | 1 | 0 | 1 | [429](https://doi.org/10.1038/s41586-021-03707-9) (178) | 751 | 100% | 0% | organism role 69% | Gut strains, mouse fluids |
| 9 | COMA rat atlas | 29 | 3 | 3 | 0 | 1 | 3 | 1 | 2 | 3 | [5](https://doi.org/10.1007/s00018-025-05783-w) (5) | 837 | 81% | 40% | tissue 55% | Organs, fluids, age, time |
| 10 | **Metabolomics Workbench** (in use) | 28 | 2 | 3 | 3 | 1 | 1 | 2 | 2 | 2 | [1,156](https://doi.org/10.1093/nar/gkv1042) (476) | 19,545 | 100% | 42% | biospecimen 31% | Studies, samples, species |
| 11 | **Blood Exposome** (in use) | 28 | 1 | 3 | 2 | 1 | 2 | 3 | 3 | 3 | [365](https://doi.org/10.1289/ehp4713) (138) | 52,842 | 66% | 66% | biospecimen 49% | Blood, exposure |
| 12 | NPASS 3.0 | 28 | 2 | 2 | 2 | 2 | 2 | 3 | 2 | 1 | [301](https://doi.org/10.1093/nar/gkx1026) (94) | 145,535 | 47% | 26% | organism role 10% | Organism part, amount |
| 13 | MODOMICS | 27 | 1 | 1 | 3 | 3 | 3 | 0 | 3 | 1 | [1,811](https://doi.org/10.1093/nar/gkx1030) (174) | 365 | 48% | 80% | - | Modified nucleosides |
| 14 | Mouse brain atlas | 27 | 1 | 3 | 2 | 1 | 3 | 1 | 2 | 3 | [251](https://doi.org/10.1038/s41467-021-26310-y) (113) | 1,409 | 80% | 44% | tissue 48% | Brain |
| 15 | BMRB metabolomics | 26 | 0 | 2 | 3 | 3 | 2 | 2 | 3 | 1 | [1,765](https://doi.org/10.1093/nar/gkm957) (91) | 2,988 | 51% | 62% | - | NMR of pure compounds |
| 16 | Natural Products Atlas | 26 | 2 | 2 | 2 | 2 | 1 | 3 | 1 | 2 | [487](https://doi.org/10.1021/acscentsci.9b00806) (150) | 33,497 | 91% | 6% | organism role 3% | Bacteria and fungi |
| 17 | CyanoMetDB | 26 | 2 | 2 | 2 | 2 | 1 | 2 | 1 | 3 | [436](https://doi.org/10.1016/j.watres.2021.117017) (175) | 2,856 | 73% | 17% | organism role 2% | Cyanobacteria |
| 18 | CMNPD | 26 | 1 | 2 | 2 | 2 | 2 | 3 | 2 | 2 | [311](https://doi.org/10.1093/nar/gkaa763) (159) | 27,233 | 34% | 43% | - | Marine organisms |
| 19 | StreptomeDB 4.0 | 26 | 2 | 2 | 1 | 2 | 2 | 2 | 2 | 2 | [147](https://doi.org/10.1093/nar/gks1253) (12) | 7,892 | 61% | 27% | organism role 14% | Streptomyces strains |
| 20 | CMAUP 2.0 | 26 | 2 | 2 | 1 | 2 | 2 | 3 | 2 | 1 | [111](https://doi.org/10.1093/nar/gky965) (27) | 44,984 | 43% | 22% | organism role 16% | Plant species |
| 21 | Bile acid library | 26 | 1 | 3 | 0 | 3 | 3 | 0 | 2 | 3 | [2](https://doi.org/10.1093/sumbio/qvag039) (2) | 185 | 95% | 24% | - | Exact isomers of bile acids |
| 22 | **MoTrPAC** (in use) | 25 | 3 | 3 | 2 | 1 | 1 | 0 | 0 | 2 | [385](https://doi.org/10.1038/s41586-023-06877-w) (328) | 480 | 100% | 0% | tissue 65% | Rat tissues |
| 23 | OzFAD fatty acids | 25 | 1 | 2 | 1 | 3 | 3 | 0 | 2 | 2 | [72](https://doi.org/10.1038/s41467-023-39617-9) (44) | 126 | 99% | 43% | biospecimen 16% | Double-bond positions |
| 24 | YMDB 2.0 | 23 | 1 | 2 | 2 | 2 | 1 | 1 | 2 | 3 | [218](https://doi.org/10.1093/nar/gkr916) (17) | 1,889 | 97% | 31% | organism role 49% | Yeast |
| 25 | TPPT plant toxins | 23 | 2 | 1 | 1 | 3 | 1 | 1 | 1 | 3 | [121](https://doi.org/10.1021/acs.jafc.8b01639) (26) | 1,505 | 76% | 5% | organism role 25% | Toxic plants |
| 26 | WormJam-DB | 23 | 1 | 2 | 1 | 3 | 1 | 2 | 2 | 2 | [43](https://doi.org/10.3389/fmolb.2018.00096) (4) | 2,006 | 92% | 22% | organism role 59% | *C. elegans* |
| 27 | RepoRT (isomeric files) | 22 | 0 | 1 | 1 | 3 | 3 | 2 | 2 | 2 | [57](https://doi.org/10.1038/s41592-023-02143-z) (44) | 10,662 | 60% | 32% | - | Isomers of standards |
| 28 | GNPS Drug Library | 22 | 2 | 2 | 0 | 1 | 2 | 2 | 1 | 3 | [17](https://doi.org/10.1038/s41467-025-65993-5) (17) | 5,118 | 88% | 11% | disease 16% | Origin of exposure, indication |
| 29 | DoOR 2.0 | 21 | 1 | 1 | 2 | 1 | 3 | 1 | 1 | 2 | [261](https://doi.org/10.1038/srep21841) (52) | 655 | 94% | 10% | - | Fruit fly smell receptors |
| 30 | M2OR | 21 | 1 | 1 | 1 | 1 | 3 | 1 | 2 | 3 | [84](https://doi.org/10.1093/nar/gkad886) (74) | 710 | 88% | 22% | - | Mammalian smell receptors |
| 31 | **MSnLib** (in use) | 21 | 0 | 1 | 1 | 1 | 3 | 3 | 3 | 3 | [71](https://doi.org/10.1038/s41592-025-02813-0) (69) | 46,907 | 24% | 65% | - | Bioactive structures |
| 32 | iOBPdb | 21 | 1 | 1 | 1 | 1 | 3 | 1 | 2 | 3 | [30](https://doi.org/10.1038/s41597-023-02195-y) (24) | 1,775 | 81% | 27% | - | Insect binding proteins |
| 33 | Urinary volatilome | 21 | 1 | 2 | 0 | 1 | 3 | 1 | 2 | 3 | not found | 824 | 68% | 33% | biospecimen 59% | Volatiles in urine |
| 34 | **MassSpecGym** (in use) | 20 | 0 | 1 | 2 | 1 | 2 | 3 | 2 | 3 | [156](https://doi.org/10.48550/arxiv.2410.23326) (154) | 28,923 | 58% | 29% | - | Benchmark structures |
| 35 | RefMet | 18 | 0 | 2 | 2 | 2 | 0 | 2 | 2 | 2 | [154](https://doi.org/10.1038/s41592-020-01009-y) (84) | 10,796 | 100% | 21% | - | Names |

Equal scores are ordered by citations. Phenol-Explorer scores well but is a
source of OP, so it can only show that the import is complete.

**How stable it is.** Under five other weightings (all equal; known and large;
mostly context; mostly structure; without citations), LOTUS, MassBank Human, MIBiG 5.0 (active entries) and
PubChem Transformations always stay in the top ten. MITE and COMA are 2nd and 3rd without
citations, and 18th and 20th when known and large datasets count most.
Differences of one or two points mean little.

**Corrected on 2027-01-01** after reading the files for the analysis: the brain
atlas has a value for every compound in all ten regions, so it says only "brain"
(context 3 to 1, rank 3 to 14), and the downloads of CMNPD do not name the
organisms, so it says only "marine" (context 2 to 1, rank 10 to 18).

### Outside the ranking

- **Controls:** GNPS Synthesis (should be absent: 3% in OP; in use) and MSMLS
  standards (should be present: 99.8% in OP; new). Both are worth having.
- **Mostly synthetic compounds:** PDB components, Crystallography Open Database,
  PubChem CCS, Drug Repurposing Hub, B3DB, optical rotation, METLIN-CCS,
  StereoAtlas. Good for testing structures, not biology.
- **No structures, or not checked well enough to score.** Most promising first:
  1. RESOLUTE: measured transporters, with pairs without effect; ChEBI ids.
  2. Cellular Lipid Atlas and blood-cell atlas: cell types; names only.
  3. Human brain lipidome atlas: human tissue; lipid names only.
  4. IEMbase biomarkers: inherited diseases; no open file found.
  5. Organelle lipid atlas of A549 cells: cell compartments; no structures.
  6. MiMeDB 2.0: microbial or human origin; site has to be used by hand.
  7. MetabFlow: reactions of natural products; could join MITE.
  8. NPBS Atlas and IMPPAT 2.0: plant parts; files could not be fetched.
  9. M2iOR: insect smell receptors with non-responses; export not completed.
  10. Carbohydrate Structure Database: sugars; needs a converter.
  11. BacDive: what bacteria can and cannot use; no bulk file.
  12. LMU sterol library: rare sterols; fetch by hand.
  13. MACC: cell types; site did not answer.
- **All other resources** rank below these: sections 3 to 6 give the reason for
  each.

## 1. New datasets for biological context

Not in the order of the overall ranking, which also counts size and citations.

| Resource | Found by | Skeletons | In OP | New | Context or structure it gives | Licence | Checked | Assessment |
|---|---|---|---|---|---|---|---|---|
| [MITE 1.33](https://github.com/mite-standard/mite_data) | B | 1,142 | 45% | 61% | Enzyme and reaction per compound pair, 7 kinds of evidence | CC0 | yes | **Add.** Independent, and OP lacks more than half of it |
| [Ageing mouse brain atlas (Ding 2021)](https://doi.org/10.1038/s41467-021-26310-y) | B C | 1,409 | 80% | 44% | Mouse brain as a whole: every compound has a value in every region; age, sex | CC BY 4.0 | yes | **Add.** About half of the annotations rest on predicted spectra; compare by skeleton |
| [COMA rat circadian atlas](https://coma.metabolomics.fgu.cas.cz) | B c | 837 | 81% | 40% | 16 organs and fluids, age, time of day; measured per compound | CC BY 4.0 (article) | yes | **Add.** Only 20% of the keys have stereochemistry; compare by skeleton |
| [Transformations in PubChem](https://zenodo.org/records/19150892), with [MetXBioDB](https://zenodo.org/records/19365341) | A B C | 8,771 (MetXBioDB 2,999) | 53% (62%) | 53% (43%) | Parent and product, organism, often the enzyme | CC BY 4.0 | yes | **Add as one dataset:** it holds 95% of MetXBioDB, and the NORMAN lists S68 and S74 feed into it. Partly built from ChEMBL. Organism for about half |
| [Exposome-Explorer](https://exposome-explorer.iarc.fr) | a B C | 1,024 | 83% | 15% | Measured concentrations in blood, urine, and also breast milk (183 biomarkers), adipose tissue (164), cord serum (88), placenta (39), amniotic fluid (22); diet, pollutants, microbes; cancer for 87 compounds | "All Rights Reserved" | yes | **Add after asking IARC.** Widest mix of contexts in one small source |
| [GNPS Drug Library](https://doi.org/10.1038/s41467-025-65993-5) | A C | 5,118 | 88% | 11% | Origin of an exposure (drug, food, own metabolism, personal care); indication for 2,983 keys | CC BY 4.0 | yes | Optional. Was already planned for later, but ranks low: 6% of chiral structures fully defined, few new compounds, and OP has a disease for only 16% of its matches |
| [Gut microbe metabolite library (Han 2021)](https://doi.org/10.1038/s41586-021-03707-9) | B C | 751 | 99.5% | 0.3% | Level changes of compounds in cultures of 178 gut strains; 460 production records for 34 metabolites; mouse fluids | not stated | yes | **Add for context only.** Needs a threshold for "makes" and "uses". Agents and checker disagree on how much is ready to use |
| [RESOLUTE transporter mapping](https://doi.org/10.1038/s44320-025-00106-4) | D | 189 metabolites |  |  | 378 human transporters, measured, also pairs without effect | CC BY 4.0 | yes | **Add for context only.** ChEBI ids, no structures. One of few with negative results |

## 2. New datasets for structures at higher resolution

Chosen for exact stereochemistry or as a control.

| Resource | Found by | Skeletons | In OP | New | Context or structure it gives | Licence | Checked | Assessment |
|---|---|---|---|---|---|---|---|---|
| [Bile acid library](https://zenodo.org/records/18687816) | b C E | 185 | 95% | 24% | 261 to 277 stereoisomers on 185 skeletons, 57 with two or more; enzyme or bacterium for 26 | CC BY 4.0 | yes | **Add.** OP has the skeletons, so this tests whether it has the right isomer |
| [MSMLS standards, in MultiMS2](https://zenodo.org/records/17417089) | E | 564 | 99.8% | 1% | Common metabolite standards | MIT, data CC0 | yes | **Add as positive control.** Leave out the two drug libraries in the same release |
| [MODOMICS 2025](https://genesilico.pl/modomics/) | C | 365 | 48% | 80% | Modified RNA nucleosides; 87% fully defined; base and enzyme | none stated | yes | **Add if the licence is cleared.** Small, but a clear gap in OP |
| [RepoRT, isomeric files](https://github.com/boecker-lab/RepoRT) | E | 10,662 | 61% | 32% | Mostly standards; 79% fully defined, 777 skeletons with several isomers | CC BY-SA | yes | **Good option** for a large stereochemistry test. Drugs mixed in; never use its stereo-free files |
| [OzFAD human fatty acids](https://doi.org/10.1038/s41467-023-39617-9) | E | 126 | 99% | 43% | Measured double-bond positions; 187 of 359 names give an exact structure | CC BY | yes | **Good option.** Names have to be converted |
| [CyanoMetDB v3](https://zenodo.org/records/13854577) | A B C | 2,856 | 73% | 17% | Cyanobacterial genus, species, strain; whether NMR was used | CC BY 4.0 | yes | Optional. 83% in LOTUS; OP has an organism role for 2% of its matches; 7% of the given keys disagree with their structures |
| [MIBiG 5.0](https://mibig.secondarymetabolites.org) | A C | 4,605 | 71% | 28% | Gene cluster and organism; method of structure evidence for 39% | CC BY 4.0 | yes | **Good option.** 70% in LOTUS |
| [BMRB metabolomics](https://bmrb.io/metabolomics/) | E | 2,988 | 51% | 62% | NMR of pure compounds | none stated | yes | Possible. Includes synthetic fragments |
| [Carbohydrate Structure Database](https://osf.io/p6dhg/) | E |  |  |  | Sugar linkage and organism for every record | CC0 | partly | Later. Best for sugars, but at most about 2,200 structures convert, and a converter is needed |
| [LMU sterol library](https://doi.org/10.1016/j.jlr.2026.101179) | E | 110 sterols |  |  | Rare sterols, authentic standards | CC BY (article) | partly | Possible. Supplement has to be fetched by hand |

## 3. Could be useful, with a clear limit



| Resource | Found by | Skeletons | In OP | New | Context or structure it gives | Licence | Checked | Assessment |
|---|---|---|---|---|---|---|---|---|
| [Natural Products Atlas 3.0](https://www.npatlas.org) | A B C | 33,497 | 91% | 6% | Producing bacterium or fungus; 494 rows with structure corrections | CC BY-NC 4.0 | yes | 94% in LOTUS. Use only to test corrected structures |
| [NPASS 3.0](https://doi.org/10.1093/nar/gkaf1196) | A b | 145,535 | 47% | 26% | Organism part, amount, co-culture and symbiont | none stated | partly | Best lead for plant organs. 72% in LOTUS |
| [NPBS Atlas](https://doi.org/10.1186/s13321-025-01116-y) | A | 218,941 compounds |  |  | Organism part, marine sources | CC BY-NC 4.0 | partly | Download link is broken |
| [CMNPD](https://doi.org/10.1093/nar/gkaa763) | a D | 27,233 | 34% | 43% | Marine; the downloads do not name the organisms | CC BY-NC-SA 4.0 | yes | 43% not in LOTUS, and OP lacks two thirds: a clear gap for marine life |
| [CMAUP 2.0](https://bidd.group/CMAUP/) | A B c | 44,984 | 43% | 22% | Plant species, 412,761 pairs | none stated | yes | 76% in LOTUS |
| [StreptomeDB 4.0](https://doi.org/10.1093/nar/gkae1030) | D | 7,892 | 61% | 27% | Producing Streptomyces strains | CC BY-NC 4.0 | yes | 71% in LOTUS |
| [IMPPAT 2.0](https://doi.org/10.1021/acsomega.3c00156) | a b D | 17,967 compounds |  |  | Plant part | not found | no | Site refuses automated access; try by hand |
| [TPPT plant toxins](https://pubs.acs.org/doi/10.1021/acs.jafc.8b01639) | A | 1,505 | 76% | 5% | 492 plant genera; 88% fully defined | CC BY 4.0 | yes | 93% in LOTUS, so little new. Good stereochemistry |
| [Urinary volatilome](https://zenodo.org/records/7385508) | A C | 824 | 68% | 33% | Urine, volatile compounds, disease groups | CC BY 4.0 | partly | Small; many identifications are library matches |
| [M2iOR](https://m2ior.chemsensim.fr) | A B | 763 molecules |  |  | Insect smell receptors, with non-responses | not found | partly | Export never completed |
| [M2OR](https://github.com/chemosim-lab/m2or) | A C | 710 | 88% | 22% | Mammalian smell receptors, with non-responses | Apache-2.0 (repository) | yes | Narrow topic |
| [iOBPdb](https://doi.org/10.1038/s41597-023-02195-y) | D | 1,775 | 81% | 27% | Insect odorant-binding proteins | CC BY | yes | Blanks are untested pairs, not negatives |
| [DoOR 2.0](https://doi.org/10.1038/srep21841) | D | 655 | 95% | 10% | Fruit fly receptors and neurons | CC BY-SA 4.0 | partly | Narrow topic; agent had found no licence, checker did |
| [Pyrfume](https://doi.org/10.1038/s41597-024-04051-z) (also GoodScents, Leffingwell, AromaDb) | D E | 20,000+ odorants |  |  | Smell, receptors, behaviour | MIT; parts restricted | no | Narrow topic |
| [BacDive 2025](https://doi.org/10.1093/nar/gkae959) | D |  |  |  | What 104,316 strains can and cannot use | CC BY 4.0 | yes | Valuable negatives, but no bulk file: over 1,000 requests |
| [WormJam-DB](https://zenodo.org/records/13619985) | A | 2,006 | 92% | 22% | *C. elegans* | CC BY-SA 4.0 | yes | One organism; built partly from OP sources |
| [YMDB 2.0](https://ymdb.ca) | a D | 1,889 | 97% | 31% | Yeast | CC BY 4.0 (Zenodo copy) | yes | One organism |
| [B3DB](https://github.com/theochem/B3DB) | C | 4,023 |  |  | Crosses the blood-brain barrier or not | CC0 | no | Mostly drugs; has negatives |
| [Gut bacteria and drugs (Zimmermann 2019)](https://doi.org/10.1038/s41586-019-1291-3) | C | 271 drugs |  |  | Depletion by 76 strains, with negatives | not found | no | Drugs only |
| CYP450 interaction dataset (Sci Data 2025) | B | about 2,000 compounds |  |  | 6 human enzymes, also non-substrates | none stated | no | Stereochemistry removed |
| Prokaryote chemotaxis atlas (2025) | B |  |  |  | Attractant, repellent or neutral for 400+ strains | CC BY-NC-ND 4.0 | yes | Names only |
| [Drug Repurposing Hub](https://doi.org/10.1038/nm.4306) | C | 6,682 | 96% | 12% | Indication, mechanism | not found | no | Drugs, file from 2020 |
| ISTransbase (2024) | C |  |  |  | Transporter substrates and inhibitors | not found | no | Mostly drugs, partly ChEMBL; no bulk file |
| MetaboliteCOVID (2023) | A | 337 metabolites |  |  | COVID-19, fluids | not found | no | Small |
| MetabFlow (2026) | A | about 3,200 compounds |  |  | Enzyme and microbe reactions of natural products | not found | no | Worth a check next to MITE |
| Carotenoids Database | B | 1,204 carotenoids |  |  | 722 organisms, cis/trans | not found | no | Its InChIKey file is empty |
| [PubChem experimental CCS](https://zenodo.org/records/15129712) | E | 8,995 |  |  | Collision cross sections; 66% fully defined | CC BY 4.0 | yes | Mostly drugs and pollutants |
| [UCL-MetIsoLib](https://github.com/kserafimov10/UCLMetIsoLib) | E | about 495 |  |  | Isomers of central metabolism | MIT | partly | Checker missed the open copy. Includes names without a standard |
| [THSTI IROA standards](https://zenodo.org/records/7530170) | E | 349 |  |  | Standards | CC BY 4.0 | partly | Overlaps MSMLS. Checker looked at another THSTI dataset |
| Steroid Atlas supplement (2026) | C | 241 steroids |  |  | Steroids, 92% fully defined, evidence tier | not found | partly | File was opened by agent C; checker could not find it. Contains failed matches |
| [GISSMO](https://gissmo.bmrb.io/library) | E | 1,235 keys |  |  | Fitted NMR | not found | no | Subset test for BMRB |
| [Plant Metabolite Spectral Library](https://zenodo.org/records/6916522) | E | 433 compounds |  |  | Plant standards | CC BY | no | Keys are malformed; use its SMILES |
| [BOKU flavonoids](https://zenodo.org/records/16762591) | E | 239 compounds |  |  | Source plant for some | CC BY | no | Little stereochemistry |
| [Lichen MS/MS database](https://doi.org/10.1038/s41597-025-04488-w) | D | 650 compounds |  |  | Lichens | CC BY 4.0 | no | Organism per compound not confirmed |
| D-amino acids in natural products (2023) | E | 132 peptides |  |  | Organism, activity | CC BY | no | Names only; needs mapping by hand |
| [SugarBase v12](https://github.com/BojarLab/glycowork) | E | 23,745 to 50,461 glycans |  |  | Species, tissue, disease | MIT | partly | Many are protein glycans; agents counted different files |
| GlyTouCan | E | 287,894 glycans |  |  | Registry | CC BY | partly | Upper limit for glycans, outside the scope of metabolites |
| [METLIN-CCS](https://doi.org/10.1038/s41592-023-02078-5) | E | 27,633 compounds |  |  | Standards, 750 lipids | not checked | no | Access unknown |

## 4. Right biology, but no exact structures

These fill gaps (cell type, human tissue, fluids, disease). They need matching by lipid notation or by an id.

| Resource | Found by | Skeletons | In OP | New | Context or structure it gives | Licence | Checked | Assessment |
|---|---|---|---|---|---|---|---|---|
| [Cellular Lipid Atlas](https://doi.org/10.1038/s41556-024-01377-z) | D |  |  |  | Lipids of immune cell types, human and mouse | CC BY | yes | **Best lead for cell types.** Lipid short names only |
| [Blood-cell metabolic atlas](https://doi.org/10.1038/s43587-024-00669-1) | D |  |  |  | 12 blood cell types, young and old | article closed | yes | Names only |
| [Human brain lipidome atlas](https://doi.org/10.1038/s41467-024-48734-y) | D |  |  |  | 75 human brain regions | CC BY 4.0 | yes | **Best lead for human tissue.** Lipid names only |
| [Lipid transfer proteins](https://doi.org/10.1038/s41586-025-10040-y) | D |  |  |  | 101 human proteins and the lipids they carry | CC BY | no | Lipid names only |
| C=C-resolved lipidome (2022, MTBLS5861) | C | 648 lipids |  |  | Human and mouse eye, testis, brain; double-bond positions | CC BY | yes | Raw data and names. Not the same study as OzFAD |
| [Human Metabolome Atlas](https://doi.org/10.64898/2026.05.21.726638) | A c | 1,768 molecules |  |  | 70 human cell lines, 22 tissues | CC BY-NC-ND | no | No bulk file |
| MACC | a b | 244 metabolites |  |  | 226 cell subtypes, 4,206 pairs | CC BY-NC | no | Site did not answer; try again |
| Organelle lipid atlas of A549 cells (2026) | a c | about 1,400 lipids |  |  | 7 cell compartments | not found | no | **Best lead for cell compartments**; no structures |
| Lysosomal ageing atlas (Dryad, 2026) | a B c |  |  |  | Lysosome, 4 tissues | CC0 | no | 133 GB of raw data |
| Human kidney lipid atlas (2025) | c |  |  |  | Human kidney | not found | no | No structure table confirmed |
| [Ten mouse organs atlas](https://doi.org/10.1186/s13073-025-01535-4) | a c d | 3,779 metabolites |  |  | 10 mouse organs | not found | no | HMDB ids; the file is 156 MB |
| 12-organ mouse ageing atlas (2026) | c |  |  |  | Mouse organs | not found | no | Structures not obtained |
| MetaboAtlas21 | c d |  |  |  | Mouse tissues | not yet open | no | Data announced "upon publication" |
| AMDB | a |  |  |  | Tissues of non-human vertebrates | not found | no | No structures |
| MMMDB | a c | 219 metabolites |  |  | Mouse tissues | not found | no | Site did not answer |
| gmMAP | c |  |  |  | Tissues | not found | no | Tissue labels are predicted |
| Mouse lipid and tumour atlases, UK Biobank plasma, A549 | a |  |  |  | Single studies | mixed | no | Context belongs to the study |
| [IEMbase biomarkers](https://doi.org/10.1186/s13023-023-02683-9) | a D |  |  |  | Inherited metabolic diseases, fluid, age | not checked | partly | **Best lead for inherited diseases.** No open bulk file found |
| ILDMDB (2026) | A | 1,000+ metabolites |  |  | Lung diseases | not found | no | Database ids only |
| ProMENDA (2024) | A |  |  |  | Depression, tissues | not found | no | 22,519 entries from 1,370 studies; ids not checked |
| [Human volatilome](https://doi.org/10.1088/1752-7163/abf1d0) | a b c D | 1,846 to 2,746 compounds |  |  | Breath, skin, saliva, milk, semen and more | closed | no | CAS numbers only |
| [HBDB, breath](https://doi.org/10.1093/database/baz139) | D | 1,140 compounds |  |  | Breath and 60 diseases | not found | no | Identifiers unknown |
| mVOC 4.0 | A | about 3,500 volatiles |  |  | Microbes that emit them | not found | no | Server was down |
| gutMGene 2.0 | b c | 830 metabolites |  |  | Gut microbes | CC BY-NC | no | No file confirmed |
| MIDAS (2023) | c | 401 metabolites |  |  | 33 enzymes, measured binding | not found | no | Already on our later list |
| groovDB (2026) | c | 320 ligands |  |  | Bacterial regulators | not found | no | No download address |
| [Arabidopsis seed atlas](https://doi.org/10.1038/s41597-025-04563-2) | D |  |  |  | Seed stages | CC BY-NC-ND | no | Identifiers unknown |
| AtMetExpress | b | 167 structures |  |  | Arabidopsis organs | not found | no | One species, small |
| Baker Lab oxylipins (2026) | E | 354 names |  |  | Oxylipins | CC BY | yes | No structures |
| [Lipid Interactome](https://doi.org/10.1093/bioinformatics/btaf651) | D |  |  |  | Lipid probes and proteins | CC BY | no | Probes are not natural lipids |
| MMDB (EPA) | D |  |  |  | Chemicals in environment and body | public | no | Over 300 GB |
| Amphibian skin alkaloids (2005) | d | 800+ alkaloids |  |  | Frog skin toxins | not found | no | Unverified lead for toxins |
| HepG2 metabolome; 173 cancer cell lines (2022) | b |  |  |  | Cell lines | mixed | no | One cell line, or ambiguous names |
| NHANES / CDC exposure report | b |  |  |  | Measured human exposure | public | no | No machine-readable ids |

## 5. Already in OmniPath Metabo, or built from its sources

Agreement here tests the import, not the coverage.

| Resource | Found by | Skeletons | In OP | New | Context or structure it gives | Licence | Checked | Assessment |
|---|---|---|---|---|---|---|---|---|
| [Phenol-Explorer 3.6](http://phenol-explorer.eu) | A B C | 683 | 99% | 11% | 459 foods with amounts | asks permission for commercial use | yes | A source of OP |
| [Human-GEM 2.2.0](https://github.com/SysBioChalmers/Human-GEM) | A B C | 2,699 |  |  | 9 cell compartments, inferred | CC BY 4.0 | yes | Same content as Metabolic Atlas, a source of OP |
| [SLC substrate ontology](https://doi.org/10.15252/msb.20209652) | B |  |  |  | Transporters and their location | CC BY 4.0 | yes | ChEBI ids only; OP has an SLC source |
| TCDB substrates | A c |  |  |  | Transporters | not found | no | A source of OP; often classes of compounds |
| [RefMet](https://www.metabolomicsworkbench.org/databases/refmet/) | B c | 10,796 | 99.7% | 21% | Names | not found | no | A source of OP |
| LIPID MAPS LMSD | A b C d |  |  |  | Lipid structures | CC BY 4.0 / CC0 | partly | A source of OP. Three agents met a login message at the download, one checker saw none on the page. Use the copy in OP or download it with an account |
| SwissLipids | a b c |  |  |  | Lipids | not found | no | A source of OP |
| Rhea / ChEBI | a E |  |  |  | Enzyme reactions | CC BY | no | Sources of OP |
| MACdb | b c |  |  |  | Cancer | CC BY-NC-ND | no | A source of OP |
| MRCLinkdb | D |  |  |  | Receptors and transporters | CC BY 4.0 | no | A source of OP |
| MEBOCOST; MetalinksDB | c d |  |  |  | Receptors | mixed | no | MEBOCOST is a source of OP; MetalinksDB is part of the OmniPath family |
| HMDB, FooDB | a b c d |  |  |  | Fluids, tissues, foods | mixed | no | Sources of OP |
| Guide to Pharmacology; DrugCentral; BindingDB | a b c d |  |  |  | Drug targets | mixed | no | Sources of OP |
| [HUBMet](https://doi.org/10.1186/s13059-025-03922-x) | A b |  |  |  | 34 tissues, graded, inferred from proteins | CC BY-NC 4.0 | partly | Built on HMDB ids; no structures |
| [MarkerDB 2.0](https://doi.org/10.1093/nar/gkae1056) | A c | 1,377 compounds |  |  | Fluids, diseases, concentrations | asks permission for commercial use | yes | Built on HMDB ids; no structures |
| [MiMeDB 2.0](https://doi.org/10.1093/nar/gkaf1272) | A B c | 29,295 metabolites |  |  | Microbial, human or other origin | CC BY-NC | no | HMDB family, otherwise attractive. Site refuses automated access |
| CSF and saliva metabolome databases | D | 452 and 1,237 |  |  | Cerebrospinal fluid, saliva, diseases | non-commercial | no | HMDB family |
| LMDB, livestock | D | 1,202 metabolites |  |  | 33 fluids and tissues of livestock | non-commercial | no | HMDB family; the animals are new |
| PathBank, T3DB / SynCED, ECMDB, MCDB, BovineDB | a b c d |  |  |  | Pathways, toxins, *E. coli*, milk | mixed | no | HMDB family; sites refuse automated access |
| [StereoAtlas](https://zenodo.org/records/23158759) | E |  |  |  | How isomers differ in activity | CC BY | yes | Made from ChEMBL; no full structures |
| PDB components with BioLiP | A B C | 48,889 | 55% | 82% | Crystal structures, bound protein | CC0 | yes | Partly: BioLiP uses BindingDB. Best stereochemistry (98% of carbon centres, 85% with double bonds), but 6.5% natural compounds |
| GPCRdb, GLASS2, MultiTargetDB | c d |  |  |  | Receptor ligands | mixed | no | Mostly from ChEMBL and similar |

## 6. Not recommended



| Resource | Found by | Skeletons | In OP | New | Context or structure it gives | Licence | Checked | Assessment |
|---|---|---|---|---|---|---|---|---|
| [Crystallography Open Database](https://www.crystallography.net/cod/) | A B C | 117,810 |  |  | Crystal structures | CC0 | yes | 2% natural compounds, no context |
| NP-MRD 2025 | A B | 155,501 |  |  | NMR of natural products | CC BY-NC | yes | 85% in LOTUS, uses OP sources |
| COCONUT 2.0; THEOBROMA; MarineNP | A b B c C |  |  |  | Natural products | mixed | yes | Collections of others; 81% of THEOBROMA is COCONUT |
| PMhub; RefMetaPlant; CropMetabolome | a c D |  |  |  | Plants | CC BY-NC | no | PMhub carries an expression of concern |
| ArchLips | D | 219,348 lipids |  |  | Archaeal lipids | CC BY-NC 4.0 | no | Predicted structures |
| Optical rotation set | E | 511 | 90% | 16% | Measured rotation | MIT | yes | Taken from PubChem; structure test only |
| CTD | a b c |  |  |  | Diseases, genes | restrictive | no | InChIKey column is empty; CAPTCHA; terms of use |
| KNApSAcK | a b | 63,735 metabolites |  |  | Species | no redistribution | no | No bulk download |
| PheroBase | a b c d | about 22,000 |  |  | Pheromones | unclear | no | No open download. Topic stays a gap |
| PhytoHub | a |  |  |  | Plant compounds in the diet | not found | no | Site was down |
| Norine | e |  |  |  | Peptides with D-amino acids | not found | no | Certificate problem; useful if repaired |
| BitterDB | e |  |  |  | Bitter taste | not found | no | Site did not answer |
| PlantFAdb; Utrecht, RECETOX and glycan CCS libraries; FAHFA library | e |  |  |  | Structures | mixed | no | No stereochemistry, derivatives or predicted |
| CMRT; CLC-DB; WFSR food toxicants; WUR library | e |  |  |  | Structures | mixed | no | Synthetic, contaminants, or access on request |
| CMCDS; GlycoShape; BA-LysDB; LipidIN; AURIC; SOUR | a e |  |  |  | Structures or spectra | mixed | no | Calculated or predicted |
| ToxBase; ExpoLib; ECID; FragHub; Spectraverse | a c |  |  |  | Spectra | mixed | no | No biological context. ToxBase could serve for exposure |
| ModelSEED; MetaNetX; Virtual Metabolic Human | b d |  |  |  | Pathways | mixed | no | Context comes from other databases |
| GMMAD v2; MPMdb; MetaboliticsDB; CASMDB; SuperNatural 3.0; MeFSAT; NPCDR 2.0; VARIDT 4.0; ANPDB | a b |  |  |  | Various | mixed | no | Collections of others, or centred on proteins |
| BioDolphin; MPLID; LipidFun; FoodAtlas | A b |  |  |  | Lipid-protein links, foods | mixed | no | Duplicate a listed context, or non-commercial parts |
| MetaboLights; METASPACE | a b |  |  |  | Study data | mixed | no | Repositories; would need reprocessing per study |
| Unified CCS Compendium; UJI, UAntwerp and REFCCS libraries; LIPID MAPS Ion Mobility | e |  |  |  | Collision cross sections | mixed | no | The first four are inside PubChem experimental CCS; the last refuses automated access |
| Pan-repository bile acid spectra; milk-transfer models; single-cohort fluid studies; post-mortem studies | d e |  |  |  | Single studies or annotations | mixed | no | No table of compounds with context |
| Parasite metabolic models (LeishCyc and others) | d |  |  |  | Parasites | not found | no | Genome-scale models, no measured compounds |
| CMMC-KB |  |  |  |  |  |  |  | Left out on instruction |

## 7. The datasets in use, seen by the agents

| Dataset | Found by | What they said |
|---|---|---|
| LOTUS | A B C | Ranked first or second by all three |
| Blood Exposome | A b C | Broad, but structures without stereochemistry, and "reported in blood" is not a measurement |
| Metabolomics Workbench | a b c | Species and sample belong to the study, not to the compound |
| MassSpecGym, MSnLib | a c | Structures only, no biological context |
| MassBank | b | Spectra; no context seen |
| MoTrPAC, GNPS Synthesis | - | Not named |

## 8. Kinds of biology without a good dataset

- **Cell compartment, measured:** only raw data or lipid names.
- **Cell type, and human organs other than brain:** lipid names only.
- **Inherited metabolic diseases:** IEMbase exists, without an open file.
- **Toxins and venoms:** hardly searched; the search tool refused the topic.
- **Pheromones; parasites; fish:** nothing open.
- **Sweat, bile, semen:** CAS numbers only. Breast milk, placenta and cord
  blood are partly covered by Exposome-Explorer.
- **Whole lipids with measured chain position and double bonds:** no table.

## 9. Limits of this search

- Consensus returned 3 papers per search (no account was active).
- Sites of the HMDB family and some others refuse automated access, so their
  entries rest on papers.
- Resources marked "no" under *Checked* need a look before they are used.
