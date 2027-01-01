# Large structural datasets: candidates

**Status:** search finished 2027-01-02, nothing selected yet. The
Crystallography Open Database and ECBD were dropped on 2027-01-02: mainly
synthetic compounds, outside the scope of OP. Aim: large
datasets with high structural resolution to show the coverage of OmniPath
Metabo (OP). Biological context was optional. The earlier, context-led
search is in `dataset_candidates.md`.

## How it was done

- Three independent open searches (A, B, C) with the same prompt, not told
  about OP, the datasets in use or earlier candidates; two gap searches (D:
  kinds of compounds, E: kinds of evidence) that saw what A to C found; two
  checkers (F, G) that tried to disprove the claims.
- Eight files were then measured here the same way: InChIKeys recomputed
  from SMILES with RDKit, compared with release `2026.12.01` and the six
  datasets in use.
- Every resource named is listed, also if only one search named it.
- "Skeleton" is the first InChIKey block. "Fully defined" is the share of
  compounds with a tetrahedral stereocentre in which all centres are
  defined. It does not show that the configuration is right.
- Consensus was not available to the agents. Zenodo failed often, so newer
  deposits there may be missing.

## Measured

| Dataset | Skeletons | In OP | New vs the six | Fully defined | Exact key in OP |
|---|---|---|---|---|---|
| NMRexp (`ml_ready`) | 1,202,927 | 1.2% | 99.3% | 31.1% | 1.2% |
| THEOBROMA | 485,994 | 27.0% | 63.4% | 85.6% | 13.5% |
| COCONUT, all | 479,694 | 27.8% | 62.6% | 76.5% | 19.6% |
| COCONUT, not only in vendor or general collections | 310,316 | 39.7% | 44.9% | 71.7% | 30.6% |
| COCONUT, only in vendor or general collections | 208,520 | 13.8% | 84.1% | 84.6% | 2.8% |
| Probes & Drugs | 127,972 | 66.8% | 76.9% | 51.8% | 61.7% |
| FDA registry (UNII), as registered | 114,336 | 37.9% | 73.2% | 67.8% | 34.1% |
| FDA registry, largest part, neutral | 94,415 | 40.9% | 67.5% | not measured | not measured |
| Crystallography Open Database, split, metal-free, 6+ heavy atoms | 111,173 | 7.9% | 94.0% | 75.4% | 5.9% |
| ECBD | 108,593 | 4.6% | 97.8% | 72.4% | 4.3% |
| PDB components, all | 48,889 | 54.7% | 82.2% | 87.8% | 47.2% |
| PDB components, organic, metal-free, 6+ heavy atoms | 48,130 | 54.7% | 82.5% | 88.2% | 47.1% |

Skeletons that OP has only from ChEMBL or BindingDB: Probes & Drugs 31.4%,
PDB 17.6%, FDA 4.1%, COCONUT 2.6%, crystals 2.2%, ECBD 2.1%. COCONUT and
THEOBROMA share 87 to 88% of their skeletons.

COCONUT collections treated as vendor or general: Super Natural II and 3,
ZINC NP, InterBioScreen, Specs, AnalytiCon, Indofine, NCI DTP, ChemSpider,
PubChem. A compound is kept if any other collection lists it.

## Proposed ranking

| Rank | Dataset | Kind | For | Against |
|---|---|---|---|---|
| 1 | COCONUT, filtered | natural | largest usable set; CC0 | 48% of skeletons in LOTUS; no flag for predicted compounds |
| 2 | FDA registry (UNII) | drugs, other registered substances | large, new kind, little dependence on ChEMBL | registration is no proof that a compound was made; the file states no licence (the openFDA copy is CC0) |
| 3 | PDB components | bound to proteins | best stereochemistry, CC0 (PDB archive) | 41% of entries in ChEMBL or BindingDB; fragments |
| dropped | Crystallography Open Database | mostly synthetic | most independent, CC0 | outside the scope of OP; racemates need care |
| dropped | ECBD (EU-OPENSCREEN) | screening | physical samples, checked by LC-MS | outside the scope of OP; CC BY 4.0, but the terms page is stricter |
| reserve | Broad Institute in PubChem | screening | 116,324 skeletons, 81% fully defined (checker G) | no licence; undocumented mixture; not measured against OP |
| reserve | NMRexp, skeletons in 2+ papers | synthetic | 120,905 skeletons (checker G), CC BY 4.0 | read from images; stereochemistry unreliable |

Not proposed after checking: THEOBROMA (little beyond COCONUT, about 40%
charged forms), NPASS (99% in COCONUT, no clear licence), Probes & Drugs
(two thirds linked to sources of OP), CycPeptMPDB (3,214 skeletons, more than
half of the entries from two studies, no licence).

## Every resource found

"Found by" gives the searches that ranked or described it. Sizes are as
reported by the searches, not checked here unless listed above.

### Natural products

| Resource | Found by | Reported size | Note |
|---|---|---|---|
| COCONUT | A B C | see above | rank 1 |
| THEOBROMA | B C | see above | not proposed |
| LOTUS / Wikidata | A B C | about 150,000 skeletons | in use |
| NPASS 3.0 | A C | 145,533 skeletons | not proposed |
| NP-MRD | B C | 142,878 skeletons (6 of 7 files) | most spectra predicted; CC BY-NC |
| NP Atlas | A B C | 33,497 skeletons | 99.6% in COCONUT |
| MarBioAct-DB | A C | 83,052 compounds | built from CMNPD, NPASS and others |
| CMAUP 2.0 | D | 44,984 skeletons | subset of NPASS |
| CyanoMetDB v3 | E | 2,857 skeletons | reference per compound; small |
| StreptomeDB 4.0 | D | 8,552 compounds | no file link found |
| MarineNP | B | 74,507 | derived from COCONUT |
| ANPDB, LANaPDB | A B C | 11,000 to 13,000 | small, ANPDB is in THEOBROMA |
| CSIRO Australian Natural Products | E | not found | site did not answer |
| TCMBank, SymMap, TeroKit, IMPPAT 2.0 | D | 18,000 to 150,000 | not reachable or no structures |
| NPDBEjeCol, NAPRORE-CR | B | under 2,000 | too small |

### Lipids, peptides, sugars

| Resource | Found by | Reported size | Note |
|---|---|---|---|
| LIPID MAPS LMSD | A B C | about 44,000 skeletons | source of OP; about 22,000 generated |
| SwissLipids | A D | 779,701 | source of OP; mostly generated |
| LMISSD | B C D | not found | generated |
| CycPeptMPDB | B D | 3,214 skeletons | not proposed |
| CyclicPepedia | A B C | 8,744 | under 10,000 |
| DBAASP | D | 25,542 entries | no whole-peptide SMILES confirmed |
| Carbohydrate Structure Database | D | at most 8,953 fully defined | needs a converter; CC0 |
| GlyTouCan, GlyGen | A B C D | about 250,000; 29,000 | many not fully defined; no SMILES file found |
| Automated glycan assembly set | A | 690 | too small |

### Drugs, bioactivity, screening

| Resource | Found by | Reported size | Note |
|---|---|---|---|
| ChEMBL 37 | A B C | 2.9 million | source of OP |
| BindingDB | A B C | 1.46 million | source of OP |
| FDA registry (UNII / GSRS) | D E | see above | rank 2 |
| ECBD | A C | see above | dropped |
| Broad Institute in PubChem | E | 116,324 skeletons | reserve |
| PubChem tested compounds | A E | 5.3 million | includes ChEMBL |
| Probes & Drugs | A | see above | not proposed |
| Enveda-180 | A C | about 184,000 skeletons | Enamine compounds; measured; over 200 MB |
| JUMP Cell Painting | A B C | 115,684 skeletons | no stereochemistry |
| CO-ADD | C | 99,833 skeletons | 8% fully defined |
| NCI/DTP Open | A B C | 265,242 | 10% fully defined; licence not found |
| MLSMR, Tox21 in PubChem | E | 406,097; 11,252 | MLSMR mostly in ChEMBL |
| LINCS L1000 | E | 11,710 skeletons | many isomers per skeleton |
| Broad Repurposing Hub | D | 6,711 skeletons | 96% in OP (earlier test) |
| Molport, MedChemExpress | B; E | 5.4 million; 130,236 | vendor catalogues |
| HiQBind | E | 12,398 skeletons | subset of the PDB ligands |
| PLINDER, ToxCast, NCATS | E, B | not found | not checked |
| DrugBank | A | not found | needs an account |
| Papyrus | A C | 1.27 million | mostly ChEMBL |
| LAGOM drug metabolites | D | 5,322 | from DrugBank; link not verified |
| BELKA | C | about 133 million | members not characterised singly |

### Crystals, NMR, spectra, chromatography

| Resource | Found by | Reported size | Note |
|---|---|---|---|
| PDB components | A B C | see above | rank 3 |
| Crystallography Open Database | A B C E | see above | dropped |
| CSD; transition-metal SMILES from it | C D | 206,982 (metals) | not open; no stereochemistry |
| OE62 | A | 61,489 | from the CSD |
| NMRexp | A B C | see above | reserve |
| Literature-agreed NMR | A | 51,443 skeletons | every compound is in PubChem |
| NMRBank | A B C | 146,425 skeletons | structures made from names |
| nmrshiftdb2 | A C | 55,444 skeletons | 31% fully defined |
| NMRGym | B C | 269,999 | access on request |
| FragHub | B | 417,185 skeletons | merges MSnLib, GNPS, MassBank; licence CC BY; not opened |
| GNPS, MULTIPLEX-SYNTHESIS | B C | 61,908; over 100,000 | pooled synthesis, identity not checked |
| MSnLib | A B C | 46,907 skeletons | in use |
| MassSpecGym | A B C | about 29,000 | in use |
| Spectraverse | A B | 44,234 skeletons | stereochemistry removed |
| MassBank, all | A C | about 18,500 skeletons | human part in use |
| MoNA in PubChem | E | 1.02 million | probably mostly predicted |
| NIST Mass Spectrometry in PubChem | E | 263,520 | 10% fully defined; restricted terms |
| NIST, mzCloud, METLIN 960K | A B C | 68,635 (NIST) | commercial or no file |
| MS-DIAL standards | E | 7,722 and 8,469 skeletons | merged libraries |
| MultiMS2, matchms library | B E | 2,899; not found | small; merge of others |
| METLIN SMRT | A B C | 79,890 skeletons | no licence; stereochemistry reports conflict |
| CMRT chiral chromatography | A C | 12,762 skeletons | 99% fully defined; no licence; little biology |
| METLIN-CCS, CCS in PubChem | C E | 27,633; 8,995 | no file; small |
| RepoRT, MetabFlow | C | 8,809; 3,200 | RepoRT measured in the earlier search |

### Environment, food, properties

| Resource | Found by | Reported size | Note |
|---|---|---|---|
| DSSTox / CompTox | A B C D | 1.2 to 1.4 million | file server refused downloads |
| ChemConnect | D | not found | possible open copy of DSSTox, 554 MB, not opened |
| PubChemLite | A B C | about 470,000 | one structure per skeleton |
| NORMAN SusDat | A B C | over 100,000 | suspected compounds, not opened |
| PubChem PFAS tree | D | 17,492 (CompTox part) | not shown to be made |
| OpenFoodTox 3.0 | D | 5,535 skeletons | small; CC BY-ND |
| GoodScents, Leffingwell | D E | about 4,000 to 5,000 skeletons | small |
| FooDB, T3DB, MiMeDB | A D | not found | FooDB is a source of OP; others blocked |
| Blood Exposome | B | 52,842 skeletons (our count) | in use |
| Melting points (Bradley; patents) | E | 19,381; 13,769 skeletons | mostly flat compounds; CC0 |
| IUPAC pKa, ThermoML, BigSolDB | E | 10,518; 8,255; 1,626 | small |
| DB for chromophore | D | 6,796 skeletons | dyes |

### Metabolic networks and general collections

| Resource | Found by | Reported size | Note |
|---|---|---|---|
| ChEBI | A B C | 188,758 keys | source of OP |
| HMDB, RefMet, KEGG, BRENDA, Rhea | A B C D | various | sources of OP |
| ModelSEED | D | 26,292 skeletons | from KEGG, MetaCyc, ChEBI, Rhea |
| MetaNetX 4.5 | A D | 199,804 keys | mostly SwissLipids and unclear entries |
| CTD, YMDB | D | none; 1,998 keys | no keys; old |
| PubChem | A B C | about 125 million | includes compounds never made |
| CAS Common Chemistry, ChemIDplus | D E | nearly 500,000; 387,803 | no file; names only |
| Thieme, Springer Nature in PubChem | E | 932,415; 786,474 | synthesis; no-derivatives or no licence |
| CHORISO, USPTO, Open Reaction Database | A B E | reactions | text-mined; products not counted |
| SureChEMBL | A B C | 31 million | patents, includes compounds never made |
| ZINC, Enamine, GDB, MolPILE, SAVI, CPSea | A B C D | various | computer-generated or catalogue |
| QM9-OR, GEOM, OPoly26, UpKast, CROWN | A C E | various | computed, or no data file |
| KNApSAcK, HERB, ETCM, PPDB, Norine, NA-DB, MetalCytoToxDB | B D E | not found | named, not checked or no file |
