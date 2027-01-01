# Why the datasets match OmniPath Metabo only in part

**Status:** 2027-01-02, release `2026.12.01`. The figures use this matching (X51). Numbers marked (test) come from
one-off tests whose scripts are not in the repository; all others are written by
step 06 (`06_extended_matching.Rmd`) to `data/derived/bio-benchmark-extended/matching_*.tsv`.

## Short answer

The matching works. Most compounds that do not match are not in OmniPath Metabo
(OP). They are mainly rarely reported compounds, and some are left out by the
potency limit of the ChEMBL import. Better matching rules add less than one
percentage point, except for the FDA registry (3.3 points).

## How matching works

1. Each structure of a dataset gets an InChIKey: the one supplied, or one
   computed from its InChI or SMILES.
2. Its first block (the skeleton, without stereochemistry) is compared with every
   chemical entity of OP.
3. A match is graded: exact, same stereochemistry, other stereochemistry, or one
   side without stereochemistry.

Step 06 extends this. Both sides are reduced to the **compound**: without salt
partners, solvents, charge, stereochemistry and isotopes. Levels:

| Level | Rule | In OP? |
|---|---|---|
| Exact | same full InChIKey | yes |
| Same skeleton | same first block | yes |
| Without salt or charge | same first block of the compound | yes |
| Tautomer | hydrogens on other N, O or S atoms | yes |
| Not found | none of these | no |

A drug and its salts count once. Mixtures are left out and counted.

## Coverage

| Dataset | Compounds | First block only | Extended | Without ChEMBL and BindingDB |
|---|---|---|---|---|
| MassBank Human | 2,571 | 82.1% | 82.2% | 81.8% |
| Blood Exposome | 52,835 | 66.4% | 66.7% | 60.1% |
| MassSpecGym | 28,923 | 58.0% | 58.3% | 51.0% |
| PDB small molecules | 48,064 | 54.7% | 55.1% | 37.1% |
| FDA registry | 94,198 | 38.0% | 41.3% | 36.8% |
| LOTUS | 151,864 | 40.8% | 41.2% | 38.0% |
| COCONUT, filtered | 310,085 | 39.6% | 39.9% | 37.2% |
| CMNPD | 27,158 | 33.8% | 34.7% | 30.7% |
| MSnLib | 46,907 | 24.2% | 24.4% | 19.8% |

Counted per registered structure, where every salt of a drug counts again, the
FDA registry has 46.4%.

## Is the matching at fault?

- Of the COCONUT compounds from FooDB and ChEBI, both sources of OP, 99.99% and
  99.8% are found.
- Of the FDA compounds missed by structure, 0.1% are found by PubChem id (test).
- Altered compounds (a double bond removed or moved, an alcohol oxidised, a methyl
  group moved) are taken for the original in at most 0.3% of the cases.
- In 100 random pairs of the two new levels, the formulas agree for 88 of the 90
  that could be compared; the other two differ in how the charge is drawn.
- Entries of OP without an InChIKey are mostly generic structures and names of
  lipid species, which cannot match one exact compound (test).

## Why compounds are missing

**1. OP is large, but mostly not natural products** (test). Of 2.47 million
skeletons, 64% come only from drug-discovery sources and 19% only from SwissLipids.
About 17% come from the metabolite, food and pathway sources.

**2. Most missing compounds are rarely reported.** Datasets that share sources are
one group, so COCONUT and LOTUS do not count as two reports.

| Other groups that have the compound | Found in OP, range over the datasets |
|---|---|
| none | 7 to 60% |
| 1 | 65 to 79% |
| 2 | 92 to 94% |
| 3 | 97 to 100% |
| 4 | over 99.8% |

| Organisms of the compound in LOTUS | Compounds | Found in OP |
|---|---|---|
| 1 | 102,843 | 37% |
| 2 | 25,206 | 42% |
| 3 to 5 | 15,237 | 50% |
| 6 to 20 | 6,534 | 73% |
| 21 to 100 | 1,678 | 94% |
| over 100 | 366 | 98% |

Well-studied compounds are reported more often, so this also measures attention.

**3. The ChEMBL import has a potency limit.** The import code keeps compounds with
a pChEMBL value above 5, and a few others. Of the missing compounds, 7 to 21% are in
ChEMBL 36; for LOTUS these are 11% of all its compounds. In a random sample of 80
LOTUS compounds that ChEMBL has and OP lacks, 79 had no value above 5; all 80 of a
comparison group from OP had one (test). BindingDB has the same limit; its full list
was not checked. The code was read in a copy of 11 December 2026, which may differ
from the one used for the release.

**4. Some collections are mainly synthetic.** MSnLib contains screening libraries,
and compounds that only it has are found in 7% of the cases.

## Rules that were tested and not used

| Rule | Result (test) |
|---|---|
| Ignore bond orders | 1 to 6 points more, but 65 to 90% of the extra pairs have other formulas: other compounds |
| Names and identifiers | almost nothing new; useful as a check |
| Related compounds | for about 40% of the missing sugar-bound LOTUS compounds the sugar-free part is in OP: related, not covered |

Not tested: lipid species (an exact lipid against a name such as "TG 52:2").

## Open

- Should the potency limit stay? A question for the maintainers of OP.
- The salt list, the COCONUT filter and the groups of datasets are proposed
  (`decision_log.md`, X46 to X48).
