"""
The datasets added to the benchmark, as uniform tables.

    prepare_new_datasets.py fetch   [dataset ...]   download missing raw files
    prepare_new_datasets.py lineage                 taxonomy of MIBiG (NCBI)
    prepare_new_datasets.py convert [dataset ...]   write the tables

The tables are the same as in analyses/bio-benchmark/prepare_datasets.py, and
so is the rule that turns a structure into an InChIKey: this script only adds
readers. The tables go to build/bio-benchmark-extended/<dataset>/. Datasets
of reactions have one more, pairs.parquet: substrate and product of each
reaction, as record ids, with what the dataset states about the reaction.
"""

import argparse
import csv
import json
import logging
import re
import sys
import tarfile
import time
import urllib.parse
import urllib.request
import xml.etree.ElementTree as ElementTree
import zipfile
from pathlib import Path
from typing import Any

import pandas as pd
import yaml

REPO_ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPO_ROOT / 'analyses' / 'bio-benchmark'))

import prepare_datasets as base  # noqa: E402

HERE = Path(__file__).resolve().parent
CONFIG = HERE / 'config' / 'datasets.yml'
# The shared functions read these three names of their module.
base.CONFIG = CONFIG
base.RAW = REPO_ROOT / 'data' / 'raw' / 'bio-benchmark-extended'
base.BUILD = REPO_ROOT / 'build' / 'bio-benchmark-extended'

TAXONOMY = 'https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi'
# Elements that are not metals, by atomic number; 0 is an open position.
NON_METALS = {
    0, 1, 2, 5, 6, 7, 8, 9, 10, 14, 15, 16, 17, 18, 33, 34, 35, 36, 52, 53, 54,
    85,
}
RANKS = ('domain', 'kingdom', 'phylum', 'class', 'genus', 'species')

log = logging.getLogger('bio-benchmark-extended')


def write_pairs(dataset: str, rows: Any) -> None:
    """
    Writes the reactions of a dataset.
    """

    folder = base.BUILD / dataset
    folder.mkdir(parents = True, exist_ok = True)
    pd.DataFrame(rows).to_parquet(folder / 'pairs.parquet', index = False)


# ---- Reactions ----------------------------------------------------------


def mite(folder: Path) -> base.Tables:
    """
    One row for each substrate or product of an example reaction. An entry is
    one enzyme; its reactions have a type and examples with structures.
    """

    rows, stated, pairs = [], [], []
    left_out: dict[str, int] = {}

    with zipfile.ZipFile(folder / 'mite_data-1.33.zip') as archive:

        names = sorted(
            n for n in archive.namelist()
            if re.search(r'/mite_data/data/MITE\d+\.json$', n)
        )
        entries = [json.loads(archive.read(n)) for n in names]

    for entry in entries:

        if entry['status'] != 'active':

            reason = f'entry {entry["status"]}'
            left_out[reason] = left_out.get(reason, 0) + 1
            continue

        enzyme = entry['enzyme']

        for i, kind in enumerate(entry['reactions']):

            for j, example in enumerate(kind['reactions']):

                reaction = f'{entry["accession"]}:{i}:{j}'
                records = []

                for role, smiles in (
                    ('substrate', example['substrate']),
                    *(('product', p) for p in example['products']),
                ):

                    record = f'{reaction}:{len(records)}'
                    records.append(record)
                    rows.append({'record': record, 'smiles': smiles})
                    stated.append((record, 'role', role))
                    stated += [
                        (record, 'reaction_type', t)
                        for t in kind['tailoring']
                    ]

                pairs += [
                    {
                        'substrate': records[0],
                        'product': product,
                        'reaction': reaction,
                        'type': kind_name,
                        'enzyme': (enzyme.get('databaseIds') or {}).get(
                            'uniprot',
                        ),
                        'system': None,
                        'source': 'MITE',
                    }
                    for product in records[1:]
                    for kind_name in kind['tailoring']
                ]

    write_pairs('mite', pairs)

    return (
        base.table(pd.DataFrame(rows)),
        pd.DataFrame(stated, columns = ['record', 'field', 'term']),
        left_out,
    )


def system_group(text: str, rules: pd.DataFrame) -> str:
    """
    Group of a biological system, by the first pattern that fits.
    """

    if text in ('', 'NA'):

        return 'Not given'

    for pattern, group in rules.itertuples(index = False):

        if re.search(pattern, text, flags = re.IGNORECASE):

            return group

    return 'Other'


def transformations(folder: Path) -> base.Tables:
    """
    One row for each PubChem compound that is part of a transformation.
    """

    steps = pd.read_csv(
        folder / 'PubChem_all_transformations_wExtraInfo.csv',
        dtype = str,
        keep_default_na = False,
    )
    compounds = pd.read_csv(
        folder / 'Transformations_CID_Info_all.csv',
        dtype = str,
    ).drop_duplicates('CID')
    ends = ['predecessorcid', 'successorcid']
    used = set(steps[ends[0]]) | set(steps[ends[1]])
    compounds = compounds[compounds['CID'].isin(used)].reset_index(drop = True)
    known = steps[ends].isin(set(compounds['CID'])).all(axis = 1)
    records = base.table({
        'record': compounds['CID'],
        'name': compounds['Title'],
        'database_id': 'CID:' + compounds['CID'],
        'inchikey': compounds['InChIKey'],
        'inchi': compounds['InChI'],
        'smiles': compounds['SMILES'],
    })
    rules = pd.read_csv(HERE / 'config' / 'biosystem_groups.tsv', sep = '\t')
    steps['system'] = [system_group(t, rules) for t in steps['biosystem']]
    # "S73 | METXBIODB | Metabolite Reaction Database ..." or "ChEMBL".
    steps['source'] = steps['datasetref'].str.split(' | ', regex = False).map(
        lambda parts: parts[1] if len(parts) > 1 else parts[0],
    )
    other = steps.loc[steps['system'] == 'Other', 'biosystem']
    log.info('systems without a group: %s', dict(other.value_counts().head(25)))
    steps = steps[known]
    write_pairs('transformations', {
        'substrate': steps[ends[0]],
        'product': steps[ends[1]],
        'reaction': steps.index.astype(str),
        'type': steps['transformation'].replace('', None),
        'enzyme': steps['enzyme'].replace('', None),
        'system': steps['system'],
        'source': steps['source'],
    })
    long = pd.concat([
        pd.DataFrame({
            'record': steps[end],
            'role': role,
            'system': steps['system'],
            'source': steps['source'],
        })
        for end, role in zip(ends, ('substrate', 'product'), strict = True)
    ]).melt('record', var_name = 'field', value_name = 'term')

    return records, long.drop_duplicates(), {
        'transformation, compound not in the table': int((~known).sum()),
    }


# ---- Organisms ----------------------------------------------------------


def mibig_entries(folder: Path) -> list[dict]:
    """
    All entries of MIBiG, also the retired ones.
    """

    with tarfile.open(folder / 'mibig_json_5.0.tar.gz') as archive:

        return [
            json.load(archive.extractfile(member))
            for member in archive.getmembers()
            if member.name.endswith('.json')
        ]


def lineage() -> None:
    """
    The ranks above every organism of MIBiG, from NCBI Taxonomy. MIBiG gives
    the taxon id, so this adds no origin, only the group of a stated one.
    """

    folder = base.RAW / 'mibig'
    wanted = sorted({
        str(e['taxonomy']['ncbiTaxId']) for e in mibig_entries(folder)
    })
    rows = []

    for start in range(0, len(wanted), 200):

        query = urllib.parse.urlencode({
            'db': 'taxonomy',
            'id': ','.join(wanted[start:start + 200]),
            'retmode': 'xml',
        }).encode()

        with urllib.request.urlopen(TAXONOMY, query, timeout = 60) as response:

            tree = ElementTree.parse(response)

        for taxon in tree.getroot():

            ranks = {
                t.findtext('Rank'): t.findtext('ScientificName')
                for t in (*taxon.findall('LineageEx/Taxon'), taxon)
            }
            # NCBI called the domain "superkingdom" until 2025.
            ranks.setdefault('domain', ranks.get('superkingdom'))
            merged = [i.text for i in taxon.findall('AkaTaxIds/TaxId')]
            rows += [
                {'taxon': i, **{r: ranks.get(r) for r in RANKS}}
                for i in (taxon.findtext('TaxId'), *merged)
            ]

        time.sleep(0.5)

    table = pd.DataFrame(rows).drop_duplicates('taxon')
    table[table['taxon'].isin(wanted)].sort_values('taxon').to_csv(
        folder / 'ncbi_lineage.tsv',
        sep = '\t',
        index = False,
    )
    missing = set(wanted) - set(table['taxon'])
    log.info('%d taxa, not found: %s', len(wanted), sorted(missing))


def mibig(folder: Path) -> base.Tables:
    """
    One row for each compound of a gene cluster.
    """

    lineages = pd.read_csv(
        folder / 'ncbi_lineage.tsv',
        sep = '\t',
        dtype = str,
        keep_default_na = False,
    ).set_index('taxon').to_dict('index')
    rows, stated = [], []
    left_out: dict[str, int] = {}

    for entry in mibig_entries(folder):

        for i, compound in enumerate(entry['compounds']):

            reason = (
                f'entry {entry["status"]}' if entry['status'] != 'active' else
                'no structure' if not compound.get('structure') else
                'partial structure' if compound.get('partial_structure') else
                None
            )

            if reason:

                left_out[reason] = left_out.get(reason, 0) + 1
                continue

            record = f'{entry["accession"]}:{i}'
            rows.append({
                'record': record,
                'name': compound['name'],
                'smiles': compound['structure'],
            })
            taxon = str(entry['taxonomy']['ncbiTaxId'])
            stated += [
                (record, 'organism', entry['taxonomy']['name']),
                (record, 'ncbi_taxon', taxon),
                *(
                    (record, rank, name)
                    for rank, name in lineages.get(taxon, {}).items()
                    if name
                ),
                *(
                    (record, 'cluster_class', c['class'])
                    for c in entry['biosynthesis']['classes']
                ),
            ]

    return (
        base.table(pd.DataFrame(rows)),
        pd.DataFrame(stated, columns = ['record', 'field', 'term']),
        left_out,
    )


def cmnpd(folder: Path) -> base.Tables:
    """
    One row for each compound. The downloads do not name the organisms; only
    the web pages do. So the whole dataset has one context: marine.
    """

    frame = pd.read_csv(
        folder / 'CMNPD_1.0_calc_prop.tsv',
        sep = '\t',
        dtype = str,
        usecols = [
            'COMPOUND_ID',
            'SMILES',
            'STANDARD_INCHI',
            'STANDARD_INCHI_KEY',
        ],
        encoding = 'utf-8-sig',
    )
    records = base.table({
        'record': frame['COMPOUND_ID'],
        'database_id': frame['COMPOUND_ID'],
        'inchikey': frame['STANDARD_INCHI_KEY'],
        'inchi': frame['STANDARD_INCHI'],
        'smiles': frame['SMILES'],
    })

    return records, base.context(records['record'], origin = 'marine'), {}


# ---- Tissues ------------------------------------------------------------


def brainatlas(folder: Path) -> base.Tables:
    """
    One row for each annotated feature. Every feature has a value above zero
    in every sample of all ten regions, so the regions do not tell compounds
    apart. The context is the brain as a whole.
    """

    frame = pd.read_excel(
        folder / '41467_2021_26310_MOESM5_ESM.xlsx',
        header = None,
        dtype = object,
    )
    top = frame.index[frame[0] == '#'][0]
    header = frame.loc[top]
    region = frame.loc[frame.index[frame[14] == 'Region'][0]]
    body = frame.loc[top + 1:]
    body = body[body[0].notna()]
    samples = [
        c for c in frame.columns
        if c > 14 and isinstance(region[c], str) and region[c] != 'poolQC'
    ]
    empty = body[samples].apply(pd.to_numeric, errors = 'coerce').fillna(0) <= 0

    if empty.to_numpy().any():

        raise ValueError('brainatlas: values are missing; use the regions')

    at = {name: c for c, name in header.items() if isinstance(name, str)}
    records = base.table({
        'record': body[0].astype(str),
        'name': body[at['Annotation']],
        'inchikey': body[at['INCHIKEY']],
        'smiles': body[at['SMILES']],
    })

    return records, base.context(
        records['record'],
        tissue = 'brain',
        organism = 'Mus musculus',
        annotation = body[at['MSI level']],
    ), {}


def coma(folder: Path) -> base.Tables:
    """
    One row for each feature. A feature counts as detected in an organ by the
    rule `detected_share` of config.yml.
    """

    settings = yaml.safe_load((HERE / 'config' / 'config.yml').read_text())
    frame = pd.read_excel(
        folder / 'complete_data_set.xlsx',
        header = None,
        dtype = object,
    )
    top = frame.index[frame[18] == 'Unit'][0]
    organ = frame.loc[frame.index[frame[18] == 'Matrix'][0]]
    at = {name: c for c, name in frame.loc[top].items() if name is not None}
    body = frame.loc[top + 1:]
    # The file ends with the expression of clock genes.
    measured = body[at['INCHIKEY']].notna()
    left_out = {'no InChIKey (clock genes)': int((~measured).sum())}
    body = body[measured]
    records = base.table({
        'record': body.index.astype(str),
        'name': body[at['Metabolite name (short)']],
        'inchikey': body[at['INCHIKEY']],
    })
    values = body[[c for c in frame.columns if c > 18]].apply(
        pd.to_numeric,
        errors = 'coerce',
    )
    found = []

    for name in organ[19:].dropna().unique():

        columns = [c for c in values.columns if organ[c] == name]
        share = (values[columns] > 0).mean(axis = 1)
        found.append(base.context(
            records.loc[
                (share >= settings['detected_share']).to_numpy(),
                'record',
            ],
            tissue = name,
        ))

    return records, pd.concat([
        *found,
        base.context(records['record'], organism = 'Rattus norvegicus'),
    ]), left_out


# ---- Structures only ----------------------------------------------------


def coconut(folder: Path) -> base.Tables:
    """
    One row for each compound. Compounds that only vendors or general
    collections list stay in the table, but are not main records.
    """

    frame = pd.read_csv(
        folder / 'coconut_csv-01-2027.zip',
        dtype = str,
        usecols = [
            'identifier',
            'name',
            'canonical_smiles',
            'standard_inchi',
            'standard_inchi_key',
            'collections',
            'organisms',
        ],
    )
    general = set((HERE / 'config' / 'coconut_general_collections.txt')
                  .read_text().splitlines())
    collections = frame['collections'].fillna('').map(
        lambda text: {c.strip() for c in text.split('|')} - {''},
    )
    main = collections.map(lambda names: bool(names - general))
    records = base.table({
        'record': frame['identifier'],
        'name': frame['name'],
        'database_id': frame['identifier'],
        'inchikey': frame['standard_inchi_key'],
        'inchi': frame['standard_inchi'],
        'smiles': frame['canonical_smiles'],
        'main': main,
    })
    organisms = frame['organisms'].fillna('').map(
        lambda text: sorted({o.strip() for o in text.split('|')} - {''}),
    )
    stated = pd.concat([
        pd.DataFrame({
            'record': frame['identifier'],
            'field': field,
            'term': terms,
        }).explode('term').dropna(subset = 'term')
        for field, terms in (
            ('collection', collections.map(sorted)),
            ('organism', organisms),
        )
    ])

    return records, stated, {
        'only in vendor or general collections (kept, not main)': int(
            (~main).sum(),
        ),
    }


def unii(folder: Path) -> base.Tables:
    """
    One row for each registered substance with a structure.
    """

    with (
        zipfile.ZipFile(folder / 'UNII_Data.zip') as archive,
        archive.open('UNII_Records_4Aug2026.txt') as handle,
    ):

        frame = pd.read_csv(
            handle,
            sep = '\t',
            dtype = str,
            quoting = csv.QUOTE_NONE,
            encoding_errors = 'replace',
        )

    written = frame['SMILES'].notna()
    substance = frame['INGREDIENT_TYPE'] == 'INGREDIENT SUBSTANCE'
    left_out = {
        'no structure': int((~written).sum()),
        'ionic moiety or fragment': int((written & ~substance).sum()),
    }
    frame = frame[written & substance].reset_index(drop = True)
    records = base.table({
        'record': frame['UNII'],
        'name': frame['DISPLAY_NAME'],
        'database_id': 'UNII:' + frame['UNII'],
        'inchikey': frame['INCHIKEY'],
        'smiles': frame['SMILES'],
    })

    return records, base.context(
        records['record'],
        pubchem = frame['PUBCHEM'],
    ), left_out


def pdbligands(folder: Path) -> base.Tables:
    """
    One row for each organic component of the PDB without metals and with at
    least six heavy atoms. Ions, solvents and metal clusters are left out.
    """

    from rdkit import Chem, RDLogger

    RDLogger.DisableLog('rdApp.*')
    frame = pd.read_csv(
        folder / 'Components-smiles-stereo-oe.smi',
        sep = '\t',
        header = None,
        names = ['smiles', 'id', 'name'],
        dtype = str,
        quoting = csv.QUOTE_NONE,
        keep_default_na = False,
    )

    def reason(smiles: str) -> str | None:

        mol = Chem.MolFromSmiles(smiles)

        if mol is None:

            return 'SMILES not readable'

        elements = {a.GetAtomicNum() for a in mol.GetAtoms()}

        return (
            'metal' if elements - NON_METALS else
            'no carbon or fewer than six heavy atoms'
            if 6 not in elements or mol.GetNumHeavyAtoms() < 6 else
            None
        )

    why = frame['smiles'].map(reason)
    frame = frame[why.isna()].reset_index(drop = True)
    records = base.table({
        'record': frame['id'],
        'name': frame['name'],
        'database_id': 'PDB:' + frame['id'],
        'smiles': frame['smiles'],
    })

    return records, base.context(
        records['record'],
        component = frame['id'],
    ), {str(k): int(n) for k, n in why.value_counts().items()}


READERS = {
    f.__name__: f
    for f in (
        mite,
        transformations,
        mibig,
        cmnpd,
        brainatlas,
        coma,
        coconut,
        unii,
        pdbligands,
    )
}


def main() -> None:

    registry = yaml.safe_load(CONFIG.read_text())
    parser = argparse.ArgumentParser(description = __doc__.split('\n\n')[0])
    parser.add_argument('command', choices = ('fetch', 'lineage', 'convert'))
    parser.add_argument('datasets', nargs = '*')
    args = parser.parse_args()
    unknown = set(args.datasets) - set(registry)

    if unknown:

        parser.error(f'unknown dataset: {", ".join(sorted(unknown))}')

    if args.command == 'lineage':

        lineage()
        return

    # convert() of the shared script looks a reader up by its name.
    vars(base).update(READERS)

    for name in args.datasets or registry:

        getattr(base, args.command)(name, registry[name])


if __name__ == '__main__':

    sys.path.insert(0, str(REPO_ROOT / 'python'))

    from utils.log import configure_pipeline_log

    configure_pipeline_log('bio-benchmark-extended')
    main()
