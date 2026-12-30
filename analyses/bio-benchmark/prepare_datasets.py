"""
Published datasets as uniform tables, with one InChIKey per structure.

    prepare_datasets.py fetch   [dataset ...]   download missing raw files
    prepare_datasets.py convert [dataset ...]   write the tables

The tables go to build/bio-benchmark/<dataset>/ (gitignored, compound level):

- records.parquet: one row for each record of the dataset, as published.
  `s` points to the structure, `main` says if it counts for the main result.
- structures.parquet: one row for each distinct structure as written, with
  the InChIKey and the route that led to it.
- context.parquet: what the dataset states about a key (organism, tissue,
  sample type, study), as written: `inchikey`, `field`, `term`.
- context_name.parquet (names sets only): the same for every name, with or
  without a key: `s`, `field`, `term`.

Two more tables: lotus/lineage.parquet (the ranks above each species) and
bloodexposome/study_names.parquet (every name that a study lists, also those
without a structure). `convert gine2026` writes the ClassyFire classes to
classes/gine2026.parquet.

One rule turns every structure into a key: a full InChIKey is kept as given,
else the InChI is hashed, else the SMILES is converted, else the name is
looked up in RefMet. Nothing is standardised: salts, charges and tautomers
stay as published.
"""

import argparse
import csv
import hashlib
import json
import logging
import os
import re
import subprocess
import sys
import urllib.request
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

from typing import Any

import pandas as pd
import yaml

REPO_ROOT = Path(__file__).resolve().parents[2]
CONFIG = Path(__file__).resolve().parent / 'config' / 'datasets.yml'
RAW = REPO_ROOT / 'data' / 'raw' / 'bio-benchmark'
BUILD = REPO_ROOT / 'build' / 'bio-benchmark'

FULL_KEY = re.compile(r'[A-Z]{14}-[A-Z]{10}-[A-Z]')
FIRST_BLOCK = re.compile(r'[A-Z]{14}')
# Start of the second block when a structure has neither stereochemistry
# nor isotopes.
FLAT_BLOCK = 'UHFFFAOY'
STRUCTURE = ('inchikey', 'inchi', 'smiles')

log = logging.getLogger('bio-benchmark')
Tables = tuple[pd.DataFrame, pd.DataFrame, dict[str, int]]


# ---- Raw files ----------------------------------------------------------


def digest(path: Path, algorithm: str) -> str:
    """
    Hex digest of a file.
    """

    with open(path, 'rb') as handle:

        return hashlib.file_digest(handle, algorithm).hexdigest()


def check_raw(dataset: str, spec: dict) -> None:
    """
    Stops if a raw file is missing or differs from the registry.
    """

    folder = RAW / dataset

    for entry in spec['files']:

        if 'glob' in entry:

            paths = sorted(folder.glob(entry['glob']))

            if len(paths) != entry['count']:

                raise ValueError(
                    f'{dataset}: {len(paths)} files match {entry["glob"]}, '
                    f'expected {entry["count"]}',
                )

            if 'sha256_of_list' in entry:

                # Same text as `find . | sort | xargs shasum -a 256`.
                listing = ''.join(
                    f'{digest(p, "sha256")}  ./{p.relative_to(folder)}\n'
                    for p in paths
                )
                found = hashlib.sha256(listing.encode()).hexdigest()

                if found != entry['sha256_of_list']:

                    raise ValueError(f'{dataset}: files differ: {found}')

            continue

        path = folder / entry['name']

        for algorithm in ('sha256', 'md5'):

            if algorithm in entry:

                found = digest(path, algorithm)

                if found != entry[algorithm]:

                    raise ValueError(f'{path}: {algorithm} is {found}')


def fetch(dataset: str, spec: dict) -> None:
    """
    Downloads the files that are missing and have a URL.
    """

    for entry in spec['files']:

        if 'url' not in entry or (RAW / dataset / entry['name']).exists():

            continue

        path = RAW / dataset / entry['name']
        path.parent.mkdir(parents = True, exist_ok = True)
        partial = path.with_name(path.name + '.part')
        log.info('%s: downloading %s', dataset, entry['name'])

        with (
            urllib.request.urlopen(entry['url'], timeout = 60) as response,
            open(partial, 'wb') as out,
        ):

            while chunk := response.read(1 << 20):

                out.write(chunk)

        partial.rename(path)


# ---- Structure to InChIKey ----------------------------------------------


def inchi_from_smiles(smiles: str) -> str | None:
    """
    Standard InChI of a SMILES, None if RDKit cannot read it.
    """

    from rdkit import Chem

    mol = Chem.MolFromSmiles(smiles)

    return (Chem.MolToInchi(mol) or None) if mol is not None else None


def key_from_inchi(inchi: str) -> str | None:
    """
    InChIKey of an InChI, None if it cannot be hashed.
    """

    from rdkit import Chem

    key = Chem.InchiToInchiKey(inchi)

    return key if key and FULL_KEY.fullmatch(key) else None


def layers(inchi: str | None) -> dict[str, bool | None]:
    """
    What the layers of an InChI state: stereochemistry, isotopes, charge
    (a charge or proton layer) and several components.
    """

    if not inchi:

        return dict.fromkeys(('stereo', 'isotope', 'charged', 'mixture'))

    main, _, isotopic = inchi.partition('/i')
    parts = main.split('/')[1:]

    return {
        'stereo': any(p[:1] in ('t', 'b') for p in parts[1:]),
        'isotope': bool(isotopic),
        'charged': any(p[:1] in ('q', 'p') for p in parts[1:]),
        'mixture': '.' in parts[0] if parts else None,
    }


def translate(row: tuple[str | None, str | None, str | None]) -> dict:
    """
    One structure as written, to its key.

    Args:
        row: InChIKey (full or first block), InChI and SMILES as given.

    Returns:
        `key`, `route` (inchikey, inchi or smiles), `failure` (why there is
        no key), `computed_key` (from the InChI or SMILES, to check a given
        key) and the layers.
    """

    from rdkit import RDLogger

    RDLogger.DisableLog('rdApp.*')
    given, inchi, smiles = row
    full = given if given and FULL_KEY.fullmatch(given) else None
    computed, route, used = None, None, None

    if inchi:

        computed, route, used = key_from_inchi(inchi), 'inchi', inchi

    if not computed and smiles:

        used = inchi_from_smiles(smiles)
        computed = key_from_inchi(used) if used else None
        route = 'smiles'

    failure = None

    if full:

        route = 'inchikey'

    elif not computed:

        written = [n for n, v in (('InChI', inchi), ('SMILES', smiles)) if v]
        failure = (
            f'{" and ".join(written)} not readable' if written else
            'malformed InChIKey' if given else
            'no structure'
        )
        route = None

    # The second block of a given key can say more than a flat SMILES.
    key = full or computed
    known = layers(used if computed else None)

    if full and full != computed:

        layered = full[15:23] != FLAT_BLOCK
        known['stereo'] = layered and not known['isotope']

    return {
        'key': key,
        'route': route,
        'failure': failure,
        'computed_key': computed,
        **known,
    }


def lipid_notation(name: str) -> str:
    """
    A lipid name of MoTrPAC in the notation of RefMet.

    `PC(38:4)_lp_c` becomes `PC 38:4` (the suffix is the platform and a
    letter for an unresolved isomer), `SM(d18:1/16:0)` becomes
    `SM 18:1;O2/16:0`. Of alternatives (`PC(P-36:4)/PC(O-36:5)`) no choice
    is made.
    """

    name = re.sub(r'_[a-z]{2}(_[a-z]+)?$', '', name)
    match = re.fullmatch(r'([A-Za-z0-9]+)\(([^()]*\d+:\d+[^()]*)\)', name)

    if not match:

        return name

    return f'{match[1]} ' + re.sub(r'\bd(\d+:\d+)', r'\1;O2', match[2])


def refmet_keys(names: pd.Series) -> pd.DataFrame:
    """
    RefMet's InChIKey of each distinct name: exact name first, then the
    name in RefMet's lipid notation.
    """

    table = pd.read_csv(RAW / 'refmet' / 'refmet.csv', dtype = str)
    table.columns = table.columns.str.strip()
    keys = dict(zip(table['refmet_name'], table['inchi_key'], strict = True))
    rows = []

    for name in names:

        adjusted = lipid_notation(name) if name else None
        found = name if name in keys else adjusted if adjusted in keys else None
        key = keys.get(found)
        key = key if isinstance(key, str) and FULL_KEY.fullmatch(key) else None
        rows.append({
            'key': key,
            'route': (
                None if key is None else
                'name' if found == name else
                'name, notation adjusted'
            ),
            'failure': (
                None if key else
                'no name' if not name else
                'name not in RefMet' if found is None else
                'RefMet gives no structure'
            ),
            'computed_key': None,
            **layers(None),
            'stereo': None if key is None else key[15:23] != FLAT_BLOCK,
        })

    return pd.DataFrame(rows)


# ---- Readers ------------------------------------------------------------
#
# Each returns the records (columns `record`, `name`, `database_id`, `main`
# and the structure as written), the context (`record`, `field`, `term`) and
# the rows it left out, by reason.


def table(columns: dict[str, Any]) -> pd.DataFrame:
    """
    Records with every standard column, empty text as missing.
    """

    frame = pd.DataFrame(columns)

    for column in ('name', 'database_id', *STRUCTURE):

        if column not in frame:

            frame[column] = None

        text = frame[column].astype('object')
        frame[column] = text.where(text.notna() & (text != ''), None)

    if 'main' not in frame:

        frame['main'] = True

    return frame


def context(record: pd.Series, **fields: Any) -> pd.DataFrame:
    """
    Long table of what each record states, without missing values.
    """

    return pd.concat(
        [
            pd.DataFrame({'record': record, 'field': field, 'term': values})
            for field, values in fields.items()
        ],
        ignore_index = True,
    ).dropna(subset = 'term')


def massbankhuman(folder: Path) -> Tables:
    """
    Annotated features of the mzTab-M files. Levels 4 (formula) and 5
    (nothing) state no structure. A file is human if all of its samples that
    are not blanks are.
    """

    rows, stated, left_out = [], [], {}
    tissue = re.compile(r'^sample\[(\d+)\]-(species|tissue)\[1\]$')

    for path in sorted(folder.glob('HSA*/*.mztab')):

        samples: dict[str, dict[str, str]] = {}
        header: list[str] = []
        accession = path.parent.name
        features = []

        with open(path, encoding = 'utf-8') as handle:

            for line in handle:

                parts = line.rstrip('\n').split('\t')

                if parts[0] == 'MTD' and (found := tissue.match(parts[1])):

                    # [cv, accession, name, value]; the name may be quoted.
                    value = parts[2].strip()[1:-1]
                    cv = next(csv.reader([value], skipinitialspace = True))
                    samples.setdefault(found[1], {})[found[2]] = cv[2].strip()

                elif parts[0] == 'SMH':

                    header = parts

                elif parts[0] == 'SML':

                    features.append(dict(zip(header, parts, strict = True)))

        real = [
            s
            for s in samples.values()
            if 'blank' not in {v.lower() for v in s.values()}
        ]
        human = bool(real) and all(
            s.get('species') == 'Homo sapiens' for s in real
        )
        types = {s['tissue'] for s in real if s.get('tissue')}

        for f in features:

            level = f['reliability']

            if level not in ('2', '3'):

                reason = f'annotation level {level}'
                left_out[reason] = left_out.get(reason, 0) + 1
                continue

            value = {k: None if v == 'null' else v for k, v in f.items()}
            record = f'{accession}:{f["SML_ID"]}'
            rows.append({
                'record': record,
                'name': value['chemical_name'],
                'database_id': value['database_identifier'],
                'inchi': value['inchi'],
                'smiles': value['smiles'],
                'main': human,
            })

            if len(types) == 1:

                stated.append((record, 'sample_type', next(iter(types))))

            stated.append((record, 'study', accession))

            if human:

                stated.append((record, 'organism', 'Homo sapiens'))

    return (
        table(pd.DataFrame(rows)),
        pd.DataFrame(stated, columns = ['record', 'field', 'term']),
        left_out,
    )


def lotus(folder: Path) -> Tables:
    """
    One row is a structure, an organism and a reference. The lineage is
    stated rank by rank, so that a class can be compared at any level.
    """

    frame = pd.read_csv(
        folder / '260413_frozen_metadata.csv.gz',
        dtype = str,
        na_values = ['NA'],
        keep_default_na = False,
    )
    frame = frame.replace('', None)
    records = table({
        'record': frame.index.astype(str),
        'name': frame['structure_nameTraditional'],
        'database_id': frame['structure_wikidata'],
        'inchikey': frame['structure_inchikey'],
        'inchi': frame['structure_inchi'],
        'smiles': frame['structure_smiles'],
    })
    ranks = {
        rank: frame[f'organism_taxonomy_{number}{rank}']
        for number, rank in (
            ('01', 'domain'),
            ('02', 'kingdom'),
            ('03', 'phylum'),
            ('04', 'class'),
            ('08', 'genus'),
            ('09', 'species'),
        )
    }
    lineage = pd.DataFrame(ranks).dropna(subset = 'species').drop_duplicates()
    BUILD.joinpath('lotus').mkdir(parents = True, exist_ok = True)
    lineage.to_parquet(BUILD / 'lotus' / 'lineage.parquet')
    stated = context(
        records['record'],
        organism = frame['organism_name'],
        ncbi_taxon = frame['organism_taxonomy_ncbiid'],
        **ranks,
    )

    return records, stated, {}


def bloodexposome(folder: Path) -> Tables:
    """
    One row for each PubChem compound. The SMILES has no stereochemistry, the
    key often has. Two smaller tables say which compounds metabolomics
    studies detected; the others come from the literature only.
    """

    frame = pd.read_csv(
        folder / 'blood_exposome_chemicals_july_2023.csv',
        dtype = str,
    )
    # Titles with a comma are not quoted in the Workbench table, and the
    # study id anchors the row.
    row = re.compile(r'^(.*),(\d+|NA|),([^,]*),(ST\d+),.*$')
    lines = (folder / 'metabolomics_wb_blood_july_2023.csv').read_text(
        encoding = 'utf-8',
    ).splitlines()[1:]
    found = [m for line in lines if (m := row.match(line))]
    pmc = pd.read_csv(
        folder / 'pmc_metabolomics_july_2023.csv',
        dtype = str,
        encoding = 'cp1252',
    )
    groups = {
        'Workbench blood studies': (
            {m[2] for m in found if m[2].isdigit()},
            {k[0] for m in found if (k := FULL_KEY.search(m[3]))},
        ),
        'PMC metabolomics papers': (
            set(pmc['CID'].dropna()),
            set(pmc['InChIKey'].dropna()),
        ),
    }
    records = table({
        'record': frame['CID'],
        'name': frame['Title'],
        'database_id': 'CID:' + frame['CID'],
        'inchikey': frame['InChIKey'],
        'smiles': frame['CanonicalSMILES'],
    })
    detected = {
        name: frame['CID'].isin(cids) | frame['InChIKey'].isin(keys)
        for name, (cids, keys) in groups.items()
    }
    # Every name of every study. The key is the one given, else the one of the
    # CID in the chemicals table; many lipid names have neither.
    names = pd.concat(
        [
            pd.DataFrame(
                [(m[4], m[1].strip('"'), m[2], m[3]) for m in found],
                columns = ['study', 'name', 'cid', 'inchikey'],
            ).assign(evidence = 'Workbench blood studies'),
            pmc.rename(columns = {
                'PMCID': 'study',
                'Title': 'name',
                'CID': 'cid',
                'InChIKey': 'inchikey',
            })[['study', 'name', 'cid', 'inchikey']].assign(
                evidence = 'PMC metabolomics papers',
            ),
        ],
        ignore_index = True,
    )
    given = names['inchikey'].str.extract(f'({FULL_KEY.pattern})')[0]
    by_cid = names['cid'].map(
        frame.drop_duplicates('CID').set_index('CID')['InChIKey'],
    )
    names['inchikey'] = given.where(given.notna(), by_cid)
    BUILD.joinpath('bloodexposome').mkdir(parents = True, exist_ok = True)
    names.drop(columns = 'cid').drop_duplicates().to_parquet(
        BUILD / 'bloodexposome' / 'study_names.parquet',
    )
    neither = ~pd.concat(detected.values(), axis = 1).any(axis = 1)
    stated = pd.concat([
        context(records['record'], sample_type = 'blood'),
        *(
            context(records['record'][mask], evidence = name)
            for name, mask in (
                *detected.items(),
                ('literature only', neither),
            )
        ),
    ])

    return records, stated, {
        'Workbench table, row not readable': len(lines) - len(found),
    }


def msnlib(folder: Path) -> Tables:
    """
    One row for each spectrum.
    """

    frame = pd.read_parquet(
        folder / 'msnlib_ms2.parquet',
        columns = ['identifier', 'smiles', 'inchikey'],
    )

    return (
        table({'record': frame['identifier'], **frame[['inchikey', 'smiles']]}),
        pd.DataFrame(columns = ['record', 'field', 'term']),
        {},
    )


def massspecgym(folder: Path) -> Tables:
    """
    One row for each spectrum. The InChIKey is the first block only, and the
    SMILES carries the stereochemistry.
    """

    frame = pd.read_csv(
        folder / 'MassSpecGym.tsv',
        sep = '\t',
        dtype = str,
        usecols = ['identifier', 'smiles', 'inchikey'],
    )

    return (
        table({'record': frame['identifier'], **frame[['inchikey', 'smiles']]}),
        pd.DataFrame(columns = ['record', 'field', 'term']),
        {},
    )


def gnpssynthesis(folder: Path) -> Tables:
    """
    One row for each spectrum. Each file also holds a MoNA export, which is
    another library and left out.
    """

    frame = pd.concat(
        [
            pd.read_csv(
                path,
                dtype = str,
                usecols = [
                    'spectrum_id',
                    'Compound_Name',
                    'Smiles',
                    'INCHI',
                    'InChIKey_smiles',
                    'GNPS_library_membership',
                ],
            )
            for path in sorted(folder.glob('*.csv'))
        ],
        ignore_index = True,
    )
    library = frame['GNPS_library_membership'].fillna('not stated')
    mine = library.str.contains('MULTIPLEX')
    left_out = {
        f'library {name}': int(n)
        for name, n in library[~mine].value_counts().items()
    }
    frame = frame[mine].reset_index(drop = True)

    return (
        table({
            'record': frame['spectrum_id'],
            'name': frame['Compound_Name'],
            'inchikey': frame['InChIKey_smiles'],
            'inchi': frame['INCHI'],
            'smiles': frame['Smiles'],
        }),
        pd.DataFrame(columns = ['record', 'field', 'term']),
        left_out,
    )


def workbench(folder: Path) -> Tables:
    """
    One row for each named metabolite of an analysis. Species and sample
    source belong to the study. A study with several cannot be assigned to
    one of them, so it states none.
    """

    single = {}

    for field, column in (
        ('organism', 'Latin name'),
        ('source', 'Sample source'),
    ):

        name = 'species' if field == 'organism' else 'source'
        listing = json.loads((folder / 'lists' / f'{name}.json').read_text())
        found: dict[str, set[str]] = {}

        for entry in listing.values():

            found.setdefault(entry['Study ID'], set()).add(entry[column])

        single[field] = {
            study: next(iter(values))
            for study, values in found.items()
            if len(values) == 1
        }

    rows = []

    for path in sorted((folder / 'studies').glob('ST*_metabolites.json')):

        found = json.loads(path.read_text())

        if isinstance(found, list):

            entries = found

        elif 'study_id' in found:

            entries = [found]

        else:

            entries = list(found.values())

        rows += [e for e in entries if isinstance(e, dict)]

    frame = pd.DataFrame(rows)
    records = table({
        'record': frame.index.astype(str),
        'name': frame['refmet_name'],
        'written_name': frame['metabolite_name'],
        'database_id': frame['refmet_id'],
    })
    study = frame['study_id']
    # Every name of every study, for the coverage per study.
    BUILD.joinpath('workbench').mkdir(parents = True, exist_ok = True)
    pd.DataFrame({
        'study': study,
        'organism': study.map(single['organism']),
        'name': frame['refmet_name'],
        'written_name': frame['metabolite_name'],
    }).drop_duplicates().to_parquet(
        BUILD / 'workbench' / 'study_names.parquet',
        index = False,
    )

    return (
        records,
        context(
            records['record'],
            organism = study.map(single['organism']),
            source = study.map(single['source']),
        ),
        {},
    )


def motrpac(folder: Path) -> Tables:
    """
    One row for each named feature of a tissue. The file is an R object.
    """

    code = (
        'x <- load(commandArgs(TRUE)[1]);'
        'write.table(get(x)[c("tissue", "metabolite_refmet",'
        '"metabolite_name")], sep = "\\t", quote = FALSE, row.names = FALSE)'
    )
    text = subprocess.run(
        ['Rscript', '-e', code, str(folder / 'METAB_FEATURE_ID_MAP.rda')],
        capture_output = True,
        text = True,
        check = True,
    ).stdout
    lines = [line.split('\t') for line in text.splitlines()]
    frame = pd.DataFrame(lines[1:], columns = lines[0]).replace('NA', None)
    records = table({
        'record': frame.index.astype(str),
        'name': frame['metabolite_refmet'],
        'written_name': frame['metabolite_name'],
        # Labelled internal standards were added, not measured in the rat.
        'main': ~frame['metabolite_refmet'].str.contains(
            r'istd\]',
            case = False,
            na = False,
        ),
    })

    return (
        records,
        context(
            records['record'],
            tissue = frame['tissue'],
            organism = 'Rattus norvegicus',
        ),
        {},
    )


# ---- Tables -------------------------------------------------------------


def convert(dataset: str, spec: dict) -> None:
    """
    Writes the three tables of one dataset and its reader summary.
    """

    check_raw(dataset, spec)
    records, stated, left_out = globals()[dataset](RAW / dataset)

    if not records['record'].is_unique:

        raise ValueError(f'{dataset}: record ids are not unique')

    by_name = spec['set'] == 'names'
    identity = ['name'] if by_name else list(STRUCTURE)
    structures = records[identity].drop_duplicates().reset_index(drop = True)
    structures.insert(0, 's', structures.index)
    records = records.merge(structures, on = identity, how = 'left')

    if by_name:

        check_raw('refmet', yaml.safe_load(CONFIG.read_text())['refmet'])
        converted = refmet_keys(structures['name'])

    else:

        # itertuples gives NaN for missing values in a mixed column.
        rows = [
            tuple(v if isinstance(v, str) else None for v in row)
            for row in structures[identity].itertuples(index = False)
        ]

        with ProcessPoolExecutor(max_workers = min(8, os.cpu_count())) as pool:

            converted = pd.DataFrame(
                pool.map(translate, rows, chunksize = 500),
            )

    structures = pd.concat([structures, converted], axis = 1)

    if len(records) != records['record'].nunique():

        raise ValueError(f'{dataset}: the join to structures added rows')

    folder = BUILD / dataset
    folder.mkdir(parents = True, exist_ok = True)

    if by_name:

        main_records = records.loc[records['main'], ['record', 's']]
        stated.merge(main_records, on = 'record')[
            ['s', 'field', 'term']
        ].drop_duplicates().to_parquet(folder / 'context_name.parquet')

    keyed = records.loc[records['main'], ['record', 's']].merge(
        structures[['s', 'key']].dropna(),
        on = 's',
    )
    stated = stated.merge(keyed[['record', 'key']], on = 'record')
    stated = (
        stated[['key', 'field', 'term']]
        .rename(columns = {'key': 'inchikey'})
        .drop_duplicates()
        .astype(str)
    )

    drop = [c for c in STRUCTURE if c in records]
    records.drop(columns = drop).to_parquet(folder / 'records.parquet')
    structures.to_parquet(folder / 'structures.parquet')
    stated.to_parquet(folder / 'context.parquet')

    import rdkit

    from rdkit import Chem

    summary = {
        'dataset': dataset,
        'version': str(spec['version']),
        'rdkit': rdkit.__version__,
        'inchi': Chem.GetInchiVersion(),
        'records': len(records),
        'left_out': left_out,
    }
    (folder / 'reader.json').write_text(json.dumps(summary, indent = 2))
    log.info(
        '%s: %d records, %d structures as written, %d keys',
        dataset,
        len(records),
        len(structures),
        structures['key'].nunique(),
    )


def gine2026(spec: dict) -> None:
    """
    ClassyFire classes of Giné et al. 2026, one row for each first block.

    Some organic compounds carry an inorganic class, for example alkaloids as
    "Homogeneous non-metal compounds". A structure with a carbon-carbon bond
    in the kingdom "Inorganic compounds" is flagged `implausible`; the class
    stays as published.
    """

    from rdkit import Chem, RDLogger

    RDLogger.DisableLog('rdApp.*')
    check_raw('gine2026', spec)
    folder = RAW / 'gine2026'
    ranks = ['kingdom', 'superclass', 'class', 'subclass', 'direct_parent']
    # SMILES hold line breaks, so the files need a real CSV reader.
    frames = [
        pd.read_csv(
            folder / f'{name}_database_classyfire.csv',
            dtype = str,
            usecols = [block, 'smiles', *ranks],
        ).rename(columns = {block: 'block1'})
        for name, block in (
            ('structure', 'inchikey_14chr'),
            ('spectra', 'InChIKey'),
        )
    ]
    frame = pd.concat(frames, ignore_index = True)
    frame = frame[
        frame['block1'].fillna('').str.fullmatch(FIRST_BLOCK.pattern)
        & frame['superclass'].notna()
    ].drop_duplicates('block1')
    bond = Chem.MolFromSmarts('[#6]~[#6]')

    def has_carbon_bond(smiles: Any) -> bool:

        if not isinstance(smiles, str):

            return False

        # Only the bonds matter, so odd valences need no check.
        mol = Chem.MolFromSmiles(smiles, sanitize = False)

        return mol is not None and mol.HasSubstructMatch(bond)

    inorganic = frame['kingdom'] == 'Inorganic compounds'
    frame['implausible'] = False
    frame.loc[inorganic, 'implausible'] = [
        has_carbon_bond(s) for s in frame.loc[inorganic, 'smiles']
    ]
    (BUILD / 'classes').mkdir(parents = True, exist_ok = True)
    frame.drop(columns = 'smiles').to_parquet(
        BUILD / 'classes' / 'gine2026.parquet',
    )
    log.info(
        'gine2026: %d first blocks with a class, %d implausible',
        len(frame),
        frame['implausible'].sum(),
    )


def main() -> None:

    registry = yaml.safe_load(CONFIG.read_text())
    parser = argparse.ArgumentParser(description = __doc__.split('\n\n')[0])
    parser.add_argument('command', choices = ('fetch', 'convert'))
    parser.add_argument('datasets', nargs = '*')
    args = parser.parse_args()
    unknown = set(args.datasets) - set(registry)

    if unknown:

        parser.error(f'unknown dataset: {", ".join(sorted(unknown))}')

    for name in args.datasets or registry:

        if args.command == 'fetch':

            fetch(name, registry[name])

        elif name == 'gine2026':

            gine2026(registry[name])

        elif registry[name]['set'] != 'lookup':

            convert(name, registry[name])


if __name__ == '__main__':

    sys.path.insert(0, str(REPO_ROOT / 'python'))

    from utils.log import configure_pipeline_log

    configure_pipeline_log('bio-benchmark')
    main()
