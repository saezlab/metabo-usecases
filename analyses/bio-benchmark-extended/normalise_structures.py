"""
The compound behind every structure, for the extended matching (step 06).

    normalise_structures.py forms    [--jobs N]
    normalise_structures.py controls [--jobs N]

Both sides, OmniPath Metabo (OP) and the datasets, get the same treatment:

1. Parts without carbon are removed, then the salt partners and solvents of
   `config/salt_partners.tsv`, as long as another part is left.
2. What is left is neutralised, without stereochemistry and isotopes. Two or
   more different parts are a mixture: not one compound, so it has no main part.
3. `main` is the first InChIKey block of that compound, `tautomer` the same
   for all ways to place its hydrogens on N, O and S; `smiles` is its structure
   if parts were removed.

forms:    build/.../forms/<dataset>.parquet and op.parquet, one row per first
          block.
controls: build/.../forms/controls.parquet. Real compounds are altered into
          other compounds; no rule may see the altered one as the same.
"""

import argparse
import hashlib
import sys
import time
from collections.abc import Callable, Iterable
from multiprocessing import Pool

import pandas as pd
import yaml
from rdkit import Chem, RDLogger
from rdkit.Chem import AllChem, rdMolHash
from rdkit.Chem.MolStandardize import rdMolStandardize

from chemical_space import HERE, ROOT, SEED, connect

RDLogger.DisableLog('rdApp.*')
SETTINGS = yaml.safe_load((HERE / 'config' / 'config.yml').read_text())
BASE = yaml.safe_load(
    (ROOT / 'analyses/bio-benchmark/config/config.yml').read_text(),
)
BUILD = ROOT / SETTINGS['build_directory']
FORMS = BUILD / 'forms'
STARTED = time.time()
UNCHARGER = rdMolStandardize.Uncharger()
COLUMNS = [
    'block1',
    'status',
    'main',
    'tautomer',
    'parts',
    'removed',
    'smiles',
]
# Changes that give another compound, as reactions.
ALTERED = {
    'double bond removed': '[C:1]=[C:2]>>[C:1][C:2]',
    'alcohol to ketone or aldehyde': (
        '[C;X4;H1,H2;!$(C([OH])[O,N]):1]-[OX2H:2]>>[C:1]=[O:2]'
    ),
    'double bond moved': (
        '[C;X4;H1,H2,H3;!$(C[#7,#8,#16]);!$(C[C,c]=,:[#7,#8,#16]):1]'
        '[C;!$(C[#7,#8,#16]):2]=[C;!$(C[#7,#8,#16]);!$(CC=[#7,#8,#16]):3]'
        '>>[C:1]=[C:2][C:3]'
    ),
    'methyl group moved on a ring': (
        '[CH3:1][c:2][cH:3]>>[cH:2][c:3][CH3:1]'
    ),
}


def say(text: str) -> None:
    """
    Progress with the time since the start.
    """

    print(f'{time.time() - STARTED:6.0f} s  {text}', flush = True)


def neutral(mol: Chem.Mol) -> Chem.Mol:
    """
    Neutral form without stereochemistry and isotopes.
    """

    mol = UNCHARGER.uncharge(mol)
    Chem.RemoveStereochemistry(mol)

    for atom in mol.GetAtoms():

        atom.SetIsotope(0)

    return Chem.MolFromSmiles(Chem.MolToSmiles(mol))


def first_block(mol: Chem.Mol) -> str:
    """
    First InChIKey block, which leaves out stereochemistry.
    """

    return Chem.MolToInchiKey(mol)[:14]


PARTNERS = {
    first_block(neutral(Chem.MolFromSmiles(s)))
    for s in pd.read_csv(
        HERE / 'config' / 'salt_partners.tsv',
        sep = '\t',
    )['smiles']
}


def tautomer(mol: Chem.Mol) -> str:
    """
    Short hash of the structure without the places of its mobile hydrogens.
    """

    text = rdMolHash.MolHash(mol, rdMolHash.HashFunction.HetAtomTautomer)

    return hashlib.md5(text.encode()).hexdigest()


def forms(text: str) -> dict:
    """
    Status, main part and tautomer hash of a SMILES or InChI.
    """

    read = Chem.MolFromInchi if text.startswith('InChI=') else (
        Chem.MolFromSmiles
    )
    mol = read(text)

    if mol is None or mol.GetNumAtoms() == 0:

        return {'status': 'not readable'}

    parts = Chem.GetMolFrags(mol, asMols = True)
    organic = [
        p for p in parts
        if any(a.GetAtomicNum() == 6 for a in p.GetAtoms())
    ]
    found = {first_block(n): n for n in map(neutral, organic or parts)}
    left = {b: m for b, m in found.items() if b not in PARTNERS} or found
    result = {'parts': len(parts), 'removed': len(parts) > 1}

    if len(left) > 1:

        return {'status': 'mixture', **result}

    (block, compound), = left.items()

    return {
        'status': 'compound',
        'main': block,
        'tautomer': tautomer(compound),
        # The map needs the structure only where it is not the given one.
        'smiles': Chem.MolToSmiles(compound) if len(parts) > 1 else None,
        **result,
    }


def row(given: tuple[str, str]) -> dict:
    """
    Forms of one first block; RDKit raises for a few unusual structures.
    """

    block1, text = given

    try:

        return {'block1': block1, **forms(text)}

    except Exception:  # RDKit has no common base class for its errors

        return {'block1': block1, 'status': 'not readable'}


def write(name: str, rows: Iterable[tuple[str, str]], pool: Pool) -> None:
    """
    One table of forms.
    """

    table = pd.DataFrame(
        pool.imap(row, rows, chunksize = 500),
    ).reindex(columns = COLUMNS)
    # A table without salts has no SMILES, but the column needs a type.
    table['smiles'] = table['smiles'].astype('string')
    table.to_parquet(FORMS / f'{name}.parquet', index = False)
    say(f'{name}: {table["status"].value_counts().to_dict()}')


def dataset_rows(con: 'duckdb.DuckDBPyConnection', name: str) -> list:  # noqa: F821
    """
    First block and one structure of the main records of a dataset.
    """

    folder = next(
        f for f in (BUILD / name, ROOT / BASE['build_directory'] / name)
        if f.exists()
    )

    return con.execute(f"""
        SELECT left(key, 14), min(coalesce(smiles, inchi))
        FROM read_parquet('{folder}/structures.parquet')
        WHERE key IS NOT NULL AND coalesce(smiles, inchi) IS NOT NULL
          AND s IN (SELECT s FROM read_parquet('{folder}/records.parquet')
                    WHERE main)
        GROUP BY 1 ORDER BY 1
    """).fetchall()


def make_forms(pool: Pool) -> None:
    """
    Forms of the datasets and of OP.
    """

    con = connect(BASE)

    for name in SETTINGS['figure_datasets']:

        write(name, dataset_rows(con, name), pool)

    write('op', con.execute("""
        SELECT e.group_connectivity,
               coalesce(min(i.id) FILTER (i.ns = 'smiles'),
                        min(i.id) FILTER (i.ns = 'inchi'))
        FROM entity e JOIN entity_identifier i USING (entity_n)
        WHERE e.entity_type = 'chemical_entity'
          AND coalesce(e.group_connectivity, '') <> ''
          AND i.ns IN ('smiles', 'inchi')
        GROUP BY 1 ORDER BY 1
    """).fetchall(), pool)


def altered(text: str) -> list[dict]:
    """
    Every alteration of a compound, and whether the rules tell it apart.
    """

    rows = []

    try:

        mol = neutral(Chem.MolFromSmiles(text))
        before = forms(Chem.MolToSmiles(mol))

        for name, smarts in ALTERED.items():

            products = AllChem.ReactionFromSmarts(smarts).RunReactants((mol,))

            if before['status'] != 'compound' or not products:

                continue

            other = Chem.MolToSmiles(products[0][0])

            # A symmetric molecule can give itself.
            if Chem.MolFromSmiles(other) is None or (
                Chem.CanonSmiles(other) == Chem.MolToSmiles(mol)
            ):

                continue

            after = forms(other)
            rows.append({
                'alteration': name,
                'before': Chem.MolToSmiles(mol),
                'after': Chem.CanonSmiles(other),
                'same_main': before['main'] == after.get('main'),
                'same_tautomer': before['tautomer'] == after.get('tautomer'),
            })

    except Exception:  # as in row()

        return rows

    return rows


def make_controls(pool: Pool, size: int = 4000) -> None:
    """
    Altered structures of a random sample of every dataset.
    """

    con = connect(BASE)
    tables = []

    for name in SETTINGS['figure_datasets']:

        sample = pd.DataFrame(
            dataset_rows(con, name),
            columns = ['block1', 'structure'],
        )
        sample = sample[~sample['structure'].str.startswith('InChI=')]
        sample = sample.sample(min(size, len(sample)), random_state = SEED)
        table = pd.DataFrame(
            r for rows in pool.imap(altered, sample['structure'], 50)
            for r in rows
        )
        tables.append(table.assign(dataset = name))

    table = pd.concat(tables)
    table.to_parquet(FORMS / 'controls.parquet', index = False)
    say(table.groupby('alteration')[['same_main', 'same_tautomer']].agg(
        ['size', 'sum'],
    ).to_string())


COMMANDS: dict[str, Callable[[Pool], None]] = {
    'forms': make_forms,
    'controls': make_controls,
}


def main() -> None:

    parser = argparse.ArgumentParser(description = __doc__.split('\n\n')[0])
    parser.add_argument('command', choices = COMMANDS)
    parser.add_argument('--jobs', type = int, default = 8)
    args = parser.parse_args()
    FORMS.mkdir(parents = True, exist_ok = True)

    with Pool(args.jobs) as pool:

        COMMANDS[args.command](pool)


if __name__ == '__main__':

    sys.exit(main())
