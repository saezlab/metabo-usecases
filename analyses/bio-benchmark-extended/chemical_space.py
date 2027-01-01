"""
Map of chemical space, and the distance of missing compounds to OmniPath Metabo.

    chemical_space.py [--per-dataset N] [--from-op N] [--queries N] [--jobs N]

First test (see docs/decision_log.md). Needs step 01 and its own environment
(README.md). Writes:

- build/.../space/compounds.parquet: one row per sampled compound, with its
  place on the map (TMAP tree of nearest neighbours) and where it occurs.
- build/.../space/groups.parquet: one row per study, sample set, species or
  organ, placed by the mean fingerprint of its compounds (UMAP).
- data/derived/.../distance_to_op.tsv: similarity of the compounds that OP
  lacks to the closest compound that it has, per dataset.

Fingerprints are Morgan, radius 2, 2,048 bits, without stereochemistry, so
that one skeleton has one fingerprint.
"""

import argparse
import os
import time
from multiprocessing import get_context
from pathlib import Path

import duckdb
import numpy as np
import pandas as pd
import yaml
from rdkit import Chem, RDLogger
from rdkit.Chem import rdFingerprintGenerator

ROOT = Path(__file__).resolve().parents[2]
HERE = Path(__file__).resolve().parent
SEED = 20270101
BITS = 2048
RDLogger.DisableLog('rdApp.*')
GENERATOR = rdFingerprintGenerator.GetMorganGenerator(
    radius = 2,
    fpSize = BITS,
    includeChirality = False,
)
OP: dict[str, np.ndarray] = {}


def fingerprint(text: str) -> np.ndarray | None:
    """
    Packed fingerprint of a SMILES or InChI, None if it cannot be read.
    """

    read = Chem.MolFromInchi if text.startswith('InChI=') else (
        Chem.MolFromSmiles
    )
    mol = read(text)

    if mol is None or mol.GetNumAtoms() == 0:

        return None

    bits = GENERATOR.GetFingerprintAsNumPy(mol)

    return np.packbits(bits).view(np.uint64)


def nearest(query: tuple[str, np.ndarray]) -> tuple[float, int]:
    """
    Tanimoto similarity of, and position of, the closest OP compound that is
    not the compound itself.
    """

    block1, bits = query
    # In blocks that fit the processor's cache; all at once is far slower.
    both = np.concatenate([
        np.bitwise_count(OP['bits'][i:i + 8192] & bits).sum(
            axis = 1, dtype = np.int32,
        )
        for i in range(0, len(OP['bits']), 8192)
    ])
    union = OP['size'] + int(np.bitwise_count(bits).sum()) - both
    score = both / np.maximum(union, 1)
    score[OP['block1'] == block1] = -1
    best = int(score.argmax())

    return float(score[best]), best


def connect(config: dict) -> duckdb.DuckDBPyConnection:
    """
    The pinned release, read only.
    """

    path = (
        Path(os.environ['OMNIPATH_DATA_ROOT']) / 'serving' /
        f'{config["release"]}.duckdb'
    )
    con = duckdb.connect(str(path), read_only = True)
    con.execute("SET memory_limit = '24GB'; SET threads = 16")

    return con


def structures(con: duckdb.DuckDBPyConnection, tables: list[Path]) -> None:
    """
    Tables `op` and `compound`: one structure for each skeleton.
    """

    con.execute("""
        CREATE TEMP TABLE op AS
        SELECT e.group_connectivity AS block1,
               coalesce(min(i.id) FILTER (i.ns = 'smiles'),
                        min(i.id) FILTER (i.ns = 'inchi')) AS structure
        FROM entity e JOIN entity_identifier i USING (entity_n)
        WHERE e.entity_type = 'chemical_entity'
          AND e.group_connectivity IS NOT NULL AND i.ns IN ('smiles', 'inchi')
        GROUP BY ALL
    """)
    files = ', '.join(f"'{t}'" for t in tables)
    con.execute(f"""
        CREATE TEMP TABLE given AS
        SELECT left(key, 14) AS block1, min(coalesce(smiles, inchi)) AS structure
        FROM read_parquet([{files}], union_by_name = true)
        WHERE key IS NOT NULL AND coalesce(smiles, inchi) IS NOT NULL
        GROUP BY ALL
    """)


def draw(compounds: pd.DataFrame, groups: pd.DataFrame, path: Path) -> None:
    """
    Quick look at both maps.
    """

    import matplotlib

    matplotlib.use('Agg')
    import matplotlib.pyplot as plt

    fig, axes = plt.subplots(2, 2, figsize = (15, 15))
    place = {
        'Only in OmniPath': '#c9c9c9',
        'In both': '#006384',
        'Only in the datasets': '#c8553d',
    }
    size = {'s': 2.5, 'linewidths': 0}

    for name, colour in place.items():

        part = compounds[compounds['place'] == name]
        axes[0, 0].scatter(part['x'], part['y'], c = colour, label = name, **size)

    axes[0, 0].set_title('Compounds: where they occur')
    axes[0, 1].scatter(compounds['x'], compounds['y'], c = '#e3e3e3', **size)
    palette = plt.get_cmap('tab10')

    for i, name in enumerate(sorted(compounds['category'].dropna().unique())):

        part = compounds[compounds['category'] == name]
        axes[0, 1].scatter(
            part['x'], part['y'], color = palette(i), label = name, **size,
        )

    axes[0, 1].set_title('Compounds: category of the dataset (one of them)')

    for i, name in enumerate(sorted(groups['kind'].unique())):

        part = groups[groups['kind'] == name]
        axes[1, 0].scatter(
            part['x'], part['y'], color = palette(i), label = name, s = 9,
            linewidths = 0,
        )

    axes[1, 0].set_title('Studies, sample sets, species and organs')
    shown = axes[1, 1].scatter(
        groups['x'], groups['y'], c = groups['share_in_op'], s = 9,
        cmap = 'viridis', vmin = 0, vmax = 1, linewidths = 0,
    )
    axes[1, 1].set_title('The same: share of compounds in OmniPath')
    fig.colorbar(shown, ax = axes[1, 1], shrink = 0.5)

    for axis in axes.flat:

        axis.set_xticks([])
        axis.set_yticks([])

        if axis.get_legend_handles_labels()[0]:

            axis.legend(markerscale = 4, fontsize = 8, loc = 'best')

    fig.tight_layout()
    path.parent.mkdir(parents = True, exist_ok = True)
    fig.savefig(path, dpi = 130)


def main() -> None:

    import tmap
    import umap

    parser = argparse.ArgumentParser(description = __doc__.split('\n\n')[0])
    parser.add_argument('--per-dataset', type = int, default = 1500)
    parser.add_argument('--from-op', type = int, default = 12000)
    parser.add_argument('--queries', type = int, default = 400)
    parser.add_argument('--jobs', type = int, default = 40)
    args = parser.parse_args()
    started = time.time()

    def say(text: str) -> None:

        print(f'{time.time() - started:5.0f} s  {text}', flush = True)

    settings = yaml.safe_load((HERE / 'config' / 'config.yml').read_text())
    base = yaml.safe_load(
        (ROOT / 'analyses/bio-benchmark/config/config.yml').read_text(),
    )
    build = ROOT / settings['build_directory']
    derived = ROOT / settings['derived_directory']
    (build / 'space').mkdir(parents = True, exist_ok = True)
    home = pd.read_csv(HERE / 'config' / 'categories.tsv', sep = '\t')
    home = home[home['home']].set_index('dataset')['category']
    con = connect(base)
    folders = {
        d: next(
            f / d for f in (build, ROOT / base['build_directory'])
            if (f / d / 'structures.parquet').exists()
        )
        for d in home.index
    }
    # The sets matched by name give no structure of their own.
    structures(con, [
        f / 'structures.parquet' for d, f in folders.items()
        if d not in ('workbench', 'motrpac', 'coma')
    ])
    matches = con.execute(f"""
        SELECT dataset, block1, bool_or(outcome <> 'Not in OP') AS in_op
        FROM read_parquet('{build / 'match.parquet'}') GROUP BY ALL
    """).df()
    op = con.execute('SELECT * FROM op ORDER BY block1').df()
    given = con.execute('SELECT * FROM given').df().set_index('block1')
    say(f'{len(op)} skeletons in OP, {len(given)} given by the datasets')
    text = given['structure'].combine_first(op.set_index('block1')['structure'])

    with get_context('fork').Pool(args.jobs) as pool:

        bits = pool.map(fingerprint, op['structure'], chunksize = 2000)

    read = np.array([b is not None for b in bits])
    OP['bits'] = np.stack([b for b in bits if b is not None])
    OP['block1'] = op.loc[read, 'block1'].to_numpy()
    OP['size'] = np.bitwise_count(OP['bits']).sum(axis = 1, dtype = np.int32)
    say(f'{read.sum()} fingerprints of OP')

    # ---- Distance of the missing compounds ------------------------------

    missing = matches[~matches['in_op']]
    missing = missing[missing['block1'].isin(text.index)]
    asked = missing.groupby('dataset').sample(frac = 1, random_state = SEED)
    asked = asked.groupby('dataset').head(args.queries)
    # Reference: how close OP's own compounds are to each other.
    own = pd.Series(OP['block1']).sample(args.queries, random_state = SEED)
    asked = pd.concat([
        asked[['dataset', 'block1']],
        pd.DataFrame({'dataset': 'OmniPath itself', 'block1': own}),
    ])
    queries = [
        (b, fingerprint(s))
        for b, s in zip(asked['block1'], text[asked['block1']], strict = True)
    ]
    readable = [q[1] is not None for q in queries]
    asked = asked[readable]

    with get_context('fork').Pool(args.jobs) as pool:

        found = pool.map(
            nearest, [q for q in queries if q[1] is not None], chunksize = 8,
        )

    asked['similarity'] = [f[0] for f in found]
    asked['closest'] = [OP['block1'][f[1]] for f in found]
    asked.to_parquet(build / 'space' / 'nearest.parquet')
    total = missing.groupby('dataset').size()
    table = asked.groupby('dataset')['similarity'].agg(
        sampled = 'size',
        q25 = lambda s: s.quantile(0.25),
        median = 'median',
        q75 = lambda s: s.quantile(0.75),
        # The same fingerprint: lipids that differ in chain length, for example.
        share_identical = lambda s: (s == 1).mean(),
        share_close = lambda s: (s >= 0.7).mean(),
        share_far = lambda s: (s < 0.4).mean(),
    ).round(4)
    table.insert(0, 'missing_with_structure', total.reindex(table.index))
    table.sort_values('median').to_csv(derived / 'distance_to_op.tsv', sep = '\t')
    print(table.sort_values('median').to_string())
    say('nearest neighbours')

    # ---- Map of compounds -----------------------------------------------

    sampled = matches[matches['block1'].isin(text.index)]
    sampled = sampled.groupby('dataset').sample(frac = 1, random_state = SEED)
    sampled = sampled.groupby('dataset').head(args.per_dataset)
    everywhere = set(matches['block1'])
    rest = pd.Series(OP['block1'])
    rest = rest[~rest.isin(everywhere)].sample(args.from_op, random_state = SEED)
    sampled['category'] = sampled['dataset'].map(home)
    compounds = pd.concat([
        sampled.drop_duplicates('block1'),
        pd.DataFrame({'block1': rest, 'in_op': True}),
    ], ignore_index = True)
    compounds['place'] = np.select(
        [compounds['dataset'].isna(), compounds['in_op'].astype(bool)],
        ['Only in OmniPath', 'In both'],
        'Only in the datasets',
    )
    packed = [fingerprint(s) for s in text[compounds['block1']]]
    good = [p is not None for p in packed]
    compounds = compounds[good].reset_index(drop = True)
    matrix = np.unpackbits(
        np.stack([p for p in packed if p is not None]).view(np.uint8), axis = 1,
    )
    encoder = tmap.Minhash(BITS, 42, 512)
    hashes = encoder.batch_from_binary_array(
        [tmap.VectorUchar(row) for row in matrix],
    )
    forest = tmap.LSHForest(512, 64)
    forest.batch_add(hashes)
    forest.index()
    layout = tmap.LayoutConfiguration()
    layout.k, layout.kc, layout.node_size = 20, 10, 1 / 40
    x, y, source, target, _ = tmap.layout_from_lsh_forest(forest, layout)
    compounds['x'], compounds['y'] = list(x), list(y)
    compounds.to_parquet(build / 'space' / 'compounds.parquet')
    pd.DataFrame({'source': list(source), 'target': list(target)}).to_parquet(
        build / 'space' / 'edges.parquet',
    )
    say(f'map of {len(compounds)} compounds')

    # ---- Map of studies, species and organs -----------------------------

    wanted = {
        'lotus': ('species', 60, 'LOTUS species'),
        'massbankhuman': ('study', 20, 'MassBank Human dataset'),
        'coma': ('tissue', 20, 'COMA organ'),
        'mibig': ('genus', 20, 'MIBiG genus'),
    }
    parts = []

    for name, (field, least, kind) in wanted.items():

        members = con.execute(f"""
            SELECT DISTINCT term, left(inchikey, 14) AS block1
            FROM read_parquet('{folders[name] / 'context.parquet'}')
            WHERE field = '{field}'
        """).df()
        parts.append(members.assign(dataset = name, kind = kind, least = least))

    studies = con.execute(f"""
        SELECT DISTINCT n.study AS term, left(s.key, 14) AS block1
        FROM read_parquet('{folders['workbench'] / 'study_names.parquet'}') n
        JOIN read_parquet('{folders['workbench'] / 'structures.parquet'}') s
          USING (name) WHERE s.key IS NOT NULL
    """).df()
    parts.append(studies.assign(
        dataset = 'workbench', kind = 'Workbench study *', least = 20,
    ))
    members = pd.concat(parts, ignore_index = True).merge(
        matches, on = ['dataset', 'block1'],
    )
    members = members[members['block1'].isin(text.index)]
    size = members.groupby(['kind', 'term'])['block1'].transform('size')
    members = members[size >= members['least']]
    blocks = members['block1'].unique()

    with get_context('fork').Pool(args.jobs) as pool:

        packed = pool.map(fingerprint, text[blocks], chunksize = 500)

    lookup = {
        b: np.unpackbits(p.view(np.uint8))
        for b, p in zip(blocks, packed, strict = True) if p is not None
    }
    rows, centres = [], []

    for (kind, term), part in members.groupby(['kind', 'term']):

        centres.append(np.mean(
            [lookup[b] for b in part['block1'] if b in lookup], axis = 0,
        ))
        rows.append({
            'kind': kind,
            'term': term,
            'compounds': len(part),
            'share_in_op': part['in_op'].mean(),
        })

    groups = pd.DataFrame(rows)
    place = umap.UMAP(
        n_neighbors = 15, min_dist = 0.15, metric = 'cosine',
        random_state = SEED,
    ).fit_transform(np.stack(centres))
    groups['x'], groups['y'] = place[:, 0], place[:, 1]
    groups.to_parquet(build / 'space' / 'groups.parquet')
    say(f'map of {len(groups)} groups')
    draw(compounds, groups, HERE / 'output' / 'figures' / 'chemical_space_test.png')
    say('done')


if __name__ == '__main__':

    main()
