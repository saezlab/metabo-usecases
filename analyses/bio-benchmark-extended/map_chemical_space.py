"""
Map of chemical space with every compound of OmniPath Metabo (OP).

    map_chemical_space.py prepare | tree | umap | distance |
                          describe | export

Run `prepare` first, and `describe` and `export` last; the others can run at the
same time (README.md). `chemical_space.py` is the earlier test with a sample of OP.

- prepare:  one structure per skeleton, its features, and the nearest
            neighbours of every compound (LSH forest).
- tree:     TMAP, the minimum spanning tree of the neighbours.
- umap:     UMAP of the same neighbours.
- distance: the closest OP compound of every compound that OP lacks.
- describe: what the areas of the maps are: chemical class, source, origin.
- export:   the small tables in data/derived that the figure reads.

Features are Morgan environments, radius 2, without stereochemistry, and each
is counted: an environment that occurs three times gives three features. The
Jaccard similarity of such sets is the Tanimoto similarity of the counts. A
plain fingerprint cannot tell lipids apart that differ in chain length.
"""

import argparse
import json
import time
from itertools import product
from multiprocessing import get_context
from pathlib import Path

import numba
import numpy as np
import pandas as pd
import yaml
from rdkit import Chem, RDLogger
from rdkit.Chem import rdFingerprintGenerator

from chemical_space import HERE, ROOT, SEED, connect, structures

RDLogger.DisableLog('rdApp.*')
GENERATOR = rdFingerprintGenerator.GetMorganGenerator(
    radius = 2,
    includeChirality = False,
)
WORDS = 64          # 4,096 bits per compound for the distances
NEIGHBOURS = 15
SETTINGS = yaml.safe_load((HERE / 'config' / 'config.yml').read_text())
USED = list(SETTINGS['figure_datasets'])
BASE = yaml.safe_load(
    (ROOT / 'analyses/bio-benchmark/config/config.yml').read_text(),
)
BUILD = ROOT / SETTINGS['build_directory']
DERIVED = ROOT / SETTINGS['derived_directory']
SPACE = BUILD / 'space_full'
# Written by step 06: the compounds of the datasets, and the entries of OmniPath
# Metabo (OP) behind every compound.
COMPOUNDS = BUILD / 'compounds.parquet'
MEMBERS = BUILD / 'members.parquet'
STARTED = time.time()


def say(text: str) -> None:
    """
    Progress with the time since the start.
    """

    print(f'{time.time() - STARTED:6.0f} s  {text}', flush = True)


def features(text: str) -> np.ndarray | None:
    """
    Sorted features of a SMILES or InChI, None if it cannot be read.
    """

    read = Chem.MolFromInchi if text.startswith('InChI=') else (
        Chem.MolFromSmiles
    )
    mol = read(text)

    if mol is None or mol.GetNumAtoms() == 0:

        return None

    counts = GENERATOR.GetSparseCountFingerprint(mol).GetNonzeroElements()
    ids = np.fromiter(counts.keys(), np.uint64, len(counts))
    times = np.fromiter(counts.values(), np.int64, len(counts))
    nth = np.concatenate([np.arange(t, dtype = np.uint64) for t in times])
    # One number for each pair of environment and occurrence.
    mixed = np.repeat(ids, times) * np.uint64(0x9E3779B97F4A7C15)
    mixed ^= (nth + np.uint64(1)) * np.uint64(0xC2B2AE3D27D4EB4F)
    mixed ^= mixed >> np.uint64(31)

    return np.unique((mixed >> np.uint64(8)).astype(np.uint32) >> 1)


def folder_of(dataset: str) -> Path:
    """
    Folder with the prepared tables of a dataset.
    """

    return next(
        f / dataset for f in (BUILD, ROOT / BASE['build_directory'])
        if (f / dataset / 'records.parquet').exists()
    )


def prepare(jobs: int) -> None:
    """
    Compounds, features and nearest neighbours.
    """

    import tmap

    con = connect(BASE)
    structures(con, [folder_of(d) / 'structures.parquet' for d in USED])
    names = ', '.join(f"'{d}'" for d in USED)
    forms = [str(BUILD / 'forms' / f'{d}.parquet') for d in (*USED, 'op')]
    compounds = con.execute(f"""
        WITH found AS (
            SELECT compound, string_agg(DISTINCT dataset, '+' ORDER BY dataset)
                       AS datasets,
                   count(DISTINCT dataset) AS n_datasets,
                   bool_or(level < 5) AS in_op
            FROM read_parquet('{COMPOUNDS}')
            WHERE dataset IN ({names}) GROUP BY 1
        ),
        resource AS (
            SELECT compound, count(DISTINCT resource) AS n_resources,
                   bool_or(dataset = 'op') AS in_op FROM (
                SELECT m.dataset, m.compound, unnest(e.resources) AS resource
                FROM read_parquet('{MEMBERS}') m
                JOIN entity e ON e.group_connectivity = m.op_block1
                WHERE e.entity_type = 'chemical_entity'
            ) GROUP BY 1
        ),
        -- a compound that only occurs as a salt
        bare AS (
            SELECT main AS compound, min(smiles) AS structure
            FROM read_parquet({forms}) WHERE smiles IS NOT NULL GROUP BY 1
        )
        SELECT compound AS block1, datasets,
               coalesce(n_datasets, 0) AS n_datasets,
               coalesce(n_resources, 0) AS n_resources,
               coalesce(f.in_op, false) OR coalesce(r.in_op, false) AS in_op,
               -- a few thousand structures of OP cannot be read
               coalesce(g.structure, o.structure, b.structure) AS structure
        FROM found f FULL JOIN resource r USING (compound)
        LEFT JOIN op o ON o.block1 = compound
        LEFT JOIN given g ON g.block1 = compound
        LEFT JOIN bare b USING (compound)
        ORDER BY 1
    """).df()
    compounds['place'] = np.select(
        [compounds['n_datasets'] == 0, compounds['in_op']],
        ['op_only', 'both'],
        'datasets_only',
    )
    everything = compounds['place'].value_counts()
    compounds = compounds[compounds['structure'].notna()]
    say(f'{len(compounds)} compounds with a structure')

    with get_context('fork').Pool(jobs) as pool:

        found = pool.map(features, compounds['structure'], chunksize = 2000)

    good = np.array([f is not None for f in found])
    compounds = compounds[good].reset_index(drop = True)
    found = [f for f in found if f is not None]
    placed = compounds['place'].value_counts()
    pd.DataFrame({'all': everything, 'on_map': placed}).rename_axis(
        'place',
    ).to_csv(DERIVED / 'space_compounds.tsv', sep = '\t')
    print(pd.DataFrame({'all': everything, 'on_map': placed}).to_string())
    compounds.drop(columns = 'structure').to_parquet(
        SPACE / 'compounds.parquet',
    )
    offsets = np.concatenate([[0], np.cumsum([len(f) for f in found])])
    np.savez(
        SPACE / 'features.npz',
        values = np.concatenate(found),
        offsets = offsets,
    )
    say('features')

    tmap.set_num_threads(jobs) if hasattr(tmap, 'set_num_threads') else None
    encoder = tmap.Minhash(512, SEED)
    forest = tmap.LSHForest(512, 64)

    for i in range(0, len(found), 200000):

        forest.batch_add(encoder.batch_from_sparse_binary_array(
            [tmap.VectorUint(f.tolist()) for f in found[i:i + 200000]],
        ))

    forest.index()
    say('forest')
    source, target = tmap.VectorUint(), tmap.VectorUint()
    weight = tmap.VectorFloat()
    forest.get_knn_graph(source, target, weight, NEIGHBOURS + 1, 10)
    edges = pd.DataFrame({
        'source': np.array(source, np.int32),
        'target': np.array(target, np.int32),
        'distance': np.array(weight, np.float32),
    })
    edges = edges[edges['source'] != edges['target']]
    edges.to_parquet(SPACE / 'neighbours.parquet')
    say(f'{len(edges)} neighbours')


def tree() -> None:
    """
    TMAP layout.
    """

    import tmap

    count = len(pd.read_parquet(SPACE / 'compounds.parquet', columns = ['place']))
    edges = pd.read_parquet(SPACE / 'neighbours.parquet')
    layout = tmap.LayoutConfiguration()
    layout.node_size = 1 / 75
    layout.mmm_repeats = 2
    layout.sl_extra_scaling_steps = 5
    layout.sl_scaling_type = tmap.RelativeToDrawing
    x, y, source, target, _ = tmap.layout_from_edge_list(
        count,
        list(zip(
            edges['source'].tolist(),
            edges['target'].tolist(),
            edges['distance'].tolist(),
            strict = True,
        )),
        layout,
    )
    pd.DataFrame({'x': list(x), 'y': list(y)}).to_parquet(
        SPACE / 'tree.parquet',
    )
    say(f'tree with {len(list(source))} branches')


def umap_layout(jobs: int) -> None:
    """
    UMAP of the neighbours, started from the two main components.
    """

    import umap
    from scipy.sparse import csr_matrix
    from sklearn.decomposition import TruncatedSVD

    numba.set_num_threads(jobs)
    stored = np.load(SPACE / 'features.npz')
    offsets = stored['offsets']
    count = len(offsets) - 1
    matrix = csr_matrix(
        (
            np.ones(len(stored['values']), np.float32),
            (stored['values'] % 8192).astype(np.int32),
            offsets,
        ),
        shape = (count, 8192),
    )
    start = TruncatedSVD(8, random_state = SEED).fit_transform(matrix)
    # The first component is mostly the size of a compound.
    first = start[:, 1:3] / start[:, 1:3].std() * 3
    first += np.random.default_rng(SEED).normal(0, 0.01, first.shape)
    say('start')
    edges = pd.read_parquet(SPACE / 'neighbours.parquet')
    edges = edges.sort_values(['source', 'distance'], kind = 'stable')
    rank = edges.groupby('source').cumcount().to_numpy() + 1
    kept = rank <= NEIGHBOURS
    # -1 and the largest distance where fewer neighbours were found.
    index = np.full((count, NEIGHBOURS + 1), -1, np.int32)
    distance = np.ones((count, NEIGHBOURS + 1), np.float32)
    index[:, 0], distance[:, 0] = np.arange(count), 0
    at = edges['source'].to_numpy()[kept], rank[kept]
    index[at] = edges['target'].to_numpy()[kept]
    distance[at] = edges['distance'].to_numpy()[kept]
    say(f'{(index[:, 1] < 0).sum()} compounds without a neighbour')
    place = umap.UMAP(
        n_neighbors = NEIGHBOURS + 1,
        min_dist = 0.1,
        init = first.astype(np.float32),
        precomputed_knn = (index, distance, None),
        n_epochs = 200,
        n_jobs = jobs,
        verbose = False,
    ).fit_transform(start.astype(np.float32))
    pd.DataFrame({'x': place[:, 0], 'y': place[:, 1]}).to_parquet(
        SPACE / 'umap.parquet',
    )
    say('umap')


@numba.njit(inline = 'always')
def popcount(x: np.uint64) -> np.uint64:
    """
    Number of bits set.
    """

    x = x - ((x >> np.uint64(1)) & np.uint64(0x5555555555555555))
    x = (x & np.uint64(0x3333333333333333)) + (
        (x >> np.uint64(2)) & np.uint64(0x3333333333333333)
    )
    x = (x + (x >> np.uint64(4))) & np.uint64(0x0F0F0F0F0F0F0F0F)

    return (x * np.uint64(0x0101010101010101)) >> np.uint64(56)


@numba.njit(parallel = True)
def closest(
        query: np.ndarray,
        query_size: np.ndarray,
        bits: np.ndarray,
        size: np.ndarray,
        skip: np.ndarray,
) -> tuple[np.ndarray, np.ndarray]:
    """
    Best Jaccard similarity of each query in `bits`, which is sorted by size.

    The search starts at compounds of the same size and stops in each
    direction where the sizes alone rule out a better one.
    """

    score = np.zeros(len(query), np.float32)
    where = np.full(len(query), -1, np.int64)

    for q in numba.prange(len(query)):

        n = query_size[q]
        start = np.searchsorted(size, n)
        best, best_at = -1.0, -1

        for step in (1, -1):

            i = start if step == 1 else start - 1

            while 0 <= i < len(size):

                low, high = min(n, size[i]), max(n, size[i])

                if low <= best * high:

                    break

                if i != skip[q]:

                    both = np.uint64(0)

                    for w in range(bits.shape[1]):

                        both += popcount(query[q, w] & bits[i, w])

                    value = both / (n + size[i] - both)

                    if value > best:

                        best, best_at = value, i

                i += step

        score[q], where[q] = best, best_at

    return score, where


def packed(values: np.ndarray, offsets: np.ndarray, rows: np.ndarray):
    """
    Bit vectors of the given compounds.
    """

    bits = np.zeros((len(rows), WORDS), np.uint64)
    length = offsets[rows + 1] - offsets[rows]
    row = np.repeat(np.arange(len(rows)), length)
    inside = np.arange(length.sum()) - np.repeat(
        np.cumsum(length) - length, length,
    )
    bit = values[np.repeat(offsets[rows], length) + inside] % (WORDS * 64)
    np.bitwise_or.at(
        bits,
        (row, bit // 64),
        np.uint64(1) << (bit % 64).astype(np.uint64),
    )

    return bits


def distance(jobs: int) -> None:
    """
    Similarity of each missing compound to the closest one in OP.
    """

    numba.set_num_threads(jobs)
    compounds = pd.read_parquet(SPACE / 'compounds.parquet')
    stored = np.load(SPACE / 'features.npz')
    values, offsets = stored['values'], stored['offsets']
    in_op = np.flatnonzero(compounds['in_op'].to_numpy())
    bits = packed(values, offsets, in_op)
    size = np.bitwise_count(bits).sum(axis = 1, dtype = np.int64)
    order = np.argsort(size, kind = 'stable')
    bits, size, in_op = bits[order], size[order], in_op[order]
    missing = np.flatnonzero(~compounds['in_op'].to_numpy())
    # Reference: OP's own compounds against the others of OP.
    own = np.random.default_rng(SEED).choice(len(in_op), 20000, replace = False)
    query = np.concatenate([packed(values, offsets, missing), bits[own]])
    skip = np.concatenate([np.full(len(missing), -1), own])
    say(f'{len(missing)} missing compounds')
    score, where = closest(
        query,
        np.bitwise_count(query).sum(axis = 1, dtype = np.int64),
        bits, size, skip,
    )
    block1 = compounds['block1'].to_numpy()
    pd.DataFrame({
        'block1': block1[np.concatenate([missing, in_op[own]])],
        'datasets': np.concatenate([
            compounds['datasets'].to_numpy()[missing],
            np.full(len(own), 'op', object),
        ]),
        'similarity': score,
        'closest': block1[in_op[where]],
    }).to_parquet(SPACE / 'nearest.parquet')
    say('distances')


def positions(place: pd.DataFrame, width: int, cut: float) -> pd.DataFrame:
    """
    Column and row of every compound in a square grid, -1 without a place.
    """

    # The outermost compounds of a UMAP may not set the scale.
    low, high = place.quantile(cut), place.quantile(1 - cut)
    span = (high - low).max() * 1.02
    at = ((place - (low + high) / 2) / span + 0.5) * width

    return np.floor(at.clip(0, width - 1)).fillna(-1).astype(int)


CUT = {'tree': 0, 'umap': 0.0005}
# The kind of source in OP; a compound of both kinds counts as a lipid.
SOURCES = {
    'Lipid databases': ('swisslipids', 'lipidmaps'),
    'Bioactivity databases': ('chembl', 'bindingdb', 'guidetopharma'),
}


def describe() -> None:
    """
    Chemical class, source and origin of the compounds, and labels for the
    areas of both maps in which one source, or one class among the compounds
    with a class, is the most frequent. A label is its largest such area.
    """

    from scipy import ndimage

    compounds = pd.read_parquet(SPACE / 'compounds.parquet')
    con = connect(BASE)
    classes = ROOT / BASE['build_directory'] / 'classes' / 'gine2026.parquet'
    found = con.execute(f"""
        WITH r AS (
            SELECT m.compound AS block1,
                   list_distinct(flatten(list(e.resources))) AS resources
            FROM read_parquet('{MEMBERS}') m
            JOIN entity e ON e.group_connectivity = m.op_block1
            WHERE e.entity_type = 'chemical_entity' GROUP BY 1
        )
        SELECT block1, resources, superclass, class
        FROM r FULL JOIN (
            SELECT block1, superclass, class FROM read_parquet('{classes}')
            WHERE NOT implausible
        ) USING (block1)
    """).df().set_index('block1')
    found = found.reindex(compounds['block1']).reset_index()
    source = pd.Series('Other sources', found.index)
    resources = [set() if r is None or r is pd.NA or isinstance(r, float)
                 else set(r) for r in found['resources']]

    for name, wanted in reversed(SOURCES.items()):

        source[[not r.isdisjoint(wanted) for r in resources]] = name

    source[~compounds['in_op'].to_numpy()] = 'Not in OmniPath'
    known = pd.read_parquet(folder_of('lotus') / 'context.parquet')
    groups = {
        ('kingdom', 'Archaeplastida'): 'Plants and algae',
        ('kingdom', 'Fungi'): 'Fungi',
        ('domain', 'Bacteria'): 'Bacteria',
        ('kingdom', 'Metazoa'): 'Animals',
    }
    known['origin'] = [
        groups.get(k) for k in zip(known['field'], known['term'], strict = True)
    ]
    known = known.dropna(subset = 'origin')
    known = pd.DataFrame({
        'block1': known['inchikey'].str[:14],
        'origin': known['origin'],
    }).drop_duplicates()
    # Only compounds from one group: shared ones do not tell areas apart.
    lotus = pd.read_parquet(COMPOUNDS).query("dataset == 'lotus'")
    known['block1'] = known['block1'].map(
        lotus.set_index('block1')['compound'],
    )
    known = known.dropna(subset = 'block1').drop_duplicates()
    known = known[~known['block1'].duplicated(keep = False)]
    about = pd.DataFrame({
        'superclass': found['superclass'],
        'class': found['class'],
        'source': source,
        'origin': compounds['block1'].map(known.set_index('block1')['origin']),
    })
    print(about.notna().mean().round(3).to_string())
    print(about['source'].value_counts().to_string())
    about.to_parquet(SPACE / 'about.parquet')
    labels = []
    in_op = compounds['in_op'].to_numpy()
    given = compounds['n_datasets'].to_numpy() > 0
    layers = {
        'source': about['source'].where(about['source'].isin(SOURCES)),
        'class': about['class'],
    }

    for which, (layer, name) in product(('umap', 'tree'), layers.items()):

        width = 110
        common = name.value_counts().index[:60]
        place = pd.read_parquet(SPACE / f'{which}.parquet')
        at = positions(place, width, CUT[which])
        on = (at['x'] >= 0).to_numpy()
        flat = (at['x'] * width + at['y']).to_numpy()
        named = on & name.isin(common).to_numpy()
        code = pd.Categorical(name[named], common).codes
        counts = np.bincount(
            code.astype(np.int64) * width ** 2 + flat[named],
            minlength = len(common) * width ** 2,
        ).reshape(len(common), width, width).astype(float)
        smooth = ndimage.gaussian_filter(counts, (0, 1.2, 1.2))
        first = np.where(smooth.max(axis = 0) > 0.5, smooth.argmax(axis = 0), -1)

        for c, title in enumerate(common):

            areas, number = ndimage.label(first == c, np.ones((3, 3)))

            if number == 0:

                continue

            size = ndimage.sum(counts[c], areas, range(1, number + 1))

            if size.max() == 0:

                continue

            area = areas == size.argmax() + 1
            inside = on & area.ravel()[flat.clip(0)]
            x, y = np.unravel_index((smooth[c] * area).argmax(), area.shape)
            part = inside & given
            labels.append({
                'map': which,
                'layer': layer,
                'label': title,
                # as a part of the width of the map
                'x': (x + 0.5) / width,
                'y': (y + 0.5) / width,
                'compounds': int(inside.sum()),
                'of_this_kind': int(counts[c][area].sum()),
                'share_of_named': counts[c][area].sum() / counts[:, area].sum(),
                'share_of_kind': counts[c][area].sum() / counts[c].sum(),
                'dataset_compounds': int(part.sum()),
                'share_in_op': in_op[part].mean() if part.any() else None,
            })

    labels = pd.DataFrame(labels).round(4)
    labels = labels.sort_values(
        ['map', 'layer', 'of_this_kind'], ascending = False,
    )
    labels.to_csv(DERIVED / 'space_labels.tsv', sep = '\t', index = False)
    print(labels.groupby(['map', 'layer']).head(28).to_string())


def cells(
        place: pd.DataFrame,
        compounds: pd.DataFrame,
        width: int,
        cut: float,
) -> pd.DataFrame:
    """
    Counts of the compounds in each cell of a square grid. UMAP gives no place
    to compounds without a neighbour; they are left out.
    """

    placed = place.notna().all(axis = 1)
    at, compounds = positions(place, width, cut)[placed], compounds[placed]
    table = pd.DataFrame({'x': at['x'], 'y': at['y']})
    table['compounds'] = 1

    for name in ('op_only', 'both', 'datasets_only'):

        table[name] = (compounds['place'] == name).astype(int)

    lists = compounds['datasets'].fillna('').str.split('+')

    for name in USED:

        table[name] = [int(name in d) for d in lists]
        table[f'{name}_missing'] = table[name] * table['datasets_only']

    table['sum_datasets'] = compounds['n_datasets']
    table['sum_resources'] = compounds['n_resources']

    return table.groupby(['x', 'y'], as_index = False).sum()


def export() -> None:
    """
    Tables for the figure.
    """

    compounds = pd.read_parquet(SPACE / 'compounds.parquet')
    about = pd.read_parquet(SPACE / 'about.parquet')
    sizes, left_out = {}, {}

    for name, width in (('tree', 1400), ('umap', 110), ('umap', 700)):

        place = pd.read_parquet(SPACE / f'{name}.parquet')
        table = cells(place, compounds, width, CUT[name])
        sizes[f'{name}_{width}'] = len(table)
        without_place = int(place['x'].isna().sum())
        left_out[name] = without_place
        path = DERIVED / f'space_{name}_{width}.tsv.gz'
        table.astype(np.int32).to_csv(
            path,
            sep = '\t',
            index = False,
            # without a time stamp, so that equal tables are equal files
            compression = {'method': 'gzip', 'mtime': 0},
        )
        say(f'{path.name}: {len(table)} cells, {path.stat().st_size >> 10} kB')

        assert table['compounds'].sum() == len(compounds) - without_place
        assert (
            table[['op_only', 'both', 'datasets_only']].sum(axis = 1)
            == table['compounds']
        ).all()

    # The most frequent class, source and origin of each cell of the UMAP, and
    # how many of the cell's compounds have it.
    at = positions(pd.read_parquet(SPACE / 'umap.parquet'), 350, CUT['umap'])
    parts = []

    for what in ('superclass', 'source', 'origin'):

        kept = about[what].notna() & (at['x'] >= 0)
        kept &= about[what] != 'Not in OmniPath'
        one = pd.DataFrame({
            'x': at['x'], 'y': at['y'], 'value': about[what],
        })[kept].value_counts().rename('compounds').reset_index()
        one['of'] = one.groupby(['x', 'y'])['compounds'].transform('sum')
        parts.append(
            one.drop_duplicates(['x', 'y']).assign(descriptor = what),
        )

    pd.concat(parts).sort_values(['descriptor', 'x', 'y']).to_csv(
        DERIVED / 'space_umap_descriptors.tsv.gz',
        sep = '\t',
        index = False,
        compression = {'method': 'gzip', 'mtime': 0},
    )
    nearest = pd.read_parquet(SPACE / 'nearest.parquet')
    nearest['dataset'] = nearest['datasets'].str.split('+')
    nearest = nearest.explode('dataset')
    given = nearest.groupby('dataset')['similarity']
    given.agg(
        compounds = 'size',
        q25 = lambda s: s.quantile(0.25),
        median = 'median',
        q75 = lambda s: s.quantile(0.75),
        share_identical = lambda s: (s > 0.9999).mean(),
        share_close = lambda s: (s >= 0.7).mean(),
        share_far = lambda s: (s < 0.4).mean(),
    ).round(4).sort_values('median').to_csv(
        DERIVED / 'space_distance.tsv', sep = '\t',
    )
    # The distribution in steps of 0.02, for the plot.
    nearest['bin'] = (nearest['similarity'] * 50).clip(upper = 49).astype(int)
    steps = nearest.groupby(['dataset', 'bin']).size().rename('compounds')
    steps = steps.reset_index()
    steps['from'] = (steps.pop('bin') / 50).round(2)
    steps.to_csv(DERIVED / 'space_distance_steps.tsv', sep = '\t', index = False)
    print(pd.read_csv(DERIVED / 'space_distance.tsv', sep = '\t').to_string())
    (DERIVED / 'space_parameters.json').write_text(json.dumps({
        'release': BASE['release'],
        'neighbours': NEIGHBOURS,
        'datasets': USED,
        'cells': sizes,
        'compounds_without_a_place': left_out,
        'note': 'UMAP runs in parallel, so a new run gives a slightly '
                'different map; the exported cells belong to one run.',
    }, indent = 2) + '\n')


def main() -> None:

    parser = argparse.ArgumentParser(description = __doc__.split('\n\n')[0])
    parser.add_argument('step', choices = (
        'prepare', 'tree', 'umap', 'distance', 'describe',
        'export',
    ))
    parser.add_argument('--jobs', type = int, default = 24)
    args = parser.parse_args()
    SPACE.mkdir(parents = True, exist_ok = True)

    if args.step in ('prepare', 'umap', 'distance'):

        {
            'prepare': prepare,
            'umap': umap_layout,
            'distance': distance,
        }[args.step](args.jobs)

    else:

        {
            'tree': tree,
            'describe': describe,
            'export': export,
        }[args.step]()


if __name__ == '__main__':

    main()
