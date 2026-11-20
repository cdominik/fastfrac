# FastFrac, Copyright (c) 2026 Carsten Dominik. MIT License (see LICENSE).
"""Reading FastFrac run directories (run.txt, pos.npy, rad.npy, tree.npy)."""
import os
from dataclasses import dataclass, field

import numpy as np

TREE_COLUMNS = ['id', 'start', 'count', 'child_a', 'child_b', 'round', 'rg',
                'gamma_target', 'gamma_used', 'outcome', 'attempts', 'relax']


@dataclass
class Run:
    """One aggregate. Lengths in units of the monomer radius a (a_g for polydisperse)."""
    path: str
    info: dict                      # run.txt as strings
    pos: np.ndarray                 # (N, 3)
    rad: np.ndarray                 # (N,)
    tree: np.ndarray = None         # (nodes, k) for cluster-cluster, else None
    tree_columns: list = field(default_factory=list)

    @property
    def n(self):
        return len(self.pos)

    def get(self, key, default=None, cast=str):
        v = self.info.get(key)
        if v is None:
            return default
        try:
            return cast(v)
        except ValueError:
            return default

    @property
    def df(self):
        return self.get('df', cast=float)

    @property
    def kf(self):
        return self.get('kf', cast=float)

    @property
    def method(self):
        return self.get('method', '?')

    def tcol(self, name):
        """A column of the merge tree by name."""
        return self.tree[:, self.tree_columns.index(name)]

    def node_slice(self, k):
        """Index range of the monomers of tree node k (1-based id)."""
        row = self.tree[k - 1]
        s = int(row[1]) - 1
        return slice(s, s + int(row[2]))


def read_kv(path):
    kv = {}
    with open(path) as f:
        for line in f:
            if ' = ' in line:
                k, v = line.split(' = ', 1)
                kv[k.strip()] = v.strip()
    return kv


def load_run(path, mmap=False):
    """Load a run directory. mmap=True maps pos.npy instead of reading it (very large N)."""
    info = read_kv(os.path.join(path, 'run.txt'))
    mode = 'r' if mmap else None
    pos = np.load(os.path.join(path, info.get('pos_file', 'pos.npy')), mmap_mode=mode)
    rf = os.path.join(path, info.get('rad_file', 'rad.npy'))
    rad = np.load(rf, mmap_mode=mode) if os.path.exists(rf) else np.ones(len(pos))
    tree, cols = None, []
    tf = info.get('tree_file')
    if tf and os.path.exists(os.path.join(path, tf)):
        tree = np.load(os.path.join(path, tf))
        cols = info.get('tree_columns', ' '.join(TREE_COLUMNS)).split()
    return Run(path=path, info=info, pos=pos, rad=rad, tree=tree, tree_columns=cols)


def save_run(path, info, pos, rad, tree=None):
    """Write a run directory (run.txt, pos.npy, rad.npy, tree.npy) from Python."""
    os.makedirs(path, exist_ok=True)
    info = dict(info)
    info.update(n=str(len(pos)), pos_file='pos.npy', rad_file='rad.npy')
    np.save(os.path.join(path, 'pos.npy'), np.ascontiguousarray(pos, dtype='<f8'))
    np.save(os.path.join(path, 'rad.npy'), np.ascontiguousarray(rad, dtype='<f8'))
    if tree is not None:
        np.save(os.path.join(path, 'tree.npy'), np.ascontiguousarray(tree, dtype='<f8'))
        info['tree_file'] = 'tree.npy'
    else:
        info.pop('tree_file', None)
    with open(os.path.join(path, 'run.txt'), 'w') as f:
        for k, v in info.items():
            f.write(f'{k} = {v}\n')


def write_coords(path, pos, rad, header=()):
    """Text coordinates: '#' header lines, then index radius x y z (1-based index)."""
    with open(path, 'w') as f:
        for h in header:
            f.write(f'# {h}\n')
        f.write('# columns: index radius x y z  (units of the monomer radius a)\n')
        for i, (p, r) in enumerate(zip(pos, rad), 1):
            f.write(f'{i} {r:.16e} {p[0]:.16e} {p[1]:.16e} {p[2]:.16e}\n')
