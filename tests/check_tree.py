#!/usr/bin/env python3
# FastFrac, Copyright (c) 2026 Carsten Dominik. MIT License (see LICENSE).
"""
Consistency of a cluster-cluster run directory (pos.npy, tree.npy, run.txt):
 - node ranges are contiguous, children adjacent (A then B), counts add up;
 - the Rg of each node's monomers in the final aggregate equals the stored Rg
   (nodes move rigidly after they are formed);
 - exact merges obey N = kf Rg^Df;
 - no overlaps, one connected aggregate.
Usage: python3 tests/check_tree.py RUNDIR   (exit status 1 on failure)
"""
import os
import sys

import numpy as np
from scipy.spatial import cKDTree
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components


def check(d, verbose=True):
    kv = dict(l.split(' = ', 1) for l in open(os.path.join(d, 'run.txt')).read().splitlines())
    df, kf = float(kv['df']), float(kv['kf'])
    p = np.load(os.path.join(d, 'pos.npy'))
    t = np.load(os.path.join(d, 'tree.npy'))
    n = len(p)
    errs = []
    root = t[-1]
    if int(root[1]) != 1 or int(root[2]) != n:
        errs.append('root does not cover all monomers')
    leaves = t[t[:, 3] == 0]
    grown = t[(t[:, 3] > 0) & (t[:, 4] == 0)]
    added = int((grown[:, 2] - t[grown[:, 3].astype(int) - 1, 2]).sum()) if len(grown) else 0
    if int(leaves[:, 2].sum()) + added != n:
        errs.append('leaf counts plus singly added monomers do not add up to N')
    maxrel = 0.0
    lawdev = 0.0
    for row in t:
        k, s, c, a, b = (int(x) for x in row[:5])
        if a and b:
            ra, rb = t[a - 1], t[b - 1]
            if int(ra[1]) != s or int(rb[1]) != s + int(ra[2]) or int(ra[2] + rb[2]) != c:
                errs.append(f'node {k}: children not adjacent/consistent')
        elif a:                                   # adaptive: A grown by single monomers
            ra = t[a - 1]
            if int(ra[1]) != s or int(ra[2]) >= c:
                errs.append(f'node {k}: monomer-grown node inconsistent with its child')
        q = p[s - 1:s - 1 + c]
        rg = np.sqrt(((q - q.mean(0)) ** 2).sum(1).mean())
        if row[6] > 0:
            maxrel = max(maxrel, abs(rg - row[6]) / row[6])
        if row[9] in (0, 3):                    # exact merges and monomer-grown nodes
            lawdev = max(lawdev, abs(c / (kf * row[6] ** df) - 1))
    if maxrel > 1e-9:
        errs.append(f'node Rg differs from stored Rg (max rel {maxrel:.1e})')
    if lawdev > 1e-9:
        errs.append(f'exact merge violates the law (max rel {lawdev:.1e})')
    cd = 2.0 - float(kv.get('jkr_d0', 0.0))      # contact distance (JKR: 2 - d0)
    tree = cKDTree(p)
    over = tree.query_pairs(np.sqrt(cd * cd - 1e-6) - 1e-9, output_type='ndarray')
    pairs = tree.query_pairs(cd + 1e-6, output_type='ndarray')
    ncomp = connected_components(coo_matrix((np.ones(len(pairs)), (pairs[:, 0], pairs[:, 1])), shape=(n, n)),
                                 directed=False)[0] if n > 1 else 1
    if len(over):
        errs.append(f'{len(over)} overlapping pairs')
    if ncomp != 1:
        errs.append(f'{ncomp} disconnected parts')
    if verbose:
        oc = t[:, 9]
        print(f'{d}: N={n} nodes={len(t)} merges exact/relaxed/ballistic/grown {int((oc == 0).sum())}/{int((oc == 1).sum())}/'
              f'{int((oc == 2).sum())}/{int((oc == 3).sum())}; node Rg max rel dev {maxrel:.1e}; law dev (exact merges) {lawdev:.1e}; '
              f'contacts/monomer {2 * len(pairs) / n:.4f} -> ' + ('OK' if not errs else 'FAIL: ' + '; '.join(errs)))
    return not errs


if __name__ == '__main__':
    sys.exit(0 if all(check(d) for d in sys.argv[1:]) else 1)
