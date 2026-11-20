#!/usr/bin/env python3
# FastFrac, Copyright (c) 2026 Carsten Dominik. MIT License (see LICENSE).
"""Checks for a polydisperse run directory: law (count form, mass-weighted R_g of the centres,
masses ~ r^3), no overlaps (distance >= r_i + r_j - tol), one connected cluster of touching
particles, radius statistics. Usage: python3 tests/check_poly.py RUNDIR [RUNDIR ...]"""
import os, sys
import numpy as np
from scipy.spatial import cKDTree


def check(d):
    kv = dict(l.split(' = ', 1) for l in open(os.path.join(d, 'run.txt')).read().splitlines() if ' = ' in l)
    p = np.load(os.path.join(d, 'pos.npy')); r = np.load(os.path.join(d, 'rad.npy'))
    n = len(r); df = float(kv['df']); kf = float(kv['kf'])
    m = r ** 3
    c = (m[:, None] * p).sum(0) / m.sum()
    rg = np.sqrt((m * ((p - c) ** 2).sum(1)).sum() / m.sum())
    law = n / (kf * rg ** df)
    t = cKDTree(p)
    pairs = t.query_pairs(2 * r.max() + 1e-6, output_type='ndarray')
    dist = np.linalg.norm(p[pairs[:, 0]] - p[pairs[:, 1]], axis=1)
    rs = r[pairs[:, 0]] + r[pairs[:, 1]]
    overl = int((dist < rs - 1e-6).sum())
    touch = pairs[dist < rs + 1e-6]
    # connectivity over touching pairs
    parent = np.arange(n)
    def find(a):
        while parent[a] != a:
            parent[a] = parent[parent[a]]; a = parent[a]
        return a
    for a, b in touch:
        ra, rb = find(a), find(b)
        if ra != rb:
            parent[ra] = rb
    ncomp = len({find(i) for i in range(n)})
    lr = np.log(r)
    ok = abs(law - 1) < 1e-9 and overl == 0 and ncomp == 1
    print(f'{d}: N={n} sigma_g={kv.get("sigma_g")} law {law:.12f}  overlaps {overl}  components {ncomp}  '
          f'contacts/particle {2 * len(touch) / n:.3f}  r_geo {np.exp(lr.mean()):.3f} sigma {np.exp(lr.std()):.3f} '
          f'range {r.min():.3f}-{r.max():.3f} -> {"OK" if ok else "FAIL"}')
    return ok


if __name__ == '__main__':
    res = [check(d) for d in sys.argv[1:]]
    sys.exit(0 if all(res) else 1)
