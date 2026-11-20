#!/usr/bin/env python3
# FastFrac, Copyright (c) 2026 Carsten Dominik. MIT License (see LICENSE).
"""Check one run directory (works for very large N; reads pos.npy memory-mapped):
non-finite coordinates, coordinate range, run.txt summary, law from the data, overlaps and
contacts for a sample of monomers (every monomer must touch at least one neighbour exactly
and overlap none; neighbours up to r_i + r_max, so polydisperse runs are right; contact
distance = r_i + r_j, or the JKR equilibrium distance when the run has jkr_d0 > 0).
python3 tests/check_run.py RUNDIR [--sample 200000]"""
import argparse, math, os, sys
import numpy as np
from scipy.spatial import cKDTree

ap = argparse.ArgumentParser(); ap.add_argument('run'); ap.add_argument('--sample', type=int, default=200000)
a = ap.parse_args()
kv = dict(l.split(' = ', 1) for l in open(os.path.join(a.run, 'run.txt')).read().splitlines() if ' = ' in l)
for k in ('method', 'n', 'df', 'kf', 'sigma_g', 'merges', 'exact_merges', 'law_ratio', 'build_seconds', 'warning', 'note'):
    if k in kv:
        print(f'run.txt {k:14s} = {kv[k]}')
pos = np.load(os.path.join(a.run, 'pos.npy'), mmap_mode='r')
rad = np.load(os.path.join(a.run, 'rad.npy'), mmap_mode='r') if os.path.exists(os.path.join(a.run, 'rad.npy')) else None
print(f'pos.npy shape {pos.shape}, dtype {pos.dtype}; file size {os.path.getsize(os.path.join(a.run, "pos.npy")):,} bytes '
      f'(expected {pos.shape[0] * 24 + 128:,} or a little more)')
bad = 0; lo = np.full(3, np.inf); hi = np.full(3, -np.inf); zero_rows = 0
step = 5_000_000
for s in range(0, len(pos), step):
    blk = np.asarray(pos[s:s + step])
    fin = np.isfinite(blk).all(1)
    bad += int((~fin).sum())
    if fin.any():
        lo = np.minimum(lo, blk[fin].min(0)); hi = np.maximum(hi, blk[fin].max(0))
    zero_rows += int((blk == 0).all(1).sum())
print(f'non-finite rows: {bad:,}   rows exactly (0,0,0): {zero_rows:,}   coordinate range: {lo} .. {hi}')
if bad:
    first = next(i for s in range(0, len(pos), step) for i in np.where(~np.isfinite(np.asarray(pos[s:s + step])).all(1))[0] + s)
    print(f'first non-finite row: {first:,} of {len(pos):,}')
    sys.exit(1)
n = len(pos)
m = np.ones(n) if rad is None else np.asarray(rad) ** 3
c = np.zeros(3); M = 0.0; s2 = 0.0
for s in range(0, n, step):
    blk = np.asarray(pos[s:s + step]); w = m[s:s + step]
    c += (w[:, None] * blk).sum(0); M += w.sum()
c /= M
for s in range(0, n, step):
    blk = np.asarray(pos[s:s + step]) - c; s2 += float((m[s:s + step] * (blk * blk).sum(1)).sum())
rg = math.sqrt(s2 / M)
print(f'R_g from the data {rg:.6g}; law ratio N/(kf R_g^Df) = {n / (float(kv["kf"]) * rg ** float(kv["df"])):.10f}')
k = min(a.sample, n)
idx = np.random.default_rng(0).choice(n, k, replace=False)
P = np.asarray(pos); r = np.ones(n) if rad is None else np.asarray(rad)
d0 = float(kv.get('jkr_d0', 0.0))
tree = cKDTree(P)
# every neighbour that could touch or overlap monomer i: centre distance <= r_i + r_max
best = np.full(k, np.inf); worst_overlap = np.zeros(k)
for t, i in enumerate(idx):
    nb = tree.query_ball_point(P[i], r[i] + r.max() + 1e-6)
    nb = np.array([j for j in nb if j != i])
    if len(nb):
        rs = r[i] + r[nb]
        if d0 > 0:   # JKR equilibrium contact distance
            rs = rs - d0 * (2.0 * r[i] * r[nb] / (r[i] + r[nb])) ** (1.0 / 3.0)
        rel = (np.linalg.norm(P[nb] - P[i], axis=1) - rs) / rs   # > 0 gap, < 0 overlap
        best[t] = np.abs(rel).min()                               # closest to exact contact
        worst_overlap[t] = -rel.min() if rel.min() < 0 else 0.0
print(f'sample of {k:,} monomers (all neighbours within r_i + r_max): best contact |d - d_eq|/d_eq '
      f'max {best.max():.2e}; monomers without an exact contact (> 1e-9): {(best > 1e-9).sum():,}; '
      f'largest overlap {worst_overlap.max():.2e}; overlaps > 1e-9: {(worst_overlap > 1e-9).sum():,}'
      + (f'  (JKR d0 = {d0:g})' if d0 > 0 else ''))
