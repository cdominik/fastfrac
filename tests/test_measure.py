#!/usr/bin/env python3
# FastFrac, Copyright (c) 2026 Carsten Dominik. MIT License (see LICENSE).
"""
Checks of python/fastfrac/measure.py against exact computations and known values.
Builds small aggregates with bin/fastfrac. Usage: python3 tests/test_measure.py
"""
import math
import os
import subprocess
import sys
import tempfile

import numpy as np
from scipy.spatial.distance import pdist

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(ROOT, 'python'))
from fastfrac.io import load_run          # noqa: E402
from fastfrac import measure as M         # noqa: E402

BIN = os.path.join(ROOT, 'bin', 'fastfrac')
TMP = tempfile.mkdtemp(prefix='ff_meas_')
fails = 0


def check(name, ok, detail=''):
    global fails
    fails += not ok
    print(f'  {"ok  " if ok else "FAIL"} {name}  {detail}')


def build(name, *opts):
    out = os.path.join(TMP, name)
    subprocess.run([BIN, *opts, f'--out={out}', '--text=no', '--quiet'], check=True)
    return load_run(out)


print('measure.py checks')

# projected area of simple disc arrangements
a1 = M.projected_area(np.array([[0.3, 0.7]]), np.array([1.0]), px=0.05)
check('area of one disc = pi', abs(a1 / math.pi - 1) < 0.01, f'{a1 / math.pi:.4f} pi')
a2 = M.projected_area(np.array([[0.0, 0.0], [5.0, 0.0]]), np.ones(2), px=0.05)
check('two separate discs = 2 pi', abs(a2 / (2 * math.pi) - 1) < 0.01, f'{a2 / math.pi:.4f} pi')
a3 = M.projected_area(np.array([[0.0, 0.0], [2.0, 0.0]]), np.ones(2), px=0.02)
exact3 = 2 * math.pi - (2 * math.acos(1.0) - 0)        # touching discs: no overlap
check('touching discs = 2 pi', abs(a3 / exact3 - 1) < 0.01, f'{a3 / math.pi:.4f} pi')
a4 = M.projected_area(np.array([[0.0, 0.0], [1.0, 0.0]]), np.ones(2), px=0.02)
lens = 2 * math.acos(0.5) - 0.5 * math.sqrt(3)         # overlap of unit discs at distance 1
check('overlapping discs = 2 pi - lens', abs(a4 / (2 * math.pi - lens) - 1) < 0.01,
      f'{a4:.4f} vs {2 * math.pi - lens:.4f}')

# S(q) from the histogram vs brute-force Debye sum
r = build('sq', '--n=2000', '--df=1.8', '--seed=2')
p = np.asarray(r.pos)
h = M.pair_histogram(p)
q = np.geomspace(0.005, 5, 25)
sf = M.structure_factor(h, q=q)
d = pdist(p)
ex = np.array([1 + 2 * np.sum(np.sinc(qq * d / np.pi)) / len(p) for qq in q])
rel = np.max(np.abs(sf['s'] / ex - 1))
check('S(q) binned vs exact Debye (all pairs)', rel < 5e-3, f'max rel diff {rel:.1e}')

# mass-radius from the histogram vs direct counting (all centres)
mr = M.mass_radius(h, M.gyration(p)['rg'])
rr = np.array([5.0, 10.0, 30.0])
from scipy.spatial import cKDTree     # noqa: E402
direct = np.array([cKDTree(p).query_ball_point(p, x, return_length=True).mean() for x in rr])
hist = np.interp(rr, mr['r'], mr['n'])
check('<N(r)> from histogram vs direct count', np.max(np.abs(hist / direct - 1)) < 0.02,
      ' '.join(f'{a:.2f}/{b:.2f}' for a, b in zip(hist, direct)))

# gyration and tree fit agree with the builder
g = M.gyration(p)
check('R_g = run.txt rg', abs(g['rg'] / r.get('rg', cast=float) - 1) < 1e-9)
ts = M.tree_statistics(r)
check('tree Df fit = run.txt df_fit', abs(ts['df_fit'] - r.get('df_fit', cast=float)) < 1e-6,
      f'{ts["df_fit"]:.6f}')
deg = M.contacts(p, r.rad)
check('contacts >= 2(N-1)/N (connected tree)', deg.mean() >= 2 * (len(p) - 1) / len(p) - 1e-12,
      f'{deg.mean():.5f}')

# sampled centres agree with all centres
r2 = build('samp', '--n=8000', '--df=1.8', '--seed=5')
p2 = np.asarray(r2.pos); rg2 = M.gyration(p2)['rg']
full = M.mass_radius(M.pair_histogram(p2), rg2)
samp = M.mass_radius(M.pair_histogram(p2, m=800, seed=3), rg2)
check('mass-radius slope: 800 sampled centres vs all',
      abs(full['slope'] - samp['slope']) < max(3 * samp['slope_err'], 0.02),
      f'{samp["slope"]:.4f}+-{samp["slope_err"]:.4f} vs {full["slope"]:.4f}')

# mass-radius slope recovers Df (within ~0.05, centre-averaged)
for df in (1.5, 1.8, 2.1):
    rr_ = build(f'df{df}', '--n=10000', f'--df={df}', '--seed=4')
    pp = np.asarray(rr_.pos)
    s = M.mass_radius(M.pair_histogram(pp), M.gyration(pp)['rg'])['slope']
    check(f'mass-radius slope ~ Df = {df}', abs(s - df) < 0.08, f'{s:.3f}')

# projections: area ratio <= 1, D2 between 1 and 2.1
pr = M.projections(r, orientations=4)
check('projected area <= sum of cross sections', pr['area_ratio'] <= 1.0 + 1e-9, f'{pr["area_ratio"]:.3f}')
check('projected-area exponent D_p plausible (1 ... 2.1)', 1.0 < pr['dp'] < 2.1, f'{pr["dp"]:.3f}')

# ---- polydisperse: weighted measures against direct sums
import subprocess, tempfile, math as _m
from fastfrac.io import load_run as _load
from scipy.spatial.distance import pdist as _pdist
_d = tempfile.mkdtemp()
subprocess.run([os.path.join(ROOT, 'bin', 'fastfrac'), '--n=2000', '--df=1.8', '--sigma-g=2', '--seed=4',
                f'--out={_d}', '--text=no', '--quiet'], check=True)
_r = _load(_d); _p = np.asarray(_r.pos); _a = np.asarray(_r.rad)
_w = M.masses(_a) / M.masses(_a).mean()
_h = M.pair_histogram(_p, weights=_w)
_q = np.array([0.02, 0.1, 0.3, 1.0])
_sf = M.structure_factor(_h, q=_q)['s']
_dd = _pdist(_p); _iu = np.triu_indices(len(_p), 1); _ww = _w[_iu[0]] * _w[_iu[1]]
_direct = np.array([((_w ** 2).sum() + 2 * (_ww * np.sinc(qq * _dd / _m.pi)).sum()) / _w.sum() for qq in _q])
check('weighted S(q) equals the weighted Debye sum', np.max(np.abs(_sf / _direct - 1)) < 2e-3)
_mr = M.mass_radius(_h, M.gyration(_p, _a)['rg'])
_rr = 10.0
_k = np.searchsorted(_mr['r'], _rr)
_from_h = _mr['n'][_k]
_D = np.sqrt(((_p[:, None, :] - _p[None, :, :]) ** 2).sum(-1))
_direct_n = float((_w[:, None] * _w[None, :] * (_D <= _mr['r'][_k])).sum() / _w.sum())
check('weighted mass within r equals direct summation', abs(_from_h / _direct_n - 1) < 1e-9)
check('lens volume: touching 0, nested = smaller sphere, identical = sphere',
      abs(M.lens_volume(1.0, 2.0, 3.0)) < 1e-12 and abs(M.lens_volume(1.0, 3.0, 1.0) - 4 / 3 * _m.pi) < 1e-12
      and abs(M.lens_volume(2.0, 2.0, 0.0) - 4 / 3 * _m.pi * 8) < 1e-9)
_fv = M.fracval_correlation(_p, _a, r=np.array([1e-6, 0.05, 3.5 * M.gyration(_p, _a)['rg'] * 3]), orientations=20)
check('FracVAL f(r): 1 at r -> 0, decreasing, 0 far out', abs(_fv['f'][0] - 1) < 1e-6 and _fv['f'][1] < 1 and _fv['f'][2] == 0)
# ---- hydrodynamic radius (Kirkwood): exact for all centres, sampled estimate, dimer
_d2 = tempfile.mkdtemp()
subprocess.run([os.path.join(ROOT, 'bin', 'fastfrac'), '--n=3000', '--df=1.8', '--seed=2', f'--out={_d2}', '--text=no',
                '--quiet'], check=True)
_p2 = np.asarray(_load(_d2).pos)
_inv = 1.0 / _pdist(_p2)
_rh_direct = 1.0 / (1.0 / 3000 + 2.0 * _inv.sum() / 3000 ** 2)
_rh = M.hydrodynamic_radius(M.pair_histogram(_p2))['rh']
_rhs = M.hydrodynamic_radius(M.pair_histogram(_p2, m=300, seed=1))
check('R_h (Kirkwood) equals the direct double sum', abs(_rh / _rh_direct - 1) < 1e-12, f'{_rh:.4f}')
check('R_h from 300 sampled centres within 3 errors', abs(_rhs['rh'] - _rh_direct) < 3 * _rhs['rh_err'] + 1e-9,
      f'{_rhs["rh"]:.3f} +- {_rhs["rh_err"]:.3f}')
_dimer = M.hydrodynamic_radius(M.pair_histogram(np.array([[0.0, 0, 0], [2.0, 0, 0]])))['rh']
check('R_h of a touching dimer = 4/3 a (Kirkwood)', abs(_dimer - 4 / 3) < 1e-12, f'{_dimer:.6f}')
# ---- every plot card must draw for a polydisperse run
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as _plt
from fastfrac import plotting as _pl
_d3 = tempfile.mkdtemp()
subprocess.run([os.path.join(ROOT, 'bin', 'fastfrac'), '--df=1.8', '--sigma-g=1.5', '--n=300',
                '--seed=3', f'--out={_d3}', '--text=no', '--quiet'], check=True)
_r3 = _load(_d3)
_S3, _T3 = M.measure(_r3, log=lambda *a: None)
_cardfail = ''
for _key, _title, _fn, *_rest in _pl.PLOTS:
    try:
        _fig, _ax = _plt.subplots()
        _fn(_ax, _S3, _T3)
        _plt.close(_fig)
    except Exception as _exc:          # noqa: BLE001 - any card crash is the failure
        _cardfail = f'{_key}: {_exc}'
        break
check('all plot cards draw on a polydisperse run', _cardfail == '', _cardfail)
print('all measure checks passed' if fails == 0 else f'{fails} check(s) FAILED')
sys.exit(1 if fails else 0)
