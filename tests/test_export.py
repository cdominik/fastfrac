#!/usr/bin/env python3
# FastFrac, Copyright (c) 2026 Carsten Dominik. MIT License (see LICENSE).
"""Export checks: FaSTMM2 geometry.h5 layout and values, scaling, node export, text formats."""
import os, subprocess, sys, tempfile
import numpy as np
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(ROOT, 'python'))
from fastfrac import export as E
fails = 0


def check(name, ok, detail=''):
    global fails
    print(f'  {"ok  " if ok else "FAIL"} {name}  {detail}'); fails += 0 if ok else 1


print('export checks')
d = tempfile.mkdtemp()
subprocess.run([os.path.join(ROOT, 'bin', 'fastfrac'), '--n=1500', '--df=1.8', '--sigma-g=2', '--seed=3',
                f'--out={d}', '--text=no', '--quiet'], check=True)
p = np.load(os.path.join(d, 'pos.npy')); r = np.load(os.path.join(d, 'rad.npy'))
w = r ** 3; pc = p - (w[:, None] * p).sum(0) / w.sum()
try:
    import h5py
    files = E.export(d, 'fastmm2', a=0.05, m=complex(1.75, 0.43), wavelength=0.55)
    with h5py.File(files[0]) as f:
        ok = sorted(f.keys()) == ['angles', 'coord', 'param_i', 'param_r', 'radius', 'tind']
        c, rad = f['coord'][()], f['radius'][()]
        eps = f['param_r'][()] + 1j * f['param_i'][()]
        ok = ok and c.shape == (len(r), 3) and f['tind'].dtype == np.int32 and f['angles'].shape == (len(r), 3)
    check('fastmm2: datasets, shapes, types', ok)
    check('fastmm2: positions and radii scaled by a', np.allclose(c, 0.05 * pc, atol=1e-13) and np.allclose(rad, 0.05 * r))
    check('fastmm2: permittivity = m^2', np.allclose(eps, (1.75 + 0.43j) ** 2))
    from scipy.spatial import cKDTree
    pr = cKDTree(c).query_pairs(2 * rad.max() + 1e-9, output_type='ndarray')
    dd = np.linalg.norm(c[pr[:, 0]] - c[pr[:, 1]], axis=1); rs = rad[pr[:, 0]] + rad[pr[:, 1]]
    check('fastmm2: contacts exact and no overlaps after scaling', (np.abs(dd - rs) / rs < 1e-9).sum() >= len(r) - 1
          and ((rs - dd) / rs).max() < 1e-9)
    sh = open(files[1]).read()
    check('fastmm2: run script with k = 2 pi / wavelength', f'-k {2 * np.pi / 0.55:.10g}' in sh)
except ImportError:
    print('  skip fastmm2 checks (h5py not installed)')
t = np.load(os.path.join(d, 'tree.npy')); row = t[(t[:, 3] > 0) & (t[:, 2] >= 100)][0]
out = E.export(d, 'xyzr', node=int(row[0]))[0]
x = np.loadtxt(out)
s, cnt = int(row[1]) - 1, int(row[2])
sub = p[s:s + cnt]; ws = r[s:s + cnt] ** 3
check('node export: the cluster\'s monomers, re-centred', x.shape == (cnt, 4) and
      np.allclose(x[:, :3], sub - (ws[:, None] * sub).sum(0) / ws.sum(), atol=1e-8))
cs = np.loadtxt(E.export(d, 'csv', m=complex(1.6, 0.1))[0], delimiter=',', skiprows=1)
check('csv: columns and refractive index', cs.shape == (len(r), 6) and np.allclose(cs[:, 4:], [1.6, 0.1]))
# JKR runs: the xyzr header (and fastmm2 attrs) repeat which radius the overlaps are tuned to
dj = tempfile.mkdtemp()
subprocess.run([os.path.join(ROOT, 'bin', 'fastfrac'), '--n=400', '--df=1.8', '--seed=3',
                '--jkr-material=25:54:0.17:0.1', f'--out={dj}', '--text=no', '--quiet'], check=True)
hdr = ''.join(l for l in open(E.export(dj, 'xyzr')[0]) if l.startswith('#'))
check('xyzr: JKR note in the header', 'JKR equilibrium contacts' in hdr and 'a_u = 0.1 um' in hdr)
try:
    import h5py
    with h5py.File(E.export(dj, 'fastmm2', a=0.1)[0]) as f:
        check('fastmm2: JKR attrs', f.attrs['fastfrac_jkr_d0'] > 0 and 'a_u' in f.attrs['fastfrac_jkr_note'])
except ImportError:
    pass
print('all export checks passed' if fails == 0 else f'{fails} check(s) FAILED')
sys.exit(1 if fails else 0)
