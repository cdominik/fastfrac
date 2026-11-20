#!/usr/bin/env python3
# FastFrac, Copyright (c) 2026 Carsten Dominik. MIT License (see LICENSE).
"""
Checks of bin/fastfrac-check (Fortran measurements for very large N) against
python/fastfrac/measure.py. Below N = 20000 both use every monomer as a centre, so the
pair-distance results must agree to rounding. Usage: python3 tests/test_check.py
"""
import os
import re
import subprocess
import sys
import tempfile

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(ROOT, 'python'))
from fastfrac import measure as M         # noqa: E402
from fastfrac.io import load_run          # noqa: E402

BIN = os.path.join(ROOT, 'bin', 'fastfrac')
CHECK = os.path.join(ROOT, 'bin', 'fastfrac-check')
TMP = tempfile.mkdtemp(prefix='ff_check_')
fails = 0


def check(name, ok, detail=''):
    global fails
    fails += not ok
    print(f'  {"ok  " if ok else "FAIL"} {name}  {detail}')


def num(pattern, text):
    m = re.search(pattern, text)
    return float(m.group(1)) if m else float('nan')


print('fastfrac-check vs measure.py')
for name, opts in (('mono', ['--n=10000', '--df=1.8', '--seed=7']),
                   ('poly', ['--n=8000', '--df=1.8', '--sigma-g=2', '--seed=3']),
                   ('ratio', ['--n=8000', '--df=2.5', '--seed=3'])):
    out = os.path.join(TMP, name)
    subprocess.run([BIN, *opts, f'--out={out}', '--text=no', '--quiet'], check=True)
    txt = subprocess.run([CHECK, out], check=True, capture_output=True, text=True).stdout
    S, _ = M.measure(load_run(out), do_proj=False)
    check(f'{name}: no FAIL', 'FAIL' not in txt and 'done' in txt)
    for key, pat in (('rg', r'R_g\s+(\S+)'), ('aniso', r'R1/R3 = (\S+)'), ('r_out', r'R_out\s+(\S+)'),
                     ('contacts_mean', r'contacts per monomer (\S+)'), ('mr_slope', r'D_f = (\S+) \+-'),
                     ('tree_df_fit', r'nodes N >= 8: D_f = (\S+),')):
        a, b = num(pat, txt), S[key]
        check(f'{name}: {key}', abs(a - b) <= 1e-6 * abs(b), f'{a:.8g} vs {b:.8g}')
    if 'rh' in S and S['rh'] == S['rh']:
        a = num(r'R_h = (\S+)', txt)
        check(f'{name}: rh', abs(a - S['rh']) <= 1e-6 * S['rh'], f'{a:.8g} vs {S["rh"]:.8g}')
print('all fastfrac-check checks passed' if fails == 0 else f'{fails} FAILED')
sys.exit(1 if fails else 0)
