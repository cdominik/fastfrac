#!/usr/bin/env python3
# FastFrac, Copyright (c) 2026 Carsten Dominik. MIT License (see LICENSE).
"""
Tests for the Fortran builder.

1. fdlibm: ff_fdlibm's sin, cos, pow, acos, hypot and atan2 against stored reference
   values (tests/data/fdlibm_cases.txt, computed with the fdlibm library; atan2 see
   the note in tests/fdlibm_cases.js), bit for bit.
2. Invariants of every aggregate: no overlaps, connected (contacts at 2a),
   N = kf (Rg/a)^Df at every prefix where the placement was exact; merge-tree checks;
   polydisperse contacts; JKR equilibrium contacts; the exact projected area of
   fastfrac-check against an independent implementation.
3. Reproducibility: SHA-256 of the coordinates of fixed runs must equal
   tests/data/expected_hashes.txt. This checks that compiler, CPU and platform
   produce exactly the same bits.
4. Every option that takes a word or a range is accepted.

Usage: python3 tests/run_tests.py [--quick]
"""
import hashlib
import os
import shutil
import subprocess
import sys
import tempfile

import numpy as np
from scipy.spatial import cKDTree
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
BIN = os.path.join(ROOT, 'bin', 'fastfrac')
FDCHK = os.path.join(ROOT, 'bin', 'fdlibm_check')


def kf_auto(df):
    return 1.9 - 0.75 * (df - 1) if df < 1.8 else 1.3 - 0.25 * (df - 1.8)


def read_run(d):
    kv = {}
    with open(os.path.join(d, 'run.txt')) as f:
        for line in f:
            if '=' in line:
                k, v = line.split('=', 1)
                kv[k.strip()] = v.strip()
    return kv


def run_fortran(n, df, kf, seed, out):
    cmd = [BIN, '--method=pc', f'--n={n}', f'--df={df}', f'--kf={kf}', f'--seed={seed}',
           f'--out={out}', '--raw', '--text=no', '--quiet']
    subprocess.run(cmd, check=True)
    return np.load(os.path.join(out, 'pos.npy')), read_run(out)


_NODE = None


def check_fdlibm_stored():
    r = subprocess.run([FDCHK, os.path.join(ROOT, 'tests', 'data', 'fdlibm_cases.txt')], capture_output=True, text=True)
    print('ff_fdlibm vs stored V8 results:', r.stdout.strip().splitlines()[-1] if r.stdout.strip() else r.stderr.strip())
    return r.returncode == 0


def invariants(p, df, kf):
    n = len(p)
    tree = cKDTree(p)
    over = tree.query_pairs(r=np.sqrt(4 - 1e-6) - 1e-9, output_type='ndarray')
    pairs = tree.query_pairs(r=2 + 1e-6, output_type='ndarray')
    if n > 1:
        a = coo_matrix((np.ones(len(pairs)), (pairs[:, 0], pairs[:, 1])), shape=(n, n))
        ncomp = connected_components(a, directed=False)[0]
    else:
        ncomp = 1
    # law at every prefix
    c = np.cumsum(p, axis=0)
    c2 = np.cumsum((p * p).sum(axis=1))
    k = np.arange(1, n + 1)
    rg2 = c2 / k - (c * c).sum(axis=1) / k**2
    ratio = k[1:] / (kf * np.sqrt(np.maximum(rg2[1:], 1e-300)) ** df)
    lawdev = np.abs(ratio - 1)
    return len(over), ncomp, float(np.median(lawdev)), float((lawdev > 1e-6).mean())


def cca_section(tmp, quick):
    sys.path.insert(0, os.path.join(ROOT, 'tests'))
    from check_tree import check
    cases = [(1.2, 1), (1.8, 11), (2.3, 1), (2.6, 3)] if not quick else [(1.8, 11), (2.6, 3)]
    n = 3000
    bad = 0
    print(f'CCA, N = {n}, plain cluster-cluster (--force-cca)')
    for df, seed in cases:
        out = os.path.join(tmp, 'c')
        cmd = [BIN, '--method=cca', '--force-cca', f'--n={n}', f'--df={df}', f'--seed={seed}',
               f'--out={out}', '--text=no', '--quiet']
        subprocess.run(cmd, check=True)
        print(f'  Df {df} seed {seed}: ', end='')
        bad += not check(out)
    return bad


def check_hashes(tmp):
    bad = 0
    print('Reproducibility (tests/data/expected_hashes.txt):')
    with open(os.path.join(ROOT, 'tests', 'data', 'expected_hashes.txt')) as f:
        for line in f:
            if line.startswith('#') or not line.strip():
                continue
            opts, h, note = [x.strip() for x in line.split('|')]
            out = os.path.join(tmp, 'h')
            subprocess.run([BIN, '--method=pc', *opts.split(), '--raw', '--text=no', '--quiet', f'--out={out}'], check=True)
            with open(os.path.join(out, 'pos.npy'), 'rb') as g:
                got = hashlib.sha256(g.read()).hexdigest()
            ok = got == h
            bad += not ok
            print(f'  {"same " if ok else "DIFFERENT"}  {opts}   ({note})')
    return bad


OPTION_CASES = ['--ratio=auto --df=2.6', '--ratio=schedule --df=2.6', '--ratio=predict --df=2.6',
                '--ratio=0.1 --df=2.6', '--attempts=auto', '--kf=auto', '--ns=auto', '--text=auto',
                '--seeds=1:2', '--method=pc --pc-group=4 --pc-spread=0.5', '--adaptive --df=2.6',
                '--force-cca --df=2.5',
                '--sigma-g=1.5', '--method=pc --sigma-g=1.5 --df=2.0 --kf=1.0', '--kf-window --sigma-g=2',
                '--jkr-d0=0.004 --df=2.6', '--method=pc --jkr-d0=0.01',
                '--sigma-g=1.5 --jkr-d0=0.004', '--jkr-d0=0', '--jkr-material=25:54:0.17:0.1',
                '--method=pc --jkr-material=37:7:0.25:1']

# options and values that must be refused
REJECT_CASES = ['--method=bogus', '--bogus=1', '--df=0.5', '--df=3.5', '--kf=-1', '--n=0',
                '--ratio=0', '--ratio=1.5', '--ratio=bogus', '--sigma-g=0.5', '--ns=1', '--attempts=0',
                '--seed=-1', '--seeds=5:2', '--text=maybe', '--adaptive --sigma-g=1.5',
                '--jkr-d0=0.3', '--jkr-d0=-0.1', '--jkr-d0=bogus',
                '--jkr-d0=0.004 --jkr-material=25:54:0.17:0.1', '--jkr-material=25:54:0.17',
                '--jkr-material=25:54:0.6:0.1', '--jkr-material=25:54:0.17:-1',
                '--jkr-material=25:54:0.17:1e-6']


def check_options(tmp):
    """Every option that takes a word (auto, schedule, ...) or a range must be accepted."""
    bad = 0
    for a in OPTION_CASES:
        r = subprocess.run([BIN, '--n=300', *a.split(), '--quiet', f'--out={os.path.join(tmp, "opt")}'],
                           capture_output=True, text=True)
        if r.returncode != 0:
            bad += 1
            print(f'  option FAIL {a}: {(r.stderr or r.stdout).strip().splitlines()[0]}')
    for a in REJECT_CASES:
        r = subprocess.run([BIN, '--n=300', *a.split(), '--quiet', f'--out={os.path.join(tmp, "opt")}'],
                           capture_output=True, text=True)
        if r.returncode == 0:
            bad += 1
            print(f'  option FAIL (accepted, must be refused): {a}')
    print('all options accepted/refused as required' if bad == 0 else f'{bad} option case(s) FAILED')
    return bad


def area_section(tmp):
    """fastfrac-check --area: the exact projected area (union of disks) against an
    independent numpy arc sweep, and the invariants of the max-area search."""
    bad = 0
    print('projected area (fastfrac-check --area)')
    # projected area: fastfrac-check --area against an independent
    # numpy arc sweep (exact union of unit disks), and the search invariants
    chk = os.path.join(ROOT, 'bin', 'fastfrac-check')

    def _union_area(pos, rad, d):
        d = d / np.linalg.norm(d)
        a = np.array([1., 0., 0.]) if abs(d[0]) <= 0.9 else np.array([0., 1., 0.])
        e1 = np.cross(a, d); e1 /= np.linalg.norm(e1)
        e2 = np.cross(d, e1)
        P = np.stack([pos @ e1, pos @ e2], 1)
        dist = np.linalg.norm(P[:, None, :] - P[None, :, :], axis=2)
        area = 0.0
        for i in range(len(P)):
            iv = []
            dead = False
            ri = rad[i]
            for j in np.nonzero(dist[i] < ri + rad)[0]:
                if j == i:
                    continue
                dd, rj = dist[i, j], rad[j]
                if dd <= 0.0 and ri == rj:
                    if j < i:
                        dead = True
                        break
                    continue
                if dd <= rj - ri:
                    dead = True
                    break
                if dd <= ri - rj:
                    continue
                th = np.arctan2(P[j, 1] - P[i, 1], P[j, 0] - P[i, 0])
                al = np.arccos(np.clip((dd * dd + ri * ri - rj * rj) / (2 * dd * ri), -1, 1))
                lo, hi = th - al, th + al
                if lo < -np.pi:
                    iv += [(lo + 2 * np.pi, np.pi), (-np.pi, hi)]
                elif hi > np.pi:
                    iv += [(lo, np.pi), (-np.pi, hi - 2 * np.pi)]
                else:
                    iv.append((lo, hi))
            if dead:
                continue
            cx, cy = P[i]
            if not iv:
                area += np.pi * ri * ri
                continue
            iv.sort()
            ce = iv[0][1]
            for s, e in iv[1:] + [(iv[0][0] + 2 * np.pi, 0.0)]:
                if s > ce:
                    area += 0.5 * (ri * ri * (s - ce) + ri * cx * (np.sin(s) - np.sin(ce))
                                   - ri * cy * (np.cos(s) - np.cos(ce)))
                    ce = e
                else:
                    ce = max(ce, e)
        return area

    def _chk_area(out, spec):
        r = subprocess.run([chk, out, f'--area={spec}'], capture_output=True, text=True)
        line = [l for l in r.stdout.splitlines() if l.startswith('proj_area')][0].split()
        return (float(line[1]), np.array([float(x) for x in line[3:6]])) if spec == 'max' else float(line[1])

    out = os.path.join(tmp, 'parea')
    subprocess.run([BIN, '--method=pc', '--df=2.0', '--n=400', '--seed=13', f'--out={out}', '--raw',
                    '--text=no', '--quiet'], check=True)
    pos = np.load(os.path.join(out, 'pos.npy'))
    ones = np.ones(len(pos))
    emax = 0.0
    for d in ([0., 0., 1.], [1., 2., 3.], [-1., 0.3, 0.2]):
        ff = _chk_area(out, ','.join(str(x) for x in d))
        ua = _union_area(pos, ones, np.array(d))
        emax = max(emax, abs(ff - ua) / ua)
    amax, adir = _chk_area(out, 'max')
    r = subprocess.run([chk, out, '--area=max'], capture_output=True, text=True)
    ain = float([l for l in r.stdout.splitlines() if l.startswith('proj_area_inertia')][0].split()[1])
    adirarea = _chk_area(out, ','.join(str(x) for x in adir))
    scan = max(_union_area(pos, ones, np.array([np.sqrt(1 - z * z) * np.cos(ph), np.sqrt(1 - z * z) * np.sin(ph), z]))
               for z, ph in [((k + 0.5) / 60, 2 * np.pi * ((k * 0.6180339887498949) % 1)) for k in range(60)])
    ok = (emax < 1e-10 and amax >= ain and abs(adirarea - amax) / amax < 1e-12 and amax >= scan * 0.999)
    bad += not ok
    print(f'  projected area: numpy rel err {emax:.1e}, max {amax:.4f} >= inertia {ain:.4f}: '
          f'{amax >= ain}, >= 60-dir scan {scan:.4f}: {amax >= scan * 0.999}' + ('' if ok else '   FAIL'))
    out = os.path.join(tmp, 'pareap')
    subprocess.run([BIN, '--method=pc', '--df=1.8', '--kf=1.0', '--sigma-g=2', '--n=300', '--seed=13',
                    f'--out={out}', '--raw',
                    '--text=no', '--quiet'], check=True)
    pos = np.load(os.path.join(out, 'pos.npy'))
    prad = np.load(os.path.join(out, 'rad.npy'))
    emax = 0.0
    for d in ([0., 0., 1.], [1., 2., 3.]):
        ff = _chk_area(out, ','.join(str(x) for x in d))
        ua = _union_area(pos, prad, np.array(d))
        emax = max(emax, abs(ff - ua) / ua)
    amax, adir = _chk_area(out, 'max')
    r = subprocess.run([chk, out, '--area=max'], capture_output=True, text=True)
    ain = float([l for l in r.stdout.splitlines() if l.startswith('proj_area_inertia')][0].split()[1])
    ok = emax < 1e-10 and amax >= ain
    bad += not ok
    print(f'  projected area (polydisperse): numpy rel err {emax:.1e}, max {amax:.4f} >= inertia '
          f'{ain:.4f}: {amax >= ain}' + ('' if ok else '   FAIL'))
    return bad


def poly_section(tmp):
    """Polydisperse aggregates: contacts at r_i + r_j exactly, no overlaps, one component."""
    bad = 0
    print('polydisperse contacts (--sigma-g)')
    cases = [('cca sigma=1.5', ['--df=1.8', '--sigma-g=1.5', '--n=1500']),
             ('cca sigma=2 df=1.6', ['--df=1.6', '--sigma-g=2', '--kf=1.0', '--n=1000']),
             ('cca sigma=1.5 df=2.5', ['--df=2.5', '--sigma-g=1.5', '--kf=0.8', '--n=1000']),
             ('pc sigma=2', ['--method=pc', '--df=1.8', '--sigma-g=2', '--kf=1.0', '--n=1000'])]
    for name, args in cases:
        out = os.path.join(tmp, 'pp')
        subprocess.run([BIN, *args, '--seed=11', f'--out={out}', '--text=no', '--quiet'], check=True)
        p = np.load(os.path.join(out, 'pos.npy'))
        rr = np.load(os.path.join(out, 'rad.npy'))
        n = len(p)
        tree = cKDTree(p)
        pairs = tree.query_pairs(r=2 * rr.max() + 1e-6, output_type='ndarray')
        dd = np.linalg.norm(p[pairs[:, 0]] - p[pairs[:, 1]], axis=1)
        ct = rr[pairs[:, 0]] + rr[pairs[:, 1]]
        over = int((dd < ct * (1 - 1e-9)).sum())
        touching = np.abs(dd - ct) < 1e-9
        a = coo_matrix((np.ones(touching.sum()), (pairs[touching, 0], pairs[touching, 1])), shape=(n, n))
        ncomp = connected_components(a, directed=False)[0]
        ok = over == 0 and ncomp == 1 and touching.sum() >= n - 1
        bad += not ok
        print(f'  {name}: N={n} overlaps={over} parts={ncomp} contacts={int(touching.sum())}'
              + ('' if ok else '   FAIL'))
    # the same seed gives the same radii in both builders
    o1, o2 = os.path.join(tmp, 'pr1'), os.path.join(tmp, 'pr2')
    subprocess.run([BIN, '--df=1.8', '--sigma-g=1.5', '--n=800', '--seed=5', f'--out={o1}',
                    '--text=no', '--quiet'], check=True)
    subprocess.run([BIN, '--method=pc', '--df=2.5', '--kf=0.5', '--sigma-g=1.5', '--n=800', '--seed=5',
                    f'--out={o2}', '--text=no', '--quiet'], check=True)
    r1, r2 = np.load(os.path.join(o1, 'rad.npy')), np.load(os.path.join(o2, 'rad.npy'))
    same = np.array_equal(np.sort(r1), np.sort(r2))
    bad += not same
    print('  poly radii: cca and pc draw the same radii for the same seed' + ('' if same else '   FAIL'))
    return bad


def jkr_section(tmp):
    """--jkr-d0: every contact sits at the JKR equilibrium distance
    d_eq = r_i + r_j - d0 (2 r_i r_j / (r_i + r_j))^(1/3), no pair is closer,
    and the aggregate is one connected component of equilibrium contacts."""
    bad = 0
    d0 = 0.004
    cases = [('pc', ['--method=pc', '--df=2.4', '--n=2000']),
             ('pc poly', ['--method=pc', '--df=1.8', '--sigma-g=1.8', '--kf=1.1', '--n=1200']),
             ('cca', ['--method=cca', '--df=1.8', '--n=1500']),
             ('cca force df=2.3', ['--method=cca', '--force-cca', '--df=2.3', '--n=1000']),
             ('cca poly', ['--method=cca', '--df=1.8', '--sigma-g=1.6', '--kf=1.0', '--n=800']),
             ('cca ratio df=2.6', ['--method=cca', '--df=2.6', '--n=1500'])]
    print(f'JKR equilibrium contacts (--jkr-d0={d0})')
    for name, args in cases:
        out = os.path.join(tmp, 'jkr')
        subprocess.run([BIN, *args, f'--jkr-d0={d0}', '--seed=11', f'--out={out}', '--text=no', '--quiet'],
                       check=True)
        kv = read_run(out)
        p = np.load(os.path.join(out, 'pos.npy'))
        r = np.load(os.path.join(out, 'rad.npy'))
        n = len(p)
        tree = cKDTree(p)
        pairs = tree.query_pairs(r=2 * r.max() + 1e-6, output_type='ndarray')
        i, j = pairs[:, 0], pairs[:, 1]
        d = np.linalg.norm(p[i] - p[j], axis=1)
        deq = r[i] + r[j] - d0 * (2.0 * r[i] * r[j] / (r[i] + r[j])) ** (1.0 / 3.0)
        rel = (d - deq) / deq
        over = int((rel < -1e-9).sum())
        touching = np.abs(rel) < 1e-9
        worst = np.abs(rel[touching]).max() if touching.any() else float('nan')
        best = np.full(n, np.inf)
        np.minimum.at(best, i, np.abs(rel))
        np.minimum.at(best, j, np.abs(rel))
        noexact = int((best > 1e-9).sum())
        a = coo_matrix((np.ones(touching.sum()), (i[touching], j[touching])), shape=(n, n))
        ncomp = connected_components(a, directed=False)[0]
        ok = (over == 0 and noexact == 0 and ncomp == 1
              and abs(float(kv.get('jkr_d0', 0.0)) - d0) < 1e-15)
        bad += not ok
        print(f'  {name}: N={n} overlaps={over} no-exact-contact={noexact} parts={ncomp} '
              f'worst contact {worst:.1e}' + ('' if ok else '   FAIL'))
    # --jkr-material: the builder's d0 equals the units-module formula bit for bit
    # (both end in pow of the same doubles) and the material is recorded
    sys.path.insert(0, os.path.join(ROOT, 'python'))
    from fastfrac import units
    out = os.path.join(tmp, 'jkrm')
    subprocess.run([BIN, '--method=pc', '--df=2.0', '--n=400', '--seed=3',
                    '--jkr-material=25:54:0.17:0.1', f'--out={out}', '--text=no', '--quiet'], check=True)
    kv = read_run(out)
    want = units.jkr_d0(0.1e-6, gamma=25e-3, E=54e9, nu=0.17)
    got = float(kv.get('jkr_d0', 0.0))
    ok = (abs(got - want) <= 1e-12 * want and abs(float(kv.get('jkr_au_um', 0.0)) - 0.1) < 1e-12
          and 'jkr_material' in kv
          and abs(units.jkr_radius(want, gamma=25e-3, E=54e9, nu=0.17) - 0.1e-6) < 1e-18)
    bad += not ok
    print(f'  --jkr-material: d0 {got:.6e} vs units.jkr_d0 {want:.6e}, a_u and material recorded, '
          f'jkr_radius inverts' + ('' if ok else '   FAIL'))
    print('all JKR equilibrium checks passed' if bad == 0 else f'{bad} JKR case(s) FAILED')
    return bad


def check_command_key(tmp):
    """run.txt's `command` line must recreate the run bit for bit (seed pinned, --out
    pinned to the run's own directory; a --seeds batch member gets its own line)."""
    import shlex
    bad = 0
    o1 = os.path.join(tmp, 'ck1')
    subprocess.run([BIN, '--df=2.0', '--n=300', '--seeds=8:9', '--raw',
                    '--text=no', '--quiet', f'--out={o1}'], check=True)
    run_dir = os.path.join(o1, 'seed_9')
    cmd = next(line.split('=', 1)[1].strip() for line in open(os.path.join(run_dir, 'run.txt'))
               if line.startswith('command ') or line.startswith('command='))
    toks = shlex.split(cmd)
    ok = toks[0] == 'fastfrac' and '--seed=9' in toks and f'--out={run_dir}' in toks
    o2 = os.path.join(tmp, 'ck2')
    toks = [BIN if t == 'fastfrac' else (f'--out={o2}' if t.startswith('--out=') else t) for t in toks]
    subprocess.run(toks, check=True)
    with open(os.path.join(run_dir, 'pos.npy'), 'rb') as f:
        d1 = f.read()
    with open(os.path.join(o2, 'pos.npy'), 'rb') as f:
        d2 = f.read()
    ok = ok and d1 == d2
    bad += not ok
    print('run.txt command recreates the run bit for bit' if ok
          else f'run.txt command round trip FAILED: {cmd}')
    return bad


def main():
    quick = '--quick' in sys.argv
    if not os.path.exists(BIN) or not os.path.exists(FDCHK):
        sys.exit('build first: make bin/fastfrac bin/fdlibm_check')
    tmp = tempfile.mkdtemp(prefix='fastfrac_test_')
    failures = 0 if check_fdlibm_stored() else 1
    failures += check_options(tmp)
    failures += check_command_key(tmp)
    n = 1500 if quick else 3000
    cases = [(df, seed) for df in (1.0, 1.3, 1.6, 1.8, 2.0, 2.3, 2.6, 3.0) for seed in (1, 7, 123456789)]
    if quick:
        cases = cases[::3]
    print(f'PC, N = {n}')
    print(f'{"Df":>5} {"seed":>10} | {"overlap":>7} {"parts":>5} {"law dev":>9} {"inexact":>7}')
    for df, seed in cases:
        kf = kf_auto(df)
        pf, kv = run_fortran(n, df, 'auto', seed, os.path.join(tmp, 'f'))
        ov, ncomp, lawmed, inexact = invariants(pf, df, float(kv['kf']))
        ok = ov == 0 and ncomp == 1 and lawmed < 1e-9
        failures += not ok
        print(f'{df:>5.2f} {seed:>10} | {ov:>7} {ncomp:>5} {lawmed:>9.1e} {inexact:>7.4f}'
              + ('' if ok else '   FAIL'))
    print('all invariants hold' if failures == 0 else f'{failures} case(s) FAILED')
    failures += cca_section(tmp, quick)
    failures += poly_section(tmp)
    failures += area_section(tmp)
    failures += jkr_section(tmp)
    hbad = check_hashes(tmp)
    print('all hashes match' if hbad == 0 else f'{hbad} hash(es) differ')
    failures += hbad
    shutil.rmtree(tmp)
    sys.exit(1 if failures else 0)


if __name__ == '__main__':
    main()
