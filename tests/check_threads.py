#!/usr/bin/env python3
# FastFrac, Copyright (c) 2026 Carsten Dominik. MIT License (see LICENSE).
"""
Thread determinism check: every case and seed is built once with 1 thread (reference) and
REPEATS times with each other thread count; pos.npy must be bit-identical, and every aggregate
must be free of overlaps. Differing runs are kept (run.txt, tree.npy, pos.npy, rad.npy) under
OUT/ for comparison.

  python3 tests/check_threads.py [--threads 2,4,6] [--repeats 3] [--seeds 1:5] [--out threadcheck]

Cases: equal monomers and polydisperse, plain cluster-cluster and size ratio (incl. a case
that once differed between thread counts: N 1000, D_f 1.68, k_f 0.98, sigma_g 2).
"""
import argparse, hashlib, os, shutil, subprocess, sys, tempfile
import numpy as np
from scipy.spatial import cKDTree

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
BIN = os.path.join(ROOT, 'bin', 'fastfrac')
CASES = [  # (n, df, kf or None, sigma_g)
    (1000, 1.68, 0.98, 2.0), (1000, 1.48, 0.77, 3.0), (1000, 2.6, 0.25, 2.0), (500, 2.6, 0.25, 2.0),
    (20000, 1.8, None, 2.0), (20000, 2.5, 0.462, 2.0), (20000, 1.8, None, 1.0), (20000, 2.5, None, 1.0),
]


def build(n, df, kf, sg, seed, threads):
    d = tempfile.mkdtemp(prefix='tc_')
    args = [BIN, f'--n={n}', f'--df={df}', f'--seed={seed}', f'--out={d}', '--text=no', '--quiet']
    if kf is not None:
        args.append(f'--kf={kf}')
    if sg > 1:
        args.append(f'--sigma-g={sg}')
    subprocess.run(args, check=True, env=dict(os.environ, OMP_NUM_THREADS=str(threads)))
    p = np.load(os.path.join(d, 'pos.npy')); r = np.load(os.path.join(d, 'rad.npy'))
    return d, hashlib.sha256(p.tobytes()).hexdigest()[:12], overlap(p, r)


def overlap(p, r):
    t = cKDTree(p)
    pr = t.query_pairs(2 * r.max() + 1e-6, output_type='ndarray')
    if not len(pr):
        return 0.0
    d = np.linalg.norm(p[pr[:, 0]] - p[pr[:, 1]], axis=1); rs = r[pr[:, 0]] + r[pr[:, 1]]
    return float(max(0.0, ((rs - d) / rs).max()))


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--threads', default='2,4,6'); ap.add_argument('--repeats', type=int, default=3)
    ap.add_argument('--seeds', default='1:5'); ap.add_argument('--out', default='threadcheck')
    a = ap.parse_args()
    ths = [int(v) for v in a.threads.split(',')]; s0, s1 = (int(v) for v in a.seeds.split(':'))
    os.makedirs(a.out, exist_ok=True)
    bad = 0; total = 0
    for n, df, kf, sg in CASES:
        for seed in range(s0, s1 + 1):
            ref_dir, ref, ov = build(n, df, kf, sg, seed, 1)
            flags = [] if ov < 1e-8 else [f'overlap {ov:.2g} at 1 thread']
            for th in ths:
                for rep in range(a.repeats):
                    d, h, ovt = build(n, df, kf, sg, seed, th); total += 1
                    if h != ref or ovt >= 1e-8:
                        bad += 1
                        tag = f'N{n}_df{df}_kf{kf}_sg{sg}_s{seed}'
                        keep = os.path.join(a.out, tag)
                        if not os.path.exists(os.path.join(keep, 't1')):
                            shutil.copytree(ref_dir, os.path.join(keep, 't1'))
                        shutil.copytree(d, os.path.join(keep, f't{th}_r{rep}'), dirs_exist_ok=True)
                        flags.append(f'{th} threads (repeat {rep}): hash {h} vs {ref}, overlap {ovt:.2g}')
                    shutil.rmtree(d, ignore_errors=True)
            shutil.rmtree(ref_dir, ignore_errors=True)
            print(f'N {n:6d} Df {df} kf {kf} sigma {sg} seed {seed}: ' + ('ok' if not flags else '; '.join(flags)), flush=True)
    print(f'\n{total} multi-thread builds, {bad} differing or overlapping' + (f'; kept in {a.out}/' if bad else ''))
    sys.exit(1 if bad else 0)


if __name__ == '__main__':
    main()
