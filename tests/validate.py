#!/usr/bin/env python3
# FastFrac, Copyright (c) 2026 Carsten Dominik. MIT License (see LICENSE).
"""
Validation study: structure statistics of ensembles across D_f.

  python3 tests/validate.py run OUT.csv --n 1e4 --seeds 1:20 --df 1.8,1.9,...,2.8 \\
                            --methods default,pc [--jobs 8] [--extra "--ratio=predict"]
  python3 tests/validate.py summary OUT.csv [--pdf validate.pdf]

Polydisperse: --sigma-g 1,2,3 adds sigma_g as a dimension; --kf auto (builder's value where it can
choose one, other cases skipped), suggest (also covers them with the viewer's suggested value), or a
number. Polydisperse measures use mass weights and fit windows in units of the mass-weighted mean
radius; --fracval adds the slope of FracVAL's f(r) (N <= 2e4).

run: one aggregate per (method, D_f, seed), built with bin/fastfrac (one thread each, jobs in
parallel), measured, one CSV row appended per aggregate (restartable: rows already present are
skipped). Methods: default (plain cluster-cluster up to D_f 2.3, largest size ratio above),
pc (particle-cluster), cca (plain cluster-cluster, forced above 2.3), predict (--ratio=predict).

Measures: anisotropy R1/R3 and R2/R3, R_out/R_g, centre-averaged mass-radius slope over
3 a - 0.7 R_g and local slopes (3-10 a, 10 a - 0.7 R_g), S(q) slope, contacts per monomer,
projected-area exponent D_p, filling factor, law ratio, size ratio used, build time.

summary: per (method, D_f) mean and standard error of each measure; with --pdf, the measures
against D_f (methods as separate curves, a line at D_f 2.3 where the default switches method).
"""
import argparse
import csv
import math
import multiprocessing as mp
import os
import shutil
import subprocess
import sys
import tempfile
import time

import numpy as np

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(ROOT, 'python'))
BIN = os.path.join(ROOT, 'bin', 'fastfrac')

FIELDS = ['method', 'n', 'df', 'sigma_g', 'kf', 'seed', 'x', 'law_ratio', 'exact_frac', 'aniso', 'r2r3', 'rout_rg',
          'mr_slope', 'mr_local_small', 'mr_local_large', 'sq_slope', 'contacts', 'dp', 'phi', 'r_mass_mean',
          'fv_slope', 'rg_fracval_rg', 'build_s', 'measure_s']
MEASURES = ['aniso', 'r2r3', 'rout_rg', 'mr_slope', 'mr_local_small', 'mr_local_large', 'sq_slope', 'contacts',
            'dp', 'phi', 'x', 'law_ratio', 'exact_frac', 'fv_slope', 'kf']
LABELS = dict(aniso='R1/R3', r2r3='R2/R3', rout_rg='R_out/R_g', mr_slope='mass-radius slope (3a-0.7Rg)',
              mr_local_small='local slope 3-10 a', mr_local_large='local slope 10 a-0.7 R_g', sq_slope='-S(q) slope',
              contacts='contacts per monomer', dp='D_p', phi='filling factor', x='size ratio x', law_ratio='law ratio',
              exact_frac='exact merges', fv_slope='FracVAL f(r) slope (expected D_f - 3)', kf='k_f used')


def choose_kf(df, sigma, mode):
    """k_f option for one case: None = builder's automatic value; mode 'auto' raises if the
    builder cannot choose one (polydisperse outside its window), 'suggest' then takes the value the
    viewer proposes (monodisperse value clamped into the workable window with 15 % margin), a
    number is used as given."""
    if mode not in ('auto', 'suggest'):
        return float(mode)
    if sigma <= 1.0:
        return None
    out = subprocess.run([BIN, '--kf-window', f'--df={df}', f'--sigma-g={sigma}'], capture_output=True,
                         text=True, check=True).stdout.split()
    lo, hi, kauto, ok = float(out[1]), float(out[3]), float(out[5]), out[7] == 'yes'
    if ok:
        return None
    if mode == 'auto':
        raise ValueError(f'D_f {df}, sigma_g {sigma}: no automatic k_f (workable {lo:.2f}-{hi:.2f}); '
                         'use --kf suggest or a value')
    return round(min(max(kauto, 1.15 * lo), hi / 1.15), 3)


def method_opts(method):
    return {'default': ['--method=cca'], 'pc': ['--method=pc'], 'cca': ['--method=cca', '--force-cca'],
            'predict': ['--method=cca', '--ratio=predict']}[method]


def one(task):
    method, n, df, sigma, kfopt, seed, extra, fracval = task
    from fastfrac.io import load_run
    from fastfrac import measure as M
    d = tempfile.mkdtemp(prefix='ff_val_')
    try:
        env = dict(os.environ, OMP_NUM_THREADS='1')
        opts = [f'--sigma-g={sigma}'] if sigma > 1 else []
        if kfopt is not None:
            opts.append(f'--kf={kfopt}')
        subprocess.run([BIN, *method_opts(method), *extra, *opts, f'--n={n}', f'--df={df}', f'--seed={seed}',
                        f'--out={d}', '--text=no', '--quiet'], check=True, env=env)
        r = load_run(d)
        t0 = time.time()
        p = np.asarray(r.pos); rad = np.asarray(r.rad)
        g = M.gyration(p, rad)
        poly = sigma > 1
        mm = M.masses(rad)
        rm = float((mm * rad).sum() / mm.sum()) if poly else 1.0      # fit windows in particle radii
        h = M.pair_histogram(p, m=min(len(p), 2000), seed=seed, weights=(mm / mm.mean()) if poly else None)
        rr, nr = h['edges'][1:], h.get('self', 1.0) + np.cumsum(h['h']) / h.get('norm', h['m'])

        def slope(a, b):
            if b <= 1.5 * a:
                return math.nan
            xs = np.geomspace(a, b, 25)
            return float(np.polyfit(np.log(xs), np.log(np.interp(xs, rr, nr)), 1)[0])
        hi = 0.7 * g['rg']
        sf = M.structure_factor(h, rg=g['rg'], fit=(3.0 / g['rg'], 0.5 / rm))
        deg = M.contacts(p, rad)
        fv = math.nan
        if fracval and n <= 20000:
            rr_f = np.geomspace(2.0 * rm, 1.5 * g['rg'], 18)
            fr = M.fracval_correlation(p, rad, r=rr_f, orientations=12, seed=seed)
            sel = (rr_f >= 3.0 * rm) & (rr_f <= hi) & (fr['f'] > 0)
            if sel.sum() >= 4:
                fv = float(np.polyfit(np.log(rr_f[sel]), np.log(fr['f'][sel]), 1)[0])
        pr = M.projections(r, orientations=4)
        q = p - g['com']
        info = r.info
        merges = float(info.get('merges', 0) or 0)
        rgfv = math.sqrt(g['rg'] ** 2 + 0.6 * (mm * rad ** 2).sum() / mm.sum()) if poly else math.nan
        row = dict(method=method, n=n, df=df, sigma_g=sigma, kf=float(info['kf']), seed=seed,
                   x=float(info.get('ratio', 1.0 if method != 'pc' else 0)),
                   law_ratio=float(info['law_ratio']),
                   exact_frac=(float(info.get('exact_merges', 0)) / merges) if merges else float(info.get('exact_fraction', 1)),
                   aniso=g['aniso'], r2r3=float(g['radii'][1] / g['radii'][2]),
                   rout_rg=float(np.sqrt((q * q).sum(1)).max() / g['rg']), mr_slope=slope(3 * rm, hi),
                   mr_local_small=slope(3 * rm, 10 * rm), mr_local_large=slope(10 * rm, hi), sq_slope=-sf['slope'],
                   contacts=float(deg.mean()), dp=pr['dp'], phi=M.filling_factor(rad, g['rg']), r_mass_mean=rm,
                   fv_slope=fv, rg_fracval_rg=rgfv / g['rg'] if poly else math.nan,
                   build_s=float(info['build_seconds']), measure_s=time.time() - t0)
        return row
    finally:
        shutil.rmtree(d, ignore_errors=True)


def run(a):
    dfs = [float(v) for v in a.df.split(',')]
    sgs = [float(v) for v in a.sigma_g.split(',')]
    s0, s1 = (int(v) for v in a.seeds.split(':'))
    n = int(float(a.n))
    extra = a.extra.split() if a.extra else []
    done = set()
    if os.path.exists(a.csv):
        with open(a.csv) as f:
            for r in csv.DictReader(f):
                done.add((r['method'], int(r['n']), float(r['df']), float(r.get('sigma_g') or 1), int(r['seed'])))
    kfs = {}
    for df in dfs:
        for sg in sgs:
            try:
                kfs[(df, sg)] = choose_kf(df, sg, a.kf)
            except ValueError as ex:
                print('skipped:', ex)
    tasks = [(m, n, df, sg, kfs[(df, sg)], s, extra, a.fracval) for m in a.methods.split(',') for df in dfs
             for sg in sgs if (df, sg) in kfs for s in range(s0, s1 + 1) if (m, n, df, sg, s) not in done]
    print(f'{len(tasks)} aggregates to build ({len(done)} already in {a.csv}), {a.jobs} jobs', flush=True)
    new = not os.path.exists(a.csv)
    t0 = time.time()
    with open(a.csv, 'a', newline='') as f, mp.Pool(a.jobs) as pool:
        w = csv.DictWriter(f, fieldnames=FIELDS)
        if new:
            w.writeheader()
        for k, row in enumerate(pool.imap_unordered(one, tasks), 1):
            w.writerow({kk: row[kk] for kk in FIELDS}); f.flush()
            if k % max(1, len(tasks) // 20) == 0 or k == len(tasks):
                print(f'  {k} / {len(tasks)}  ({time.time() - t0:.0f} s)', flush=True)


def summary(a):
    rows = list(csv.DictReader(open(a.csv)))
    groups = {}
    for r in rows:
        groups.setdefault((r['method'], int(r['n']), float(r.get('sigma_g') or 1), float(r['df'])), []).append(r)
    keys = sorted(groups)
    cols = ['aniso', 'rout_rg', 'mr_slope', 'mr_local_small', 'mr_local_large', 'sq_slope', 'contacts', 'x',
            'kf', 'exact_frac', 'fv_slope']
    print(f'{"method":>8} {"N":>8} {"sigma":>5} {"Df":>5} {"n":>3} | ' + ' '.join(f'{c:>14}' for c in cols) + ' | law ok')
    stats = {}
    for k in keys:
        g = groups[k]
        line = f'{k[0]:>8} {k[1]:>8} {k[2]:>5.2f} {k[3]:>5.2f} {len(g):>3} | '
        st = {}
        for c in cols + MEASURES:
            v = np.array([float(r[c]) for r in g if r.get(c) not in (None, '', 'nan')])
            st[c] = (v.mean(), v.std(ddof=1) / math.sqrt(len(v)) if len(v) > 1 else 0.0) if len(v) else (math.nan, 0)
        stats[k] = st
        line += ' '.join(f'{st[c][0]:>8.3f}±{st[c][1]:<5.3f}' for c in cols)
        law = np.array([abs(float(r['law_ratio']) - 1) < 1e-6 for r in g])
        line += f' | {law.mean():.2f}'
        print(line)
    if a.pdf:
        import matplotlib
        matplotlib.use('Agg')
        import matplotlib.pyplot as plt
        show = ['aniso', 'rout_rg', 'mr_slope', 'mr_local_small', 'mr_local_large', 'sq_slope', 'exact_frac', 'x']
        fig, axs = plt.subplots(2, 4, figsize=(16, 7.5))
        marks = {'default': 'o-', 'pc': 's--', 'cca': '^:', 'predict': 'd-.'}
        cols_s = ['#2459C9', '#0F7B6C', '#C2560E', '#7A3EB1', '#8A3A08']
        sigmas = sorted({k[2] for k in keys})
        for ax, c in zip(axs.ravel(), show):
            for m in sorted({k[0] for k in keys}):
                for n in sorted({k[1] for k in keys if k[0] == m}):
                    for si, sg in enumerate(sigmas):
                        ks = [k for k in keys if k[0] == m and k[1] == n and k[2] == sg]
                        if not ks:
                            continue
                        xs = [k[3] for k in ks]; ys = [stats[k][c][0] for k in ks]; es = [stats[k][c][1] for k in ks]
                        ax.errorbar(xs, ys, yerr=es, fmt=marks.get(m, 'o-'), color=cols_s[si % len(cols_s)], ms=4,
                                    capsize=2, label=f'{m} N={n:g} σg={sg:g}')
            if c in ('mr_slope', 'mr_local_small', 'mr_local_large', 'sq_slope'):
                lim = ax.get_xlim(); ax.plot(lim, lim, color='gray', lw=0.8, zorder=0); ax.set_xlim(lim)
            if c == 'x':
                ax.set_yscale('log')
            ax.axvline(2.3, color='gray', lw=0.8, ls=':')
            ax.set(xlabel='target D_f', title=LABELS[c])
        axs[0, 0].legend(fontsize=7)
        fig.tight_layout(); fig.savefig(a.pdf)
        print('plots ->', a.pdf)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest='cmd', required=True)
    r = sub.add_parser('run'); r.add_argument('csv'); r.add_argument('--n', default='1e4')
    r.add_argument('--seeds', default='1:20'); r.add_argument('--df', default='1.8,1.9,2.0,2.1,2.2,2.3,2.4,2.5,2.6,2.7,2.8')
    r.add_argument('--methods', default='default,pc'); r.add_argument('--jobs', type=int, default=os.cpu_count() or 1)
    r.add_argument('--extra', default='')
    r.add_argument('--sigma-g', default='1', help='comma list of sigma_g (1 = equal monomers)')
    r.add_argument('--kf', default='auto', help="auto (builder's value; skip cases without one), suggest, or a value")
    r.add_argument('--fracval', action='store_true', help="also FracVAL's f(r) slope (N <= 2e4; slow)")
    s = sub.add_parser('summary'); s.add_argument('csv'); s.add_argument('--pdf', default=None)
    a = ap.parse_args()
    run(a) if a.cmd == 'run' else summary(a)


if __name__ == '__main__':
    main()
