#!/usr/bin/env python3
# FastFrac, Copyright (c) 2026 Carsten Dominik. MIT License (see LICENSE).
"""
Benchmark: build time, peak memory and thread scaling of bin/fastfrac.

  python3 tests/bench.py --n 1e5,1e6 --df 1.8,2.3 --threads 1,8,32,92 [--method cca]
                         [--seed 3] [--csv bench.csv] [--timeout 3600]

For every (N, Df, threads) one aggregate is built (no text output) and the
following are reported: build time (from run.txt), wall time, peak resident
memory of the process, bytes per monomer, exact merges, law ratio, and the
SHA-256 prefix of pos.npy (identical for all thread counts if all is well).
Results are appended to the CSV file. Run directories go to a temporary folder
and are deleted afterwards.

Peak memory comes from os.wait4 (Linux: ru_maxrss in kB; macOS: bytes).
"""
import argparse
import hashlib
import os
import shutil
import subprocess
import sys
import tempfile
import time

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
BIN = os.path.join(ROOT, 'bin', 'fastfrac')


def read_run(d):
    kv = {}
    with open(os.path.join(d, 'run.txt')) as f:
        for line in f:
            if ' = ' in line:
                k, v = line.split(' = ', 1)
                kv[k.strip()] = v.strip()
    return kv


def run(n, df, threads, method, seed, timeout, extra):
    out = tempfile.mkdtemp(prefix='ff_bench_')
    cmd = [BIN, f'--method={method}', f'--n={n}', f'--df={df}', f'--seed={seed}', f'--out={out}',
           '--text=no', '--quiet', *extra]
    env = dict(os.environ, OMP_NUM_THREADS=str(threads))
    t0 = time.time()
    p = subprocess.Popen(cmd, env=env)
    deadline = t0 + timeout
    while True:
        pid, status, ru = os.wait4(p.pid, os.WNOHANG)
        if pid:
            break
        if time.time() > deadline:
            p.kill(); os.wait4(p.pid, 0)
            shutil.rmtree(out, ignore_errors=True)
            return None
        time.sleep(0.05)
    wall = time.time() - t0
    rss = ru.ru_maxrss * (1 if sys.platform == 'darwin' else 1024)
    if status != 0:
        shutil.rmtree(out, ignore_errors=True)
        return dict(error=f'exit status {status}')
    kv = read_run(out)
    with open(os.path.join(out, 'pos.npy'), 'rb') as f:
        h = hashlib.sha256(f.read()).hexdigest()[:12]
    shutil.rmtree(out, ignore_errors=True)
    return dict(build=float(kv['build_seconds']), wall=wall, rss=rss, method=kv['method'],
                exact=kv.get('exact_merges', '-'), merges=kv.get('merges', '-'),
                ratio=float(kv['law_ratio']), hash=h)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--n', default='1e5,3e5')
    ap.add_argument('--df', default='1.8,2.3')
    ap.add_argument('--threads', default='1')
    ap.add_argument('--method', default='cca')
    ap.add_argument('--seed', type=int, default=3)
    ap.add_argument('--csv', default='bench.csv')
    ap.add_argument('--timeout', type=float, default=3600)
    ap.add_argument('--extra', default='', help='more fastfrac options, e.g. "--attempts=5000"')
    a = ap.parse_args()
    ns = [int(float(x)) for x in a.n.split(',')]
    dfs = [float(x) for x in a.df.split(',')]
    ths = [int(x) for x in a.threads.split(',')]
    new = not os.path.exists(a.csv)
    with open(a.csv, 'a') as csv:
        if new:
            csv.write('host,method,n,df,threads,build_s,wall_s,peak_rss_bytes,bytes_per_monomer,exact_merges,merges,law_ratio,hash\n')
        host = os.uname().nodename
        print(f'{"N":>10} {"Df":>5} {"thr":>4} | {"build s":>9} {"speedup":>7} {"peak MB":>9} {"B/mono":>7} | '
              f'{"exact/merges":>14} {"law":>8} {"hash":>12}')
        for n in ns:
            for df in dfs:
                base = None
                for th in ths:
                    r = run(n, df, th, a.method, a.seed, a.timeout, a.extra.split())
                    if r is None:
                        print(f'{n:>10} {df:>5} {th:>4} | timeout after {a.timeout:.0f} s'); continue
                    if 'error' in r:
                        print(f'{n:>10} {df:>5} {th:>4} | {r["error"]}'); continue
                    base = base or r['build']
                    bpm = r['rss'] / n
                    print(f'{n:>10} {df:>5} {th:>4} | {r["build"]:>9.2f} {base / r["build"]:>7.2f} '
                          f'{r["rss"] / 1e6:>9.0f} {bpm:>7.0f} | {r["exact"] + "/" + r["merges"]:>14} '
                          f'{r["ratio"]:>8.5f} {r["hash"]:>12}', flush=True)
                    csv.write(f'{host},{r["method"]},{n},{df},{th},{r["build"]:.3f},{r["wall"]:.3f},{r["rss"]},'
                              f'{bpm:.1f},{r["exact"]},{r["merges"]},{r["ratio"]:.8f},{r["hash"]}\n')
                    csv.flush()


if __name__ == '__main__':
    main()
