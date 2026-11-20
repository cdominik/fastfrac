#!/usr/bin/env python3
# FastFrac, Copyright (c) 2026 Carsten Dominik. MIT License (see LICENSE).
"""Numerical checks of the derivations (the merge geometry of the builder): merge equation, Gamma
formula, small-piece limit, R_g of a power-law sphere, lens volume limits, orientation average
of exp(iq.r), weighted S(q) at q -> 0, log-normal third moment."""
import math
import numpy as np
rng = np.random.default_rng(1)
fails = 0


def check(name, ok, detail=''):
    global fails
    print(f'  {"ok  " if ok else "FAIL"} {name}  {detail}')
    fails += 0 if ok else 1


def rg2(p, m):
    c = (m[:, None] * p).sum(0) / m.sum()
    return float((m * ((p - c) ** 2).sum(1)).sum() / m.sum())


# merge equation
pa, pb = rng.normal(size=(40, 3)), rng.normal(size=(25, 3)) * 2
ma, mb = rng.uniform(0.2, 3, 40) ** 3, rng.uniform(0.2, 3, 25) ** 3
pb = pb - (mb[:, None] * pb).sum(0) / mb.sum() + np.array([3.0, -1.0, 2.0])
pa = pa - (ma[:, None] * pa).sum(0) / ma.sum()
G = float(np.linalg.norm((mb[:, None] * pb).sum(0) / mb.sum()))
M = ma.sum() + mb.sum()
lhs = M * rg2(np.vstack([pa, pb]), np.concatenate([ma, mb]))
rhs = ma.sum() * rg2(pa, ma) + mb.sum() * rg2(pb, mb) + ma.sum() * mb.sum() / M * G ** 2
check('merge equation M R^2 = M_A R_A^2 + M_B R_B^2 + M_A M_B/M Gamma^2', abs(lhs / rhs - 1) < 1e-13, f'{abs(lhs / rhs - 1):.1e}')

# Gamma formula reproduces the target
Rt2 = 7.0
G2 = M / (ma.sum() * mb.sum()) * (M * Rt2 - ma.sum() * rg2(pa, ma) - mb.sum() * rg2(pb, mb))
u = np.array([0.3, -0.5, 0.8]); u /= np.linalg.norm(u)
pb2 = pb - (mb[:, None] * pb).sum(0) / mb.sum() + math.sqrt(G2) * u
check('placing B at Gamma gives the target R^2', abs(rg2(np.vstack([pa, pb2]), np.concatenate([ma, mb])) / Rt2 - 1) < 1e-13)

# small-piece limit, equal monomers
df, kf = 2.5, 1.0
for eps in (1e-2, 1e-3, 1e-4):
    NA = 1e5; NB = eps * NA; N = NA + NB
    RA2 = (NA / kf) ** (2 / df); R2 = (N / kf) ** (2 / df); RB2 = 0.3 * RA2
    g2 = N * N / (NA * NB) * R2 - N / NB * RA2 - N / NA * RB2
    lim = (1 + 2 / df) * RA2 - RB2
    check(f'small-piece limit, eps={eps:g}', abs(g2 / lim - 1) < 3 * eps, f'ratio {g2 / lim:.5f}')

# R_g of a sphere with density ~ r^(Df-3)
r = np.linspace(1e-6, 1, 400001)
for df in (1.8, 2.5):
    w = r ** (df - 3) * r * r
    rg = math.sqrt(np.trapezoid(w * r * r, r) / np.trapezoid(w, r))
    check(f'power-law sphere R/R_g = sqrt(1+2/Df), Df={df}', abs(1 / rg - math.sqrt(1 + 2 / df)) < 1e-3, f'{1 / rg:.4f} vs {math.sqrt(1 + 2 / df):.4f}')

# lens volume
def lens(a1, a2, d):
    return math.pi * (a1 + a2 - d) ** 2 * (d * d + 2 * d * (a1 + a2) - 3 * (a1 - a2) ** 2) / (12 * d)
check('lens: touching spheres -> 0', abs(lens(1, 2, 3)) < 1e-12)
check('lens: identical spheres d->0 -> full sphere', abs(lens(1, 1, 1e-9) - 4 / 3 * math.pi) < 1e-6)
# lens via the two caps
a1, a2, d = 1.0, 0.7, 1.2
x1 = (d * d + a1 * a1 - a2 * a2) / (2 * d); h1 = a1 - x1; h2 = a2 - (d - x1)
caps = math.pi * h1 * h1 / 3 * (3 * a1 - h1) + math.pi * h2 * h2 / 3 * (3 * a2 - h2)
check('lens formula = sum of two caps', abs(caps / lens(a1, a2, d) - 1) < 1e-12)

# orientation average of exp(i q.r) = sin(qr)/(qr)
q, rr = 2.3, 1.7
mu = np.linspace(-1, 1, 200001)
avg = np.trapezoid(np.cos(q * rr * mu), mu) / 2
check('<exp(i q.r)> over directions = sinc', abs(avg - math.sin(q * rr) / (q * rr)) < 1e-9)

# weighted S(0) = N for mean weight 1
w = rng.uniform(0.2, 3, 500) ** 3; w = w / w.mean()
check('weighted S(0) = N', abs((w.sum() ** 2 / w.sum()) - len(w)) < 1e-9)

# log-normal third moment
for sg in (2.0, 3.0):
    x = np.exp(rng.normal(0, math.log(sg), 4_000_000))
    check(f'<a^3> = exp(4.5 ln^2 sg), sg={sg}', abs(np.mean(x ** 3) / math.exp(4.5 * math.log(sg) ** 2) - 1) < 0.1,
          f'{np.mean(x ** 3):.1f} vs {math.exp(4.5 * math.log(sg) ** 2):.1f} (Monte Carlo, heavy tail)')

# size-ratio chains: the code's splitting rule (ff_cca.f90, ratio_split_count) and a worked example
def split(m, x, ns, nbmin=1):
    s, b = m, []
    while s > 2 * ns:
        nb = min(max(1, int(math.floor(s * x / (1 + x) + 0.5))), s // 2)
        if nb < nbmin:
            break
        b.append(nb); s -= nb
    return s, b


def depth(m, x, ns, nbmin=1):
    s, b = split(m, x, ns, nbmin)
    return 1 + (max(depth(v, x, ns, nbmin) for v in b) if b else 0)


def leaves(m, x, ns, nbmin=1):
    s, b = split(m, x, ns, nbmin)
    return 1 + sum(leaves(v, x, ns, nbmin) for v in b)


a0, pieces = split(100000, 0.025, 32)
check('chain example N 1e5, x 0.025: A0 63, 298 merges, last pieces 2439, 2380, 2321',
      a0 == 63 and len(pieces) == 298 and pieces[:3] == [2439, 2380, 2321])
check('merge count formula ln(N/N0)/ln(1+x) = 298.5', abs(math.log(1e5 / 63) / math.log(1.025) - 298.5) < 0.1)
check('recursion depth 3, 11184 subclusters', depth(100000, 0.025, 32) == 3 and leaves(100000, 0.025, 32) == 11184)
a0p, pp = split(100000, 0.025, 32, nbmin=64)
check('polydisperse (minimum piece 64): A0 2589, 148 merges, depth 2',
      a0p == 2589 and len(pp) == 148 and depth(100000, 0.025, 32, 64) == 2)
check('x = 1: N 2048 -> pieces 1024, 512, 256, 128, 64 and A0 64 (equal-size merges)',
      split(2048, 1.0, 32) == (64, [1024, 512, 256, 128, 64]))
# the singular limit D_f = 1
g1 = 2 * math.sqrt(4 ** (1 / 1.0) - 1); g105 = 2 * math.sqrt(4 ** (1 / 1.05) - 1)
check('equal merges: Gamma/R = 2 sqrt(3) at D_f 1, 3.313 at 1.05', abs(g1 - 2 * math.sqrt(3)) < 1e-12 and abs(g105 - 3.313) < 1e-3,
      f'{g1:.4f}, {g105:.4f}')
for n in (2, 3, 100, 10000):
    xk = 2 * np.arange(n) - (n - 1)                         # centres of a straight chain, a = 1
    rg = math.sqrt((xk ** 2).mean())
    ok = abs(rg - 2 * math.sqrt((n * n - 1) / 12)) < 1e-9 and abs(n / rg - math.sqrt(3) * n / math.sqrt(n * n - 1)) < 1e-9
    check(f'straight chain N={n}: R_g and k_f = sqrt(3) N / sqrt(N^2-1) = {n / rg:.4f}', ok)
check('straight chain reach / R_g -> sqrt(3)', abs(10000 / (2 * math.sqrt((10000 ** 2 - 1) / 12)) - math.sqrt(3)) < 1e-6)
print('all math checks passed' if fails == 0 else f'{fails} check(s) FAILED')
