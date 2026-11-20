# FastFrac, Copyright (c) 2026 Carsten Dominik. MIT License (see LICENSE).
"""
Measurements on FastFrac aggregates.

All lengths in units of the monomer radius a (geometric mean radius a_g for
polydisperse aggregates). Masses are r^3 (equal monomers: 1).

  gyration(pos, rad)            centre of mass, R_g, principal radii, anisotropy R1/R3
  outer_radius(...)             largest distance of a monomer surface from the centre of mass
  filling_factor(...)           phi = sum r^3 / R^3 with R = sqrt(5/3) R_g
  contacts(pos, rad)            contacts per monomer (coordination numbers)
  pair_histogram(pos, ...)      distances from M monomers (sampled or all) to all others;
                                the basis of the three following measurements
  mass_radius(h, ...)           <N(r)> around a monomer, averaged over the centres; slope fit
  density_correlation(h)        c(r): monomer density at distance r from a monomer
  structure_factor(h, q)        S(q) of the monomer centres (Debye), S(0) = N; slope fit
  tree_statistics(run)          cluster-cluster merge tree: R_g vs N of all nodes, per-round table
  prefix_fit(pos)               particle-cluster: R_g of prefixes (growth order) vs N
  projections(run, ...)         projected area and projected R_g of nodes / prefixes over random
                                orientations; projected-area exponent D_p (area ~ R_g,proj^D_p)
  hydrodynamic_radius(h)        R_h in the Kirkwood approximation (equal monomers), from the
                                pair distances of pair_histogram
  fracval_correlation(pos, rad) FracVAL's f(r): overlap volume with a shifted copy / volume
                                (exact sum of lens volumes); polydisperse runs up to N 2e4
  measure(run, ...)             everything above; returns (summary dict, tables dict)

Polydisperse aggregates: pair distances are weighted by mass (in units of the mean mass), S(q)
is the point-particle (RDG) limit with amplitudes ~ volume, and fit windows scale with the
mass-weighted mean radius <r>_m.

Command line:  python3 -m fastfrac.measure RUNDIR [...]   (see --help)
"""
import argparse
import math
import os
import sys
import time

import numpy as np
from scipy.spatial import cKDTree
from scipy.special import sici

from .io import load_run

DR_LIN = 0.01       # linear distance bins of this width, centred on multiples of DR_LIN
R_LIN = 100.005     # (so the contact distance 2 lies at a bin centre) up to this radius
LOG_PER_DECADE = 1000


# ---------------------------------------------------------------- basics
def masses(rad):
    return np.asarray(rad, dtype=float) ** 3


def gyration(pos, rad=None):
    """Centre of mass, R_g, principal radii R1 >= R2 >= R3 (sqrt of gyration-tensor
    eigenvalues; R1^2 + R2^2 + R3^2 = R_g^2), principal axes (columns), anisotropy R1/R3."""
    p = np.asarray(pos, dtype=float)
    w = np.ones(len(p)) if rad is None else masses(rad)
    w = w / w.sum()
    com = w @ p
    q = p - com
    t = (q * w[:, None]).T @ q
    ev, vec = np.linalg.eigh(t)
    ev, vec = ev[::-1], vec[:, ::-1]
    ev = np.maximum(ev, 0)
    radii = np.sqrt(ev)
    return dict(com=com, rg=float(np.sqrt(ev.sum())), radii=radii, axes=vec,
                aniso=float(radii[0] / radii[2]) if radii[2] > 0 else math.inf)


def outer_radius(pos, rad, com):
    q = np.asarray(pos) - com
    return float(np.max(np.sqrt((q * q).sum(1)) + rad))


def filling_factor(rad, rg):
    """phi = (total monomer volume) / R^3, R = sqrt(5/3) R_g (sphere with the same R_g)."""
    r = math.sqrt(5.0 / 3.0) * rg
    return float(masses(rad).sum() / r ** 3) if r > 0 else math.nan


def contacts(pos, rad, tol=1e-6):
    """Contacts per monomer: pairs with centre distance <= (r_i + r_j)(1 + tol)."""
    rad = np.asarray(rad, dtype=float)
    tree = cKDTree(pos)
    pairs = tree.query_pairs(2 * rad.max() * (1 + tol), output_type='ndarray')
    if len(pairs):
        d = np.sqrt(((pos[pairs[:, 0]] - pos[pairs[:, 1]]) ** 2).sum(1))
        pairs = pairs[d <= (rad[pairs[:, 0]] + rad[pairs[:, 1]]) * (1 + tol)]
    deg = np.bincount(pairs.ravel(), minlength=len(pos)) if len(pairs) else np.zeros(len(pos), int)
    return deg


# ---------------------------------------------------------------- pair distances
def _n_lin():
    """Number of linear bins: [0, dr/2), then width dr centred on k*dr, up to R_LIN."""
    return int(round(R_LIN / DR_LIN + 0.5))


def _bin_edges(rmax):
    nl = _n_lin()
    lin = np.concatenate([[0.0], (np.arange(nl) + 0.5) * DR_LIN])   # last edge = R_LIN
    nlog = max(1, int(math.ceil(LOG_PER_DECADE * math.log10(max(rmax, R_LIN * 1.01) / R_LIN))))
    log = R_LIN * 10 ** (np.arange(1, nlog + 1) / LOG_PER_DECADE)
    return np.concatenate([lin, log])


def _bin_index(d, nlin):
    idx = np.empty(d.shape, dtype=np.int64)
    small = d < R_LIN
    idx[small] = np.floor(d[small] / DR_LIN + 0.5).astype(np.int64)
    big = ~small
    idx[big] = nlin + np.floor(LOG_PER_DECADE * np.log10(d[big] / R_LIN)).astype(np.int64)
    return idx


def pair_histogram(pos, m=None, budget=2e8, groups=8, seed=0, exact_below=20000, progress=None, weights=None):
    """Histogram of distances from M centre monomers to all other monomers.

    weights (polydisperse): particle weights, e.g. masses in units of the mean mass; every pair
    then counts w_c w_j, and the normalisation 'norm' is the summed weight of the centres
    ('self' = sum w_c^2 / norm, the centre's own contribution). Without weights norm = M and
    self = 1, i.e. plain counts.

    m: number of centres (default: all for N <= exact_below, else ~budget/N, at
    least 200; 100 above N = 2e6). Centres are split into `groups` for error estimates.
    Returns dict(edges, h (summed over groups), hg (groups x bins), m, n, groups).
    progress: optional callable(fraction) called after each chunk of centres.
    """
    p = np.ascontiguousarray(pos, dtype=float)
    n = len(p)
    p = p - p.mean(0)
    wts = None if weights is None else np.asarray(weights, dtype=float)
    if m is None:
        m = n if n <= exact_below else int(min(n, max(200 if n <= 2e6 else 100, budget / n)))
    m = min(m, n)
    rng = np.random.default_rng(seed)
    centres = np.arange(n) if m == n else np.sort(rng.choice(n, size=m, replace=False))
    groups = max(1, min(groups, m))
    gid = np.arange(m) % groups
    sq = (p * p).sum(1)
    rmax = 2 * math.sqrt(sq.max()) + 4
    edges = _bin_edges(rmax)
    nlin = _n_lin()
    nb = len(edges) - 1
    hg = np.zeros((groups, nb + 1))
    invg = np.zeros(groups)                                  # sum of 1/r per group (hydrodynamic radius)
    chunk = max(1, int(2e7 // n))
    for s in range(0, m, chunk):
        c = centres[s:s + chunk]
        d2 = sq[c][:, None] + sq[None, :] - 2.0 * (p[c] @ p.T)
        d = np.sqrt(np.maximum(d2, 0.0))
        d[np.arange(len(c)), c] = -1.0                      # drop self pairs
        for g in np.unique(gid[s:s + chunk]):
            rows = gid[s:s + chunk] == g
            dd = d[rows].ravel()
            dd = dd[dd >= 0]
            if wts is None:
                idx = np.minimum(_bin_index(dd, nlin), nb)
                hg[g] += np.bincount(idx, minlength=nb + 1)
                invg[g] += float((1.0 / dd[dd > 0]).sum())
            else:
                dr = d[rows]
                ww = wts[c[rows]][:, None] * wts[None, :]
                keep = dr >= 0
                idx = np.minimum(_bin_index(dr[keep], nlin), nb)
                hg[g] += np.bincount(idx, weights=ww[keep], minlength=nb + 1)
        if progress:
            progress(min(1.0, (s + chunk) / m))
    hg = hg[:, :nb]
    if wts is None:
        mg = np.bincount(gid, minlength=groups).astype(float)
        norm, selfw, selfg = float(m), 1.0, np.ones(groups)
    else:
        wc = wts[centres]
        mg = np.bincount(gid, weights=wc, minlength=groups)
        norm = float(wc.sum())
        selfw = float((wc * wc).sum() / norm)
        selfg = np.bincount(gid, weights=wc * wc, minlength=groups) / np.maximum(mg, 1e-300)
    return dict(edges=edges, h=hg.sum(0), hg=hg, m=m, n=n, groups=groups, mg=mg,
                norm=norm, self=selfw, selfg=selfg, weighted=wts is not None, invg=invg)


def hydrodynamic_radius(h, a=1.0):
    """Hydrodynamic radius in the Kirkwood (Kirkwood-Riseman, pre-averaged) approximation for
    N equal spheres of radius a:  1/R_h = 1/(N a) + (1/N^2) sum_{i != j} 1/r_ij,
    so that a single sphere has R_h = a. The double sum is computed exactly for the centre
    monomers of the pair histogram (all monomers for N <= 20000) and scaled by N/M; the error
    is the standard error over the centre groups. Accuracy of the approximation itself: roughly
    10-20 % for fractal aggregates. Equal monomers only (returns NaN for weighted histograms).
    Returns dict(rh, rh_err)."""
    if h.get('weighted') or 'invg' not in h:
        return dict(rh=math.nan, rh_err=math.nan)
    n, m = h['n'], h['m']
    mg = np.asarray(h['mg'], float); invg = np.asarray(h['invg'], float)
    per_centre = invg.sum() / m                               # <sum_j 1/r_cj> over centres
    inv_rh = 1.0 / (n * a) + per_centre / n
    rh = 1.0 / inv_rh
    ok = mg > 0
    err = math.nan
    if ok.sum() > 1 and m < n:
        g = invg[ok] / mg[ok]
        se = g.std(ddof=1) / math.sqrt(ok.sum())             # error of per_centre
        err = rh * rh * se / n                                # d(1/R_h) -> dR_h
    elif m == n:
        err = 0.0
    return dict(rh=float(rh), rh_err=float(err))


def _fit_slope(x, y):
    ok = np.isfinite(x) & np.isfinite(y)
    if ok.sum() < 3:
        return math.nan, math.nan
    a, b = np.polyfit(x[ok], y[ok], 1)
    return a, b


def mass_radius(h, rg, rmin=3.0, rmax_frac=0.7):
    """<N(r)>: monomers within r of a monomer (itself included), averaged over the
    centres, at the bin edges. Slope of log N vs log r between rmin and rmax_frac R_g
    (recovers D_f within ~0.05 when averaged over many centres)."""
    r = h['edges'][1:]
    nr = h.get('self', 1.0) + np.cumsum(h['h']) / h.get('norm', h['m'])
    nrg = h.get('selfg', np.ones(len(h['mg'])))[:, None] + np.cumsum(h['hg'], axis=1) / h['mg'][:, None]
    rmax = rmax_frac * rg
    sel = (r >= rmin) & (r <= rmax)
    res = dict(r=r, n=nr, window=(rmin, rmax), slope=math.nan, slope_err=math.nan, prefactor=math.nan)
    if sel.sum() >= 5 and rmax > 2 * rmin:
        # fit on log-spaced points so the linear bins do not dominate
        rs = np.geomspace(rmin, rmax, 40)
        ns = np.interp(rs, r, nr)
        a, b = _fit_slope(np.log(rs), np.log(ns))
        slopes = [_fit_slope(np.log(rs), np.log(np.interp(rs, r, row)))[0] for row in nrg]
        res.update(slope=a, prefactor=math.exp(b),
                   slope_err=float(np.std(slopes, ddof=1) / math.sqrt(len(slopes))) if len(slopes) > 1 else math.nan)
    return res


def density_correlation(h, per_decade=20):
    """c(r): number density of monomers at distance r from a monomer (averaged over
    centres), rebinned logarithmically. For a fractal c ~ r^(D_f - 3) below ~R_g."""
    e = h['edges']
    cum = np.concatenate([[0.0], np.cumsum(h['h'])]) / h.get('norm', h['m'])
    lo = max(1.0, e[1])
    out_e = np.concatenate([np.arange(1.0, 4.0, 0.1), np.geomspace(4.0, e[-1], max(2, int(per_decade * np.log10(e[-1] / 4.0))))])
    out_e = np.unique(out_e[(out_e >= lo) & (out_e <= e[-1])])
    c = np.interp(out_e, e, cum)
    dn = np.diff(c)
    vol = 4.0 / 3.0 * math.pi * np.diff(out_e ** 3)
    rmid = np.sqrt(out_e[1:] * out_e[:-1])
    return dict(r=rmid, c=dn / vol, edges=out_e)


def structure_factor(h, q=None, rg=None, fit=None):
    """S(q) = 1 + (1/N) sum_{i != j} sin(q r_ij)/(q r_ij) of the monomer centres
    (weighted histogram: S(q) = sum_ij w_i w_j sinc(q r_ij) / sum w, the point-particle limit
    of Rayleigh-Debye-Gans scattering with amplitudes ~ volume; S(0) = N for mean weight 1),
    estimated from the sampled pair histogram (normalised so S(0) = N). Each bin
    contributes its exact average of sin(qr)/(qr) (uniform within the bin).
    fit: (q_lo, q_hi) window for the power-law slope (default 3/R_g ... 0.5/a)."""
    e = h['edges']
    if q is None:
        qmin = 0.5 / max(e[-1] / 2, 1.0)
        q = np.geomspace(qmin, 20.0, 300)
    q = np.asarray(q, dtype=float)
    r1, r2 = e[:-1], e[1:]
    w = h['h'] / h.get('norm', h['m'])
    keep = w > 0
    r1, r2, w = r1[keep], r2[keep], w[keep]
    s = np.empty(len(q))
    for i, qq in enumerate(q):
        si2 = sici(qq * r2)[0]
        si1 = sici(qq * r1)[0]
        s[i] = h.get('self', 1.0) + np.sum(w * (si2 - si1) / (qq * (r2 - r1)))
    res = dict(q=q, s=s, n=h['n'], slope=math.nan, window=None)
    if rg:
        lo, hi = fit if fit else (3.0 / rg, 0.5)
        sel = (q >= lo) & (q <= hi)
        if hi > 3 * lo and sel.sum() >= 5:
            res['slope'] = _fit_slope(np.log(q[sel]), np.log(s[sel]))[0]
            res['window'] = (lo, hi)
    return res


def lens_volume(r1, r2, d):
    """Volume of the intersection of two spheres (radii r1, r2, centre distance d), vectorised."""
    r1 = np.asarray(r1, dtype=float); r2 = np.asarray(r2, dtype=float); d = np.asarray(d, dtype=float)
    v = np.zeros(np.broadcast(r1, r2, d).shape)
    small = np.minimum(r1, r2) + 0 * d
    full = d <= np.abs(r1 - r2)
    v = np.where(full, 4.0 / 3.0 * math.pi * small ** 3, v)
    part = (d < r1 + r2) & ~full
    with np.errstate(invalid='ignore', divide='ignore'):
        lens = math.pi * (r1 + r2 - d) ** 2 * (d * d + 2 * d * (r1 + r2) - 3 * (r1 - r2) ** 2) / (12 * d)
    return np.where(part, lens, v)


def fracval_correlation(pos, rad, r=None, orientations=100, seed=0, max_pairs=4e7):
    """Density-density correlation as defined for FracVAL (Moran et al. 2019, eq. 15): the overlap
    volume of the aggregate with a copy shifted by r in a random direction, averaged over
    orientations, divided by the aggregate volume. Spheres of one aggregate do not overlap, so the
    overlap is exactly the sum of the pairwise lens volumes. Returns dict(r, f)."""
    from scipy.spatial import cKDTree
    p = np.asarray(pos, dtype=float); a = np.asarray(rad, dtype=float)
    va = 4.0 / 3.0 * math.pi * float((a ** 3).sum())
    g = gyration(p, a)
    if r is None:
        r = np.geomspace(0.1, 3.5 * g['rg'], 40)          # FracVAL: r_p,geo/10 ... 3.5 R_g
    rng = np.random.default_rng(seed)
    tree = cKDTree(p)
    reach = 2 * a.max()
    f = np.zeros(len(r))
    k = orientations
    if len(p) * len(r) * k > max_pairs:                     # keep the cost bounded
        k = max(8, int(max_pairs / (len(p) * len(r))))
    for i, rr in enumerate(r):
        acc = 0.0
        for _ in range(k):
            u = rng.normal(size=3); u /= np.linalg.norm(u)
            tq = cKDTree(p + rr * u)
            pr = tree.sparse_distance_matrix(tq, reach, output_type='ndarray')
            if len(pr):
                acc += float(lens_volume(a[pr['i']], a[pr['j']], pr['v']).sum())
        f[i] = acc / k / va
    return dict(r=np.asarray(r), f=f, orientations=k)


# ---------------------------------------------------------------- hierarchy
def tree_statistics(run, nmin=8):
    """Cluster-cluster: fit log N = log kf + Df log R_g over all tree nodes with N >= nmin
    (as the builder does), and a per-round table."""
    t = run.tree
    cnt, rg = run.tcol('count'), run.tcol('rg')
    sel = (cnt >= nmin) & (rg > 0)
    df_fit, b = _fit_slope(np.log(rg[sel]), np.log(cnt[sel]))
    rnd = run.tcol('round').astype(int)
    oc = run.tcol('outcome').astype(int)
    has_att = 'attempts' in run.tree_columns
    att = run.tcol('attempts') if has_att else None
    levels, inv = np.unique(rnd, return_inverse=True)
    nl = len(levels)
    nodes = np.bincount(inv, minlength=nl)
    mean_n = np.bincount(inv, weights=cnt, minlength=nl) / np.maximum(nodes, 1)
    counts = {k: np.bincount(inv, weights=(oc == v).astype(float), minlength=nl)
              for k, v in (('exact', 0), ('relaxed', 1), ('ballistic', 2), ('grown', 3))}
    with np.errstate(all='ignore'):
        if run.df is not None and run.kf is not None:
            ratio = np.where(rg > 0, cnt / (run.kf * np.maximum(rg, 1e-300) ** run.df), np.nan)
        else:                                 # no prescribed Df / kf (e.g. a foreign run)
            ratio = np.full(len(cnt), np.nan)
        rmin = np.full(nl, np.inf); rmax = np.full(nl, -np.inf)
        np.fmin.at(rmin, inv, ratio); np.fmax.at(rmax, inv, ratio)
    if has_att:
        amean = np.bincount(inv, weights=att, minlength=nl) / np.maximum(nodes, 1)
        amax = np.full(nl, -np.inf); np.maximum.at(amax, inv, att)
    rows = []
    for j, r in enumerate(levels):
        row = dict(round=int(r), nodes=int(nodes[j]), mean_n=float(mean_n[j]), exact=int(counts['exact'][j]),
                   relaxed=int(counts['relaxed'][j]), ballistic=int(counts['ballistic'][j]))
        if counts['grown'][j]:
            row['grown'] = int(counts['grown'][j])
        if r > 0:
            row['law_ratio_min'] = float(rmin[j]); row['law_ratio_max'] = float(rmax[j])
            if has_att:
                row['attempts_mean'] = float(amean[j]); row['attempts_max'] = float(amax[j])
        rows.append(row)
    merges = oc >= 0
    return dict(df_fit=df_fit, kf_fit=math.exp(b) if np.isfinite(b) else math.nan,
                n_nodes=len(t), merges=int(merges.sum()), exact=int((oc == 0).sum()),
                relaxed=int((oc == 1).sum()), ballistic=int((oc == 2).sum()), rounds=rows,
                node_n=cnt, node_rg=rg)


def prefix_fit(pos, kmin=8, npts=60):
    """Particle-cluster (growth order = index order): R_g of the first k monomers for
    log-spaced k, and the fitted Df, kf (as the builder's fitDf, but from kmin)."""
    p = np.asarray(pos, dtype=float)
    n = len(p)
    if n < 2 * kmin:
        return dict(k=np.array([]), rg=np.array([]), df_fit=math.nan, kf_fit=math.nan)
    c1 = np.cumsum(p, axis=0)
    c2 = np.cumsum((p * p).sum(1))
    k = np.unique(np.geomspace(kmin, n, npts).astype(int))
    rg = np.sqrt(np.maximum(c2[k - 1] / k - (c1[k - 1] ** 2).sum(1) / k ** 2, 0))
    a, b = _fit_slope(np.log(rg), np.log(k))
    return dict(k=k, rg=rg, df_fit=a, kf_fit=math.exp(b))


# ---------------------------------------------------------------- projections
def _random_rotations(k, rng):
    """k uniformly random rotation matrices (QR of Gaussian matrices)."""
    out = []
    for _ in range(k):
        qm, rr = np.linalg.qr(rng.normal(size=(3, 3)))
        qm = qm * np.sign(np.diag(rr))
        if np.linalg.det(qm) < 0:
            qm[:, 0] = -qm[:, 0]
        out.append(qm)
    return out


DENSE_MAX_PIXELS = 2e8        # boolean image up to this size (200 MB), else sparse keys


def projected_area(xy, rad, px=0.4):
    """Area of the union of discs (centres xy, radii rad), counting pixels of size px whose
    centre lies inside a disc. Compact projections: a boolean image (fast); extended ones:
    sparse pixel keys, counted by sorting (works at any extent)."""
    rad = np.asarray(rad, dtype=float)
    rp = rad / px
    hmax = int(math.ceil(rp.max() + 0.5))          # pixel centres within rp of a point in [0,1)
    off = np.arange(-hmax, hmax)
    ox, oy = np.meshgrid(off, off, indexing='ij')
    ox, oy = ox.ravel(), oy.ravel()
    u = xy / px
    base = np.floor(u).astype(np.int64)
    frac = u - base
    lo = base.min(0) - hmax
    span = base.max(0) + hmax - lo + 1
    dense = float(span[0]) * float(span[1]) <= DENSE_MAX_PIXELS
    if dense:
        img = np.zeros((int(span[0]), int(span[1])), dtype=bool)
    keys = []
    chunk = max(1, int(1e7 // len(ox)))
    for s in range(0, len(u), chunk):
        bx, by = base[s:s + chunk, 0][:, None] + ox, base[s:s + chunk, 1][:, None] + oy
        dx = (ox + 0.5) - frac[s:s + chunk, 0][:, None]
        dy = (oy + 0.5) - frac[s:s + chunk, 1][:, None]
        inside = dx * dx + dy * dy <= (rp[s:s + chunk, None]) ** 2
        if dense:
            img[bx[inside] - lo[0], by[inside] - lo[1]] = True
        else:
            keys.append((bx[inside] << 32) + (by[inside] & 0xFFFFFFFF))
    if dense:
        return int(np.count_nonzero(img)) * px * px
    k = np.concatenate(keys) if len(keys) > 1 else keys[0]
    k.sort()                                   # distinct count by sorting (faster than np.unique here)
    ndist = 1 + int(np.count_nonzero(k[1:] != k[:-1])) if len(k) else 0
    return ndist * px * px


def _node_selection(run, per_bin=3, nmin=8, nbins=40):
    """Index ranges for the projection fit: tree nodes (cluster-cluster) of up to N/16
    monomers in log-spaced size bins, up to per_bin per bin, or log-spaced prefixes
    (particle-cluster); the last range is the whole aggregate. Bounded work (about 1.5 N per
    orientation) whatever the shape of the tree (small size ratios give thousands of levels)."""
    n = run.n
    if run.tree is not None:
        cnt = run.tcol('count')
        root = int(np.argmax(cnt))
        rng = np.random.default_rng(1)
        edges = np.geomspace(nmin, n, nbins + 1)
        which = np.digitize(cnt, edges) - 1
        sl = []
        for b in range(nbins):
            ids = np.nonzero((which == b) & (cnt >= nmin))[0]
            ids = ids[(ids != root) & (cnt[ids] <= n / 16)]
            k = per_bin
            if len(ids) > k:
                ids = rng.choice(ids, k, replace=False)
            sl += [run.node_slice(int(i) + 1) for i in sorted(ids)]
        return sl + [slice(0, n)]
    ks = np.unique(np.geomspace(nmin, n / 16, 14).astype(int))
    return [slice(0, int(k)) for k in ks] + [slice(0, n)]


def projections(run, orientations=None, px=0.4, seed=0, progress=None):
    """Projected area A and projected R_g of the whole aggregate and of selected nodes
    (cluster-cluster) or prefixes (particle-cluster), over random orientations.
    Fit log A vs log R_g,proj over the nodes: projected-area exponent D_p (~ D_f / 1.08
    for D_f < 2, consistent with N ~ A^1.09; -> 2 for compact aggregates).
    Also A / (sum of monomer cross sections): 1 = no overlap in projection."""
    n = run.n
    if orientations is None:
        orientations = 10 if n <= 1e5 else 3
    rng = np.random.default_rng(seed)
    sel = _node_selection(run)
    pos = np.asarray(run.pos, dtype=float); rad = np.asarray(run.rad, dtype=float)
    rows = []
    a_tot = []
    work = orientations * sum(s.stop - s.start for s in sel)
    done = 0
    for rot in _random_rotations(orientations, rng):
        xy_all = pos @ rot[:, :2]
        for s in sel:
            done += s.stop - s.start
            if progress:
                progress(done / work)
            xy = xy_all[s]; r = rad[s]; w = masses(r)
            c = (w[:, None] * xy).sum(0) / w.sum()
            rgp = math.sqrt(float((w * ((xy - c) ** 2).sum(1)).sum() / w.sum()))
            area = projected_area(xy, r, px)
            rows.append((s.stop - s.start, rgp, area))
        a_tot.append(area)                        # last range = whole aggregate
    rows = np.array(rows)
    dp, b = _fit_slope(np.log(rows[:, 1]), np.log(rows[:, 2])) if len(rows) >= 3 else (math.nan, math.nan)
    cross = math.pi * float((rad ** 2).sum())
    return dict(area=float(np.mean(a_tot)), area_std=float(np.std(a_tot)), area_ratio=float(np.mean(a_tot)) / cross,
                dp=dp, nodes=rows, orientations=orientations, px=px)


# ---------------------------------------------------------------- everything
# share of the total time per stage (typical at large N), for progress bars
STAGES = [('contacts', 0.06), ('pair distances', 0.50), ('structure factor', 0.02), ('merge tree', 0.01),
          ('projections', 0.41)]


def measure(run, centres=None, budget=2e8, orientations=None, px=0.4, seed=0, do_proj=True, log=None,
            mr_window=(3.0, 0.7), sq_window=(3.0, 0.5), progress=None):
    """All measurements. Returns (summary dict, tables dict).
    mr_window = (r_min in a, r_max as a fraction of R_g) for the mass-radius fit;
    sq_window = (q_min * R_g, q_max * a) for the S(q) slope.
    progress: optional callable(fraction 0..1, stage name) for progress bars."""
    stages = [st for st in STAGES if do_proj or st[0] != 'projections']
    total = sum(w for _, w in stages)
    start = {}
    acc = 0.0
    for name, w in stages:
        start[name] = (acc / total, w / total)
        acc += w

    def say(msg):
        if log:
            log(msg)
        if progress and msg in start:
            progress(start[msg][0], msg)

    def sub(name):
        """progress callback for the inside of a stage"""
        if not progress:
            return None
        a, w = start[name]
        return lambda f: progress(a + w * f, name)
    pos = np.asarray(run.pos, dtype=float); rad = np.asarray(run.rad, dtype=float)
    S, T = {}, {}
    t0 = time.time()
    g = gyration(pos, rad)
    S.update(n=run.n, method=run.method, df=run.df, kf=run.kf, rg=g['rg'], r1=g['radii'][0], r2=g['radii'][1],
             r3=g['radii'][2], aniso=g['aniso'])
    S['r_out'] = outer_radius(pos, rad, g['com'])
    S['phi'] = filling_factor(rad, g['rg'])
    S['law_ratio'] = run.n / (run.kf * g['rg'] ** run.df) if run.kf and run.df else math.nan
    say('contacts')
    deg = contacts(pos, rad)
    S['contacts_mean'] = float(deg.mean())
    T['coordination'] = np.bincount(deg)
    poly = bool(np.ptp(rad) > 1e-12)
    if poly:
        mm = masses(rad)
        S.update(polydisperse=1, rp_geo=float(np.exp(np.log(rad).mean())), sigma_g=float(np.exp(np.log(rad).std())),
                 rg_fracval=float(math.sqrt(g['rg'] ** 2 + 0.6 * (mm * rad ** 2).sum() / mm.sum())))
    # length scale of the particles: mass-weighted mean radius (1 for equal monomers). The fit
    # windows start / end in units of it, since within a few particle radii the mass around a
    # centre is mostly its own particle (sigma_g 3: up to 9 r_p,geo).
    rm = float((masses(rad) * rad).sum() / masses(rad).sum()) if poly else 1.0
    S['r_mass_mean'] = rm
    say('pair distances')
    h = pair_histogram(pos, m=centres, budget=budget, seed=seed, progress=sub('pair distances'),
                       weights=(masses(rad) / masses(rad).mean()) if poly else None)
    S['centres'] = h['m']
    mr = mass_radius(h, g['rg'], rmin=mr_window[0] * rm, rmax_frac=mr_window[1])
    if not poly:                                              # Kirkwood approximation, equal monomers
        hr = hydrodynamic_radius(h, a=float(rad[0]))
        S.update(rh=hr['rh'], rh_err=hr['rh_err'], rh_rg=hr['rh'] / g['rg'] if g['rg'] > 0 else math.nan)
    S.update(mr_slope=mr['slope'], mr_slope_err=mr['slope_err'], mr_window=mr['window'])
    T['mass_radius'] = np.column_stack([mr['r'], mr['n']])
    dc = density_correlation(h)
    T['correlation'] = np.column_stack([dc['r'], dc['c']])
    say('structure factor')
    sf = structure_factor(h, rg=g['rg'], fit=(sq_window[0] / g['rg'], sq_window[1] / rm))
    S.update(sq_slope=sf['slope'], sq_window=sf['window'])
    T['structure_factor'] = np.column_stack([sf['q'], sf['s'], sf['s'] / run.n])
    if poly and run.n <= 20000:
        fv = fracval_correlation(pos, rad, orientations=24, seed=seed)
        T['fracval_f'] = np.column_stack([fv['r'], fv['f']])
    say('merge tree')
    if run.tree is not None:
        ts = tree_statistics(run)
        S.update(tree_df_fit=ts['df_fit'], tree_kf_fit=ts['kf_fit'], merges=ts['merges'],
                 merges_exact=ts['exact'], merges_relaxed=ts['relaxed'], merges_ballistic=ts['ballistic'])
        T['tree_rounds'] = ts['rounds']
        T['tree_nodes'] = np.column_stack([ts['node_n'], ts['node_rg']])
    else:
        pf = prefix_fit(pos)
        S.update(prefix_df_fit=pf['df_fit'], prefix_kf_fit=pf['kf_fit'])
        T['prefixes'] = np.column_stack([pf['k'], pf['rg']])
    if do_proj:
        say('projections')
        pr = projections(run, orientations=orientations, px=px, seed=seed, progress=sub('projections'))
        S.update(proj_area=pr['area'], proj_area_ratio=pr['area_ratio'], proj_dp=pr['dp'],
                 proj_orientations=pr['orientations'])
        T['projections'] = pr['nodes']
    S['measure_seconds'] = time.time() - t0
    if progress:
        progress(1.0, 'done')
    return S, T


# ---------------------------------------------------------------- output
def _fmt(v):
    if isinstance(v, float):
        return f'{v:.6g}'
    if isinstance(v, tuple):
        return ' '.join(_fmt(x) for x in v)
    return str(v)


def write_results(outdir, S, T):
    os.makedirs(outdir, exist_ok=True)
    with open(os.path.join(outdir, 'summary.txt'), 'w') as f:
        for k, v in S.items():
            f.write(f'{k} = {_fmt(v)}\n')
    heads = dict(coordination='contacts count', mass_radius='r N(r)', correlation='r c(r)',
                 structure_factor='q S(q) S(q)/N', tree_nodes='n rg', prefixes='k rg',
                 projections='n rg_proj area', fracval_f='r f')
    for k, v in T.items():
        path = os.path.join(outdir, k + '.csv')
        if k == 'coordination':
            np.savetxt(path, np.column_stack([np.arange(len(v)), v]), fmt='%d', delimiter=',', header='contacts,count')
        elif k == 'tree_rounds':
            keys = list(v[-1].keys()) if v else []
            keys = list(dict.fromkeys([kk for row in v for kk in row]))
            with open(path, 'w') as f:
                f.write(','.join(keys) + '\n')
                for row in v:
                    f.write(','.join(_fmt(row.get(kk, '')) for kk in keys) + '\n')
        else:
            np.savetxt(path, v, delimiter=',', header=heads.get(k, '').replace(' ', ','), fmt='%.8g')


def load_results(outdir):
    """Read summary.txt and the CSV tables written by write_results; (S, T) or None."""
    p = os.path.join(outdir, 'summary.txt')
    if not os.path.exists(p):
        return None
    S = {}
    for line in open(p):
        if ' = ' not in line:
            continue
        k, v = line.rstrip('\n').split(' = ', 1)
        parts = v.split()
        try:
            vals = [float(x) for x in parts]
            S[k] = vals[0] if len(vals) == 1 else tuple(vals)
            if len(vals) == 1 and k in ('n', 'centres', 'merges', 'merges_exact', 'merges_relaxed',
                                        'merges_ballistic', 'proj_orientations'):
                S[k] = int(vals[0])
        except ValueError:
            S[k] = v
    if 'proj_d2' in S and 'proj_dp' not in S:          # name used before 0.1.1
        S['proj_dp'] = S.pop('proj_d2')
    T = {}
    for name in ('fracval_f', 'coordination', 'mass_radius', 'correlation', 'structure_factor', 'tree_nodes',
                 'prefixes', 'projections'):
        f = os.path.join(outdir, name + '.csv')
        if os.path.exists(f):
            a = np.loadtxt(f, delimiter=',', ndmin=2)
            T[name] = a[:, 1].astype(int) if name == 'coordination' else a
    f = os.path.join(outdir, 'tree_rounds.csv')
    if os.path.exists(f):
        lines = open(f).read().splitlines()
        keys = lines[0].split(',')
        T['tree_rounds'] = [{k: (float(v) if v else None) for k, v in zip(keys, l.split(','))} for l in lines[1:]]
    return S, T


def plot_results(path, S, T):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    fig, ax = plt.subplots(2, 3, figsize=(13, 8))
    mr = T['mass_radius']
    a = ax[0, 0]
    a.loglog(mr[:, 0], mr[:, 1], lw=1)
    if np.isfinite(S['mr_slope']):
        lo, hi = S['mr_window']
        rr = np.geomspace(lo, hi, 10)
        n0 = np.interp(lo, mr[:, 0], mr[:, 1])
        a.loglog(rr, n0 * (rr / lo) ** S['mr_slope'], 'r--', label=f'slope {S["mr_slope"]:.3f}')
        a.legend()
    a.set(xlabel='r / a', ylabel='<N(r)>', title='mass-radius (centre-averaged)', xlim=(1, None))
    c = T['correlation']; a = ax[0, 1]
    ok = c[:, 1] > 0
    a.loglog(c[ok, 0], c[ok, 1], lw=1); a.set(xlabel='r / a', ylabel='c(r) [a$^{-3}$]', title='density correlation')
    sq = T['structure_factor']; a = ax[0, 2]
    a.loglog(sq[:, 0], sq[:, 2], lw=1)
    a.set(xlabel='q a', ylabel='S(q) / N', title=f'structure factor, slope {S["sq_slope"]:.3f}')
    a = ax[1, 0]
    co = T['coordination']
    a.bar(np.arange(len(co)), co / co.sum()); a.set(xlabel='contacts', ylabel='fraction', title=f'coordination, mean {S["contacts_mean"]:.4f}')
    a = ax[1, 1]
    if 'tree_nodes' in T:
        tn = T['tree_nodes']; ok = (tn[:, 0] >= 8) & (tn[:, 1] > 0)
        a.loglog(tn[ok, 1], tn[ok, 0], '.', ms=3)
        a.set(xlabel='R_g / a', ylabel='N', title=f'tree nodes, fitted D_f {S["tree_df_fit"]:.4f}')
    else:
        pf = T['prefixes']
        a.loglog(pf[:, 1], pf[:, 0], '.', ms=3)
        a.set(xlabel='R_g / a', ylabel='N', title=f'prefixes, fitted D_f {S["prefix_df_fit"]:.4f}')
    a = ax[1, 2]
    if 'projections' in T and len(T['projections']):
        pr = T['projections']
        a.loglog(pr[:, 1], pr[:, 2], '.', ms=3)
        a.set(xlabel='projected R_g / a', ylabel='projected area / a$^2$', title=f'projections, D_p {S["proj_dp"]:.3f}')
    target = (f'D_f = {S["df"]}  k_f = {S["kf"]:.3f}  ' if S.get('df') is not None and S.get('kf') is not None
              else '')
    fig.suptitle(f'{S["method"]}  N = {S["n"]}  {target}R_g = {S["rg"]:.4g}  '
                 f'R1/R3 = {S["aniso"]:.3f}  phi = {S["phi"]:.4f}')
    fig.tight_layout()
    fig.savefig(path)
    plt.close(fig)


def main(argv=None):
    ap = argparse.ArgumentParser(prog='python3 -m fastfrac.measure', description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('rundir', nargs='+')
    ap.add_argument('--centres', type=int, default=None,
                    help='centre monomers for pair distances (default: all for N <= 20000, else ~2e8/N)')
    ap.add_argument('--budget', type=float, default=2e8, help='distance computations when sampling (default 2e8)')
    ap.add_argument('--orientations', type=int, default=None, help='random orientations for projections')
    ap.add_argument('--px', type=float, default=0.4, help='pixel size for projected areas (units of a)')
    ap.add_argument('--no-proj', action='store_true', help='skip projections')
    ap.add_argument('--seed', type=int, default=0)
    ap.add_argument('--out', default=None, help='output directory (default RUNDIR/measure)')
    ap.add_argument('--plot', action='store_true', help='also write measure.pdf')
    a = ap.parse_args(argv)
    for d in a.rundir:
        run = load_run(d)
        S, T = measure(run, centres=a.centres, budget=a.budget, orientations=a.orientations, px=a.px,
                       seed=a.seed, do_proj=not a.no_proj, log=lambda m: print(f'  {m} ...', file=sys.stderr))
        out = a.out or os.path.join(d, 'measure')
        write_results(out, S, T)
        if a.plot:
            plot_results(os.path.join(out, 'measure.pdf'), S, T)
        print(f'{d}: N={S["n"]} Rg={S["rg"]:.5g} R1/R3={S["aniso"]:.3f} contacts={S["contacts_mean"]:.4f} '
              f'mass-radius slope={S["mr_slope"]:.3f}+-{S["mr_slope_err"]:.3f} S(q) slope={S["sq_slope"]:.3f} '
              + (f'tree Df={S["tree_df_fit"]:.4f} ' if 'tree_df_fit' in S else f'prefix Df={S["prefix_df_fit"]:.4f} ')
              + (f'Dp={S["proj_dp"]:.3f} ' if 'proj_dp' in S else '') + f'({S["measure_seconds"]:.1f} s) -> {out}')


if __name__ == '__main__':
    main()
