# FastFrac, Copyright (c) 2026 Carsten Dominik. MIT License (see LICENSE).
"""Matplotlib drawings of the measurements (shared by the GUI cards, the detail
view and exports). Each draw_* takes an Axes, the summary S and tables T."""
import math

import numpy as np

BLUE, ORANGE, SHADE = '#2459C9', '#C2560E', '#FCE9DC'


def fit_line(x, y, lo, hi):
    """Slope and prefactor of log y vs log x for lo <= x <= hi (log-spaced resampling)."""
    xs = np.geomspace(lo, hi, 40)
    ys = np.interp(xs, x, y)
    ok = ys > 0
    if ok.sum() < 3:
        return math.nan, math.nan
    a, b = np.polyfit(np.log(xs[ok]), np.log(ys[ok]), 1)
    return a, math.exp(b)


def draw_mass_radius(ax, S, T, window=None):
    mr = T['mass_radius']
    ax.loglog(mr[:, 0], mr[:, 1], color=BLUE, lw=1.4)
    lo, hi = window or S.get('mr_window', (math.nan, math.nan))
    slope = math.nan
    if np.isfinite(lo) and np.isfinite(hi) and hi > lo:
        slope, pre = fit_line(mr[:, 0], mr[:, 1], lo, hi)
        ax.axvspan(lo, hi, color=SHADE, zorder=0)
        rr = np.geomspace(lo, hi, 10)
        ax.loglog(rr, pre * rr ** slope, '--', color=ORANGE, lw=1.6)
    ax.set_xlim(1, mr[-1, 0]); ax.set_xlabel('r / a'); ax.set_ylabel('⟨N(r)⟩')
    return slope


def draw_correlation(ax, S, T, window=None):
    c = T['correlation']
    ok = c[:, 1] > 0
    ax.loglog(c[ok, 0], c[ok, 1], color=BLUE, lw=1.4)
    ax.set_xlabel('r / a'); ax.set_ylabel('c(r)  [a⁻³]')


def draw_structure_factor(ax, S, T, window=None):
    sq = T['structure_factor']
    ax.loglog(sq[:, 0], sq[:, 2], color=BLUE, lw=1.4)
    lo, hi = window or (S.get('sq_window') or (math.nan, math.nan))
    slope = math.nan
    if isinstance(lo, float) and np.isfinite(lo) and hi > lo:
        slope, pre = fit_line(sq[:, 0], sq[:, 2], lo, hi)
        ax.axvspan(lo, hi, color=SHADE, zorder=0)
        qq = np.geomspace(lo, hi, 10)
        ax.loglog(qq, pre * qq ** slope, '--', color=ORANGE, lw=1.6)
    ax.set_xlabel('q a'); ax.set_ylabel('S(q) / N')
    return slope


def draw_coordination(ax, S, T, window=None):
    co = np.asarray(T['coordination'], float)
    ax.bar(np.arange(len(co)), co / co.sum(), color=BLUE)
    ax.set_xlabel('contacts per monomer'); ax.set_ylabel('fraction')


def draw_hierarchy(ax, S, T, window=None):
    if 'tree_nodes' in T:
        tn = T['tree_nodes']; ok = (tn[:, 0] >= 8) & (tn[:, 1] > 0)
        x, y = tn[ok, 1], tn[ok, 0]
        d, k = S.get('tree_df_fit', math.nan), S.get('tree_kf_fit', math.nan)
        ax.set_xlabel('R_g / a'); ax.set_ylabel('N (tree nodes)')
    else:
        pf = T['prefixes']; x, y = pf[:, 1], pf[:, 0]
        d, k = S.get('prefix_df_fit', math.nan), S.get('prefix_kf_fit', math.nan)
        ax.set_xlabel('R_g / a'); ax.set_ylabel('N (prefixes)')
    ax.loglog(x, y, '.', color=BLUE, ms=4)
    if np.isfinite(d) and len(x):
        xs = np.geomspace(x.min(), x.max(), 10)
        ax.loglog(xs, k * xs ** d, '--', color=ORANGE, lw=1.4)


def draw_projections(ax, S, T, window=None):
    pr = T['projections']
    ax.loglog(pr[:, 1], pr[:, 2], '.', color=BLUE, ms=4)
    d = S.get('proj_dp', math.nan)
    if np.isfinite(d):
        a0 = math.exp(np.polyfit(np.log(pr[:, 1]), np.log(pr[:, 2]), 1)[1])
        xs = np.geomspace(pr[:, 1].min(), pr[:, 1].max(), 10)
        ax.loglog(xs, a0 * xs ** d, '--', color=ORANGE, lw=1.4)
    ax.set_xlabel('projected R_g / a'); ax.set_ylabel('projected area / a²')


def _f(S, k, fmt):
    v = S.get(k)
    return fmt.format(v) if isinstance(v, (int, float)) and np.isfinite(v) else '–'


# key, title, draw function, value text, table key (for CSV export), fit kind
def draw_fracval(ax, S, T, window=None):
    """FracVAL's density-density correlation f(r) (overlap with a shifted copy / volume), with a
    line of slope D_f - 3 through the window (polydisperse runs up to N = 2e4)."""
    if 'fracval_f' not in T:
        ax.text(0.5, 0.5, 'computed for polydisperse runs\n(N <= 20 000)', ha='center', va='center',
                transform=ax.transAxes, color=GREY if 'GREY' in globals() else 'gray')
        ax.set_xticks([]); ax.set_yticks([])
        return math.nan
    f = T['fracval_f']
    ok = f[:, 1] > 0
    ax.loglog(f[ok, 0], f[ok, 1], color=BLUE, lw=1.4)
    rm = S.get('r_mass_mean', 1.0) or 1.0
    rg = S.get('rg', math.nan)
    lo, hi = window or (3 * rm, 0.7 * rg)
    slope = math.nan
    if np.isfinite(lo) and np.isfinite(hi) and hi > lo:
        slope, pre = fit_line(f[ok, 0], f[ok, 1], lo, hi)
        ax.axvspan(lo, hi, color=SHADE, zorder=0)
        df = S.get('df')                  # None if the run prescribes no D_f
        df = math.nan if df is None else df
        if np.isfinite(df) and np.isfinite(pre):
            rr = np.geomspace(lo, hi, 10)
            mid = math.sqrt(lo * hi)
            y0 = float(np.interp(mid, f[ok, 0], f[ok, 1]))
            ax.loglog(rr, y0 * (rr / mid) ** (df - 3), '--', color=ORANGE, lw=1.6)
    ax.set_xlabel('r / r_p,geo'); ax.set_ylabel('f(r)')
    return slope


PLOTS = [
    ('mass_radius', 'Mass–radius ⟨N(r)⟩', draw_mass_radius,
     lambda S: f'slope {_f(S, "mr_slope", "{:.3f}")} ± {_f(S, "mr_slope_err", "{:.3f}")}', 'mass_radius', 'r'),
    ('correlation', 'Density correlation c(r)', draw_correlation, lambda S: '~ r^(Df−3)', 'correlation', None),
    ('structure_factor', 'Structure factor S(q)', draw_structure_factor,
     lambda S: f'slope {_f(S, "sq_slope", "{:.2f}")}', 'structure_factor', 'q'),
    ('coordination', 'Coordination', draw_coordination,
     lambda S: f'mean {_f(S, "contacts_mean", "{:.4f}")}', 'coordination', None),
    ('hierarchy', 'Merge tree: N vs R_g', draw_hierarchy,
     lambda S: (f'Df {_f(S, "tree_df_fit", "{:.4f}")} · kf {_f(S, "tree_kf_fit", "{:.3f}")}' if 'tree_df_fit' in S
                else f'Df {_f(S, "prefix_df_fit", "{:.4f}")} · kf {_f(S, "prefix_kf_fit", "{:.3f}")}'), None, None),
    ('projections', 'Projections', draw_projections, lambda S: f'Dp {_f(S, "proj_dp", "{:.3f}")}', 'projections', None),
    ('fracval', 'FracVAL f(r)', draw_fracval, lambda S: 'dashed: slope Df − 3', 'fracval_f', 'r'),
]
