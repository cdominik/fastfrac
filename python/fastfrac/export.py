# FastFrac, Copyright (c) 2026 Carsten Dominik. MIT License (see LICENSE).
"""Export aggregates to input files of other codes.

    python3 -m fastfrac.export RUNDIR --format fastmm2 [--out DIR] [--a 0.05] [--m 1.75+0.43j]
                               [--wavelength 0.55] [--node ID] [--list]

Every format is one function registered with @exporter; new formats need nothing else (see
"Adding a format" below). All formats receive the same Aggregate: positions and radii in the
physical length unit chosen with --a (the monomer radius, or the geometric mean radius for
polydisperse runs; default 1, i.e. FastFrac's own unit), the complex refractive index per
monomer, and the run's metadata.

Formats
  fastmm2  geometry.h5 for FaSTMM2 (fast superposition T-matrix with MLFMM; Markkanen & Yuffa
           2017; https://bitbucket.org/planetarysystemresearch/fastmm2) and run_fastmm2.sh with
           the command line. Datasets coord (n,3), radius (n), param_r / param_i (n; real and
           imaginary PERMITTIVITY, eps = m^2), tind (n, int32, 0 = Mie sphere), angles (n,3, 0).
           h5py writes row-major, FaSTMM2 reads column-major, so coord arrives as coord(3,n) as
           FaSTMM2 expects. The wavenumber k = 2 pi / wavelength uses the same length unit as
           the positions. Needs h5py.
  xyzr     plain text, one monomer per line: x y z r
  csv      CSV with header x,y,z,r,m_re,m_im

Adding a format: write a function f(agg, out_dir, opts) that writes its files into out_dir and
returns the list of paths, and decorate it with @exporter('name', 'one-line description').
"""
import argparse, cmath, math, os, sys
from dataclasses import dataclass, field
import numpy as np

FORMATS = {}


def exporter(name, description):
    """Register an export format."""
    def deco(fn):
        FORMATS[name] = (fn, description)
        return fn
    return deco


@dataclass
class Aggregate:
    pos: np.ndarray                 # (n, 3), physical units, centre of mass at the origin
    rad: np.ndarray                 # (n,), physical units
    m: np.ndarray                   # (n,) complex refractive index
    unit_scale: float               # physical length of one FastFrac unit
    info: dict = field(default_factory=dict)
    label: str = ''

    @property
    def n(self):
        return len(self.rad)

    @property
    def jkr_d0(self):
        """The run's JKR equilibrium overlap (0 = point contacts)."""
        return float(self.info.get('jkr_d0', 0.0))

    @property
    def jkr_note(self):
        """One line stating what the baked-in JKR overlaps are tuned to (None without JKR)."""
        if self.jkr_d0 <= 0:
            return None
        au = self.info.get('jkr_au_um')
        if au is not None:
            return (f'JKR equilibrium contacts, d0 = {self.jkr_d0:g}: force-free for '
                    f'{self.info.get("jkr_material", "the recorded material")} at monomer radius '
                    f'a_u = {float(au):g} um; at another radius a, contacts start displaced by '
                    f'the factor (a / a_u)^(2/3)')
        return (f'JKR equilibrium contacts, d0 = {self.jkr_d0:g}: force-free only for materials '
                f'and radii with (3/2)^(1/3) (pi gamma / (E* a_u))^(2/3) = d0 '
                f'(fastfrac.units.jkr_radius gives a_u for a material)')


def load(rundir, a=1.0, m=complex(1.5, 0.0), node=None):
    """Aggregate from a run directory, scaled so that one FastFrac length unit is a; with node,
    only that cluster of the merge tree (a contiguous range of monomers), re-centred."""
    from .io import load_run
    r = load_run(rundir)
    pos = np.asarray(r.pos, dtype=float); rad = np.asarray(r.rad, dtype=float)
    label = os.path.basename(os.path.normpath(rundir))
    if node is not None:
        t = np.load(os.path.join(rundir, 'tree.npy'))
        row = t[t[:, 0].astype(int) == int(node)]
        if not len(row):
            raise SystemExit(f'node {node} not in tree.npy')
        s, c = int(row[0, 1]) - 1, int(row[0, 2])
        pos, rad = pos[s:s + c], rad[s:s + c]
        label += f'_node{node}'
    w = rad ** 3
    pos = pos - (w[:, None] * pos).sum(0) / w.sum()
    return Aggregate(pos=pos * a, rad=rad * a, m=np.full(len(rad), complex(m)), unit_scale=a,
                     info=dict(r.info), label=label)


# ----------------------------------------------------------------------------- formats
@exporter('fastmm2', 'FaSTMM2 geometry.h5 (+ run_fastmm2.sh); permittivity eps = m^2')
def write_fastmm2(agg, out, opts):
    try:
        import h5py
    except ImportError:
        raise SystemExit('fastmm2 export needs h5py: pip install h5py')
    eps = agg.m ** 2
    path = os.path.join(out, 'geometry.h5')
    with h5py.File(path, 'w') as f:
        f.create_dataset('coord', data=np.ascontiguousarray(agg.pos, dtype=np.float64))
        f.create_dataset('radius', data=agg.rad.astype(np.float64))
        f.create_dataset('param_r', data=np.real(eps).astype(np.float64))
        f.create_dataset('param_i', data=np.imag(eps).astype(np.float64))
        f.create_dataset('tind', data=np.zeros(agg.n, dtype=np.int32))
        f.create_dataset('angles', data=np.zeros((agg.n, 3), dtype=np.float64))
        f.attrs['source'] = 'FastFrac export'
        f.attrs['n_monomers'] = agg.n
        f.attrs['length_unit'] = f'{agg.unit_scale:g} x FastFrac unit (monomer radius or r_p,geo)'
        for k in ('df', 'kf', 'sigma_g', 'seed', 'method'):
            if k in agg.info:
                f.attrs[f'fastfrac_{k}'] = str(agg.info[k])
        if agg.jkr_note:
            f.attrs['fastfrac_jkr_d0'] = agg.jkr_d0
            f.attrs['fastfrac_jkr_note'] = agg.jkr_note
    files = [path]
    lam = opts.get('wavelength')
    k = 2 * math.pi / lam if lam else None
    x = 2 * math.pi * agg.rad.mean() / lam if lam else None
    sh = os.path.join(out, 'run_fastmm2.sh')
    with open(sh, 'w') as f:
        f.write('#!/bin/sh\n# FaSTMM2 run for ' + agg.label + f' ({agg.n} monomers), written by fastfrac.export\n')
        if k:
            f.write(f'# wavelength {lam:g}, k = 2 pi / wavelength = {k:.10g} (same length unit as geometry.h5); '
                    f'mean monomer size parameter x = {x:.4g}\n')
        f.write(f'# refractive index m = {agg.m[0]:.6g}  ->  permittivity eps = m^2 = {agg.m[0] ** 2:.6g}\n')
        f.write('# Orientation averaging, angular grid, accuracy and solver settings below are examples;\n'
                '# see the FaSTMM2 documentation for their meaning and choose them for your case.\n')
        f.write('FASTMM2=${FASTMM2:-FaSTMM2}\n')
        f.write('"$FASTMM2" -geometry_file geometry.h5 -k ' + (f'{k:.10g}' if k else 'K_HERE') +
                ' -N_ave 0 -N_theta 181 -N_phi 1 -formulation 2 -acc 2 -tol 1e-6 -restart 50 -max_iter 500 \\\n'
                '    -S_out mueller.h5 -J_out jones.h5\n')
    os.chmod(sh, 0o755)
    files.append(sh)
    return files


@exporter('xyzr', 'plain text, one monomer per line: x y z r')
def write_xyzr(agg, out, opts):
    path = os.path.join(out, f'{agg.label}.xyzr')
    hdr = f'FastFrac {agg.label}: {agg.n} monomers; columns x y z r; length unit {agg.unit_scale:g}'
    if agg.jkr_note:
        hdr += '\n' + agg.jkr_note
    np.savetxt(path, np.column_stack([agg.pos, agg.rad]), fmt='%.10e', header=hdr)
    return [path]


@exporter('csv', 'CSV with header x,y,z,r,m_re,m_im')
def write_csv(agg, out, opts):
    path = os.path.join(out, f'{agg.label}.csv')
    np.savetxt(path, np.column_stack([agg.pos, agg.rad, agg.m.real, agg.m.imag]), fmt='%.10e', delimiter=',',
               header='x,y,z,r,m_re,m_im', comments='')
    return [path]


# ----------------------------------------------------------------------------- command line
def export(rundir, fmt, out=None, a=1.0, m=complex(1.5, 0.0), wavelength=None, node=None):
    """Export one run; returns the list of written files."""
    if fmt not in FORMATS:
        raise SystemExit(f'unknown format {fmt!r}; available: {", ".join(sorted(FORMATS))}')
    agg = load(rundir, a=a, m=m, node=node)
    if agg.jkr_note:                      # the baked-in overlaps are tuned to one physical radius
        print(f'note: {agg.jkr_note}', file=sys.stderr)
    out = out or os.path.join(rundir, f'export_{fmt}' + (f'_node{node}' if node is not None else ''))
    os.makedirs(out, exist_ok=True)
    return FORMATS[fmt][0](agg, out, dict(wavelength=wavelength))


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('run', nargs='?'); ap.add_argument('--format', '-f', default='fastmm2')
    ap.add_argument('--out', '-o', help='output directory (default RUNDIR/export_FORMAT)')
    ap.add_argument('--a', type=float, default=1.0,
                    help='physical length of one FastFrac unit (monomer radius or r_p,geo), default 1')
    ap.add_argument('--m', default='1.5+0j', help='complex refractive index, e.g. 1.75+0.43j')
    ap.add_argument('--eps', help='complex permittivity instead of --m, e.g. 2.88+1.5j')
    ap.add_argument('--wavelength', type=float, help='wavelength in the same unit as --a (k = 2 pi / wavelength)')
    ap.add_argument('--node', type=int, help='export only this cluster of the merge tree (node id in tree.npy)')
    ap.add_argument('--list', action='store_true', help='list the available formats')
    a = ap.parse_args(argv)
    if a.list or not a.run:
        for k, (_, d) in sorted(FORMATS.items()):
            print(f'  {k:10s} {d}')
        return
    m = cmath.sqrt(complex(a.eps.replace(' ', ''))) if a.eps else complex(a.m.replace(' ', ''))
    for p in export(a.run, a.format, a.out, a=a.a, m=m, wavelength=a.wavelength, node=a.node):
        print(p)


if __name__ == '__main__':
    main()
