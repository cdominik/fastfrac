# <img src="docs/icon/fastfrac.svg" alt="FastFrac icon" width="84"> FastFrac

**Tunable fractal aggregates, N = k_f (R_g/a)^D_f, exact for every cluster.**

FastFrac builds aggregates of spheres with a prescribed fractal dimension D_f (1 to 3) and
prefactor k_f. The scaling law holds exactly for every cluster of the merge tree, not only on
average. It handles equal and log-normally distributed monomer radii and up to ~10^8
monomers, and can place every contact at the JKR equilibrium overlap. It comes as a
command-line builder in modern Fortran with OpenMP, Python measurements, an interactive 3-D
viewer, and exporters for light-scattering codes.

- **Exact:** every merge places the clusters at the centre distance that makes the merged
  cluster obey the law; above D_f 2.3 a self-similar size-ratio scheme keeps this exact up to
  compact aggregates.
- **Reproducible:** the same version, parameters and seed give bit-identical aggregates on any
  machine and for any number of threads. Cite an aggregate as e.g.
  "FastFrac 0.2.0, `--n=1000000 --df=1.8 --kf=1.3 --seed=7`" instead of shipping coordinates.
- **Large:** 10^6 monomers in seconds, 10^8 verified (law, merges and contacts exact).
- **Polydisperse:** log-normal radii (`--sigma-g`), with the workable k_f range built in.
- **JKR contacts:** `--jkr-d0` / `--jkr-material` build force-free aggregates for a JKR
  contact law, for use as initial conditions in mechanics codes.
- **Viewer:** build, view, fly through, measure, compare ensembles, and export, all in one window.

MIT License, Copyright (c) 2026 Carsten Dominik.

## Installation

Requirements: gfortran with OpenMP, make, Python >= 3.10 (platform notes in the
[manual](docs/manual.md#1-installation)).

```
make                                            # bin/fastfrac, bin/fastfrac-check
python3 -m venv .venv && . .venv/bin/activate   # once
pip install -e "python[viewer,movies,export]"   # once: numpy scipy matplotlib + viewer, movies, export
make test                                       # builder, measurements, viewer, export
```

## Quick start

```
bin/fastfrac --n=100000 --df=1.8 --seed=7 --out=runs/a     # build
python3 -m fastfrac.measure runs/a --plot                  # measure  -> runs/a/measure/
python3 -m fastfrac runs/a                                 # view     (or: make run)
```

More examples:

```
bin/fastfrac --n=100000 --df=2.6 --out=runs/b                          # compact (size-ratio merges)
bin/fastfrac --method=pc --n=100000 --df=2.8 --out=runs/c              # particle-cluster
bin/fastfrac --n=100000 --df=1.8 --sigma-g=2 --kf=1.0 --out=runs/d     # polydisperse
bin/fastfrac --kf-window --df=1.8 --sigma-g=2                          # workable k_f range
bin/fastfrac --n=100000 --df=1.8 --jkr-material=25:54:0.17:0.1 --out=runs/e   # JKR, 0.1 um quartz
OMP_NUM_THREADS=16 bin/fastfrac --n=200 --seeds=1:500 --out=ens        # ensemble, in parallel
python3 -m fastfrac.export runs/a --format fastmm2 --a 0.015 --m 1.75+0.43j --wavelength 0.532
bin/fastfrac --help
```

A run directory holds `run.txt` (all parameters, results, and the exact command that rebuilds
it), `pos.npy` (N x 3 centres), `rad.npy` (radii), `tree.npy` (the merge tree; every cluster
of the build history is a contiguous range of `pos.npy`), and `coords.txt` for N <= 1e5.

## Documentation

The **[manual](docs/manual.md)** covers installation, how the builder works, all options,
polydisperse monomers and the workable k_f, JKR contacts, measurements, the viewer, export,
very large aggregates, reproducibility and testing, and limits.

## Repository layout

| path | content |
|---|---|
| `src/` | the builder (`fastfrac.f90`, `ff_cca.f90` cluster-cluster, `ff_pc.f90` particle-cluster, `ff_law.f90`, `ff_jkr.f90`, `ff_fdlibm.f90` portable math, ...) and the checker `fastfrac_check.f90` |
| `python/fastfrac/` | measurements, viewer, exporters, run I/O, units |
| `tests/` | `make test` suites, reference hashes, benchmark and validation scripts |
| `tools/big_run.sh` | build and check one very large aggregate |
| `docs/` | the manual |
