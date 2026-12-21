# FastFrac manual

FastFrac builds fractal aggregates of spheres that obey the scaling law

    N = k_f (R_g / a)^D_f

**exactly, for every cluster of the merge tree**, for any fractal dimension D_f from 1 to 3 and
any workable prefactor k_f, with up to ~10^8 monomers (memory permitting), with equal or
log-normally distributed monomer radii, and optionally with every contact placed at the JKR
equilibrium overlap. Results are bit-identical on every machine for a given version, parameters
and seed.

FastFrac has four parts:

| part | what it does |
|---|---|
| `bin/fastfrac` | the builder (modern Fortran, OpenMP) |
| `python3 -m fastfrac.measure` | structural measurements of a run (Python) |
| `python3 -m fastfrac` | the viewer: build, view, measure, compare and export interactively (Qt + VTK) |
| `python3 -m fastfrac.export` | input files for light-scattering and other codes |
| `bin/fastfrac-check` | measurements and consistency checks of very large runs, without Python |

**Contents**

1. [Installation](#1-installation)
2. [Quick start](#2-quick-start)
3. [The builder: `bin/fastfrac`](#3-the-builder-binfastfrac)
4. [JKR equilibrium contacts](#4-jkr-equilibrium-contacts)
5. [Measurements: `fastfrac.measure`](#5-measurements-fastfracmeasure)
6. [The viewer](#6-the-viewer)
7. [Export to other codes](#7-export-to-other-codes)
8. [Very large aggregates](#8-very-large-aggregates)
9. [Reproducibility and testing](#9-reproducibility-and-testing)
10. [Limits and advice](#10-limits-and-advice)

**Conventions.** Lengths are in units of the monomer radius a (equal monomers) or of the
geometric mean radius a_g of the radius distribution (polydisperse). R_g is the mass-weighted
radius of gyration of the monomer centres (masses ~ r^3; for equal monomers the usual
definition). For polydisperse runs, run.txt also gives R_g and k_f in the definitions of FracVAL
(+ 3/5 r^2 per monomer) and Filippov et al. (+ r^2).


## 1. Installation

Requirements: gfortran with OpenMP, make, Python >= 3.10.

**Prerequisites by platform**

- macOS: the command-line tools for `make` (`xcode-select --install`), then gfortran with OpenMP
  from Homebrew (`brew install gcc`) and a Python >= 3.10 (Homebrew's `brew install python`, or
  python.org).
- Linux, Debian/Ubuntu: `sudo apt install gfortran make python3-venv`; Fedora:
  `sudo dnf install gcc-gfortran make python3`.
- Windows: not tested; the Linux route inside WSL2 (Ubuntu) should work.

**Build, environment, test** (from the repository folder)

    make                                            # builds bin/fastfrac and bin/fastfrac-check
    python3 -m venv .venv && . .venv/bin/activate   # once: creates the environment in .venv
    pip install -e "python[viewer,movies,export]"   # once
    make test                                       # builder, measurements, viewer (headless), export

In later sessions only activate the environment: `. .venv/bin/activate` (`.` is short for
`source`). The folder `.venv` is local and not part of the repository. After moving or renaming
the repository folder, recreate it (`rm -rf .venv`, then the two lines above): environments store
absolute paths and do not survive being moved.

The extras are optional: `viewer` (PySide6, PyVista, VTK) for the viewer, `movies` (imageio)
for rotation and flight movies, `export` (h5py) for the FaSTMM2 export. Without them the builder
and the measurements work as usual (`pip install -e python`). `make test` needs the environment
active.

The installation also creates three commands in the environment, usable from any folder while it
is active: `fastfrac-view` (= `python3 -m fastfrac`), `fastfrac-measure`
(= `python3 -m fastfrac.measure`) and `fastfrac-export` (= `python3 -m fastfrac.export`).
The builder itself is `bin/fastfrac` in the repository; the viewer finds it there, or through
the environment variable `FASTFRAC_BIN`. `make run` builds if needed and starts the viewer.

**Troubleshooting the build**

    make FC=gfortran-15                    # Homebrew sometimes installs a versioned name
    make ARCH=-mcpu=native                 # if -march=native is rejected (older compilers on Apple ARM)

- macOS with conda: if a conda environment is active, `make` may use conda's gfortran, whose
  binaries recent macOS versions refuse to start ("dyld: duplicate LC_RPATH ..."; `make` warns).
  Build with Homebrew's gfortran instead: `conda deactivate` until no environment is active (or
  `make FC=/opt/homebrew/bin/gfortran`), then `make clean && make`.
- The viewer needs VTK, which publishes packages for each new Python version only some time
  after its release: if `pip install` reports no matching distribution for `vtk`, create the
  environment with an older Python, e.g. `python3.13 -m venv .venv`.
- Without OpenGL in Qt (remote sessions): `FASTFRAC_NO_GL=1` renders the 3-D view off screen
  (no mouse rotation; buttons and clicks still work).

**Compilers.** Tested: gfortran 12.4, 13.3 and 14.2 (Linux x86-64) and gfortran on macOS
(arm64), all with bit-identical aggregates. LLVM flang 18.1 also gives bit-identical results,
built without OpenMP (flang 18 fails on the OpenMP code with an internal compiler error):

    make FC=flang-new-18 FFLAGS="-O3 -march=native -ffp-contract=off"

**Do not** add `-ffast-math` or remove `-ffp-contract=off`. Fused multiply-add changes results in
the last bit, and differently on x86 and ARM; allowing it gains only 1-8 % in speed (measured at
N 1e5-3e5), while the same seed would then give different aggregates on different machines, and
the reference hashes in `make test` would fail.

For development, a build with run-time checks (array bounds, pointers):

    make clean && make FFLAGS="-O0 -g -fcheck=all -ffp-contract=off -fopenmp"

`make` rebuilds whenever the sources, the Makefile or the flags differ (a checksum, not
timestamps). `bin/fastfrac --version` shows the version and this build id, which is also written
to every run.txt.


## 2. Quick start

    bin/fastfrac --n=100000 --df=1.8 --seed=7 --out=runs/a   # build (a few seconds)
    python3 -m fastfrac.measure runs/a --plot                # measure: runs/a/measure/
    python3 -m fastfrac runs/a                               # view

A few more:

    bin/fastfrac --n=100000 --df=2.6 --out=runs/b                   # compact: size-ratio merges
    bin/fastfrac --method=pc --n=100000 --df=2.8 --out=runs/c       # particle-cluster
    bin/fastfrac --n=100000 --df=1.8 --sigma-g=2 --kf=1.0 --out=runs/d # polydisperse
    bin/fastfrac --n=100000 --df=1.8 --jkr-material=25:54:0.17:0.1 --out=runs/e   # JKR contacts
    OMP_NUM_THREADS=16 bin/fastfrac --n=200 --seeds=1:500 --out=ens          # 500 aggregates
    bin/fastfrac --help

N is an integer (`--n=100000`, not `1e5`). Every run directory contains
`run.txt` with all parameters, the results, and the exact `command` that rebuilds it.


## 3. The builder: `bin/fastfrac`

Options are `--key=value` or `--key value`. Threads: `OMP_NUM_THREADS` (default: all cores).
The result depends only on the version, the options and the seed - not on the number of threads
or the machine.

### 3.1 How aggregates are built

Every cluster that ever exists during a build obeys the law exactly: when two clusters A and B
(N_A, N_B monomers, radii of gyration R_A, R_B) are joined, their centres of mass are placed at
the distance Γ that gives the merged cluster exactly R_g = (N / k_f)^(1/D_f),

    Γ² = N² R_g² / (N_A N_B) - N R_A² / N_B - N R_B² / N_A ,   N = N_A + N_B ,

and the builder then searches for a relative orientation in which the two clusters touch (at
least one exact contact) without overlapping. The search uses one random stream per merge and
per contact attempt, which makes results independent of the thread count.

By default the method is chosen from D_f:

| D_f | method |
|---|---|
| <= 2.3 | hierarchical cluster-cluster: subclusters of ~32 monomers grown particle by particle, then merged in rounds of equal-size merges, every merge at the exact Γ |
| 2.3 - 2.8 | size-ratio merges: a growing cluster absorbs pieces of x times its size, log10 x = -8 (D_f - 2.3), the same for every N; if a merge cannot meet the exact Γ, x is halved and the build repeated (recorded in run.txt as `ratio_trials`) |
| >= 2.8 (x < 1e-4) | particle-cluster: monomers added one by one (the limit x -> 0) |

Why the size ratio above 2.3: plain cluster-cluster (equal-size merges) cannot satisfy the law
above D_f ~2.3-2.5 at large N, because the two halves would have to interpenetrate too deeply;
the attempts needed grow ~ N. Merging each cluster with a smaller one, with one ratio for every
merge of the aggregate, keeps the construction self-similar and exact. The schedule's x is below
the largest working ratio measured at N 1e4-1e6, with a margin for 1e7 (x = 0.16 at D_f 2.4,
0.025 at 2.5, 0.004 at 2.6, 6.3e-4 at 2.7).

Particle-cluster growth (`--method=pc`, and the subclusters of cluster-cluster) places each new
monomer on the shell where the law holds exactly and in contact with the cluster; large shells
are sampled instead of enumerated.

### 3.2 Aggregate options

| option | meaning |
|---|---|
| `--n=N` | number of monomers (default 1000) |
| `--df=D` | fractal dimension, 1 ... 3 (default 1.8) |
| `--kf=auto\|K` | prefactor; auto = a function of D_f (1.3 at 1.8). Polydisperse: see 3.4 |
| `--seed=S` | random seed, 0 ... 4294967295 (default 1) |
| `--sigma-g=S` | polydisperse: log-normal radii with geometric standard deviation S (default 1 = equal); see 3.4 |
| `--jkr-d0=X` | JKR equilibrium contacts: see section 4 |
| `--jkr-material=GAMMA:E:NU:AU` | JKR contacts computed from material data: see section 4 |

### 3.3 Method options

| option | meaning |
|---|---|
| `--method=cca\|pc` | cca: the scheme of 3.1 (default); pc: particle-cluster for every D_f |
| `--ratio=schedule\|auto\|X` | cca, size ratio of every merge. schedule: the default above D_f 2.3; auto: the largest x of 1, 0.5, 0.3, 0.2, 0.1, ..., 0.001 with every merge exact (about two builds); X: a fixed ratio 0 < X <= 1 |
| `--force-cca` | equal-size merges also above 2.3: exact up to about D_f 2.45 at moderate N, slower, keeps the elongated shape of cluster-cluster aggregates; above ~2.5 many merges fail (the run warns) |
| `--attempts=auto\|K` | contact attempts per merge at the exact Γ; auto: max(5000, N_A + N_B, 20 min(N_A, N_B)) |
| `--ns=auto\|M` | subcluster size (auto: max(4, min(32, round(N^0.4)))) |
| `--nbmin=M` | polydisperse size-ratio merges: the smallest piece, in monomers (default 64) |
| `--raw` | pc: keep the growth frame (default: centre of mass at the origin) |
| `--adaptive`, `--pc-group=K`, `--pc-spread=S` | experimental (see `--help`) |

If a merge cannot be made at the exact Γ within its attempts, the builder relaxes Γ step by step
and, as a last resort, joins the clusters by a ballistic approach; such merges are counted in
run.txt (`exact_merges` of `merges`) and marked in the merge tree. With the default settings
this does not happen for workable k_f (section 3.4).

### 3.4 Polydisperse monomers and the workable k_f

`--sigma-g=S` draws radii from a log-normal distribution with geometric mean 1 (the length unit)
and geometric standard deviation S, truncated to [1/S², S²] (as in FracVAL), in random order (no
size segregation). Masses ~ r³. Every merged cluster obeys N = k_f R_g^D_f exactly in count form,
with the mass-weighted merge equation; particle-cluster subclusters grow in mass form with their
own mean mass, which ends in the count form. The same seed gives the same radii for both
methods.

k_f must lie in a workable range that narrows with sigma_g and D_f: a small cluster that contains
a large monomer cannot be compact. At low D_f a lower limit appears: a small k_f asks for centre
distances the clusters cannot reach. The builder prints the range:

    bin/fastfrac --kf-window --df=2.3 --sigma-g=2
    kf_lo   0.1000  kf_hi   0.6000  kf_auto   1.1750  auto_ok no

- Without `--kf`: the monodisperse k_f is used when it lies inside the range with a 15 % margin
  (e.g. D_f 1.8 up to sigma_g ~2); otherwise the builder stops and names the range.
- With `--kf` outside the range the build runs and warns (run.txt: `warning`): many merges are
  then not exact, and subclusters deviate from the law.
- Equal monomers have a workable range too; outside it the builder warns.

The measured ranges (at least 98 % exact merges, or exact placements for `--method=pc`; N 4096,
two aggregates per point; "-" not measured, the builder interpolates there; ">= 4": up to the end
of the measured grid). Their limits are uncertain by about one step of the measured k_f grid.

Default builder (cluster-cluster; size ratio above D_f 2.3):

| D_f | sigma_g 1 | 1.45 | 2 | 2.5 | 3 |
|---|---|---|---|---|---|
| 1.4 | 0.5 - >= 4 | - | 0.6 - 2.0 | - | none (best: 97 % at 1.6) |
| 1.8 | 0.15 - >= 4 | 0.15 - >= 2 | 0.15 - 1.6 | 0.15 - 1.0 | 0.2 - 0.6 |
| 2.3 | 0.1 - 1.6 | 0.1 - 1.0 | 0.1 - 0.6 | - | 0.1 - 0.15 |
| 2.6 | 0.1 - 2.0 | 0.1 - 1.3 | 0.1 - 0.5 | - | about 0.1 |

Particle-cluster (`--method=pc`; also used by the default builder from D_f 2.8 on):

| D_f | sigma_g 1 | 2 | 3 |
|---|---|---|---|
| 1.4 | 0.5 - >= 4 | 0.8 - 2.0 | 0.8 - 1.3 |
| 1.8 | 0.1 - >= 4 | 0.1 - 2.0 | 0.1 - 0.6 |
| 2.3 | 0.1 - 3.0 | 0.1 - 0.8 | 0.1 - 0.2 |
| 2.6 | 0.1 - 2.0 | 0.1 - 0.5 | about 0.1 |

### 3.5 Output and batches

| option | meaning |
|---|---|
| `--out=DIR` | run directory (default `fastfrac_run`) |
| `--text=auto\|yes\|no` | also write coords.txt (auto: N <= 100000) |
| `--seeds=A:B` | batch: one aggregate per seed A..B, built in parallel (one per thread), in `DIR/seed_<s>/`, summary in `DIR/batch.txt` |
| `--quiet` | no progress or summary |
| `--version`, `--help` | |

On a terminal the builder shows one updating progress line and a summary; through a pipe it
writes `PROGRESS done total | text` and `STAGE text` lines (read by the viewer).

The run directory:

| file | content |
|---|---|
| `run.txt` | `key = value`: program version and build id, the exact `command`, all options, method used, R_g, the law ratio N/(k_f R_g^D_f), merges and exact merges, the size ratio and `ratio_trials` (x:ok/fail with times), build time and threads; polydisperse: sample sigma_g and geometric mean radius, `rg_fracval`, `kf_fracval`, `rg_filippov`, `kf_filippov`, `kf_workable`; JKR: `jkr_d0` and, from `--jkr-material`, `jkr_material` and `jkr_au_um`; `note` / `warning` when something deviates |
| `pos.npy` | N x 3 float64 monomer centres (centre of mass at the origin) |
| `rad.npy` | N float64 radii |
| `tree.npy` | cluster-cluster merge tree, one row per node: id, start, count, child_a, child_b, round, rg, gamma_target, gamma_used, outcome (0 exact, 1 relaxed, 2 ballistic fallback), attempts, relax (columns also listed in run.txt) |
| `coords.txt` | index, radius, x, y, z per monomer (text, with run.txt as a header) |

Every node of the merge tree owns a contiguous range of `pos.npy` (rows start-1 ... start-1+count-1),
so every cluster of the build history is available without copying. For particle-cluster runs
the index order is the growth order.

Reading a run in Python:

    from fastfrac.io import load_run
    run = load_run('runs/a')
    run.pos, run.rad, run.n, run.df, run.kf   # arrays and parameters
    run.get('rg')                             # any run.txt value
    run.tcol('count')                         # a merge-tree column by name


## 4. JKR equilibrium contacts

By default every contact is an exact point touch, d = r_i + r_j. Under a JKR contact law (adhesive
elastic spheres; Johnson, Kendall & Roberts 1971) such an aggregate is not at rest: every contact
starts on the attractive branch and snaps in when a mechanics code starts. With `--jkr-d0=X` the
builder instead places **every** contact at the JKR equilibrium overlap,

    d_eq = r_i + r_j - X (2 R)^(1/3) ,   R = r_i r_j / (r_i + r_j) ,

so the aggregate is force-free from the start. X is the equilibrium overlap of an equal pair of
unit-radius grains, 0 <= X <= 0.2. Overlaps then follow the JKR scaling for unequal radii exactly
(R^(1/3)); no pair is closer than its d_eq, and the aggregate is connected by equilibrium
contacts. X = 0 (the default) gives point contacts, bit-identical to builds without the option.
The law N = k_f R_g^D_f stays exact; the merge geometry simply uses the shorter contact distance.
All methods, polydisperse monomers and batches support it.

X depends on the material and on the physical size a_u of one code unit (the monomer radius):

    X = (3/2)^(1/3) (π γ / (E* a_u))^(2/3) ,   E* = E / (2 (1 - ν²))

(γ the surface energy, E Young's modulus, ν Poisson's ratio; identical grains). X is about 1e-3
for 0.1 µm silicates and falls as a_u^(-2/3).

**From material data.** `--jkr-material=GAMMA:E:NU:AU` computes X and records the intent:

    bin/fastfrac --n=100000 --df=1.8 --jkr-material=25:54:0.17:0.1 --out=runs/q   # quartz, 0.1 µm
    bin/fastfrac --n=100000 --df=1.8 --jkr-material=37:7:0.25:1 --out=runs/i       # water ice, 1 µm

GAMMA in erg/cm² (= mJ/m²), E in GPa, NU dimensionless, AU in µm. run.txt then records
`jkr_d0`, `jkr_material` and `jkr_au_um`. The builder refuses X > 0.2 (adhesion too strong for
the small-overlap regime).

**One radius per material.** The geometry stays in code units, and X fixes only the combination
π γ / (E* a_u). The aggregate is force-free at exactly one physical monomer radius for a given
material: at another radius a, every contact starts displaced from equilibrium by the factor
(a / a_u)^(2/3). That is why `--jkr-material` records a_u, and why the exporters repeat the note
in their headers (`fastfrac_jkr_d0`, `fastfrac_jkr_note` in FaSTMM2 files; a comment line in xyzr).
Check the length scale you export with (`--a`) against `jkr_au_um` before handing the geometry
to a mechanics code.

**Python helpers** (`fastfrac.units`, SI units):

    from fastfrac import units
    units.jkr_d0(0.1e-6, gamma=0.025, E=54e9, nu=0.17)     # X for 0.1 µm quartz, ~1.06e-3
    units.jkr_radius(0.004, gamma=0.025, E=54e9, nu=0.17)  # the a_u that X = 0.004 was built for
    units.jkr_overlap(0.1e-6)                               # the physical overlap delta_0 in m
    units.estar(E=54e9, nu=0.17)                            # E*

The builder's X equals `units.jkr_d0` bit for bit (checked by `make test`).

**In the viewer**, the Build panel has a "JKR d0 (0 = off)" field; "from E, γ" opens a calculator
(silicate and water-ice presets, unit radius, live readout). A calculator value is passed as
`--jkr-material`, so the run records the material and radius; a hand-typed value as plain
`--jkr-d0`.


## 5. Measurements: `fastfrac.measure`

    python3 -m fastfrac.measure RUNDIR [RUNDIR ...] [--centres M] [--budget B]
                                [--orientations K] [--px P] [--no-proj] [--seed S] [--out DIR] [--plot]

Results go to `RUNDIR/measure/`: `summary.txt` (key = value), one CSV per table, and
`measure.pdf` with `--plot`. N = 1e6 takes about 15 s.

**summary.txt** gives R_g, the principal radii and the anisotropy R1/R3, R_out (largest centre
distance + radius), the filling factor, the law ratio, mean contacts per monomer, the mass-radius
slope with its error, the S(q) slope, the tree fit (cluster-cluster) or prefix fit
(particle-cluster) of D_f and k_f, the projected area and the projected-area exponent D_p, and
the hydrodynamic radius R_h (equal monomers).

| table | content |
|---|---|
| `mass_radius.csv` | <N(r)> around a monomer (polydisperse: mass within r, in units of the mean mass); slope fit 3 <r>_m ... 0.7 R_g |
| `correlation.csv` | density correlation c(r) |
| `structure_factor.csv` | S(q) of the centres (Debye; polydisperse: weights ~ volume, valid for q r <~ 1) |
| `coordination.csv` | histogram of contacts per monomer |
| `tree_nodes.csv`, `tree_rounds.csv` | R_g vs N of all tree nodes; per-round statistics (merges exact/relaxed, law ratio range, attempts) |
| `prefixes.csv` | particle-cluster: R_g of growth prefixes |
| `projections.csv` | projected area and projected R_g over random orientations; exponent D_p |
| `fracval_f.csv` | polydisperse runs up to N 2e4: FracVAL's f(r) (overlap with a shifted copy / volume) |

**Which D_f estimate to use.** The **mass-radius slope** (fit over 3a ... 0.7 R_g) recovers the
prescribed D_f within about 0.05 and is the recommended structural estimate. The **tree fit**
gives the builder's law directly (it is exact by construction). **S(q)** is exact to < 1e-3
(checked against the full Debye sum), but its power-law slope from a single aggregate is only a
rough D_f estimate (crossover effects), and none above D_f ~2.3, where S(q) of compact
aggregates is sigmoidal. **D_p** (area vs projected R_g over tree nodes) lies ~8 % below D_f for
D_f < 2, consistent with the known N ~ A^1.09, and saturates near 2 for compact aggregates.

**Sampling.** Pair distances (mass-radius, c(r), S(q)) use all monomers as centres for
N <= 20000, else a random sample (~2e8/N centres, at least 200; `--centres`, `--budget`); errors
come from the spread between 8 groups of centres.

**Hydrodynamic radius** (`rh`, `rh_err`, `rh_rg`; equal monomers only): the Kirkwood
(pre-averaged Kirkwood-Riseman) approximation for N equal spheres of radius a,

    1/R_h = 1/(N a) + (1/N²) Σ_{i≠j} 1/r_ij ,

so a single sphere has R_h = a and a touching dimer 4a/3. It sets diffusion and sedimentation in
the continuum regime; in the free-molecular regime the orientation-averaged projected area is the
relevant quantity (`proj_area`). The approximation is accurate to roughly 10-20 % for fractal
aggregates; R_h/R_g is about 0.7 at D_f 1.8 and approaches the compact limit (1.29) as D_f -> 3.

The same functions are available in Python:

    from fastfrac.io import load_run
    from fastfrac import measure as M
    run = load_run('runs/a')
    S, T = M.measure(run)                 # summary dict, tables dict
    g = M.gyration(run.pos, run.rad)      # R_g, principal radii, anisotropy


## 6. The viewer

    python3 -m fastfrac [RUNDIR ...]      # or fastfrac-view, or make run

The window has three tabs: **Build & view**, **Analysis** and **Compare runs**. File menu: Open
run..., Open folder of runs..., Open ensemble..., Workspace for new runs..., Quit.

### 6.1 Build & view

**Left: the Build panel.** Cluster-cluster or particle-cluster, N, seed, D_f, k_f, subclusters,
attempts, size ratio (schedule / largest / fixed), sigma_g, "Force equal-size merges above
D_f 2.3", and the JKR d0 field (section 4). Every numeric field has a ▾ button with a menu of
typical values (typing and the arrow keys keep working): N from 10^3 to 10^8; "auto" for seed,
k_f, subclusters and attempts; D_f with the approximate values of physical aggregation processes
for orientation (DLCA ~1.8, BCCA ~1.9-2.0, RLCA ~2.1, DLA ~2.5, compact 3); sigma_g 1 to 3;
fixed size ratios.

- Values outside the workable k_f range for the current D_f, sigma_g and method are greyed out
  (with the range in the tooltip): in the k_f menu, and in the D_f menu when k_f is fixed.
- The size-ratio menu starts with the schedule's value for the current D_f, offers x = 1 to
  0.001, and greys out ratios more than twice the largest ratio that worked in measurements at
  the current D_f and N (equal monomers). Smaller ratios always work, only more slowly.
- Seed "auto" draws a new random seed for every build; it is recorded in the run's name and in
  run.txt, so any aggregate can be rebuilt by entering its seed.
- A note below the fields explains what the builder will do; for sigma_g > 1 it shows the workable
  k_f range and, where k_f must be set, offers "Use k_f = ..." and keeps Build disabled until it is.
- The **command line** of the next build is shown live, with a copy button: paste it into a shell
  or a script to reproduce the run outside the viewer.

Build / Cancel / Save run, a progress bar with the builder's stage, elapsed time. Builds are
measured afterwards (automatically up to 2e6 monomers when "Measure after building" is on; larger
runs with the Measure button). Below: the runs of the session.

A build is temporary, so that trying out parameters does not fill the disk: it is written to
`unsaved/session_<pid>/` in the workspace folder (default `~/fastfrac-runs`; File > Workspace for
new runs...), marked "unsaved" in the Runs list and the comparison table, and deleted when the
viewer quits. Save run (also File > Save run to workspace, Ctrl+S) moves the run on display into
the workspace, together with its measurements and any clusters measured from it; it waits while
the run is being loaded or measured. File > Keep every build writes every build straight into the
workspace instead. Ensembles are always written to the workspace. Exporting the comparison table
asks first if it contains unsaved runs, since the table names each run by its folder. If the
viewer crashes, its session folder stays behind and is removed the next time a viewer starts; the
folders of viewers that are still running are left alone.

**Centre: the 3-D view.** Drag to rotate, wheel to zoom (no limit), shift-drag to pan,
double-click a monomer to make it the rotation and zoom centre. Colour: uniform, hierarchy level,
merge outcome, monomer radius, or growth order (particle-cluster). The **level slider** shows the
clusters after L merge rounds (←/→ with the view focused). The **growth replay** slider shows the
aggregate after its first k arrivals (particle-cluster) or merges (cluster-cluster, snapping to the
merge sizes), with every piece at its final position (↑/↓: 1 % steps, Shift+↑/↓: single steps).
Splats (fast) or Spheres (meshes for export images). The bar below the view: Reset, View menu,
Image..., Spin, Spin movie..., Fly, Flight movie.... View menu: dark background, parallel
projection, scale bar (a round length in units of a; exact at the rotation centre, everywhere
with parallel projection), centre of mass, principal axes, R_g circle, Alt+0..3 to reset or look
along principal axis 1-3, and show/hide the side panels (also the arrows at the edges of the view
toolbar, Ctrl+[ / Ctrl+], ⌘ on macOS, or drag a divider to the edge).

**Selecting a cluster.** Click a monomer: its cluster at the current level is highlighted, and
an info card shows N, R_g, the law ratio, the round, the merge outcome, Γ target and used, and
the attempts. Parent / Child A / Child B walk the merge tree; Isolate shows only that cluster;
Measure cluster measures it (saved as a run in `RUN/clusters/node_<id>/`); Export coordinates.

**Right: the measurements panel.** R_g, R_out, principal radii, anisotropy, filling factor,
contacts, mass-radius slope, tree or prefix fit, R_h with R_h/R_g, the S(q) slope and D_p, with
small plots; click a plot for the Analysis tab. Before a measurement whose memory estimate
exceeds 80 % of the available memory the viewer asks.

**Flying through an aggregate.** Fly (or the key F in the 3-D view) switches to a first-person
camera:

| key | action |
|---|---|
| W / S, A / D, E / Q | forward / back, sideways, up / down (Shift: four times faster) |
| arrow keys, or drag | turn left/right and look up/down (30 °/s, Shift: twice as fast) |
| + / - (or wheel) | moving speed, 25 % per step |
| [ / ] | turning rate, 25 % per step |
| L | free mode (default; "up" turns with you, loops possible) / level mode (horizon level) |
| C | collision on/off (on: the camera slides along monomers instead of entering them) |
| R | start / stop recording the flight |
| Esc | end the flight and restore the previous view |

Crossing the aggregate takes about 40 s at the default speed; moving and turning have a little
inertia, which makes recorded flights smooth. The flight starts outside the aggregate looking at
its centre, or, with a cluster selected, at that cluster's edge. After recording, Flight movie...
renders the path at 30 frames per second in real time (MP4 with imageio-ffmpeg, else PNG
frames), interpolated and lightly smoothed, with pauses shortened. Fluid up to about 1e6
monomers in splat mode.

### 6.2 Analysis

Plot cards for the selected run: mass-radius, density correlation, S(q), coordination, merge
tree (N vs R_g), projections, FracVAL f(r) (polydisperse). Click a card for a large view with
zoom, log/linear axes, cursor readout, a draggable fit window and CSV export. Settings: centres,
fit windows for mass-radius and S(q), orientations, pixel size; Recompute; merge-round table;
Export CSV... / Export PDF.... Results are stored with the run in `measure/`, the same as from the
command line.

### 6.3 Compare runs and ensembles

Overlaid curves and a table of the runs of the session; Export table....

**Ensembles.** On the right of the Compare tab: many aggregates with the settings of the Build
panel, differing only in the seed. Set the first and last seed and N, then Build ensemble: the
builder makes one aggregate per seed (as many at once as threads and memory allow) in a new
workspace folder `ens_...`; the viewer measures each one with the settings of the Analysis tab
and shows the mean with its standard error and the spread (standard deviation) of the main
measures, plus a histogram of R1/R3. The ensemble also appears in the run table (italic row,
values mean ± error) and in the plots (thick mean curve, light band: spread). The table of all
aggregates is written to `ensemble.csv` in the ensemble folder. Open ensemble... loads such a
folder again (also one made with `--seeds=A:B` on the command line) and measures only the
aggregates without results.

**Threads.** Auto (default) = the available CPUs (Linux) or the performance cores (Apple
Silicon).


## 7. Export to other codes

    python3 -m fastfrac.export RUNDIR --format FORMAT [--out DIR] [--a A] [--m M | --eps EPS]
                               [--wavelength L] [--node ID]
    python3 -m fastfrac.export --list

Writes input files for other programs into `RUNDIR/export_FORMAT` (or `--out`). `--a` is the
physical length of FastFrac's unit (the monomer radius, or a_g for polydisperse runs), default 1;
positions and radii are scaled by it, and the aggregate is centred on its centre of mass. `--m`
is the complex refractive index (e.g. `1.75+0.43j`), or give the permittivity with `--eps`.
`--node ID` exports only one cluster of the merge tree (node id from tree.npy), e.g. to test a
scattering code on a small piece before the full aggregate.

| format | files | notes |
|---|---|---|
| `fastmm2` | geometry.h5, run_fastmm2.sh | FaSTMM2 (fast superposition T-matrix method with MLFMM; Markkanen & Yuffa 2017). Datasets coord, radius, param_r and param_i (real and imaginary **permittivity**, eps = m²), tind (0: Mie sphere), angles. The script contains the command line with k = 2π / wavelength in the same length unit (set the solver and angle options for your case). Needs h5py. |
| `xyzr` | NAME.xyzr | text, one monomer per line: x y z r |
| `csv` | NAME.csv | CSV with header x,y,z,r,m_re,m_im |

Example: soot-like aggregate, monomer radius 15 nm, m = 1.75 + 0.43i, wavelength 532 nm:

    python3 -m fastfrac.export runs/a --format fastmm2 --a 0.015 --m 1.75+0.43j --wavelength 0.532
    cd runs/a/export_fastmm2 && FASTMM2=/path/to/FaSTMM2 ./run_fastmm2.sh

A run with JKR contacts is force-free at one physical radius only: the export prints a
reminder, and the headers carry the note (section 4).

**Adding a format:** in `python/fastfrac/export.py`, write a function `f(agg, out_dir, opts)` that
writes its files and returns their paths, and decorate it with
`@exporter('name', 'one-line description')`; `agg` holds positions, radii, refractive indices,
the length unit and the run's metadata.


## 8. Very large aggregates

**Measuring without Python.** `bin/fastfrac-check RUNDIR` measures and verifies a run with
~60-100 bytes per monomer (N = 1e7 in a few seconds):

    bin/fastfrac-check RUNDIR [--centres=M] [--groups=8] [--seed=1] [--skip=tree,contacts,pairs]
    bin/fastfrac-check RUNDIR --area=max          # or --area=X,Y,Z: exact projected area

It reports R_g, the law ratio and the principal radii; recomputes R_g of every tree node from the
positions; checks overlaps, exact contacts, coordination and connectivity of all monomers; and
gives the mass-radius slope (also per decade) and R_h from sampled centres, with the definitions
of `fastfrac.measure` (identical results when all monomers are centres). Output: `RUNDIR/check/`.
`--area` computes the exact projected area (union of disks, analytic; along a direction, or the
direction of largest area).

**One-shot large builds.** `tools/big_run.sh N DIR [options]` checks free memory and disk
against estimates, builds (progress, wall time and peak memory in `DIR.build.log`), and runs the
checker:

    nohup tools/big_run.sh 1000000000 /scratch/ff_1e9 --df=1.8 --seed=7 &

**Resources.**

- Memory while building (peak resident size, N 1e6): Linux about 105 bytes per monomer at D_f
  1.8, 170 at D_f 2.5, 330 with sigma_g 2; macOS reports about 2-3.5x more for the same build.
  N = 1e8 needs ~11 GB on Linux.
- Time grows faster than N for cluster-cluster at higher D_f: the attempts needed for the top
  merges grow ~ N^0.5 (D_f 1.8) to ~ N^0.9 (D_f 2.3). N = 1e8 at D_f 1.8 took 68 min on six cores
  of a laptop. Measure on your machine with `tests/bench.py`, e.g.
  `python3 tests/bench.py --n 1e6,1e7 --df 1.8,2.3 --threads 1,16`.
- Parallel scaling of a single aggregate is limited by serial per-merge work (about a quarter of
  the time at N = 3e5); ensembles (`--seeds`) scale almost linearly.
- Index limit: N < 2^31 (about 2.1e9; monomer indices are 32-bit). The grid also limits the
  extent to 4e6 monomer radii: at N = 1e9 use D_f >= 1.6.
- Measuring with Python beyond 1e7 is slow and memory-hungry (about 750 bytes per monomer on
  macOS); use `fastfrac-check` for such runs.


## 9. Reproducibility and testing

**Citing aggregates.** The same version, parameters and seed give bit-identical aggregates on
any machine (tested with gfortran 12-14 and LLVM flang on Linux, and gfortran on macOS). An
aggregate is therefore fully specified by, for example, "FastFrac 0.2.0,
`--n=1000000 --df=1.8 --kf=1.3 --seed=7`". Cite aggregates in this form instead of distributing
coordinate files, and compare codes (e.g. for light scattering) on exactly the same aggregates.
run.txt records version, build id and the exact command of every run; a `--seeds` batch member
gets its own single-seed command.

This works because every random number comes from the run's own streams (one per merge and per
contact attempt), and sin, cos, pow, acos and atan2 come from a port of fdlibm (`src/ff_fdlibm.f90`)
instead of the platform's math library; together with `-ffp-contract=off`, every floating-point
operation is the same everywhere.

**Tests.** `make test` runs:

| script | checks |
|---|---|
| `tests/run_tests.py [--quick]` | fdlibm math against stored reference values (bit for bit); option acceptance and refusal; the run.txt command recreates the run; invariants of every aggregate (no overlaps, connected, the law at every exact prefix); merge-tree checks; polydisperse contacts; JKR equilibrium contacts; the exact projected area against an independent implementation; reproducibility hashes (`tests/data/expected_hashes.txt`) |
| `tests/test_measure.py` | measurement accuracy against direct computations |
| `tests/test_gui.py`, `tests/test_panel.py` | viewer and build panel, headless (skipped without PySide6) |
| `tests/test_export.py` | exporters |
| `tests/test_check.py` | `fastfrac-check` against `fastfrac.measure` |

Further scripts in `tests/`: `check_tree.py RUNDIR` (merge-tree consistency of one run),
`check_poly.py` (polydisperse invariants), `check_threads.py` (identical results for every
thread count), `check_math.py` (numerical checks of the merge geometry), `bench.py` (time,
memory, scaling), `validate.py` (ensemble statistics over D_f and sigma_g; resumable CSV,
`summary --pdf`).


## 10. Limits and advice

- **Overlaps.** Centres closer than (1 - 1e-9) of the contact distance count as overlapping, so
  any accepted overlap is below 1e-9 of it (in practice ~1e-12).
- **D_f = 1** is a singular limit: equal-size merges would need perfectly collinear placement,
  and more than a third of them cannot be made exact; the builder warns. From D_f 1.05 on all
  merges are exact. A perfectly straight chain is not possible with a constant k_f (a straight
  chain has k_f = √3 N / √(N² - 1)); k_f close to √3 = 1.73 with D_f slightly above 1 gives
  nearly straight chains (98 % of the full length at k_f 1.76).
- **Equal-size merges above D_f 2.3** (`--force-cca` or `--ratio=1`): possible up to about D_f
  2.45 at moderate N, slower, and they keep the elongated shape of cluster-cluster aggregates,
  while the size-ratio scheme makes them rounder (N 3e4: R1/R3 1.96 vs 1.48 at D_f 2.4, 1.93 vs
  1.28 at 2.45). Use them when that shape matters and N is not too large.
- **Above D_f 2.3** the size-ratio schedule is safe up to N 1e7 (checked); `--ratio=auto` finds
  the largest working x but costs about two builds.
- **Between D_f 2.6 and 2.75** the internal structure is somewhat scale-dependent (small pieces
  form a rim); particle-cluster is more self-similar there but has a fixed R_out/R_g.
- **Polydisperse:** choose k_f inside the workable range (3.4); a `warning` in run.txt means that
  subclusters deviate from the law (the final aggregate may still obey it).
- **Largest verified aggregate:** N 1e8 at D_f 1.8 (law, merges and contacts exact; viewer and
  measurement work; the Python measurement needed ~90 GB with swapping).
