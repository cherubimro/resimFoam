# 12 s statistical validation (tier-2, HPC)

Copyright (C) 2024-2026 Alin-Adrian Anton <alin.anton@upt.ro>. Part of resimFoam
(GPLv3, see [`../../../COPYING`](../../../COPYING)), built on OpenFOAM.

This is the **statistical** validation the fast property-gate tests are a proxy
for. The `testcases/mode{1,2,3}` cases and `tools/validate-recipes.sh` prove each
tool is *correct* on tiny (~0.03 s) windows; they cannot prove a **winner recipe**
holds *converged turbulence statistics*, because that is a claim about Reynolds
stresses over many shedding cycles — order **12 s** of simulated time. This
directory builds that run end to end. It is **HPC-scale and is not run in CI**:

| mesh | cells | ~steps for 12 s | rough wall-clock |
|---|---|---|---|
| `COARSE` (dx=0.003) | ~115k | 60,000 @ deltaT 2e-4 | ~1 day, 1 node |
| `VERBATIM` (dx=0.001) | ~3.3M | 60,000 | days–weeks, multi-node |

## What it validates

**Only the solver-validated winner recipe** (not a sweep — see `../../../tools/README.md`):

- **mode-2 band: `A12 + p8` at N=50** — vector-potential band (`resimPotential
  -roundtrip -mant 12`), band `p` 8-bit (`resimQuantize`), store thinned to every
  50th frame so the band is reconstructed by **cubic time interpolation**.
- **mode-3 rim: `6/3/static/static`** — `U` 6-bit, `p` 3-bit (`resimQuantize`),
  `gradU`/`gradp` time-mean (`resimStatic`).

The claim under test: **the compressed-store resimulation reproduces the source
run's converged second-order statistics** (Reynolds stresses `UPrime2Mean`, mean
field `UMean`) over the window, within the documented tolerance
(near/mid-wake statistics within a few percent of the source for the
mode-3 winner; the far-wake u'v' overshoot is the documented face-mode
signature).

## Pipeline (what `run-validation.sh` does)

```
1  source run 0 -> TEND with fieldAverage (UMean/UPrime2Mean/pMean/pPrime2Mean)
                 + station probes,  resimExtract the window [WIN_START, WIN_END]
2  apply the MODE winner recipe to the store (compression)
3  resimInit + pimpleFoamPrecise replay of the window, same fieldAverage + probes
4  resimCompare the *statistics* fields (source vs replay) through sourceCellMap
   + postProcess -func sample along the wake centreline  -> .dat
5  gnuplot overlays (source vs replay) + the tolerance GATE on peak Reynolds
   stress error  -> exit 0/1, report.txt
```

Nothing here is exact-0.0: mode-2/3 are lossy and statistical by construction.

## The whole campaign, one command, no configuration

```sh
source /path/to/openfoam2606/etc/bashrc      # the SAME env Allwmake used
( cd ../../.. && ./Allwmake )
./Allrun-campaign                            # that is all
```

`Allrun-campaign` runs the source **once** with `EXTRACT=both`, so the single
extraction feeds modes 1, 2 and 3, then validates mode 2 and mode 3 against it
and collects both verdicts under `results/`. Every rank count derives itself
from the machine — source and both replays take the node's physical cores, and
MODE=1 stays serial because the strict-0 law requires it. Nothing is edited.

`SIZE` defaults to `VERBATIM` (~3.3 M cells), which is the real campaign and
takes **days**. For a functional pass in minutes use `COARSE=1
./Allrun-campaign`. On a multi-node cluster give the source its ranks and let
the rest derive: `NPROCS=96 ./Allrun-campaign`.

Mode 1 (strict-0, bit-exact) is deliberately not part of it — a congruent
two-run pair is a different pipeline from a statistical gate. It consumes the
`m1-slice` this campaign writes; see `../resim/mode1-ghost/strict0-recipe.md`
and the runnable `../testcases/mode1-strict0/Allrun`.

## Running a single mode by hand

```sh
# 1. source the SAME OpenFOAM + PETSc env the images/Allwmake used, build resimFoam
source /path/to/openfoam2606/etc/bashrc
export PETSC_DIR=... PETSC_ARCH=...          # or use the Apptainer/Spack build
( cd ../../.. && ./Allwmake )

# 2a. interactive / single node:
MODE=2 SIZE=COARSE ./run-validation.sh       # then MODE=3, then SIZE=VERBATIM

# 2b. SLURM: edit the placeholders in submit.slurm (account, partition, nodes,
#     the env-source line, MODE/SIZE) then
sbatch submit.slurm
```

Parameters (environment variables, all have defaults in `run-validation.sh`):

| var | default | meaning |
|---|---|---|
| `MODE` | `2` | winner recipe: `2` (A12+p8) or `3` (6/3/static/static) |
| `SIZE` | `VERBATIM` | mesh: `COARSE` (dx=0.003) or `VERBATIM` (dx=0.001) |
| `TEND` | `12` | source end time (s); statistics converge over the last several s |
| `WIN_START` `WIN_END` | `6` `12` | extraction / resimulation window (the converged tail) |
| `NSTRIDE` | `50` | mode-2 store cadence N (cubic time interp over N-1 gaps) |
| `NPROCS` | physical cores | MPI ranks for the SOURCE run. Derived from the machine so a clean clone runs unconfigured; pass explicitly on a multi-node cluster (this campaign used 96 across four nodes) |
| `RIM_NSTRIDE` | `NSTRIDE` (MODE=3), `1` (else) | rim store cadence. Mode 2 needs every rim frame (window ICs), so it is never strided there. At >1 the first two frames after `WIN_START` are kept dense (cubic needs two lookback knots) and `nut` is omitted from the rim — see the script header |
| `RPROCS` | physical cores (MODE=2/3), `1` (MODE=1) | MPI ranks for the REPLAY. Modes 2/3 run the subset in parallel by default; MODE=1 stays serial for the strict-0 law. Set explicitly to share a contended node |
| `RSTOL` | `0.05` | gate: max allowed relative peak-Reynolds-stress error |

## Outputs (per run, under `runs/<MODE>-<SIZE>/`)

- `report.txt` — the verdict + measured errors (the gate reads/writes this).
- `plots/` — source-vs-replay overlays: Reynolds-stress centreline, mean-U
  profile, pointwise error.
- `validation/*.dat` — the sampled data behind the plots.

**Plotting.** `PLOTTER` (default `auto`) picks the backend; the numerical
pipeline stays C++/shell, but plotting may use any of:

| `PLOTTER` | tool | output | note |
|---|---|---|---|
| `matplotlib` | `plots/plot.py` (numpy+matplotlib) | PNG **+ PDF** | preferred — publication-quality; `auto` uses it if importable |
| `xmgrace` | `plots/plot-xmgrace.sh` | EPS | Grace `.agr`/EPS for those who prefer it |
| `gnuplot` | `plots/reynolds-stress.gp` | PNG | no-dependency fallback |

`auto` tries matplotlib → xmgrace → gnuplot. All three read the same
`validation/wake-{src,rep}.dat`, so you can re-plot after the run without
re-simulating: `RUN=runs/mode2-VERBATIM PLOTTER=matplotlib python3 plots/plot.py runs/mode2-VERBATIM`.

## Shared source: ONE extraction for all three modes

By default each `MODE` invocation runs its own 12 s source. Three knobs make a
single source run serve modes 1, 2 AND 3 (at VERBATIM that saves ~2 days and
~half the peak disk):

```sh
# 1. ONE source run, BOTH extraction writers, mode-1 slice secured before
#    compression.  M1_SLICE bounds are absolute times inside the window;
#    t0 must sit on a kept checkpoint — writes land on multiples of
#    WIN_START (writeInterval = WIN_START/DELTAT steps, purgeWrite 2),
#    so start the slice AT the window start:
EXTRACT=both M1_SLICE="6.0 6.4" MODE=2 NPROCS=96 ./run-validation.sh

# 2. mode 3 reuses that source+store — no second source run; only the rim
#    frames are copied, the reused store is never modified:
SOURCE_REUSE=runs/mode2-VERBATIM MODE=3 ./run-validation.sh

# 3. mode 1 (strict-0 baseline; NOT a 12 s replay — a short-window pair):
#    point tutorials/squareCylinderFace/testcases/mode1-strict0 at the
#    every-step full-precision band slice in runs/mode2-VERBATIM/m1-slice.
```

Rules the knobs encode (and that a manual setup must respect):

- **The mode-1 slice must be secured BEFORE compression.** Stage 2 prunes the
  band to `NSTRIDE` and applies the lossy winner recipe in place; strict-0
  forbids lossy codecs on its input, so `M1_SLICE` copies the every-step
  frames aside first. Order matters — there is no undo after stage 2.
- **`SOURCE_REUSE` copies selectively.** Mode 2 copies band frames at the
  N-stride cadence straight from the reused store (the every-step band is
  never duplicated on disk); mode 3 copies every rim frame. Frames the
  replay never consumes (the other mode's) are excluded from the
  store→subset copy for the same reason.
- **The reused source gains hardlink time aliases** (`alias_source_times`,
  idempotent) but is otherwise read-only to the reusing run.
- Disk projection at VERBATIM, 12 s, NSTRIDE=50: pristine store (band
  every-step + rim) ≈ 100-130 GB peak during stage 1-2 of the first run,
  dropping to ~45 GB after the stride prune; the reuse run adds only the rim
  subset copy. Check `df` against your filesystem before launching.

## Important notes

- **MPI / strict-0.** The 12 s *source* is multi-rank (`NPROCS`) for wall-clock.
  The *replay* rank count is `RPROCS`. **Modes 2 and 3 run the subset in
  parallel by default** — `RPROCS` resolves to the node's *physical* core count
  (not `nproc`: SMT nodes report double, and oversubscription is forbidden).
  MODE=1 defaults to 1 because the strict-0 law needs a serial replay:
  decomposition reorders floating-point summation and breaks bit-exactness.
  **That law binds MODE=1 only** — mode-2/3 gate a statistical tolerance
  (`RSTOL`), never exact-0.0, and the serial replay cost ~26 h per mode against
  ~4.5 h on 24 ranks. Measured on the VERBATIM subset (701k cells): 5.8x at 24
  ranks, which is 79% of the 7.3x Amdahl ceiling for this mesh; efficiency is
  40% at 12 ranks, 33% at 16, 24% at 24, so 12-16 is the sweet spot on a shared
  node and going past 24 buys almost nothing. The band/rim forcing is
  rank-count independent: `ResimBandConstraint` guards on `Pstream::parRun()`,
  gathers and broadcasts the global OIF face centres so every rank sees the same
  sponge geometry, and reduces the distance range and layer census; the solver
  calls `correctBoundaryConditions` collectively on all ranks.
- **BLAS/compiler provenance.** Per PORT-PLAN, record which BLAS/toolchain the
  source store was produced under; do not compare a store across a BLAS change.
  Running source + replay in the *same* image/build (Apptainer/Spack) makes this
  true by construction — the recommended way to run this on the cluster.
- **Spin-up.** Discard the initial transient: statistics are accumulated only
  over `[WIN_START, WIN_END]` via `fieldAverage timeStart`.
