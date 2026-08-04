# sqc testcases — turnkey extraction → resimulation → validation, one per mode

Three self-contained, gated test cases for the resimFoam 4D window on the
UFR2-02 square-cylinder LES tutorial (`../case`).  Each mode directory chains
**extraction → resimulation → validation** with a single `./Allrun` and ends
with a printed verdict block:

```
TESTCASE sqc-<mode>: PASS/FAIL (reason)
```

They reuse the shipped dictionaries (`../case`, `../windows`, `../resim`) by
copy+sed at run time — single source of truth, nothing in the tutorial proper
is modified.

## The three modes

| testcase | mechanism | solver (replay) | store it needs | fidelity claim | hard gate |
|---|---|---|---|---|---|
| `mode1-strict0/` | 3-cell-layer band, Dirichlet-pinned rows, exact MUMPS direct solves, congruent pair | `pimpleFoamPrecise` (needs PETSc+MUMPS) | band frames {U,p,nut} x 3 layers + maps (`g3OnlyDump`) | **bit-exact**: max abs diff = 0.0 in double precision | `resimCompare` pair + chain verdicts, exact 0.0 on U/p/nut, 0/N values differing |
| `mode2-band/` | 3-cell-layer band + sponge-blended row constraints (`fvOptions`) | `pimpleFoamPrecise` (see below) | band frames + `ghostCellMap` (extraction FO) | statistics (band tracks the store, interior free) | run completes + **activation evidence** (ghostU *and* ghostP constructed) + `resimCompare -zones` report |
| `mode3-shell/` | mixed rim BCs on `oldInternalFaces` (advective `resimValue` U + Robin `resimPressure` p), no band | stock `pimpleFoam` | rim-face tables U p nut + `gradU`/`gradp` | statistics | run completes + **activation evidence** (both rim BCs validated their tables) + probe-RMS report |

**How to choose.**
* You need the window to *reproduce the source trajectory exactly* (debugging,
  regression proofs, storage-codec validation): mode 1.  Costs the most: a
  congruent pair of direct-solve runs and per-step converged band dumps.
* You need a *statistically faithful* window driven strongly from stored data,
  and you can afford a 3-layer band store: mode 2.  The sponge blends the band
  toward the interior solution and absorbs mismatch.
* You want the *cheapest* store (rim faces only + gradients, no band) and
  accept free interior dynamics anchored at the rim: mode 3.

**Mode-2 solver caveat (measured in code).**  Stock `pimpleFoam` calls
`fvOptions.constrain()` on the momentum and turbulence equations but **not**
on the pressure equation, so the `ghostP` entry of the shipped fvOptions is
silently inert on a stock solver — U-band only.  The full mode-2 recipe
(active p-band) therefore requires `pimpleFoamPrecise`, whose `pEqn` carries
the one-line `fvOptions.constrain(pEqn)`; this testcase runs it.  Note that on
any case whose mesh carries a `ghostCells` cellZone, `pimpleFoamPrecise`
additionally performs its built-in per-step cell-layers-band overwrite from the
case-local store — that combination is the shipped band+p replay behaviour.

## Sizing knob

Default is the **verbatim production mesh**: `dx = 0.001`, 3,328,308 cells,
~130 s/step serial — the Allrun prints a bold warning with a wall-time
estimate and a `df` line before it starts.  For a minutes-scale functional
pass:

```
COARSE=1 ./Allrun        # dx = 0.003, ~115k-cell source, same dictionaries
```

The two sizes run **identical dictionaries except the one `dx` line**,
substituted by the same `#eval` blockMeshDict sed that `../Alltest` uses (the
1.36−0.4 ULP decimal-rounding guard lives inside `blockMeshDict` and is not
touched).

## Extra validation toggles + the tier-2 validators

The base `./Allrun` is the mechanism gate. Two env toggles exercise the
interpolation subsystems (see `../../../TODO.md` coverage table):

```
STRIDE=25 ./Allrun    # mode2-band: thin the store to every 25th frame so the band
                      #   fvOption CUBIC time-interpolates the gaps (probes must track)
REFINE=1  ./Allrun    # mode3-shell: resimInit -refineLevel 1 refines the rim so
                      #   spatialInterpolation2D BARYCENTRIC-interpolates the store
```

Beyond the three modes, the winner **recipes** and the optional features have
their own gates (run from the repo root):

| script | validates |
|---|---|
| `tools/validate-recipes.sh` | the codec winner recipes (A12 div-lock, p8/U6/p3 idempotent, static→mean) on the mode-2/3 stores |
| `tools/validate-crypto.sh` | the sodiumCrypto sealed-box round-trip (needs a `FOAM_USE_SODIUM=1` build) |
| `../validation-12s/` | **tier-2**: the winner recipe reproduces converged Reynolds stresses over a 12 s window (HPC; not CI) |

## Runtime (measured coarse, estimated verbatim)

| testcase | coarse (COARSE=1, serial, measured) | verbatim (dx=0.001, serial, estimated) |
|---|---|---|
| mode1-strict0 | 269 s total (dump 124 s, congruent re-run 114 s, subset 30 s; 100 steps each) | ~4 h dump + hours for the direct-solve pair (MUMPS factor storage grows superlinearly; tens of GB RAM; one member per node if RAM-bound) => ~8–24 h |
| mode2-band | 396 s total (source 361 s / 300 steps, replay 32 s / 100 steps) | ~11 h source + ~2–4 h replay => ~14–17 h, ~30–60 GB |
| mode3-shell | ~370 s total (source ~350 s / 300 steps, replay 18 s / 96 steps) | ~11 h source + ~1–2 h replay => ~13–15 h, ~30–60 GB |

Verbatim figures are extrapolations from the measured ~130 s/step source rate;
the verbatim legs were not executed as part of the testcase acceptance (the
coarse smoke exercises the identical scripts and dictionaries modulo `dx`).

## What every Allrun asserts (trap automation)

* `OMP_NUM_THREADS` exported and pinned (unset lets OpenBLAS take every core,
  ~20x slowdown); mode 1 additionally asserts the *same* OpenMP width across
  the congruent pair (solver banner compared).
* `timeFormat general;` in every generated controlDict (`fixed` breaks
  time-directory lookups of the stores).
* The subset start directory carries the source's `uniform/time` when the
  source wrote one (backward-ddt step-1 operator selection — PAIR STATE LAW in
  `man pimpleFoamPrecise`); mirrored by the script if `resimInit` did not.
* Mode 1: `*_0` old-time fields and `phi` deleted on BOTH pair members (or
  present on neither) — an asymmetric step-1 state injects a decaying ~8e-3
  pressure impulse.
* Anti-vacuity: the final verdict requires the endpoint time directory in both
  members AND grep-able activation evidence in the replay logs (a headerless
  `fvOptions` is silently ignored by OpenFOAM and the run proceeds
  unconstrained — the vacuous-PASS lesson).  Each README lists the exact
  literal log lines gated on.

## Layout

```
testcases/
├── common/testcase-functions.sh      shared bash helpers (verdict, sizing, traps)
├── mode1-strict0/                    Allrun Allclean README.md
│   ├── extraction/pimple.dump        dump-member PIMPLE dictionary (spliced)
│   ├── resimulation/pimple.subset    subset-member PIMPLE dictionary
│   └── validation/pimple.rerun       congruent re-run PIMPLE dictionary
├── mode2-band/                       Allrun Allclean README.md
│   └── extraction/probes.dict        probe stations (source + replay)
└── mode3-shell/                      Allrun Allclean README.md
    └── extraction/probes.dict
```

Run products (`extraction/source|dump`, `extraction/store`,
`resimulation/subset`, `validation/rerun`, reports) are generated next to the
committed files and removed by `./Allclean`.

Complete per-mode configuration-option tables — every function-object key,
every PIMPLE flag, every resimInit flag, every BC/fvOptions parameter — live
in the per-mode READMEs.  That is deliberate: the option space is large, and
the tables are the map.
