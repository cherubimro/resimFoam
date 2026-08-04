# tsg-mode1-strict0 — bit-exact congruent pair on the TSG cylinder window

First strict-0 exercise on a TRANSPORTED-turbulence model (k-omega SST-SAS).
The sqc strict-0 law covers algebraic LES ({U,p,nut} x 3 pinned layers +
`g3FluxReset`); SST-SAS carries two prognostic fields on top, so this
testcase adds a symmetric hard band Dirichlet on k and omega
(`resimulation/fvOptions.komega`, applied to BOTH pair members through the
stock `fvOptions.constrain(kEqn/omegaEqn)` hooks), pins the k/omega
smoothSolver sweep count (iteration-count symmetry), and freezes the
subset's wall distance to the source's (`sourceWallDist` — the
wall-distance-shadowing remedy, see RESOLVED below).

Pipeline (`./Allrun` = extraction + resimulation + validation):

1. **Dump run** (`extraction/`): frozen-rotor TSG source (2.7M cells) on
   `pimpleFoamPrecise`, iterative solvers, with the tutorial cylinder
   extraction FO (`../../windows/extraction-cylinder.dict`, ghost band
   3 layers, fields U p k omega nut) plus `g3OnlyDump` per-step converged
   band frames into the future subset store.
2. **Congruent pair** (`resimulation/`): `resimInit -ghostCells` builds the
   ~522k-cell window (ROI 485k + band 37k); the pair runs SEQUENTIALLY,
   serial processes at the SAME `OMP_NUM_THREADS`:
   * subset: reduced MUMPS direct solves, band Dirichlet from the store;
   * source re-run: same reduced solves embedded in the full domain
     (`g3Congruent`), exterior iterative, ROI re-imposed.
3. **Verdict** (`validation/`): `resimCompare -chain` — per-step pair
   strict-0 sweep, final-step raw 64-bit word identity, and the ungated
   solver-noise reference vs the dump. PASS iff exact 0.0.

## RESOLVED (2026-07-25 17:11 fresh end-to-end Allrun, freshness guard
## active): the pair closes to EXACT 0.0 — first SST-SAS strict-0 pair

`TESTCASE tsg-mode1-strict0: PASS` — [pair] 0.000e+00 on U p k omega nut
at every step (0.00012/0.00024/0.00036), band AND interior, final step
bit-identical (0 differing 64-bit words in 1566492 U values + 4x522164
scalars), y-law gate exact (pair effective wall distance bit-identical,
0/522164), ICs exact. Total Allrun wall time 1585 s at OMP=4 (dump 212 s,
subset leg ~552 s, re-run leg ~736 s, validation 17 s).

### The BINARY-IMAGE CONGRUENCE LAW (learned the hard way, 2026-07-25)

En route, this testcase produced a false alarm that is itself a law:
a flag-gated, never-executed 20-line diagnostic write added to
pimpleFoamPrecise's createFields region changed the COMPILED numerics of
the g3Congruent (re-run-only) code path by ~1 ULP globally while leaving
the subset path bit-identical — the pair failed at worst omega 1.346e-10
until the code was reverted (bisection: dump/store and subset leg
byte-reproducible across both binaries; re-run leg byte-DIFFERENT; with
the reverted image the pair closes exactly). Strict-0 pair congruence is
a property of the compiled solver image: the subset path and the
congruent-source path are different code regions whose compiled
arithmetic must stay congruent. ANY source change to the solver — even
dead code — requires re-running the pair gate; diagnostic-only code
lives in standalone tools (`common/writeStoredWallDist`), never in the
solver.

The SST-SAS measures on top of the sqc law, all in the shipped configs:

1. **k/omega band Dirichlet** with `unitDiagDirichlet true` on BOTH pair
   members (`resimulation/fvOptions.komega`). REQUIRED: without the row
   normalization the band closes only to 1 ULP (k 1.1e-16 at 4633 cells,
   omega 9.1e-13 at 4046 cells — the (diag*v)/diag round trip through
   member-different diagonals), and omega amplifies that to 9.2e-7 by
   step 3. Plus pinned k/omega sweep counts (minIter=maxIter) for
   iteration-count symmetry.
2. **Frozen source wall-distance**: `sourceWallDist true` in the SUBSET
   member's PIMPLE dict (`fvSolution.subset`), reading the one-time
   `yWall`/`yWallCells` store that `resimExtract` now dumps alongside the
   band frames (`extractWallDist`, default on with ghost extraction;
   6,266,207 B at this 522,164-cell window = 8 B y + 4 B label per cell).
   The re-run member needs NO flag: its native full-mesh meshWave y IS the
   stored y — the validation gate proves the pair's effective-y symmetry
   bitwise at every run (the wall-distance state law).
3. The three sqc state laws (below) unchanged.

### The blocker measure 2 closed (diagnosed 2026-07-20)

Without measure 2 the pair was 4 orders further from closing, by a fully
diagnosed SST-specific mechanism — WALL-DISTANCE SHADOWING:

* ICs exact 0.0; step-1 U/p exact 0.0 everywhere; band k/omega/nut exact
  0.0 at every step (measures 1+3 complete) — but interior k/omega/nut
  differed at ~5.5k of 485k cells (omega 3.1e-7 abs = ~1e-11 relative at
  step 1, growing to 9.2e-7 by step 3; U 0 -> 6.5e-13, p 0 -> 4.8e-12),
  precisely the interior shell adjacent to the band.
* Mechanism (measured): the subset's meshWave cannot see walls OUTSIDE the
  window, so 6278 BAND cells near the discs (nozzle wall just upstream)
  carried a wallDist y off by up to 3.0 mm; interior y was bit-identical
  (0/485525 differing). The SST blending functions F1/F2(y) at those band
  cells enter the SHARED interior-band face diffusivities
  (DkEff/DomegaEff) — near-saturated tanh blending shrank the macroscopic
  y difference to the observed ~1e-11 relative leak.
* The remedy overwrites wallDist y with the stored source y BEFORE the
  turbulence model constructs (its ctor already evaluates F2(y) through
  correctNut), then `correctBoundaryConditions()` lets the zeroGradient
  rim patches pick up the imposed band values. On the static (frozen-
  rotor) mesh y is never recomputed, so the one-time overwrite holds.

Algebraic-LES sources (the sqc law) are immune — sigma has no y in its
closure. If the Allrun ever fails again, it still prints the full
diagnosis battery (IC compare, wallDist band/interior split via the
shipped `common/writeWallDist` tool, signature classification).

## Why the rotor is frozen

Strict-0 pairs a full-domain member with a static window member. A spinning
rotor makes the pair asymmetric BY CONSTRUCTION: the moving member runs
`correctPhi` (a GLOBAL elliptic pcorr solve reaching into the ROI),
carries `meshPhi`/`Uf` state, and re-evaluates AMI weights — none of which
exist in the static window. The frozen-rotor case keeps the full SST-SAS
turbulence state and the developed swirling checkpoint flow (the science
target); the sliding mesh stays a mode-2/3 feature. `movingWallVelocity`
on the runner walls degenerates to no-slip, deterministically.

## Three state laws (automated in the scripts)

1. **Pair state law (step-1 ddt)**: both members start at t=0, timeIndex 0,
   from IDENTICAL checkpoint fields with NO `uniform/time` — the backward
   scheme takes the same Euler-degenerate first step on both. The scripts
   assert `uniform/time` presence symmetry.
2. **Both-or-neither, ALL fields**: no `*_0` old-time fields and no `phi`
   on EITHER member at t=0 — including `k_0`, `omega_0`, `nut_0` (the
   SST-SAS extension of the U/p law). `state_law_check` scans every `*_0`
   it finds on either side and fails on any asymmetry.
3. **Same-width law**: `OMP_NUM_THREADS` pinned (default 4) and the OpenMP
   banner compared across the pair logs in validation.

Failure signatures (strict0-recipe.md): growing impulse = phi-IC asymmetry;
decaying step-1 p impulse = timeIndex asymmetry; interior k/omega noise
before U/p = transported-state closure gap.

## Option table

### PIMPLE flags (system/fvSolution, pimpleFoamPrecise(1))

| name | default | meaning | when to change |
|---|---|---|---|
| `directSolver` | false | replace U/p solves with exact PETSc/MUMPS direct solves | true on BOTH pair members; false on the dump |
| `sourceGhostDirichlet` | false | pin band cells as Dirichlet rows inside the (reduced) direct solve | true on both pair members |
| `g3FluxReset` | false | reset band-internal face fluxes from pinned band velocities before every momentum assembly (variant-C closure; makes HbyA/rAU storage redundant) | true on both pair members |
| `sourceWallDist` | false | FROZEN WALL-DISTANCE remedy: load the source's meshWave y from the store (`yWall`/`yWallCells`) and impose it before the turbulence model constructs; effective-y symmetry is gated in validation | true on the SUBSET member (the re-run's native y is already the stored y) |
| `g3OnlyDump` | false | dump/read ONLY end-of-step converged ghost state at top-level `<time>/` dirs | true on dump AND subset |
| `g3Congruent` | false | source re-run: subset-identical assembly but reduced subset-size solves; exterior advanced iteratively, ROI re-imposed | true ONLY on the re-run member |
| `ghostPerIterationDir` | "" | path to the subset store's ghostCells dir | dump + re-run members (subset reads its own store implicitly) |
| `perIterationGhost` | false | subset reads `pimple_<N>/` per-iteration dirs instead of end-of-step state | leave false (g3OnlyDump pipeline) |
| `restoreNonSubset` | false | restore exterior cells after the MUMPS overwrite (re-run convention: reduced solve = post-processing, no feedback) | true everywhere in this recipe |
| `krylovDIC` / `krylovDILU` / `krylovGhostExtract` / `canonicalAssembly` | false | krylov-path experiments; the shipped recipe keeps them off | never here |
| `directFactorReuse` | true | bitwise (memcmp) matrix-identity gate reusing MUMPS factors between the two pressure correctors (9 -> 6 factorizations/step); no tolerance, both members take the same decision | false only to debug factor-reuse suspicion |
| `directSolverCensus` | false | per-call factor/solve census lines + first-factor RINFOG/INFOG stats (~10 lines/step) | true when auditing MUMPS behaviour |
| `pRefPoint` / `pRefValue` | — | pressure reference for the window (rim BCs fix no level) | subset member only; keep OFF the machine axis (rope core) — default here (0.054 0 0.172) |
| `nOuterCorrectors` / `nCorrectors` / `nNonOrthogonalCorrectors` | 3 / 2 / 1 | fixed PIMPLE iteration counts (residualControl REMOVED: deterministic counts) | never asymmetrically |
| `correctPhi` | no | pcorr solve on mesh change | keep no (static mesh) |

### Extraction FO keys (dump controlDict, from ../../windows/extraction-cylinder.dict)

| name | value here | meaning | when to change |
|---|---|---|---|
| `type` | resimExtract | the packaged extraction FO (needs `libs ("libresimFoam.so")` on non-linking solvers) | never |
| `cylinder` | ((0 0 0.075) (0 0 0.32) 0.08) | axis endpoints + radius of the extraction cylinder (extend feature; stored as cylinderPoint1/2+cylinderRadius in the metadata, parsed back by resimInit) | move the window (revalidate!) |
| `fields` | (U p k omega nut) | per-frame band+face fields; nut added to the tutorial set (its recompute stencil does not close at the band edge), k/omega are the SST-SAS prognostic pair | follow the turbulence model |
| `extractGhostCells` / `nGhostLayers` | true / 3 | ghost band store; 3 fully-constrained layers is the measured bit-exact floor | never below 3 for strict-0 |
| `extractWallDist` | true (default follows extractGhostCells) | one-time frozen wall-distance store `yWall`+`yWallCells` (source y at every window cell, 12 B/cell) — consumed by the subset's `sourceWallDist` | never off for SST-family strict-0 |
| `extractGradients` / `gradientFields` | true / (p k omega) | scalar d/dn face tables (mode-3 insurance; harmless here) | drop to slim the dump store |
| `extractVectorGradients` / `vectorGradientFields` | true / (U) | per-component dU_i/dn face tables | as above |
| `initialFields` | ( ) | FO-written window ICs — not needed in mode 1 (resimInit ghost mode extracts its own) | leave empty |
| `writeControl`/`writeInterval` | timeStep / 1 | every-step frames — mandatory for strict-0 | never |
| `timeStart` / `timeEnd` | dt / 1.0 | extraction window (whole run) | with the window length |

### resimInit flags (subset build)

| name | value here | meaning | when to change |
|---|---|---|---|
| `-sourceCase` | dump case | where the extraction ran | — |
| `-ghostCells` | on | recreate mesh with the ghost band; write ghostCellMap/sourceCellMap/cellZones | mode-1/2 always |
| `-nGhostLayers` | 3 | band depth (matches extraction) | never below 3 for strict-0 |
| `-initialFields` | (U p k omega nut) | subset ICs from the source start dir (exact fvMeshSubset values) | follow field set |
| `-overwrite` | on | overwrite an existing case | — |

### fvOptions (resimulation/fvOptions.komega — the SST-SAS extension)

| name | value here | meaning | when to change |
|---|---|---|---|
| `type` | scalarResimBandConstraint | band Dirichlet through fvOptions.constrain() | — |
| `fields` | (k) / (omega) | one option per transported field | follow the model |
| `dataDir` | "constant/boundaryData" | store root; the re-run member gets a shadow dir whose ghostCellMap holds SOURCE cell labels (see resimulation/run.sh) | — |
| `sponge` | false (default) | hard Dirichlet — bit-exact; sponge blending is a mode-2 feature | never in mode 1 |
| `allowTimeInterpolation` | absent (false) | exact-frame lookup only | never in mode 1 |
| `unitDiagDirichlet` | true | normalize the constrained rows (diag=1, source=value) after setValues. MEASURED requirement: fvMatrix::setValues keeps the row diagonal, so the solve returns (diag*v)/diag — a 1-ULP round trip through diagonals that DIFFER between pair members; omega amplified that to 9.2e-7 by step 3 without it | true on both pair members (mode-1 only) |

## Knobs

* `LONGER=N` — window = 3*N steps of dt=1.2e-4 (default N=1).
* `OMP_NUM_THREADS` — same width across the pair (default 4); MUMPS threads
  via OpenBLAS.
* `TSG_SOURCE_CASE`, `TSG_RIG` — see ../README.md.

## Cost (measured, serial+threads, ~2.7M source / 522k window)

See ../README.md for the measured runtime table.
