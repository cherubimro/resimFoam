# sqc-mode1-strict0 — bit-exact window replay (congruent pair)

Mode 1 replays the source trajectory **exactly**: at the final step the window
fields differ from the source by literally 0.0 in double precision, gated by
`resimCompare` (pair verdict *and* chain verdict with a raw-64-bit-word final
step).  Recipe references: `../../resim/mode1-ghost/strict0-recipe.md`,
`man pimpleFoamPrecise` (PIMPLE DICTIONARY FLAGS, FACTOR REUSE AND FAILURE
HANDLING, THREADING, PAIR STATE LAW).

## Pipeline (what Allrun does)

```
extraction/dump          DUMP member: pimpleFoamPrecise, iterative solvers,
                         resimExtract FO (3 band layers) + g3OnlyDump
                         per-step converged band frames -> the subset store
resimulation/subset      SUBSET member: resimInit band subset; exact MUMPS
                         direct solves; band pinned as Dirichlet rows;
                         g3FluxReset band-face flux closure
validation/rerun         congruent SOURCE RE-RUN member: g3Congruent reduced
                         subset-size MUMPS solves + iterative exterior + ROI
                         re-imposition; ghostCells cellZone written by
                         resimCompare -writeSourceZone; case-local store copy
validation/report.*      resimCompare pair (-zones) + chain verdicts
```

The window is the **whole run** (0 → 0.01 s, 100 steps at fixed
`deltaT 1e-4`): both pair members start from the identical fresh t=0 state,
which satisfies the pair state law by construction (see checklist).  The
window box `(0.15 -0.075 0.12)-(0.30 0.075 0.27)` is deliberately smaller
than the mode-2/3 box so the MUMPS factorizations stay laptop-sized; strict-0
is window-size independent.

A store-seeding pass (`pimpleFoamPrecise -postProcess -time 0`) runs before
the dump: the solver reads `<store>/sourceGhostCells` once at startup, and on
a fresh store the extraction FO has not executed yet.  The seeded time frames
and `extractionMetadata` are purged so the real dump regenerates them.

Run it:

```
COARSE=1 ./Allrun     # dx=0.003 smoke, minutes
./Allrun              # VERBATIM dx=0.001 (3.3M cells) — hours + tens of GB RAM
./Allclean
```

## The three state laws (checklist Allrun automates)

1. **Flux/phi-IC law** — both members must reconstruct `phi` from `U` at the
   window start, or neither: delete `phi` (and see law 2) from both start
   directories.  Signature of violation: **growing** impulse in the band
   difference.
2. **Step-1 ddt law (pair state law)** — with the `backward` ddt scheme the
   step-1 operator is selected from the absolute `timeIndex` read from
   `<t0>/uniform/time` (index < 2 degenerates to Euler).  Both members must
   carry the same time state: same `uniform/time` (or none), `*_0` old-time
   fields deleted on BOTH or NEITHER.  Signature of violation: **decaying**
   pressure impulse, ~8.1e-3 class at step 1, ~1e-5 plateau, band exactly 0.
3. **Same-width law (threading)** — the replay pair runs as single processes
   at the SAME `OMP_NUM_THREADS` with the same OpenBLAS; the Allrun compares
   the solver's `OpenMP width` banner across both logs and fails on mismatch.
   Multi-rank sources are incompatible with strict-0 by construction.

This testcase starts both members fresh at t=0 (no `uniform/time`, no `*_0`,
no `phi` anywhere), so laws 1-2 are satisfied trivially — and the script
still deletes/asserts them so the same Allrun stays correct if you move the
window start into the run (then also keep `<t0>/uniform/` on the re-run
member, as the recipe describes).

## Verdict gates

* Both replay logs reach `End`; endpoint dir `0.01` present in both members.
* Activation evidence (exact literals grepped in the logs):
  * dump: `Read sourceGhostCells`, `G3-only ghost dump`, ~100 band frames;
  * re-run: `g3-congruent momentum: iterative exterior + ROI re-imposed`,
    `Direct solver (MUMPS LU, g3-congruent) pressure`;
  * subset: `Direct solver mode: PETSc MUMPS`,
    `Direct solver (MUMPS LU) pressure`.
* `resimCompare -source validation/rerun -window resimulation/subset -zones`
  exit 0: `STRICT-0 VERDICT: PASS`, max|diff| = 0, **0/N values differing**
  for U, p, nut.
* `resimCompare -chain ... -dump extraction/dump` exit 0: per-written-step
  pair sweep + raw-bit final step; the `[noise]` line (window vs original
  dump run) is reported, never gated.

---

# Complete configuration reference (mode 1)

## 1. `resimExtract` function object (dump member controlDict)

The dump controlDict is generated from `../../windows/controlDict.Alltest` by
sed (endTime/window/box/outputDir/application).  Every key the FO reads:

| key | type | default | meaning | when to change |
|---|---|---|---|---|
| `type` | word | — | `resimExtract` | never |
| `libs` | list | — | `(resimFoam)` — loads the library | never |
| `box` | two points | REQUIRED | axis-aligned extraction window corners | move/resize the window; this testcase: `(0.15 -0.075 0.12)-(0.30 0.075 0.27)` |
| `outputDir` | fileName | REQUIRED | store/case dir the extraction writes (relative to the case) | here `../../resimulation/subset` so the store *is* the future subset case |
| `fields` | wordList | REQUIRED | rim-face tables + per-step cell-layers-band values | `(U p nut)` — the strict-0 minimal set for algebraic LES |
| `initialFields` | wordList | empty | volume IC snapshot (serial runs; written at the 3rd execute) | `(U p nut)`; resimInit re-extracts ICs from the source anyway |
| `extractGhostCells` | bool | false | write the cell-layers band store (`ghostCells/`) | **true** for modes 1-2 |
| `nGhostLayers` | label | 1 | band thickness in cell layers | **3** = measured strict-0 minimum for {U,p,nut}; 2 needs the 9-scalar store |
| `extractGradients` | bool | false | scalar normal-gradient tables (`gradp`) | mode-3 only; harmless here (inherited from the shared dict) |
| `gradientFields` | wordList | REQUIRED if above | scalars to write `grad<f>` for | `(p)` |
| `extractVectorGradients` | bool | false | per-component vector gradient tables (`gradU`) | mode-3 only |
| `vectorGradientFields` | wordList | REQUIRED if above | vectors to write `grad<f>` for | `(U)` |
| `extractFullGradientTensor` | bool | false | full 9-component grad(U) tensor tables | far-wake u'v' fidelity studies |
| `fullGradientTensorFields` | wordList | REQUIRED if above | fields for `fullGrad<f>` | with the above |
| `writeFormat` | word | binary | store stream format (`ascii` fatal-checked) | `ascii` only to debug; binary is the production/strict-0 setting |
| `writeCompression` | word | off | gzip store compression | `on` to trade CPU for disk |
| `encrypt` | bool | false | libsodium sealed-box store encryption (needs FOAM_USE_SODIUM build) | secure transport |
| `publicKey` | string | REQUIRED if encrypt | base64 32-byte public key | with `encrypt` |
| `timeStart` / `timeEnd` | scalar | run span | extraction window in time | here 0 → 0.01 (whole run) |
| `writeControl` / `writeInterval` | — | — | **do not thin the extraction** — all output happens in `execute()` every step; these gate only the (no-op) `write()` | leave `timeStep`/1 |

Behavioural notes (measured in code):
* The FO **force-sets `pRefPoint`/`pRefValue` (window centre, 0) in the live
  PIMPLE dict at construction** and warns if it overrides yours.  This
  testcase sets the same value `(0.225 0 0.195)` in all three member
  dictionaries so the pair stays reference-symmetric.
* Geometry files (`sourceGhostCells`, `cellCentres`,
  `ghostInteriorFaceCentres/Sf`, `oldInternalFaces/points`,
  `extractionMetadata`) are written at the **first execute**, i.e. after step
  1 — hence the seeding pass.
* Band frames `ghostCells/<time>/` carry the `fields` list at the band cells
  plus `phi` — the minimal store, sufficient for strict-0 with
  `g3FluxReset`; the solver-side dump can additionally write `HbyA`,
  `rAU`, `U_predicted` (`dumpAuxiliaryGhostFields`).

## 2. `pimpleFoamPrecise` PIMPLE dictionary — all flags

Spliced fragments: `extraction/pimple.dump`, `resimulation/pimple.subset`,
`validation/pimple.rerun` (this table is their documentation).  Roles:
D = dump member, S = subset, R = re-run.

| flag | type | default | meaning | this testcase |
|---|---|---|---|---|
| `nCorrectors` | label | (pimple) | pressure correctors per outer iteration | 2 on all members (recipe) |
| `nOuterCorrectors` | label | (pimple) | PIMPLE outer iterations | 3 on all members (recipe; with directSolver extra outers are redundant — the solver warns) |
| `pRefPoint` / `pRefValue` | point/scalar | — | pressure reference (rim BCs fix no level in the subset) | `(0.225 0 0.195)` / 0 on D,S,R = the window centre the FO enforces |
| `ghostPerIterationDir` | fileName | "" | path to the store's `ghostCells/`; enables band dump writing (source side) / locates the store (R) | D,R: `../../resimulation/subset/...`; S: `../subset/...` (self, evrika convention) |
| `g3OnlyDump` | bool | false | dump ONLY the converged end-of-step band state at top-level `<time>/` (no `pimple_<N>/` subdirs); both readers then consume the same fixed-point state | D true (writer), S true (reader convention) |
| `directSolver` | bool | false | replace iterative solves with exact PETSc/MUMPS direct solves | D false, S true, R true |
| `sourceGhostDirichlet` | bool | false | pin the sourceGhostCells as Dirichlet rows in the direct solve, band read from the store | S true, R true |
| `restoreNonSubset` | bool | false | restore exterior cells to pre-solve values after the MUMPS overwrite (re-run convention: reduced solve = post-processing, no feedback) | true on all members |
| `g3FluxReset` | bool | false | variant-C closure: reset band-internal face fluxes from the pinned band velocities before every momentum assembly — makes {U,p,nut}x3 layers sufficient without storing HbyA/rAU | S true, R true |
| `g3Congruent` | bool | false | re-run: branch-1 subset-identical assembly + solves swapped to reduced subset-size systems (factorization trees match bitwise); iterative exterior + ROI re-imposition | R true only |
| `g3SourceReduced` | bool | false | older variant of the above: only the pressure solve reduced | off (superseded by g3Congruent) |
| `perIterationGhost` | bool | false | subset reads `pimple_<N>/` per-outer-iteration band dirs instead of end-of-step state | false (g3OnlyDump flow) |
| `perIterationGhostInterval` | label | 1 | write/read every N-th step only (sparse store) | 1; >1 requires time interpolation |
| `ghostTimeInterpolation` | word | exact | `exact` = per-step overwrite; any other value enables 4-point Catmull-Rom (fallback linear) band interpolation between sparse dumps | exact (bit-exact path) |
| `useAuxiliaryGhostFields` | bool | true | read solver-dumped `HbyA`/`rAU`/`U_predicted` band files; silently skipped when absent | default (files present) |
| `dumpAuxiliaryGhostFields` | bool | true | dump side: also write `HbyA`/`rAU`/`U_predicted` (~2.4x store size) | default; set false + rely on g3FluxReset to trim the store (see recipe "minimal store") |
| `bitExactGhostOverwrite` | bool | true | gate the aux-field overwrite/dump paths for the bit-exact flow | default true |
| `adjustGhostFlux` | bool | false | rescale outflow OIF flux to zero net after interpolated band overwrite (mass fix for sparse stores) | false (exact store) |
| `ghostRAUFromInterior` | bool | false | heal single-layer band rAU from interior neighbours (mode-3-style single layer) | false (3 layers) |
| `ghostSponge` | bool | false | solver-side partial-Dirichlet band overwrite with distance-ramped weights (distinct from the fvOptions sponge) | false — any sponge breaks bit-exactness |
| `ghostSpongeThickness` | scalar | 0.010 | sponge ramp cap (m) | n/a here |
| `ghostSpongeProfile` | word | cubicHermite | ramp shape: `linear`, `cubicHermite`, `sinSq` | n/a |
| `ghostSpongeMinWeight` | scalar | 0.0 | weight floor; also the uniform weight for single-layer sponge | n/a |
| `ghostSingleLayerSponge` | bool | false | uniform weight for 1-layer bands | n/a |
| `directFactorReuse` | bool | true | reuse MUMPS factors when the candidate matrix is bitwise (memcmp) identical (2nd corrector): 9 → 6 factorizations/step, output unchanged by construction | default true |
| `directSolverCensus` | bool | false | print per-call `MUMPS[<tag>] factor+solve/reused factor` census lines (~10 lines/step) | off; enable when auditing reuse |
| `krylovGhostExtract` | bool | false | experimental manual-PCG band extraction path | false (recipe) |
| `krylovGhostInject` | bool | false | experimental Krylov replay/injection | false |
| `krylovDIC` | bool | false | DIC preconditioner in the manual Krylov path (p) | false |
| `krylovDILU` | bool | false | DILU preconditioner in the manual Krylov path (U) | false |
| `krylovGAMG` | bool | false | manual GAMG V-cycle in the Krylov path | false |
| `krylovTolerance` | scalar | 1e-06 | manual-Krylov absolute tolerance | n/a while krylov* false |
| `krylovRelTol` | scalar | 0 | manual-Krylov relative tolerance | n/a |
| `krylovMaxIter` | label | 20000 | manual-Krylov iteration cap | n/a |
| `canonicalAssembly` | bool | false | band-only matrix extraction with canonical diagonal/source computation | false (recipe) |
| `g3ProbeCell` | label | -1 | print p/U at one interior cell per PIMPLE phase (17 digits) — divergence localizer | set a cell id when hunting a first-diff |
| `g3ProbeGhost` | label | -1 | same for a band cell (p/Ux/HbyA/rAU) | debugging |
| `maxCo`, `rDeltaTSmoothingCoeff`, `rDeltaTDampingCoeff`, `maxDeltaT` | scalar | 0.8/0.02/1.0/GREAT | standard LTS keys (only with LTS ddt) | unused (fixed deltaT) |

Failure handling (from the man page): a failed direct solve (KSP diverged;
MUMPS INFOG(1) = -9/-19 out of workspace) is **fatal** by design — provide
RAM headroom; factor storage grows superlinearly with window size; under
memory pressure PETSc's silent workspace retry can perturb bit-exactness.

## 3. `resimInit` flags (subset build)

This testcase runs:
`resimInit -sourceCase ../../extraction/dump -ghostCells -nGhostLayers 3 -initialFields "(U p nut)" -overwrite`

| flag | argument | default | meaning | when to change |
|---|---|---|---|---|
| `-sourceCase` | dir | REQUIRED | source case the extraction ran in (config + meshes + ICs are pulled from it) | always |
| `-extractDir` | dir | cwd | the store directory to convert into a case | run inside the store instead |
| `-overwrite` | — | off | overwrite existing files | always in scripts |
| `-initialFields` | wordList | boundaryData fields | volume ICs extracted from the source at the derived start time | `"(U p nut)"` |
| `-ghostCells` | — | off | cell-layers-band subset: recreate the subset mesh with the band, write `ghostCells` cellZone + `ghostCellMap`/`sourceCellMap` | **required for modes 1-2**; incompatible with `-mode3BC` |
| `-nGhostLayers` | N | metadata (else 1) | band thickness | 3 (strict-0 minimum) |
| `-mode3BC` | — | off | write the production mode-3 rim BCs | not in mode 1 |
| `-lInf` | scalar | — | mode-3 advective relaxation length (REQUIRED with `-mode3BC`) | n/a here |
| `-preciseBC` | — | off | HbyA-based rim velocity + resimPressure (needs an HbyA extraction) | alternative face-mode pipeline |
| `-inletOutletBC` | — | off | resimInletOutlet U rim + zeroGradient scalars | face-mode alternative, no gradient tables needed |
| `-outletDirection` | vector | — | split the rim into `oldInternalFaces` + an outlet patch (pressure relief) | face modes only |
| `-outletFraction` | scalar | 0.1 | outlet fraction of the box extent | with `-outletDirection` |
| `-correctMassFlux` | — | off | least-squares rim mass-flux correction of the U tables | face modes with imbalance |
| `-refineLevel` / `-coarsenLevel` | N | 0 | multiresolution subset mesh (BCs interpolate at runtime) | resolution studies; NOT strict-0 |
| `-case` | dir | cwd | standard OpenFOAM case override | rarely |

Post-`resimInit` re-asserts the Allrun performs (the "inherited flags" trap:
resimInit copies the dump's fvSolution, so the subset would inherit
`directSolver false` etc.): the whole PIMPLE block is replaced by
`resimulation/pimple.subset`; `startTime 0`, `timeFormat general` asserted;
`0.000000` start dir normalized to `0`.

## 4. What is *not* configurable here

The subset outer-rim BCs in band mode are plain `zeroGradient` written by
resimInit (the band, not the rim, carries the information), so mode 1 has no
resim* boundary-condition dictionary and no fvOptions — configuration lives
entirely in the extraction FO + the three PIMPLE fragments + resimInit flags.

## Reference smoke numbers (COARSE=1, measured)

Subset 8,216 cells (3,276 interior + 4,940 band), 100 steps: dump 124 s,
congruent re-run 114 s, subset 30 s, 269 s total.  Verdict:

```
U:   max|diff| = 0   differing 0/24648 values     (band 0/14820, interior 0/9828)
p:   max|diff| = 0   differing 0/8216  values
nut: max|diff| = 0   differing 0/8216  values
[pair][bit] @ 0.01: 0 words differing on U, p, nut
[noise] window vs dump @ 0.01: max|dU|=4.6e-12  max|dp|=1.3e-11   (informational)
CHAIN VERDICT: PASS
```

The `[noise]` line is the expected solver-noise gap between the dump-writing
flow (full-mesh iterative) and the congruent pair flow (reduced/direct) — it
is reported, never gated.

## Failure signatures (from strict0-recipe.md)

| symptom | law violated | fix |
|---|---|---|
| growing band impulse over steps | phi-IC law | delete `phi` from both start dirs (or neither) |
| decaying p impulse ~8.1e-3 at step 1, ~1e-5 plateau, band exactly 0 | step-1 ddt law | mirror `uniform/time` + `*_0` symmetry across the pair |
| nonzero diffs everywhere from step 1 | width law / different binaries | same `OMP_NUM_THREADS`, same OpenBLAS, single rank each |
| fatal MUMPS INFOG(1)=-9/-19 | RAM | more memory / smaller window / one member per node |
