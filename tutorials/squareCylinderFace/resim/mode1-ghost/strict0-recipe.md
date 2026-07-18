# mode-1: strict-0 (bit-exact) window re-simulation

Mode-1 replays the source trajectory exactly: the re-simulated window is
**bit-identical** to the source run (max |diff| = 0.0 in double precision).
It uses the `pimpleFoamPrecise` solver (built by the top-level `Allwmake`;
needs PETSc — set `PETSC_DIR`/`PETSC_ARCH` if not at the defaults in
`applications/pimpleFoamPrecise/Make/options`).

## Minimal store (measured law)

**{U, p, nut} × 3 pinned ghost layers** is the minimal bit-exact store for
algebraic LES, together with the band-face flux convention (`g3FluxReset`).
A stored field is redundant iff its recomputation stencil closes within the
pinned layers:

| pinned layers \ scalars | 4 (U,p) | 5 (+nut) | 6 (+rAU) | 9 (+HbyA) |
|---|---|---|---|---|
| 2 | — | 8.4e-8 | 8.4e-8 | **0** |
| 3 | 2.1e-13 | **0** | **0** | **0** |

The 4-scalar/3-layer variant is "practically exact" (2e-13, decaying, −20% bytes).
Transported-variable models (k-omega SST-SAS) additionally carry the
transported fields.

## Parallel model (threads, not ranks)

Strict-0 parallelism comes from OpenMP threads only: the dump run executes
on a single rank (any `OMP_NUM_THREADS`), and the replay pair runs as single
processes at the SAME thread count with the same OpenMP/OpenBLAS library
(threads act inside MUMPS via OpenBLAS; `ICNTL(13)=1` is set by the solver
for operation-order stability). Verified: pair bit-exact 0.0 at T=2 and T=4,
dump byte-deterministic at fixed width. Multi-rank sources are incompatible
with strict-0 by construction.

## Pipeline (congruent pair)

1. **Dump run** (source case, iterative solvers) — writes per-step converged
   band frames + maps into the subset store. `system/fvSolution` PIMPLE:

   ```
   nCorrectors 2;  nOuterCorrectors 3;
   g3OnlyDump true;
   ghostPerIterationDir "../<subset>/constant/boundaryData/ghostCells";
   krylovGhostExtract false;  krylovDIC false;  krylovDILU false;
   canonicalAssembly false;   restoreNonSubset true;
   directSolver false;        sourceGhostDirichlet false;
   ```

   The source controlDict carries the `resimExtract` FO with
   `extractGhostCells true; nGhostLayers 3;` (faces, geometry, maps,
   initial fields).

2. **Subset build**: `cd <subset> && resimInit -sourceCase ../<source> -ghostCells -nGhostLayers 3 -overwrite`
   * Trap: subset `startTime` must equal source IC time = one deltaT before
     the first ghost frame; fix `startTime` by hand if the store metadata is
     incomplete, and keep `timeFormat general;` (a `fixed` format breaks
     ghost-frame directory lookups).

3. **Congruent pair** — run both serially with `pimpleFoamPrecise`:

   *Pair state law (first-step ddt symmetry).* With a `backward` ddt scheme
   OpenFOAM selects the first-step operator from the ABSOLUTE time index
   (`backwardDdtScheme::deltaT0_()`: `timeIndex() < 2` → Euler-degenerate
   step; `Time::setTime()` reads `index`/`deltaT`/`deltaT0` from
   `<t0>/uniform/time`). `resimInit` mirrors the source's
   `<t0>/uniform/time` into the window so the subset restarts at the
   source's time index. Prepare the source re-run member as a natural
   restart of the source at the window start and make its field history
   congruent with the subset's: keep `<t0>/uniform/`, delete `<t0>/*_0`
   and `<t0>/phi` (both members then reconstruct `phi` from `U` and start
   with old-time == current). An index-asymmetric pair (subset without
   `uniform/time` vs a restart carrying it) integrates DIFFERENT step-1
   systems and fails strict-0 with a macroscopic decaying pressure
   impulse (measured: max |dp| = 8.1e-3 at step 1 on this tutorial).

   *Subset* PIMPLE (add `pRefPoint`/`pRefValue` — rim BCs do not fix a level):
   ```
   nCorrectors 2;  nOuterCorrectors 3;
   pRefPoint (<quiet point>);  pRefValue 0;
   g3OnlyDump true;
   krylovDIC false;  krylovDILU false;  canonicalAssembly false;
   directSolver true;  restoreNonSubset true;
   sourceGhostDirichlet true;  g3FluxReset true;
   ```

   *Source re-run* PIMPLE (reduced same-size direct solves + iterative
   exterior + ROI re-imposition; reads the same store):
   ```
   nCorrectors 2;  nOuterCorrectors 3;
   ghostPerIterationDir "../<subset>/constant/boundaryData/ghostCells";
   krylovGhostExtract false;  krylovDIC false;  krylovDILU false;
   canonicalAssembly false;  directSolver true;  restoreNonSubset true;
   sourceGhostDirichlet true;  g3FluxReset true;
   perIterationGhost false;  g3Congruent true;
   ```
   The source re-run needs the `ghostCells` cellZone in its own
   `constant/polyMesh/cellZones` (labels = the store's `sourceGhostCells`).

4. **Verdict**: compare subset fields vs source fields restricted through the
   store's `sourceCellMap` at the final time; expect max |diff| = 0.0.

Trim the store to the 5-scalar minimum by moving `HbyA`, `rAU`, `phi` out of
each `ghostCells/<time>/` frame; keep the geometry/map files untouched.
