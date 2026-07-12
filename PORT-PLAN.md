# PORT-PLAN: old-lineage parallel execution model -> G3 strict-0 flow

Branch `g3-parallel-port` (worktree of resimFoam, branched from main @ 574d827).
Date: 2026-07-12.

## 0. The law (scope correction, recorded verbatim)

> "dump on one rank only; replay single process, same OpenMP thread count, same
> OpenMP/OpenBLAS library -- multi-rank sources are incompatible with strict-0 by
> construction."

Parallelism for strict-0 comes from OpenMP THREADS inside a single process, not
MPI ranks. A multi-rank source has per-cell operation order different from any
single-process replay (processor-patch face contributions accumulate into cell
sums in a different order than the serial interleaving; OpenFOAM ldu explicit
ops and negSumDiag are face-order-dependent), so multi-rank dumps are out of
scope for strict-0 by construction (mode-2/3 territory). No multi-rank dump
gather is built here. This is consistent with the old lineage itself: bit-exact
claims were always "source rank-0-owned MUMPS + same-OMP-width single-process
replay" (see recon, section 6).

## 1. Where the G3 dump writes live today (and what they assume)

All in `applications/pimpleFoamPrecise/` of this worktree:

- `pimpleFoamPrecise.C:772-791` -- `perIterationGhost` / `ghostPerIterationDir`
  config read. Gate at `:782-787`: the dump path is active for the source
  (`!useGhostCells`) and for `g3SourceReduced`/`g3Congruent` re-runs.
- `pimpleFoamPrecise.C:793-829` -- reads `sourceGhostCells` from the store dir;
  `:830-1251` computes it from the extraction-FO box + nGhostLayers when absent
  and writes `sourceGhostCells` + `sourceCellMap` (`:1191-1233`, master-only,
  `sortedToc()` => ascending source-cell canonical order).
- `pimpleFoamPrecise.C:1323-1396` -- `gatherGhostScalar`/`gatherGhostVector`
  lambdas: single-rank path is a direct canonical-order extraction loop
  (`result[i] = field[sourceGhostCells[i]]`).
- `pimpleFoamPrecise.C:1417-1424` -- `g3OnlyDump` flag: converged end-of-step
  band frame only, written at `pimple.finalIter()`.
- `pimpleFoamPrecise.C:3676-3904` -- THE dump writer: gathers U, p, HbyA_stored,
  rAU_stored, nut on the band and writes binary frame files into
  `ghostPerIterationDir/<time>/` (g3OnlyDump) via OFstream BINARY.
  - `:3715-3778` and `:3866-3902` -- the `serialGhostRef` load/save crutch from
    the old MPI-validation era (parallel run loads serial reference bytes). It
    assumed a serial twin run; it is retired for g3OnlyDump in this port (the
    single-rank dump IS the reference).
- `g3SourceBandOverwrite.H` (all 68 lines) -- the g3-congruent re-run's band
  mirror: reads `<time>/{U,p}` from the store and pins band cells before every
  assembly; `pimpleFoamPrecise.C:3106,3312` include sites; `:1837,3522`
  (`g3SrcPrevDir`) firstIter uses the previous step's frame.
- `overwriteGhostCells.H` -- the subset's read path (U gated on
  `bitExactGhostOverwrite` (`pimpleFoamPrecise.C:149-150`, default true), p
  always; sponge-blended assignment loops; `ghostDataIndex` identity in serial).
- The extraction FO `src/resimFoam/extraction/resimExtract/resimExtract.C`
  also writes the store's maps and frames: `writeGhostData()` `:2040-2255`
  writes `cellCentres`, `sourceGhostCells` (serial: `uniqueGhostCells_`,
  already `sortedToc()` @ `:260`), per-time `{U,p,HbyA,rAU,nut}`, `phi` at
  ghost-interior faces, `ghostInteriorFaceCentres/Sf`; plus
  `sourceCellCentres.bin`/`sourceCellVolumes.bin` consumed by
  `resimInit.C:2450,2462` and `pimpleFoamPrecise.C:434-435`.
- `pimpleFoamPrecise.C:2556-2700` -- reduced-system face-geometry save/load
  (`serialReducedFaceGeom.bin`): single-process path saves; the parallel load
  branch is dead under the law.
- Serial assumptions that REMAIN by design: everything above runs single-rank;
  the `Pstream::parRun()` branches (`:487-526`, `:678-756`, `:965-1177`,
  `:1259-1319`) stay in the tree but are not exercised by the ported model.

## 2. Old-lineage recon (files/lines, read-only repos)

Repos: `openfoam-spaceTimeWindow` (OLD-A), `openfoam-spaceTimeWindow-precise`
(OLD-B), both under `.../OpenFoam/openfoam/run/`.

1. OpenMP usage: NO `#pragma omp`, no `omp_get_*`, no `-fopenmp` in any source
   or Make/options of either repo. OpenMP enters purely at runtime via
   `OMP_NUM_THREADS` throttling the OpenBLAS pool that MUMPS calls into.
   Evidence: launch strings in OLD-B
   `src/.../spaceTimeWindowConstrainMUMPS.C:725,729,748,764,799,804`
   (emits `OMP_NUM_THREADS=<ompRank0>` for rank 0, `=1` for others); scripts
   `EVRIKA/AllrunAsymmetricOMP:120,169-180` (heterogeneous
   `mpirun -np 1 -x OMP_NUM_THREADS=$OMP_RANK0 --bind-to none ... : -np N-1 -x
   OMP_NUM_THREADS=$OMP_OTHER`, replay `OMP_NUM_THREADS=$OMP_RANK0`,
   comment "must use same OMP as rank 0 for MUMPS bitwise match");
   `test/sqc-sides-mode1-bctest/source/launch-mode1.sh:7-11`;
   `checkOMP/Allrun:12,19` (source and replay both `OMP_NUM_THREADS=4`);
   `evrika-g3-3L/run-3L.sh:15-16` (`OMP_NUM_THREADS=1` serial G3 legs).
2. Rank-0 extraction of that era:
   - OLD-B `src/spaceTimeWindow/fvOptions/corrections/extractGhostDataOnCorrect/
     extractGhostDataOnCorrect.C:268-329` -- `buildGhostSortPermutationIfNeeded()`:
     `cellProcAddressing` -> original serial cell id, `Pstream::gatherList`,
     master `ghostSortPermutation_ = sortedOrder(allOrig)` (ascending source
     cell); applied at `:501-573`.
   - OLD-B `src/pimpleFoamPrecise/pimpleFoamPrecise.C:1261-1396` -- the same
     `gatherGhostScalar/Vector` scatter-to-`sourceGhostCells`-index scheme that
     this worktree inherited verbatim (lines coincide).
3. MUMPS determinism: single ICNTL anywhere: `MatMumpsSetIcntl(F,13,1)` at
   OLD-B `src/pimpleFoamPrecise/directSolve.H:379` (+ 2 copies), i.e.
   ICNTL(13)=1 = no ScaLAPACK on the root front. No other ICNTL/CNTL set.
4. Current resimFoam mode-2 gather (reused pattern, not re-built):
   `resimExtract.C:2393-2415` (`globalIndex::gather` rank-ordered concat),
   `:321-368` (`ghostSortPermutation_` ascending-source-cell), applied
   `:2087-2247`.

## 3. The ported execution model

Chain on one machine, one binary set, same shared objects for every leg:

1. DUMP RUN (run1) -- single rank, `OMP_NUM_THREADS=T`. Iterative 2/3 flow of
   record (PCG/DIC + PBiCGStab/DILU, tol 1e-30 => fixed iteration count) with
   `g3OnlyDump true` + `ghostPerIterationDir`. Writes the store: one converged
   end-of-step band frame per step + maps, canonical ascending-source-cell
   order, all from the one rank.
2. resimInit (serial, unchanged) -- builds the subset case from run1.
3. CONGRUENT PAIR at the SAME `OMP_NUM_THREADS=T`, each single-process:
   - source re-run (run2): `g3Congruent` + `restoreNonSubset` + `g3FluxReset`,
     band pinned from the store, window solved by reduced MUMPS;
   - subset replay: `directSolver` + `sourceGhostDirichlet`(config) +
     `g3FluxReset`, same reduced MUMPS.
4. Compare: subset vs run2 through `sourceCellMap`.

Where threads act (to be re-verified with measurements during the stages):

- MUMPS numerical factorization + triangular solves, through the threaded BLAS:
  PETSc 3.24.3 `arch-linux-c-opt-sysopenblas` links
  `/usr/lib64/openblas-pthreads/libopenblas.so.0` (pthreads variant; thread
  count from `OPENBLAS_NUM_THREADS` > `GOTO_NUM_THREADS` > `OMP_NUM_THREADS`).
  MUMPS was built by PETSc WITHOUT `--with-openmp` (see
  `$PETSC_DIR/$PETSC_ARCH/lib/petsc/conf/reconfigure-*.py`), so MUMPS's own
  OpenMP tree parallelism is compiled out: threading enters ONLY through
  OpenBLAS kernels inside the fronts. This is the cleanest determinism story:
  no dynamic OpenMP scheduling inside MUMPS, deterministic static BLAS
  partitioning at fixed thread count.
- New `#pragma omp parallel for schedule(static)` on bit-safe per-element loops
  in OUR code (pure copies / per-element arithmetic, no cross-element
  accumulation, hence byte-identical at ANY width by construction): the dump
  gather loops, band overwrite loops, extract-FO collection loops (exact list
  in section 4, stage A).
- Explicitly NOT threaded: OpenFOAM lduMatrix kernels (Amul, preconditioners,
  fvc/fvm assembly) -- FP accumulation order is the strict-0 substrate and the
  core library is out of scope. The iterative dump run therefore gets little
  wall-time benefit from T; that is accepted and documented. The pair's MUMPS
  legs are where T does real work.

MUMPS ordering discipline: `ICNTL(13)=1` is currently set only on the
multi-rank path (`directSolve.H:368-380`); the pair actually runs the
`commSize_==1` path (`directSolve.H:152-278`, selected by the default
`PETSC_COMM_SELF` comm at `pimpleFoamPrecise.C:1779-1782,1885-1888`) which sets
NO ICNTLs. Port: set ICNTL(13)=1 on the serial path too (same
`PCFactorSetUpMatSolverType` + `MatMumpsSetIcntl` pattern). At one rank the
ScaLAPACK root is inert anyway, so this cannot change the serial baseline; it
pins the discipline the law names. `directSolve_serial.H` is not included by
the solver (`pimpleFoamPrecise.C:109` includes `directSolve.H` only) -- dead
file, left untouched.

Environment fingerprint recorded with every acceptance result: `ldd` of
`pimpleFoamPrecise` (libopenblas.so.0 -> openblas-pthreads, libgomp, libpetsc),
`OMP_NUM_THREADS`, host. PETSc/MUMPS compiled `-O3 -march=native` => same-machine
precondition, as in the old lineage.

## 4. Stages and acceptance ladder

Rig: fresh copy of `.../openfoam-spaceTimeWindow-precise/evrika-g3-3L`
(115k cells, 30 steps, deltaT 1e-4) into `<worktree>/_camp/<campaign>/`;
originals never mutated. Case-dict adaptations for resimFoam naming only:
FO `spaceTimeWindowExtract`->`resimExtract`, `libs (spaceTimeWindow)`->
`(resimFoam)`, `spaceTimeWindowInitCase`->`resimInit`. Binaries from this
worktree into `FOAM_USER_LIBBIN/APPBIN = <worktree>/_bin/{lib,bin}`.

- BASELINE (pre-stage): serial (T=1) full chain must reproduce the known
  strict-0 PASS with freshly built binaries (per-step p_max=U_max=0.0).
- STAGE A (threaded dump run): single-rank run1 at `OMP_NUM_THREADS=T`.
  - Work: `-fopenmp` in Make/options (solver + lib); safe static pragmas on
    (exact list, all pure per-element):
    `pimpleFoamPrecise.C` gatherGhost serial extraction loops (:1327-1331,
    :1365-1369); `overwriteGhostCells.H` U/p apply loops; `g3SourceBandOverwrite.H`
    apply loops; `resimExtract.C` writeGhostData collection loops (:2072-2075,
    :2128-2131, :2158-2161) and permutation applications; startup banner
    printing `omp_get_max_threads()`; retire serialGhostRef save/load for
    g3OnlyDump.
  - Acceptance: at fixed T in {2,4}: two repeated dump runs BYTE-IDENTICAL
    (store dir + run1 time dirs; `diff -r`, logs excluded). Cross-T
    differences allowed by the law (with pure-copy pragmas and an idle-BLAS
    iterative path, cross-T identity is in fact expected -- will be measured
    and reported either way, not claimed).
- STAGE B (threaded replay pair): store from a fixed dump run; pair at T=2 and
  T=4 (both members same T, same binary).
  - Work: ICNTL(13)=1 on the serial DirectSolver path; factor/solve wall-time
    instrumentation (log-only) to prove MUMPS threads.
  - Acceptance at each T in {2,4}:
    (i) pair strict-0: per-step max|p_src-p_sub| = max|U_src-U_sub| = 0.0
        over all 30 steps (compare.py semantics, exact 0.0);
    (ii) chain check at the final step, bit-level (uint64 view, not just
        |diff|=0): subset final {U,p} vs the source-side written interior
        through `sourceCellMap`. Two numbers reported:
        (ii-a) vs run2 (the congruent source re-run) -- REQUIRED 0.0/bit-equal;
        (ii-b) vs run1 (the dump-writing flow of record) -- MEASURED and
        reported. Architectural note, stated up front: G3 solves the window
        interior of run1 with full-mesh iterative PCG (global inner products
        couple exterior roundoff into every iterate) and the pair with reduced
        MUMPS; the two agree to solver-noise, not bitwise. The established G3
        strict-0 law ("the pair compares subset vs source-rerun; the exterior
        exists only for legitimacy") is (ii-a). If (ii-b)=0 is intended as a
        hard gate, it is a blocker by construction -- the measured gap and the
        exact mechanism (run1 window rows solved by lduMatrix PCG,
        `run1/system/fvSolution`, vs `DirectSolver` reduced MUMPS,
        `pimpleFoamPrecise.C:2743-2746`) get recorded under section 6.
    (iii) repeated replay at fixed T byte-identical (both members, `diff -r`
        on time dirs, run twice).
    Plus: MUMPS threading evidence (factor wall time at T=1/2/4).
- STAGE C (full chain, end-to-end, per T): fresh rig copy per T in {2,4}:
  dump at T -> resimInit -> pair at same T -> (i)+(ii)+(iii) all green at that
  T, documented with numbers in the commit message.

## 5. Risks

1. OpenBLAS-pthreads might ignore `OMP_NUM_THREADS` (precedence quirk) -> T
   would not throttle MUMPS BLAS. Mitigation: measure factor time at T=1/2/4;
   if flat, set `OPENBLAS_NUM_THREADS=$T` alongside and re-measure (interface
   note added to scripts + report).
2. Threaded-BLAS nondeterminism run-to-run at fixed T (e.g. size-heuristic
   thread reduction, unaligned partial sums). OpenBLAS GEMM/TRSM partitioning
   is static at fixed width, so repeats should be byte-identical; acceptance
   (iii) tests exactly this. If repeats differ: bisect by pinning
   `OPENBLAS_NUM_THREADS=1` with T>1 in our pragmas only (isolates BLAS vs
   pragma effect), document the exact op under blockers.
3. Width-dependence of the PAIR result (T=2 differs from T=1 trajectories):
   expected and allowed -- both members at the same T see identical matrices
   and identical MUMPS FP sequences, so (i) holds per width; no cross-width
   claims are made.
4. The pragmas touching a bit-sensitive loop by mistake: guarded by choosing
   only pure element-wise loops + the stage A/B byte-compare acceptance; any
   slip shows up as a byte diff at T=2 repeat or vs T=1.
5. `bitExactGhostOverwrite` default-true path needs `U` frames in the store;
   the FO writes frames too (same values for U/p/nut) after the solver dump
   each step -- writer overlap is benign-but-audited during stage A (byte
   determinism covers it either way).
6. Runtime: full chain ~13 min serial; A+B+C with repeats at 2 widths ~2-3 h.
   Disk: ~1.5 GB per campaign copy, kept under `<worktree>/_camp` (excluded
   from git via `.git/info/exclude`).

## 6. Blockers

(To be filled only if a stage cannot reach bit-identity; exact file/op.)

- Pre-registered architectural note for stage B (ii-b): subset-vs-run1
  bit-equality is excluded by the G3 two-run design (iterative full-mesh flow
  of record vs reduced-MUMPS congruent pair). Measured gap to be recorded.

## 7. Results — stage A (threaded single-rank dump run)

Rig: fresh EVRIKA-3L copies under `_camp/` (115k source cells, 30 steps,
28432-cell subset incl. 3-layer band). Binaries: this tree @ stage-A code.
Environment fingerprint: gcc 7.5.0, `libgomp.so.1` (/usr/lib64),
`libopenblas_pthreads.so.0` (/usr/lib64, pthreads variant), `libpetsc.so.3.24`
(PETSc 3.24.3 arch-linux-c-opt-sysopenblas, MUMPS static, built w/o
--with-openmp), OpenFOAM v2512 build f573cdb91d-20260114, host
192.168.1.19 (linux 5.14.21-SP4 x86_64). Same shared objects for every leg
(one binary set), per the law.

- BASELINE (pre-change binaries, T=1): full chain STRICT-0 PASS, all 30
  steps p_max=U_max=0.0 (`_camp/base/log.campaign`).
- NO-REGRESSION at T=1 (new binaries vs baseline): run1 products, the G3
  store, and both pair members BYTE-IDENTICAL (`bytecmp base t1`:
  [run1][source][subset] all "BYTE-IDENTICAL"; `serialGhostRef` excluded —
  intentionally retired for g3OnlyDump). ICNTL(13)=1 on the single-process
  MUMPS path verified inert at T=1, as predicted.
- DETERMINISM at fixed width: two independent full campaigns per width:
  - T=2: `bytecmp t2-r1 t2-r2` => [run1] [source] [subset] BYTE-IDENTICAL.
  - T=4: `bytecmp t4-r1 t4-r2` => [run1] [source] [subset] BYTE-IDENTICAL.
  (run1 section covers all 30 written time dirs; subset section covers the
  G3 store: frames {U,p,HbyA,rAU,nut,phi} per step + maps sourceGhostCells/
  sourceCellMap/ghostCellMap/cellCentres/ghostInteriorFace*/…bin.)
- WIDTH-INVARIANCE of the dump (measured, stronger than required): run1
  written fields and the store are BYTE-IDENTICAL across T=1/T=2/T=4
  (`diff -rq t1/run1 t4-r1/run1` clean; store clean). Where threads act in
  the dump run: only the bit-safe per-element loops (gather lambdas in
  pimpleFoamPrecise.C, resimExtract writeGhostData collection loops) — no
  FP-order change by construction; the iterative flow of record calls no
  BLAS. OMP_NUM_THREADS therefore cannot and does not perturb the store.

## 8. Results — stage B (threaded single-process congruent pair)

Both pair members single-process at the same OMP_NUM_THREADS=T, reading the
byte-identical store (section 7 makes "fixed store" hold across campaigns).

- (i) pair strict-0, per step over all 30 steps, subset vs source-rerun
  through sourceCellMap: p_max = U_max = 0.0 exactly, at T=2 (t2-r1, t2-r2)
  and T=4 (t4-r1, t4-r2). Log: `_camp/*/log.chaincheck`.
- (ii-a) bit-level chain check at final step 0.003000 (uint64 word compare,
  catches ±0.0/NaN): p 0/28432 words differ, U 0/85296 words differ, at
  T=2 and T=4. REQUIRED gate: PASS.
- (ii-b) measured gap vs the dump-writing run1 at 0.003000 (NOT gated,
  architectural): p 16016/28432 words differ, max|dp|=3.367e-12,
  max|dU|=1.554e-12 (same picture at T=1/2/4). This is the G3 two-run
  design: run1's window interior comes from full-mesh PCG/PBiCGStab
  iterates (tol 1e-30 => noise-floor), the pair's from reduced MUMPS. Band
  cells agree bitwise (store pins them); interior differs at solver-noise.
  Bit-equality against run1 would require the flow of record itself to run
  congruent solves — out of scope, recorded under section 6's note.
- (iii) replay determinism: covered by the campaign-repeat byte-identity in
  section 7 ([source] and [subset] BYTE-IDENTICAL at fixed T, both widths).
- MUMPS actually threads (subset leg, 28432-row reduced systems, 180
  P-solves + 90+180 U-solves): ExecutionTime(CPU)/ClockTime =
  T=1: 124.4/125 s (ratio 1.0) — T=2: 226.5/114 s (2.0) — T=4: 476.2/121 s
  (3.9). OpenBLAS-pthreads engages OMP_NUM_THREADS threads as expected.
  MUMPS wall totals (P tag): 75.4 s (T1) -> 68.0 s (T2) -> 70.6 s (T4):
  threading is ACTIVE but does not scale past 2 threads at this front size
  (~10% wall win; honest number, no speedup claim beyond it).
- Cross-width (informational, allowed by the law): pair fields differ
  between T=1 and T=2 at max|dp|≈9.2e-15 (16015/28432 p words @0.003000),
  non-accumulating (8.9e-15 @step 1). Within a width: exact 0.0. This is
  the measured demonstration of the same-width precondition.

## 9. Results — stage C (combined chain, per width)

Each campaign is the full ported chain end-to-end (single-rank threaded dump
-> resimInit -> same-width threaded pair -> compare):

| campaign | T | dump determinism | store vs T=1  | (i) strict-0  | (ii-a) bit | verdict |
|----------|---|------------------|---------------|---------------|------------|---------|
| base     | 1 | (pre-change ref) | ==            | 0.0 all steps | 0 words    | PASS |
| t1       | 1 | == baseline      | ==            | 0.0 all steps | 0 words    | PASS |
| t2-r1/r2 | 2 | byte-identical   | byte-identical| 0.0 all steps | 0 words    | PASS |
| t4-r1/r2 | 4 | byte-identical   | byte-identical| 0.0 all steps | 0 words    | PASS |

No blockers were hit at any stage; section 6 carries only the pre-registered
(ii-b) architectural note with its measured magnitude (3.367e-12).
