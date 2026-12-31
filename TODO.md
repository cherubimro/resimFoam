# TODO

## Status on 2026-11-30 (resimFoam 1.2)

Closed since the sections below were written (details in `CHANGELOG.md`):

- **Coverage** is measured (gcov/lcov, all shipped tests and validators;
  measured once with an external setup; the method is not yet part of the repository):
  51.4 % of the lines, 29.1 % of the branches, 51.2 % of the functions. Every
  tool and library is reached except the encryption in the measured build
  (built without `FOAM_USE_SODIUM`; `tests/validate-crypto.sh` and the example
  `encryptedStore` run it in a libsodium build) and the three test tools
  `resimCoarsenMesh`, `resimRecipeTest`, `resimRimFaceCheck`.
- **Tests** are in `tests/`: the validators of the recipes, the codecs (with
  unit tests of the codec core), the window tools, the opt-in libraries and the
  encryption, and the test cases `corotWindowRefined` and `multiMotionWindow`.
- **Examples**, one feature each, are in `tutorials/examples` (12; all passed). They cover the two items left open below: the encryption round
  trip (`encryptedStore`) and the coarsened (area-weighted) replay
  (`windowResolution`).
- **Prose** for the encryption and for the change of resolution: the user
  manual (sections "Store encryption" and "Changing resolution") and the
  examples' READMEs.

Still open:

- the 12 s statistical validation is the one of the 1.1 article (section
  "Validation gap" below predates it); 1.2 reproduces 1.1 bit for bit under
  `-legacy`, so it holds for that path, and variant C was checked on the
  article's window on 2026-11-21 (the statistics nearly unchanged). The 12 s
  campaign with the three mode-3 rules ran on the cluster on 2026-12-08/09
  (article window 22.0401-34.0401, 2.57 M-cell source, 24 ranks per replay;
  internal faces 3 realizations, variant C 3, the 1.1 rule 2; rule of
  `anal-s4.py`: 3 standard errors and 0.5 points). Internal faces against
  the 1.1 rule: better on 16 metrics, worse on 4 (peak shear stress at
  x/H 2 and 4, streamwise fluctuation at x/H 2.5 and 4), the centreline and
  the inlet pressure much closer to the source. Internal faces against
  variant C: C is closer on 7 metrics (mostly the velocity fluctuations),
  internal faces on 2 (the pressure fluctuation near the inlet); over the
  whole window C stays a little closer for velocity (rms 0.28 against 0.38 %
  of U_inf for the mean velocity), the same for pressure. Decided
  (2026-12-09): variant C stays the default of `resimInit -mode3BC`, the
  internal-face rule stays an option (`-mode3InternalFaceBC`), as the code
  already does;
- no CI: `tests/Alltest -full` runs every test and validator with one
  command (2026-12-01: 13 of 13 jobs pass), but nothing runs it on a push;
- the reproducible environment (first section below): the 1.2 `.sif` is
  built and passes `tests/Alltest -full` 13 of 13 inside (2026-12-04, see
  `container/README.md`); the Spack route too (2026-12-05: Spack 1.2.2,
  `tests/Alltest -full` 13 of 13, see `spack/README.md`); the Docker image
  too (2026-12-05, built with Podman, 13 of 13, two defects of the
  `Dockerfile` fixed, see `container/README.md`);
- the known limits at the end of `CHANGELOG.md`.


## Reproducible build/run environment: Spack and/or Apptainer

Date raised: 2026-07-20.

### Why this is not just packaging

PORT-PLAN.md records the strict-0 law as:

> "dump on one rank only; replay single process, same OpenMP thread count, same
> OpenMP/OpenBLAS library -- multi-rank sources are incompatible with strict-0 by
> construction."

"Same OpenMP/OpenBLAS library" makes the environment part of the correctness
contract, not a convenience. A dump and its replay must share a BLAS, and today
nothing enforces or even records which one was used. `Allwmake` checks that a
usable BLAS is present; it cannot check that it is the *same* one a store was
produced with.

This is not hypothetical. Over 2026-07-20 the PETSc under this repo went
netlib reference -> distro OpenBLAS 0.3.13 (pthreads) -> downloaded OpenBLAS
0.3.28 (USE_OPENMP=1). Any strict-0 comparison spanning that change is invalid
by the law above, and nothing in the tree would have flagged it.

Second, weaker motivation: portability. The build is verified on exactly one
configuration, openSUSE Leap 15.6 with gcc 7.5.0 (2019). Modern distros ship
gcc 13-15, and the C++ has never been compiled by one.

### Options

**Spack** — builds the whole stack (OpenFOAM, PETSc, MUMPS, ScaLAPACK,
OpenBLAS, MPI) from a spec with an explicit compiler, so the toolchain is
declared rather than inherited from the distro. A concretized `spack.lock`
pins exact versions and variants, which is the thing the strict-0 law actually
needs: a store could then record the lock hash it was produced under, and a
replay could refuse a mismatch. Costs a long first build and a dependency on
Spack packaging keeping up with OpenFOAM 2512.

**EasyBuild** — the same job as Spack, organised around toolchains rather than
specs, and the more common choice at European academic and EuroHPC sites. Its
`foss` toolchain is a versioned bundle of GCC + OpenMPI + OpenBLAS + ScaLAPACK,
which is very nearly the exact set this solver's reproducibility depends on:
naming `foss/<year><letter>` pins the compiler, the MPI and the BLAS together
as one identity. Easyconfigs land a module in a site's existing Lmod hierarchy.

TRIED IT (2026-07-22, EasyBuild 5.3.1) and hit a hard wall.  `PETSc-3.22.5-foss-
2023b.eb` exists (essentially our 3.22.4), and OpenFOAM tops at v2506 (external,
like Spack).  But two things make it materially more rigid than Spack here:

  - The stock PETSc easyconfig builds the WHOLE `foss` toolchain from source --
    `eb -D --robot` resolves **96 packages including GCC 13.2 itself**, a
    ~5-10 h build.  Spack, by contrast, took system compilers/MPI/build-tools as
    externals and built ~4 packages in ~40 min.  EasyBuild's `foss` is
    deliberately from-source; there is no clean "use the system compiler" mode.
  - The SYSTEM-toolchain shortcut (skip foss, build only PETSc build C via
    configopts, the way Spack did) does NOT work with the stock `EB_PETSc`
    easyblock: it is welded to a real toolchain.  It reads `os.getenv('CXXFLAGS')`
    (None under SYSTEM -> `TypeError: None + str` at petsc.py:183) and
    `self.toolchain.options['debug']` (SYSTEM allows only `rpath`, so feeding
    those options is rejected).  Making it work needs the full `foss` build or a
    custom easyblock subclass overriding `configure_step`.

Conclusion: EasyBuild can produce build C, but only via the full `foss`
toolchain (hours) or custom easyblock work.  Worth it only if a target site
mandates EasyBuild/Lmod; otherwise the container and the verified Spack route
already cover HPC.  The earlier worry about the toolchain supplying OpenBLAS is
moot given build C wants pthreads OpenBLAS + sequential MUMPS specifically,
which the stock foss easyconfig does not provide without customization anyway.

**Apptainer** — ships one immutable image, so the replay environment is
bit-identical by construction rather than by convention, and it is the
container runtime HPC sites actually allow (rootless, no daemon). Weaker at
*expressing* the build; it freezes whatever went in, correct or not.

**Docker** — the same immutable-image idea as Apptainer, and already half in
use here: `container/resimFoam.def` builds `From: docker://opencfd/openfoam-dev
:2512`, so the base is a Docker image and the `%post`/`%files`/`%environment`
sections map almost line-for-line to a `Dockerfile` (`RUN` / `COPY` / `ENV`).
Where it differs is deployment: Docker needs a root daemon, which HPC compute
nodes do not allow, so it is a local-dev / CI / cloud tool, not the thing that
runs on the cluster. The clean division of labour is a Dockerfile as the
authored recipe (good for CI and Docker Hub), converted to a `.sif` for the
cluster with `apptainer build resimFoam.sif docker-daemon://resimfoam:tag` (or
straight from a registry) — no second recipe to maintain. A Dockerfile mirror
of the `.def` is the concrete TODO; the build-C recipe (sequential MUMPS +
pthreads OpenBLAS, the two-knob threading) is identical in both.

**Combining** is the natural end state: a builder (Spack or EasyBuild) declares
and builds the stack, an image (Apptainer for the cluster, Docker for CI/cloud)
freezes the result into the artifact that gets distributed and cited. The lock
file or easyconfig gives provenance, the image gives reproducibility. Spack and
EasyBuild are alternatives to each other; Apptainer and Docker are alternatives
to each other (and convert between themselves); picking within each pair is
mostly a question of what the target sites already run.

### OpenFOAM lineage: pick deliberately, because the names collide

Three separate lineages ship under the name OpenFOAM, and any packaging work
has to name one:

| lineage | versioning | notes |
|---|---|---|
| ESI / OpenCFD, openfoam.com | `v2506`, `v2512` | **what this repo targets** |
| Foundation, openfoam.org | `11`, `12`, `13` | different release line and APIs |
| foam-extend | `4.1`, `5.0` | community fork off the old 1.6-ext lineage |

They are not interchangeable. resimFoam is built against ESI v2512: the compile
line carries `-DOPENFOAM=2512`, and `spongeWeightsInit.H`,
`ResimBandConstraint.C` and `resimTableFvPatchField.C` use ESI-line APIs (the
`Pstream::scatterList` deprecation the build reports is ESI's, "Since
2025-03").

Nothing in the source states this. There are no `OPENFOAM` version guards and
no lineage check anywhere, so building against openfoam.org or foam-extend
fails as ordinary compile errors with nothing pointing at the cause --- the
same failure shape as the missing-MUMPS problem `Allwmake` now catches.

This matters for packaging specifically because the package names are close
enough to pick wrong: Spack ships `openfoam` (ESI) next to `openfoam-org`
(Foundation), and EasyBuild distinguishes the lineages by easyconfig rather
than by an obviously different name. A spec or easyconfig that merely says
"OpenFOAM" is ambiguous in exactly the way that produces a stack that builds
everything except this repo.

Worth doing regardless of which tool is adopted: have `Allwmake` assert the
lineage and a minimum version, the way it now asserts PETSc's, so the
assumption is checked rather than implied.

### Open questions

- Does a current Spack package or EasyBuild easyconfig exist for OpenFOAM 2512
  (openfoam.com line, not the .org fork), and does its PETSc counterpart permit
  the flags in `bootstrapPetsc.sh`, particularly
  `--with-openmp --download-openblas`?
- Under a toolchain-based build, should PETSc keep downloading OpenBLAS at all,
  or take the toolchain's? Taking the toolchain's is more in the spirit of both
  tools and gives one BLAS across OpenFOAM and PETSc rather than two copies,
  but only if that OpenBLAS is built `USE_OPENMP=1`. A pthreads one reintroduces
  the separate `OPENBLAS_NUM_THREADS` knob that `Allwmake` warns about, and the
  `foss` toolchain's threading model needs checking rather than assuming.
- `bootstrapPetsc.sh` downloads OpenBLAS (0.3.32) into the PETSc library
  folder, which the environment puts on `LD_LIBRARY_PATH`. On Debian 13 with
  the system numpy (linked to the system `libblas.so.3`, OpenBLAS 0.3.29) that
  copy shadows the system one and `import numpy` fails (`undefined symbol:
  gotoblas`): `tests/Alltest -full` then fails codecs, rotor and wtools
  ("python3 with numpy needed"). Seen on the cluster node c1, 2026-12-08;
  passed with `/usr/lib/x86_64-linux-gnu/openblas-pthread` first on
  `LD_LIBRARY_PATH`. Pip numpy (its own OpenBLAS) is not affected. Document
  the work-around in the README, or let Alltest run python with the PETSc
  folder removed from the path?
- Should the extraction store record the BLAS/compiler identity it was written
  under, so `resimCompare` can refuse or flag a cross-environment comparison?
  That is useful independently of whether Spack or Apptainer is adopted, and is
  probably the smallest step with real value.
- MPI in a container: OpenFOAM's MPI must still match the host fabric for
  multi-rank *source* runs. Strict-0 replay is single-process, so this only
  affects mode-2/3 and source-side extraction.
- Image size and whether the tutorials/testcases ship inside it or alongside.

### Suggested first step

Record the environment in the store before automating it. Knowing which BLAS a
dump was made with is what the law requires; Spack and Apptainer are ways to
control that, but recording it is what makes a violation detectable at all.

## Validation gap: the testcases prove mechanism, not statistics

Date raised: 2026-07-20.  **Closed by the 12 s campaign of the 1.1 article** (see the status at the
top); kept as the record of the scaffolding.  **Scaffolding built 2026-07-24** (not yet run):
`tutorials/squareCylinderFace/validation-12s/` -- a self-contained, HPC-ready
run (`run-validation.sh` + `submit.slurm` + gnuplot + a relative-Reynolds-stress
gate) that drives the winner recipe (mode-2 A12+p8 @ N=50 / mode-3
6/3/static/static) over a 12 s window and checks the resimulation reproduces the
source's converged `UPrime2Mean`/`UMean` within `RSTOL`.  Runs on the cluster; see
that dir's README.  This section stays open until it has actually been run.

All three sqc testcases pass at COARSE (dx=0.003, ~115k cells) on this machine:

| testcase | window | elapsed | result |
|---|---|---|---|
| `mode1-strict0` | 0 -> 0.01 s, 100 steps | 292 s | exact 0.0; 0/24648 U words differing; bit-identical final step |
| `mode2-band` | 0.02 -> 0.03 s | 401 s | band max\|diff\| = 0, interior free by design |
| `mode3-shell` | 0.0202 -> 0.0298 s, 96 steps | 426 s | rim BCs active, probes track source |

What that establishes is that the machinery works: strict-0 really is exact,
the sponge really does pin the band while freeing the interior, the rim BCs
really do activate and validate their tables. What it does not establish is
anything about **converged turbulence statistics**, because the windows are
0.01--0.03 s of simulated time. Full validation needs on the order of 12 s.

That is a different class of run, not a longer smoke test. From today's
measurements (~0.9 s/step at 115k cells), 12 s at `deltaT 1e-4` is 120,000
steps: roughly 30 hours even at COARSE, and at the verbatim dx=0.001 mesh
(3.3M cells, ~29x) plausibly weeks on a single machine. It belongs on HPC.
Nothing of that length exists on the development box --- `$FOAM_RUN` is empty
and no case under `$HOME` has more than 50 time directories --- so if such data
exists it is on the cluster.

### A specific thing a 12 s run would settle

Both statistical modes show the same asymmetry at COARSE: velocity tracks the
source closely while pressure fluctuation is an order of magnitude high.

| mode | Umag station-0 RMS (source vs replay) | p station-0 RMS (source vs replay) |
|---|---|---|
| `mode2-band` | 2.723e-04 vs 2.697e-04 (~1%) | 1.695e-04 vs 2.411e-03 (~14x) |
| `mode3-shell` | 2.673e-04 vs 2.626e-04 (~2%) | 1.608e-04 vs 2.493e-03 (~15x) |

Consistent across two independent mechanisms (fvOptions row constraints vs rim
BCs), so it looks systematic rather than incidental. The most likely
explanation is simply that ~0.03 s is far too short for pressure statistics to
settle and this is a spin-up artifact --- but that is a hypothesis, not a
finding, and a longer window is what distinguishes the two.

Worth noting that neither gate would catch it if it were real: both test
`p fluctuation: replay RMS below 0.05 at all stations`, an absolute threshold
that 2.4e-03 clears by a factor of 20. A ratio-to-source gate would be more
informative, but only once a window long enough to make the ratio meaningful
is available --- at 0.03 s it would fail on spin-up alone.

### Interaction with the environment question above

If 12 s data already exists on the cluster, check **when it was produced**
before comparing against it. Anything predating 2026-07-20 was written under a
different BLAS (see the OpenBLAS history above), so a mode-1 strict-0
comparison against it is invalid by the law, however clean the numbers look.
Modes 2 and 3 are statistical and far less sensitive, so those comparisons
would likely still mean something.

That asymmetry is the practical argument for recording BLAS identity in the
store: it turns "was this dump made before or after the rebuild?" from
something someone has to remember into something `resimCompare` can check.

## Strict-0 is width-1-only with the USE_OPENMP OpenBLAS (regression vs §9)

Date raised: 2026-07-21.

The mode-1 strict-0 law, as PORT-PLAN.md §9 recorded it, was "same OpenMP width
-> byte-identical", validated at T = 1, 2, 4. That is no longer true with this
session's PETSc. Measured:

| OMP_NUM_THREADS | strict-0 |
|---|---|
| 1 | PASS, exact 0.0 |
| 2 | FAIL, interior ~1e-14 |
| 4 | FAIL, interior ~1e-14 |

Reproduced on two independent stacks, so it is not toolchain- or
container-specific:

| stack | width 4 U / p / nut interior max\|diff\| |
|---|---|
| dev host, openSUSE, gcc 7.5 | 4.1e-15 / 1.2e-14 / 2.3e-15 |
| container, Ubuntu 24.04, gcc 13.3 | 3.4e-15 / 1.4e-14 / 1.8e-15 |

In every case the same-width law was satisfied (all members ran at the same
width; the Allrun's width-mismatch check did not fire), the Dirichlet-pinned
band was **exactly 0**, and only the free interior diverged, at machine-epsilon
scale. The native and container digits differ slightly -- rounding noise, not a
fixed algorithmic offset, which is the signature of nondeterministic
multithreaded reduction rather than a bug.

### Isolation experiment: it is OMP threading, NOT the BLAS

A first guess blamed the threaded BLAS. A 2x2 on a PETSc rebuilt with the
pthreads OpenBLAS (USE_THREAD=1, two independent knobs) disproves that:

| | OPENBLAS_NUM_THREADS=1 | OPENBLAS_NUM_THREADS=4 |
|---|---|---|
| OMP_NUM_THREADS=1 | PASS (exact 0) | PASS (exact 0) |
| OMP_NUM_THREADS=4 | **FAIL ~1e-14** | FAIL ~1e-14 |

The verdict tracks OMP_NUM_THREADS exactly and is completely independent of
OPENBLAS_NUM_THREADS. Threaded BLAS with a serial solver (top-right) is exact
0.0; serial BLAS with a threaded solver (bottom-left) fails. **The BLAS is not
the cause.** The choice of one-knob USE_OPENMP vs two-knob pthreads OpenBLAS is
irrelevant to strict-0, and switching BLAS build does not fix multithreaded
strict-0.

The cause is the OMP_NUM_THREADS-driven path, which is two things the 2x2
cannot separate: the solver's own -fopenmp regions (the "bit-safe per-element
loops") and MUMPS's internal OpenMP factorization (MUMPS is built with OpenMP
because PETSc was configured --with-openmp).

### Confirmed: MUMPS's OpenMP is the cause; the solver loops are bit-safe

A PETSc built **without** --with-openmp (sequential MUMPS, serial OpenBLAS),
solver still compiled -fopenmp, run at OMP_NUM_THREADS=4:

| build | OMP_NUM_THREADS=1 | OMP_NUM_THREADS=4 |
|---|---|---|
| --with-openmp (threaded MUMPS) | PASS | **FAIL ~1e-14** |
| no --with-openmp (sequential MUMPS) | PASS | **PASS, exact 0.0** |

Sequential MUMPS restores exact 0.0 at width 4. Two things are now settled:

  - **MUMPS's internal OpenMP factorization was the culprit** -- its threaded
    reduction order is nondeterministic across the subset vs re-run members.
  - **The solver's own -fopenmp per-element loops ARE bit-safe at width>1** --
    they thread at OMP=4 in the sequential-MUMPS run and strict-0 still holds.
    The "bit-safe per-element loops" claim is validated.

This matches the §9 reconciliation: §9's byte-identical T=2,4 ran a sequential
MUMPS. The regression this session was building PETSc --with-openmp, which
turns MUMPS's OpenMP on.

### Recommendation for mode-1

  - **Default build (--with-openmp, threaded MUMPS -- what the container ships):**
    mode-1 strict-0 holds **only at OMP_NUM_THREADS=1**. At width>1 it fails at
    ~1e-14. Faster MUMPS for large systems and the other modes; strict-0 is
    single-threaded.

  - **Multithreaded mode-1 strict-0, if required:** build PETSc **without**
    --with-openmp (sequential MUMPS). Validated exact 0.0 at OMP=4. The catch:
    the MUMPS direct solve -- the expensive part -- is now serial; only the
    solver's per-element loops parallelize, so the speedup is limited. Mode-1 is
    designed for laptop-sized windows (strict-0 is window-size independent), so
    a serial solve is usually acceptable and small-window is the intended
    scaling axis, not threads.

  - The BLAS build is irrelevant to strict-0 (the 2x2 proved it). A "fast +
    strict-0" variant -- sequential MUMPS + pthreads OpenBLAS
    (--download-openblas-use-pthreads, no --with-openmp) so the dense BLAS
    threads via OPENBLAS_NUM_THREADS while MUMPS stays serial -- is now
    **validated**: mode-1 at OMP=4, OPENBLAS_NUM_THREADS=4 -> STRICT-0 PASS,
    exact 0.0. But at COARSE it was 456 s vs 473 s for serial BLAS -- ~3.6%, a
    single-run difference within noise. Threaded dense kernels barely help
    because the COARSE fronts are small and the MUMPS solve is a fraction of the
    pipeline (blockMesh + 100-step dump + iterative exterior + compare). It may
    matter at the verbatim 3.3M-cell window (~29x larger fronts), but that is
    untested. Not worth the extra build for laptop-sized mode-1.

### Multithread mode-1 in one table

| build | MUMPS | BLAS | strict-0 @ OMP>1 | note |
|---|---|---|---|---|
| A (default/container) | threaded | OpenMP | FAIL ~1e-14 | strict-0 only at OMP=1 |
| B (no --with-openmp) | sequential | serial | PASS | validated; serial BLAS |
| C (no --with-openmp + pthreads BLAS) | sequential | pthreads | PASS | validated; ~3.6% faster than B at COARSE (noise) |

Practical order: OMP=1 on A (ships today) > B for threaded small/medium windows
> C only for large production windows (its BLAS gain is unproven there). Scale
by window size, not threads.

The sharper statement of the law: strict-0 needs same width **and** a sequential
MUMPS factorization -- not same width alone, and not a BLAS choice.

## Coverage gaps: shipped features the testcases never exercise

Date raised: 2026-07-23.  **Superseded on 2026-11-30**: see the status at the
top (measured coverage, `tests/`, `tutorials/examples`); kept as the record.

The three sqc testcases (`mode1-strict0`, `mode2-band`, `mode3-shell`) cover the
**exact-store pipeline** end to end -- extract -> init -> solve -> compare -- on
all three packaging stacks. They do **not** touch several shipped, compiled
capabilities. This is a functional-coverage gap, not a build gap: everything
below compiles on v2606 and lives in the tree; nothing drives it at runtime.

Established by cross-referencing every compiled tool and every runtime-selectable
(RTS) library type against what the three testcases actually invoke, plus reading
the run logs for evidence of each code path firing.

### What IS covered (for contrast)

- **All 6 RTS-registered library types** are selected by at least one mode:
  `resimExtract` (functionObject), `resimBandConstraint` (fvOption), and the four
  BCs `resimTable` / `resimValue` / `resimPressure` / `resimInletOutlet`.
- **Both solver paths**: iterative (`directSolver false`, mode-1 source dump) and
  MUMPS direct (`directSolver true`, mode-1 subset + rerun); `directFactorReuse
  true`; and the `g3*` / `krylov*` / `canonicalAssembly` / `perIterationGhost*`
  strict-0 knobs.

### What is NOT covered

| item | kind | status | why untested |
|---|---|---|---|
| `resimPotential` | standalone tool | ✅ TESTED (2026-07-23) | mode-2 A12 winner: `tests/validate-recipes.sh` gates the divergence lock (`div` machine-zero, `>>` direct float32) |
| `resimStatic` | standalone tool | ✅ TESTED (2026-07-23) | mode-3 static gradU/gradp: `validate-recipes.sh` gates every frame -> time-mean |
| `resimQuantize` | standalone tool | ✅ TESTED (2026-07-23) | mode-2 p8 + mode-3 U6/p3: `validate-recipes.sh` gates lossy + idempotent |
| `sodiumCrypto` encrypt/decrypt | code path in `resimExtract` + `resimInit` | ✅ TESTED (2026-07-24) | `tests/validate-crypto.sh` (`applications/resimCryptoTest`): round-trip byte-exact + wrong-key refused. Needs a `FOAM_USE_SODIUM=1` build (still compiled out by default; now wired into the container recipes) |
| `spatialInterpolation2D` (whole class) | code path in the table BCs | ✅ TESTED (2026-07-24) | `REFINE=1 ./Allrun` in `mode3-shell` (resimInit `-refineLevel 1`) fires BARYCENTRIC at runtime and the replay tracks the source; fixed the `-refineLevel` duplicate-start-dir bug that had blocked it |
| cubic **time** interpolation (`ResimBandConstraint`) | mode-2 band replay | ✅ TESTED (2026-07-24) | `STRIDE=25 ./Allrun` in `mode2-band` subsamples the dense store so the band fvOption cubic-interpolates the gaps; probes track the source (~1%). Literal N=50 needs the 12 s window -- the COARSE 100-step window caps cubic at ~N=25 |
| `directSolverCensus` | pimpleFoamPrecise switch | never enabled | default false; diagnostic-only census print |
| `directFactorReuse false` | pimpleFoamPrecise switch | never set | only the default `true` (reuse) path runs in mode-1 |
| ~half of `resimCompare`'s 8 options | CLI options | never passed | testcases use `-chain -source -window -dump` + default pair |

The three lossy codec tools apply to **mode-2 and mode-3 only** -- mode-1 is
strict-0 (bit-exact) and forbids lossy compression by construction, so the codecs
are irrelevant there, not a mode-1 gap.  They are now covered by
`tests/validate-recipes.sh`, which gates the **winner recipes only** (mode-2
A12+p8, mode-3 6/3/static/static -- the configs the precision plots selected),
each on a deterministic property.  `sodiumCrypto` is a special case: not merely
untested but **compile-gated off** -- `FOAM_USE_SODIUM` is unset in every build,
so the sealed-box encryption is absent from the shipped binaries entirely (built
with `export FOAM_USE_SODIUM=1` before `wmake`, plus `-lsodium`). It is an
optional confidentiality/integrity feature that no build enables and no testcase
exercises; enabling and validating it (one round-trip case) is the item with real
publication weight.

### spatialInterpolation2D is dead in all three modes, and is mode-3-only by design

The interpolator is **lazily constructed**: the table BCs call
`initSpatialInterpolation()` only inside the `data.size() != patch().size()`
branch (`resimTableFvPatchField.C:128/131,158/161`). A same-mesh, same-resolution
replay -- which all three testcases are -- has store-frame size == patch size, so
the branch is never entered: the class is never even instantiated, the
mode-decision never runs, and no interpolation code executes. Confirmed by the
run logs: **0 interpolation lines** in mode-1/2/3 (the mode-print at
`spatialInterpolation2D` construction and the unconditional exact-subset `Pout`
are both absent).

Cross-resolution replay is architecturally **mode-3 only**:

| mode | how the store is applied | interpolation |
|---|---|---|
| mode-1 (strict-0) | boundary BCs (`resimInletOutlet`), but **identical mesh mandatory** | reachable but forbidden -- lossy interp would break exact 0.0 |
| mode-2 (band) | **volumetric** `ResimBandConstraint` fvOption (cell band, not a patch) | not reachable -- the class interpolates onto patch face centres |
| mode-3 (shell/rim) | boundary BCs `resimValue` (U) + `resimPressure` (p), the "mode-3 BC option" in `resimInit` with `-lInf` relaxation | the one place it is both reachable and permissible (tolerance-based) |

To exercise it, a mode-3 variant must replay on a **different-resolution** shell
than the extraction mesh, and gate on a tolerance (not exact 0.0). The canonical
trigger is a `resimInit` flag -- `-refineLevel N` / `-coarsenLevel N` re-meshes
the subset after building it, and the resim BC interpolates the store onto the
new patch at runtime:

- finer replay patch (`resimInit -refineLevel N`, or a finer `blockMeshDict`) ->
  `nTgt > nSrc` -> BARYCENTRIC (2D Delaunay + barycentric).
- coarser replay patch (`resimInit -coarsenLevel N`) -> `nTgt < nSrc` ->
  AREA_WEIGHTED (radius-averaged).
- same locations, reordered/subset (e.g. a different parallel decomposition) ->
  exact-subset direct map (1:1, weight 1.0 -- stays bit-exact).

Note `refineMesh` only refines; there is no `coarsenMesh` (OpenFOAM's only
coarsening is `dynamicRefineFvMesh` unrefinement, which merely reverts prior
refinement). A coarser replay therefore means a coarser `blockMesh`, or
`refineMesh` applied to the extraction **source** so the store is finer than the
replay. Constraints: the class handles axis-aligned box faces only (bins each
point onto one of the 6 faces, interpolates per face in 2D) and needs the store's
`points` file + `extractionMetadata` boundingBox.

## Documentation gaps: two features are doxygen-only

Date raised: 2026-07-23.  **Mostly closed on 2026-11-30**: the user manual
has the prose for both features, and the examples `encryptedStore` and
`windowResolution` demonstrate them; step 3's remainder (the validators in
`Alltest`) and step 5 were done on 2026-12-01 (below).

Documentation exists at three layers, surveyed per feature:

- **Doxygen** -- there is a `Doxyfile` and `doc/doxygen/`, and every component
  (tools and library classes alike) carries an OpenFOAM `Description` header
  block. API-layer doc coverage is uniform and complete, `sodiumCrypto` and
  `spatialInterpolation2D` included.
- **`-help` and man pages** -- every tool has `-help` (via `argList::addNote`/
  `addOption`: `resimInit` 16, `resimPotential` 14, `resimCompare` 9,
  `resimQuantize` 6, `resimStatic` 4; `pimpleFoamPrecise` only 1 -- thin). It
  also has `-help-man`, which emits a proper nroff `man(1)` page
  (`.TH "RESIMINIT" 1 ...`). OpenFOAM **does** ship man pages: `doc/man1/*.1.gz`
  for the built-in tools, on `MANPATH` (the bashrc adds `.../openfoam2606/doc`),
  bulk-generated by `bin/tools/foamCreateManpage`. The one gap is that the
  resimFoam tools -- built by `./Allwmake` into `FOAM_APPBIN`, not at OpenFOAM
  build time -- were never run through `foamCreateManpage`, so `man resimInit`
  finds nothing today even though `resimInit -help-man` produces a valid page.
  Generating them (one `foamCreateManpage` pass into `doc/man1/`, ideally baked
  into `Allwmake` or the image) is a cheap, mechanical add.
- **Prose / README** -- uneven, and this is the actual gap.

| feature | doxygen | `-help` / `-help-man` | prose / README |
|---|---|---|---|
| `resimStatic` / `resimPotential` / `resimQuantize` | yes | yes (page not in `man` db) | yes (README.md, doc-design.md, tools/) |
| `sodiumCrypto` (encryption) | yes | n/a (library class) | **none** -- no worked example, no "how to enable", no dict keys |
| `spatialInterpolation2D` (refine/coarsen replay) | yes | n/a (library class) | **none** -- no prose anywhere |

The two features with **prose docs missing entirely** (encryption, interpolation)
are exactly the two that are also untested -- so a reader has only the header
Description to go on, and no case demonstrates either. The lossy codec tools are
untested but *are* prose-documented. (Caveat: the `tools/` READMEs predate the
retired-Python era -- the codec tools' own `-help` text calls themselves
"bit-exact replacement for the retired tools/*.py" -- so check those READMEs are
not stale before citing them.)

### Suggested steps (roughly increasing effort)

0. **Man pages -- DONE (2026-07-23; installed by Allwmake 2026-07-24).**
   `foamCreateManpage` generates all seven (incl. `resimCryptoTest`) into
   `doc/man1/*.1`, rebranded resimFoam/GPLv3/author by `doc/make-manpages.sh`;
   the thin `addNote` sources were enriched. **`Allwmake` now installs them** to
   `$HOME/.local/share/man/man1` (override `RESIM_MANDIR`) so `man resimInit`
   works out of the box -- verified, non-fatal, MANPATH-aware. The container
   recipes run `Allwmake`, so the images get it too.
1. **Prose for the two doxygen-only features -- PARTIAL (2026-07-23).** The doxygen
   `Description` blocks were enriched: `spatialInterpolation2D` now documents when
   it triggers (the `resimInit -refineLevel/-coarsenLevel` path), the three
   branches and the box-face constraint; `sodiumCrypto` had stale `spaceTimeWindow*`
   tool names corrected to `resimExtract`/`resimInit`. REMAINING: a README section
   for each (the markdown prose is still absent), and note both are
   compile/runtime optional.
2. **Encryption round-trip testcase.** Extract with a `publicKey`, init with the
   matching private key, verify the decrypted store reproduces the plaintext one
   (this can even be strict-0: encryption is a transport layer, not a numeric
   one, so a decrypt->compare should be exact 0.0).
3. **Codec-tool testcases -- DONE (2026-07-23).** `tests/validate-recipes.sh`
   gates the winner recipes (A12 divergence lock, p8/U6/p3 lossy+idempotent,
   static gradU/gradp -> time-mean) on the mode-2/mode-3 stores, exit 0/1.
   DONE (2026-12-01): `tests/Alltest -full` runs it after the testcases.
4. **mode-3 cross-resolution testcase -- DONE (2026-07-24).** `REFINE=1 ./Allrun`
   in `mode3-shell` runs `resimInit -refineLevel 1`, refining the rim so
   `spatialInterpolation2D` interpolates the store onto the finer faces at
   runtime -- log.replay shows "Mode: BARYCENTRIC (refinement)" and the testcase
   passes (probes track the source).  REMAINING: an AREA_WEIGHTED (`-coarsenLevel`)
   variant, and a tolerance gate specific to the interpolation error.
5. **Minor switch coverage -- DONE (2026-12-01).** `tests/validate-mode1-options.sh`:
   `directSolverCensus true`, `directFactorReuse false` and the unused `resimCompare` options.
