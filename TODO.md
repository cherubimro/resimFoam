# TODO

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
as one identity, which is closer to how the strict-0 law is phrased than a
per-package pin is. Easyconfigs are also easier to hand to a site admin than a
Spack spec, since a module built this way lands in the site's existing Lmod
hierarchy. Less flexible than Spack when a build needs unusual flags, which
matters here: `--with-openmp --download-openblas` may fight an easyconfig that
expects to supply OpenBLAS from the toolchain (arguably it *should* supply it
--- see the open questions).

**Apptainer** — ships one immutable image, so the replay environment is
bit-identical by construction rather than by convention, and it is the
container runtime HPC sites actually allow (rootless, no daemon). Weaker at
*expressing* the build; it freezes whatever went in, correct or not.

**Combining** is the natural end state: a builder (Spack or EasyBuild) declares
and builds the stack, Apptainer freezes the result into the artifact that gets
distributed and cited. The lock file or easyconfig gives provenance, the image
gives reproducibility. Spack and EasyBuild are alternatives to each other, not
to Apptainer; picking between them is mostly a question of what the target
sites already run.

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
