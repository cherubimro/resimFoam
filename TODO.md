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

**Apptainer** — ships one immutable image, so the replay environment is
bit-identical by construction rather than by convention, and it is the
container runtime HPC sites actually allow (rootless, no daemon). Weaker at
*expressing* the build; it freezes whatever went in, correct or not.

**Both** is the natural combination: Spack declares and builds the stack,
Apptainer freezes the result into the artifact that gets distributed and cited.
The lock file gives provenance, the image gives reproducibility.

### Open questions

- Does a current Spack package exist for OpenFOAM 2512 (openfoam.com line, not
  the .org fork), and does its PETSc variant permit the flags in
  `bootstrapPetsc.sh`, particularly `--with-openmp --download-openblas`?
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
