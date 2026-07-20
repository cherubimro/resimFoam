# Spack environment

`spack.yaml` builds the dependency stack — OpenFOAM v2512, PETSc 3.22.4 with
MUMPS, OpenBLAS with OpenMP threading — as one unified concretization. Spack
builds the *dependencies*; resimFoam itself is still built by `./Allwmake`.

## Status: written, NOT built

Never run. Spack is not installed on the development machine. The variant names
and structure below reflect how Spack's packages are organised, but every line
is unverified against a real concretization — `spack concretize -f` is the
first thing to run, and reading its output is not optional.

Most likely to need adjustment:

1. **`petsc@3.22.4 +mumps +openmp ~debug`** — variant names are stable, but
   check `spack info petsc` for your Spack version. Confirm the concretized
   spec really pulls `mumps` and `scalapack`.
2. **`openblas require: threads=openmp`** — confirm with
   `spack spec -I petsc | grep openblas` that the resolved openblas carries
   `threads=openmp` and not `threads=pthreads`. This is the single most
   important thing to verify; getting it wrong is silent (see Threading).
3. **`openfoam@2512`** — confirm the version exists in your Spack. Note this
   package is the ESI line; `openfoam-org` is the Foundation fork and will not
   build this repository.
4. **MPI provider** — `openmpi` is a placeholder. On a cluster you almost
   certainly want the site MPI as an external, so Spack does not build a
   private one that cannot talk to the fabric.

## Using it

```sh
spack env create resimfoam spack.yaml
spack env activate resimfoam
spack concretize -f        # read this
spack install              # long: builds OpenFOAM and PETSc from source
```

Then build resimFoam against the environment:

```sh
source "$(spack location -i openfoam)/etc/bashrc"
export PETSC_DIR="$(spack location -i petsc)"
unset PETSC_ARCH           # Spack installs PETSc prefix-style, with no arch
./Allwmake
```

`unset PETSC_ARCH` is not a workaround — `Allwmake` handles both layouts, using
`$PETSC_DIR/include/petscconf.h` when `PETSC_ARCH` is empty and
`$PETSC_DIR/$PETSC_ARCH/include/petscconf.h` otherwise. A stale `PETSC_ARCH`
inherited from a shell profile is the more likely failure, and points the
checks at a PETSc that is not the one Spack just built.

`bootstrapPetsc.sh` is **not** used on this route; Spack builds PETSc instead.
The two are alternatives, and they agree on what the build must contain — the
flags in `bootstrapPetsc.sh` and the variants in `spack.yaml` express the same
requirements in different notations. If you change one, change the other.

## Verifying

`Allwmake` checks the resulting stack and reports what is wrong rather than
letting the compiler fail obscurely: MUMPS present, gfortran present, PETSc not
carrying its own MPI, BLAS not the netlib reference, PETSc built with OpenMP. A
clean run prints only `resimFoam: build complete`; anything else is a finding.

The real verification is the mode-1 testcase, which gates on exact 0.0:

```sh
cd tutorials/squareCylinderFace/testcases/mode1-strict0 && COARSE=1 ./Allrun
```

Roughly 5 minutes and ~1 GB of scratch. The verbatim (dx=0.001) variant needs
~24 GB and tens of GB of RAM — cluster only.

## Threading

`OMP_NUM_THREADS` governs both OpenBLAS and the solver's own OpenMP regions,
provided openblas concretized as `threads=openmp`. Verify that; if openblas
resolves to `threads=pthreads` instead, it silently answers to
`OPENBLAS_NUM_THREADS` and `OMP_NUM_THREADS=1` stops meaning a single-threaded
run — while everything still builds and runs.

Strict-0 requires dump and replay at the same width. PORT-PLAN.md §9 records
per-width validation passing byte-identical at T = 1, 2 and 4.

## Spack or a container

Both are in play; they answer different questions.

Spack *declares* the stack: a concretized `spack.lock` records exact versions
and variants, which is the provenance the strict-0 law wants — a store could
cite the lock hash it was produced under. It also integrates with a site's
existing module hierarchy, which a container does not.

An image (see `container/`) *freezes* the stack, giving bit-identical replay
environments by construction rather than by re-concretizing correctly. It is
also much less work to stand up from the recipe already verified natively.

They compose: Spack builds what goes into the image. If only one gets built,
the container is the lower-effort path to the property that actually matters
here, and EasyBuild is the harder third option — its toolchain model wants to
supply OpenBLAS, which needs checking against the `USE_OPENMP=1` requirement
before it can be trusted.
