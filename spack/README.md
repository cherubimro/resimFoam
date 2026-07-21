# Spack environment

`spack.yaml` builds the dependency stack — OpenFOAM v2512, PETSc 3.22.4 with
**sequential** MUMPS and **pthreads** OpenBLAS — as one unified concretization.
This is the same recipe as the container's build C. Spack builds the
*dependencies*; resimFoam itself is still built by `./Allwmake`.

## Status: PETSc spec concretizes (verified); full env not yet installed

The PETSc half was concretized on Spack 0.23.1 and resolves correctly:

```
petsc@3.22.1 ~openmp +mumps ^mumps@5.7.3 ~openmp ^openblas@0.3.28 threads=pthreads
             ^[e]openmpi@4.1.6   (external = the system OpenMPI OpenFOAM uses)
```

The three things that matter all resolved: **MUMPS sequential** (`~openmp` — the
strict-0 requirement), **OpenBLAS pthreads**, and OpenMPI taken as an
**external** so PETSc links the same MPI as OpenFOAM. Not yet `spack install`ed,
and `openfoam@2512` was not concretized (see below).

Still to check before a full build:

1. **`openfoam@2512`** — confirm the version exists in your Spack and builds;
   it is the ESI line (`openfoam-org` is the Foundation fork and will not build
   this repo). This is the untested half.
2. **One openmpi across both** — with `unify: true` and openmpi as an external,
   OpenFOAM and PETSc must land on the *same* openmpi. Confirm with
   `spack spec` on the full env that both show the same `[e]openmpi`.
3. **`^mumps~openmp` really sticks** — re-grep the concretized spec for
   `mumps` and confirm `~openmp`; a threaded MUMPS silently breaks strict-0.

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

Two knobs, matching build C: `OMP_NUM_THREADS` drives the solver's own
`-fopenmp` loops; `OPENBLAS_NUM_THREADS` drives the pthreads OpenBLAS. **Set
`OPENBLAS_NUM_THREADS` explicitly** — unset, pthreads OpenBLAS grabs every core.

Because MUMPS is sequential, mode-1 strict-0 is byte-exact at **any** values of
the two knobs (verified natively; see TODO.md). That is the reason for the
sequential-MUMPS spec: a threaded MUMPS breaks strict-0 at `OMP>1`, and MUMPS is
used only for strict-0 here.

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
