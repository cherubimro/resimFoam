# Spack environment

`spack.yaml` builds resimFoam's **PETSc** dependency — 3.22.4 with **sequential**
MUMPS and **pthreads** OpenBLAS, the container's build C — as a concretized
spec. OpenFOAM v2512 is used as an **external**, not built by spack (see below).
Spack builds PETSc; OpenFOAM is the system install; resimFoam itself is still
built by `./Allwmake`.

## Status: PETSc spec concretizes (verified); OpenFOAM blocked in spack 0.23.1

The PETSc half was concretized on Spack 0.23.1 and resolves correctly:

```
petsc@3.22.1 ~openmp +mumps ^mumps@5.7.3 ~openmp ^openblas@0.3.28 threads=pthreads
             ^[e]openmpi@4.1.6   (external = the system OpenMPI OpenFOAM uses)
```

The three things that matter all resolved: **MUMPS sequential** (`~openmp` — the
strict-0 requirement), **OpenBLAS pthreads**, and OpenMPI as an **external** so
PETSc links the same MPI as OpenFOAM.

**OpenFOAM v2512 is not in spack 0.23.1.** Checked: the `openfoam` package (the
ESI line — spack also ships `openfoam-org` and `foam-extend`, different
codebases) declares versions only up to **2312**; there is no 2512. So spack
cannot build the OpenFOAM v2512 resimFoam needs. Three ways forward:

1. **External OpenFOAM (recommended, what the yaml assumes).** Register the
   already-installed v2512 as an external and let spack build only PETSc against
   its MPI — mirrors the container. `spack external find openfoam`, or the
   `packages: openfoam: externals:` template in `spack.yaml` (dev-host prefix
   `/usr/lib/openfoam/openfoam2512`). Not yet run end-to-end.
2. **Add version 2512 to the package** (`spack edit openfoam`, add a `version()`
   with the right tag/hash) — carries a build risk newer OpenFOAM may need.
3. **Newer spack** — the `openfoam` package (maintained by OpenCFD) carries
   **2412 / 2506 / 2512** in spack ≥ 0.24 and `develop`. The zypper spack here
   is 0.23.1 and is NOT git-updatable, so use a git clone
   (`git clone https://github.com/spack/spack`) to get them. Even then, target
   **2512** — resimFoam has no version guards and is verified only against it,
   so 2606 risks compile breaks (e.g. `scatterList` removal).

Still to confirm once OpenFOAM is external:

- **One openmpi across both** — with `unify: true`, the external OpenFOAM and
  spack's PETSc must land on the *same* `[e]openmpi`. Check with `spack spec`.
- **`^mumps~openmp` sticks** — re-grep the concretized spec; a threaded MUMPS
  silently breaks strict-0.

## Using it

```sh
spack external find openfoam openmpi   # register system OpenFOAM v2512 + its MPI
spack env create resimfoam spack.yaml
spack env activate resimfoam
spack concretize -f                    # read this: confirm [e]openfoam@2512 + [e]openmpi
spack install                          # builds PETSc + deps (OpenFOAM is external)
```

Then build resimFoam against the environment (OpenFOAM env from the external,
PETSc from spack):

```sh
source /usr/lib/openfoam/openfoam2512/etc/bashrc   # the external OpenFOAM
export PETSC_DIR="$(spack location -i petsc)"
unset PETSC_ARCH           # Spack installs PETSc prefix-style, with no arch
export OPENBLAS_NUM_THREADS=1   # pthreads OpenBLAS -- else it grabs every core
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
supply OpenBLAS, which needs checking against the `threads=pthreads` +
sequential-MUMPS requirement before it can be trusted.
