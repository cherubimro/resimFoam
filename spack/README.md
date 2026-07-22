# Spack environment

`spack.yaml` builds resimFoam's **PETSc** dependency — 3.22.4 with **sequential**
MUMPS and **pthreads** OpenBLAS, the container's build C — as a concretized
spec. OpenFOAM v2512 is used as an **external**, not built by spack (see below).
Spack builds PETSc; OpenFOAM is the system install; resimFoam itself is still
built by `./Allwmake`.

## Status: spack-built PETSc VERIFIED end-to-end (external-OpenFOAM route)

On a git-cloned develop spack (1.3.0.dev0), `spack install` of the PETSc spec
succeeded, resimFoam built against it, and **mode-1 strict-0 passed at both
OMP=1 and OMP=4 (exact 0.0)** — a third independent stack confirming build C
after the dev-host native build and the container. The spack PETSc verified as:
sequential MUMPS, pthreads OpenBLAS (0.3.33), linked against the external system
OpenMPI 4.1.6 (same MPI OpenFOAM uses).

Build gotcha on this box: the system **cmake 3.20.4 is too old** — netlib
ScaLAPACK 2.2.3 needs ≥3.26. If you register cmake as an external it fails; drop
it (or install a newer system cmake) so spack builds a current cmake. Roughly
four packages compile (cmake, OpenBLAS, MUMPS, ScaLAPACK, PETSc) once the other
build tools are externals — ~40 min, versus hours if nothing is external.

The concretization (Spack 0.23.1, earlier) also resolves cleanly:

```
petsc@3.22.1 ~openmp +mumps ^mumps@5.7.3 ~openmp ^openblas@0.3.28 threads=pthreads
             ^[e]openmpi@4.1.6   (external = the system OpenMPI OpenFOAM uses)
```

The three things that matter all resolved: **MUMPS sequential** (`~openmp` — the
strict-0 requirement), **OpenBLAS pthreads**, and OpenMPI as an **external** so
PETSc links the same MPI as OpenFOAM.

**OpenFOAM v2512 is not in stock spack.** The `openfoam` package (the ESI line —
spack also ships `openfoam-org` and `foam-extend`, different codebases) declares
versions only up to **2312** in spack 0.23.1 and up to **2506** even in
`develop` (1.3.0.dev0). v2512 (Dec 2025) is too new for the package. Two ways to
a spack-managed OpenFOAM 2512, plus the external fallback:

1. **Build OpenFOAM 2512 with a newer spack + add the version — VERIFIED.**
   `git clone https://github.com/spack/spack` (the zypper 0.23.1 is not
   git-updatable), then add v2512 to the `openfoam` package:

   ```
   version("2512", sha256="ae9a0a133a2e996b88bd1d0f3cc229e3c49968c368feae61bd3ec63deaf337aa")
   ```

   (`spack checksum openfoam 2512` computes this; the URL pattern
   `sourceforge/v2512/OpenFOAM-v2512.tgz` resolves.)  The full env then
   concretizes — checked on spack 1.3.0.dev0:

   ```
   openfoam@2512 ^openmpi@5.0.10
   petsc@3.22.4 ~openmp +mumps ^mumps@5.9.0 ~openmp ^openblas@0.3.33 threads=pthreads
   ```

   One openmpi across both (unify), sequential MUMPS, pthreads OpenBLAS — the
   build-C recipe, whole stack. NOTE spack builds its **own** openmpi (5.0.10
   here), a *different* MPI than the dev host / container (4.1.6); internally
   consistent, but do not mix a spack-built binary with a native one.
   Concretization verified; `spack install` is a multi-hour compile, not run.

2. **External OpenFOAM (works on any spack — VERIFIED end-to-end).** Register
   the already-installed v2512 and let spack build only PETSc against its MPI —
   mirrors the container, no multi-hour OpenFOAM build, ~40 min. This is the
   route that was installed and passed mode-1 strict-0 (see Status). Register
   the system OpenMPI as an external too (so PETSc links the same MPI as
   OpenFOAM); `spack external find openmpi` hit a bug on develop, so the
   `packages: openmpi: externals:` template in `spack.yaml` (prefix
   `/usr/lib64/mpi/gcc/openmpi4`) is the reliable way. Register the common build
   tools as externals as well (`spack external find cmake python perl ...`) to
   cut the tree to ~4 compiled packages -- but NOT cmake if the system one is
   < 3.26 (see Status).

Whichever route: target **2512**, not newer — resimFoam has no version guards
and is verified only against it (2606 risks compile breaks, e.g. `scatterList`
removal).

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
