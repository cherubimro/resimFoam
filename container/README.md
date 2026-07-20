# Container images

`resimFoam.def` — Apptainer definition freezing OpenFOAM v2512, PETSc 3.22.4
(MUMPS, OpenBLAS `USE_OPENMP=1`) and resimFoam into one image.

## Status: written, NOT built

This definition has never been built or run. It was written on 2026-07-20 from
a stack that *was* verified natively on the development machine — the three sqc
testcases pass there, mode-1 strict-0 gating on exact 0.0 — but the machine has
no Apptainer installed and 6.4 GB free, against a build needing roughly 25 GB.

Treat it as a starting point that encodes a working recipe, not as a tested
artifact. The specific things to expect trouble from, in rough order:

1. **Base image name and tag.** `opencfd/openfoam-dev:2512` is what the top-level
   README points users at. Unverified: whether that tag exists, and whether it
   is the right variant (`-dev` / `-default` / `-run` differ in whether the
   wmake toolchain is present — the build needs it).
2. **OpenFOAM path inside the image.** `%post` sources
   `/usr/lib/openfoam/openfoam2512/etc/bashrc`, which is the path on the
   development host. The Docker images may place it elsewhere (e.g. under
   `/opt/`). Check with `docker run --rm <image> find / -name bashrc -path '*openfoam*'`.
3. **Package manager.** `%post` uses `apt-get`, assuming a Debian-based image.
   An RPM base needs `zypper`/`dnf` instead.
4. **Build resources.** PETSc with `--download-openblas --download-mumps
   --download-scalapack` compiles OpenBLAS and MUMPS from source: on the
   development host that stage alone took roughly 40 minutes.

## Build

Build **from the repository root**, not from `container/` — `%files` resolves
its source relative to the build working directory, so building from elsewhere
copies the wrong tree and fails at `bootstrapPetsc.sh`:

```sh
cd <repo root>
apptainer build --fakeroot container/resimFoam.sif container/resimFoam.def
apptainer test  container/resimFoam.sif          # solvers present, PETSc has MUMPS+OpenMP
```

The `%test` section is a smoke check. The real verification is the mode-1
testcase, which gates on exact 0.0:

```sh
apptainer exec --bind $PWD:/work --pwd /work resimFoam.sif \
    bash -c 'cd tutorials/squareCylinderFace/testcases/mode1-strict0 && COARSE=1 ./Allrun'
```

Expect roughly 5 minutes and ~1 GB of scratch at `COARSE`. The verbatim
(dx=0.001) variant needs ~24 GB and tens of GB of RAM — cluster only.

## Why an image, specifically

Not packaging convenience. PORT-PLAN.md states the strict-0 law as *"dump on
one rank only; replay single process, same OpenMP thread count, same
OpenMP/OpenBLAS library"*. "Same OpenBLAS" is a correctness precondition, and
nothing in the repository records or checks which BLAS a store was written
under. An image makes it true by construction.

This is not hypothetical: the PETSc under this repository moved netlib →
distro OpenBLAS 0.3.13 (pthreads) → downloaded OpenBLAS 0.3.28
(`USE_OPENMP=1`) on 2026-07-20. Any strict-0 comparison spanning that change
is invalid by the law, and nothing would have reported it.

## Threading

`OMP_NUM_THREADS` is the only knob, and defaults to 1 in the image. Because
PETSc builds OpenBLAS with `USE_OPENMP=1`, it governs both BLAS and the
solver's own OpenMP. Do **not** set `OPENBLAS_NUM_THREADS`: it has no effect on
this build, and setting it implies a second knob that does not exist here.

Strict-0 requires dump and replay at the same width. PORT-PLAN.md §9 records
per-width validation passing byte-identical at T = 1, 2 and 4.

## MPI

Strict-0 replay is single-process by construction, so it needs no host-MPI
binding — the hardest part of HPC containers does not apply to the mode that
most needs reproducibility.

Multi-rank *source* runs are different: the container's OpenMPI must be
ABI-compatible with the host launcher, so either bind the host MPI or rebuild
the image against the site's. Multi-rank sources are outside strict-0 scope
regardless.
