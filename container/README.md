# Container images

`resimFoam.def` — Apptainer definition freezing OpenFOAM v2606 (apt packages
from openfoam.com on Ubuntu 24.04), PETSc 3.25.3 (**sequential** MUMPS,
**pthreads** OpenBLAS) and resimFoam into one image.

## Status: built and validated

First validated as a v2512/PETSc-3.22.4 image (781 MB, base
`opencfd/openfoam-dev:2512`): mode-1 strict-0 exact 0.0 at OMP=1 and OMP=4,
modes 2/3 pass. Revalidated 2026-07-26 as the current v2606/PETSc-3.25.3 image
(807 MB, ~19 min build): sqc mode-1 strict-0 exact 0.0; TSG modes 2/3 pass,
statistically indistinguishable from v2512 (deltas at the 12th-17th
significant digit); TSG mode-1 strict-0 exact 0.0 at **OMP=1**. The `.sif` is
a build artifact (gitignored); the repo tracks only this recipe.

**Provenance note (RC2).** The openfoam.com apt repository currently resolves
the `openfoam2606` metapackages to `2606.0~rc2-1` — a v2606
**release-candidate** build (build string `_481094f-20260618`). The definition
pins only the metapackage names, so the image follows whatever the repository
ships; cite the exact build string from the solver log header in any store
provenance that matters.

**v2606-image threading caveat (SST-SAS strict-0).** On this image the
transported-turbulence (k-omega SST-SAS) strict-0 pair is exact 0.0 at
`OMP_NUM_THREADS=1` but differs by 1 ULP at 2 band-adjacent cells (k/nut,
step 3) at OMP=4; the same pair is exact at both widths on the native v2512
build. OpenFOAM itself contains no OpenMP in any equation path (verified by
inspection of both trees) — the mechanism is still under investigation; the
active suspects are the compiler's code generation for resimFoam's own
element-wise OpenMP regions (vector-body/scalar-remainder boundaries move
with the chunk partition) and OpenBLAS thread gating inside the image.
Measured width map on this image (same binaries, freshness-guarded pairs):
OMP=1 and OMP=2 exact 0.0 (OpenBLAS serial); OMP=4 shows the 1-ULP
divergence; **OMP=1 + OPENBLAS_NUM_THREADS=4 is exact 0.0 AND the fastest
configuration measured** (pair legs ~2x faster than all-serial; end-to-end
1505 s vs 1585 s for the native-v2512 OMP=4 reference — all of the speed
lives in threaded OpenBLAS under sequential MUMPS, none in the solver-loop
threads). Recommended operating point for TSG-class strict-0 on this image:
`OMP_NUM_THREADS=1` + `OPENBLAS_NUM_THREADS=4` on BOTH pair members. Avoid
`OMP_NUM_THREADS>=4` until the partition-boundary mechanism is closed;
algebraic-LES strict-0 (sqc) and modes 2/3 are measured width-independent.

Notes carried over from bringing it up (each was a real fix):

1. **Build from the repository root**, not `container/` — `%files` source is
   relative to the build working directory (see Build below).
2. **OpenFOAM path** inside the base image is
   `/usr/lib/openfoam/openfoam2606/etc/bashrc` (apt packages; the older
   `opencfd/openfoam-dev:2512` base used `.../openfoam2512/etc/bashrc`).
3. **Package manager** is `apt-get` (Debian base). An RPM base needs
   `zypper`/`dnf` instead, and the PETSc deps installed in `%post`
   (`gfortran cmake python3 patch bzip2`) named accordingly.
4. **Build resources.** PETSc compiles OpenBLAS + MUMPS + ScaLAPACK from
   source (~40 min); the whole build needs ~25 GB scratch.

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

Expect roughly 5 minutes and ~1 GB of scratch at `COARSE`.

### Strict-0 at production resolution, without the overnight wait

`COARSE` changes the mesh, so it cannot tell you whether bit-exactness holds at
dx=0.001. `TEND` shortens the *window* instead and leaves the mesh alone:

```sh
apptainer exec --bind $PWD:/work --pwd /work resimFoam.sif \
    bash -c 'cd tutorials/squareCylinderFace/testcases/mode1-strict0 && TEND=0.001 ./Allrun'
```

Measured on a 24-core node: **54 min, peak 6.5 GB RSS**, verdict exact 0.0 on
455,394 values at dx=0.001. The full 100-step window is 8–24 h; the shortened
one is sound because strict-0 is a congruence property and the gate already
compares every step (see the `Allrun` header).

### The statistical campaign (modes 2 and 3)

```sh
apptainer exec --bind $PWD:/work --pwd /work resimFoam.sif \
    bash -c 'cd tutorials/squareCylinderFace/validation-12s && COARSE=1 ./Allrun-campaign'
```

One source run feeds both modes; each replay is parallel by default over the
node's physical cores. Drop `COARSE=1` for the real 12 s campaign (days), and
pass `NPROCS=` explicitly on a multi-node cluster. Neither mode needs PETSc.

The image carries `python3-numpy`/`python3-matplotlib` so the figures are
actually produced — `PLOTTER` defaults to `auto` and there is no gnuplot or
xmgrace here, so without them the campaign would silently write `.dat` only.
`wget` and `util-linux` are present for the same reason: the reference-data
fetcher prefers `wget`, and `lscpu` is what derives *physical* cores for the
rank defaults (the fallback would otherwise return logical cpus and
oversubscribe on SMT hosts).

## Why an image, specifically

Not packaging convenience. PORT-PLAN.md states the strict-0 law as *"dump on
one rank only; replay single process, same OpenMP thread count, same
OpenMP/OpenBLAS library"*. "Same OpenBLAS" is a correctness precondition, and
nothing in the repository records or checks which BLAS a store was written
under. An image makes it true by construction.

This is not hypothetical: the PETSc under this repository churned through
several BLAS/threading builds on 2026-07-20/21. Any strict-0 comparison
spanning a build change is invalid by the law, and nothing would have reported
it — the image ends that by pinning one build.

## Threading

Two knobs, both defaulting to 1 in the image:

* `OMP_NUM_THREADS` — the solver's own `-fopenmp` loops.
* `OPENBLAS_NUM_THREADS` — the pthreads OpenBLAS. **Set it explicitly** — unset,
  pthreads OpenBLAS grabs every core.

MUMPS is built **sequential** (no OpenMP), so mode-1 strict-0 is byte-exact at
**any** values of the two knobs — verified in the image at OMP=1 and OMP=4.
That is the whole reason for the sequential-MUMPS build: a threaded MUMPS breaks
strict-0 at width>1, and MUMPS is used only for strict-0 here. See the repo
`TODO.md` for the isolation experiments behind this.

## MPI

Strict-0 replay is single-process by construction, so it needs no host-MPI
binding — the hardest part of HPC containers does not apply to the mode that
most needs reproducibility.

Multi-rank *source* runs are different: the container's OpenMPI must be
ABI-compatible with the host launcher, so either bind the host MPI or rebuild
the image against the site's. Multi-rank sources are outside strict-0 scope
regardless.

## Docker

`Dockerfile` is a line-for-line mirror of `resimFoam.def` — same build C
(sequential MUMPS + pthreads OpenBLAS, both via `bootstrapPetsc.sh`), same
base image, same relocate-to-`FOAM_APPBIN` step. Build **from the repo root**
(the `COPY` context is the whole tree; a repo-root `.dockerignore` keeps out the
`.sif`, build artifacts and testcase output):

```sh
docker build -f container/Dockerfile -t resimfoam:2512 .
docker run --rm resimfoam:2512 pimpleFoamPrecise -help
```

Status: **built and validated** (image `resimfoam:2512`, 2.65 GB). mode-1
strict-0 passes inside it at OMP=1 and OMP=4 — exact 0.0, sequential MUMPS
confirmed.

Running a case (the image runs as root by default; use your uid to keep output
yours):

```sh
docker run --rm --user "$(id -u):$(id -g)" -e HOME=/tmp \
  -v /etc/passwd:/etc/passwd:ro -v /etc/group:/etc/group:ro \
  -e OMP_NUM_THREADS=1 -e OPENBLAS_NUM_THREADS=1 \
  -v "$PWD":/work -w /work/tutorials/squareCylinderFace/testcases/mode1-strict0 \
  resimfoam:2512 bash -c 'COARSE=1 ./Allrun'
```

Two docker-run notes: mount `/etc/passwd` + `/etc/group` read-only so your uid
resolves inside the container (else OpenFOAM's `getpwuid`/`$HOME` lookups make
it exit non-zero after finishing); and run `Allclean` on the **host** before,
not inside the bind mount — an in-container `Allclean` under `--user` raced the
overlay and spuriously failed the first `blockMesh` (the run then repeated and
passed). Neither is a resimFoam or build-C issue; both are docker bind-mount /
`--user` quirks.

Docker vs Apptainer: Docker needs a root daemon, which HPC compute nodes do not
allow — so Docker is the **local-dev / CI / registry** artifact, and the `.sif`
is what runs on the cluster. No need to maintain two images: build the Docker
one and convert it, `apptainer build resimFoam.sif docker-daemon://resimfoam
:2512` (or straight from a registry with `docker://`). Threading (two knobs,
`OMP_NUM_THREADS` + `OPENBLAS_NUM_THREADS`, both default 1) is set in the
`Dockerfile`'s `ENV` exactly as in the `.def`'s `%environment`.
