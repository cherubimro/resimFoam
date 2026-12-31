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

**resimFoam 1.2 (2026-12-01).** The recipe unchanged, checked natively on its
base image, `ubuntu:24.04`. Apptainer 1.5.5 cannot build there
(no user namespace: `--fakeroot` and a root build both stop
before `%post`), so the recipe's sections ran natively, as Apptainer runs
them: the tree at `/opt/resimFoam` (`%files`), `%post` under `/bin/sh -e`
(13 minutes on 8 cores: OpenFOAM 2606 from the apt repository, PETSc
3.25.3 from source, `./Allwmake` with libsodium, the relocation into
`FOAM_APPBIN` / `FOAM_LIBBIN`), then as another user (a different `$HOME`,
as at run time) `%test` (passes) and `tests/Alltest -full` under
`%environment` and `%runscript`: 13 of 13 jobs pass in 8 minutes. The apt
repository still serves the release candidate (`2606.0~rc2-1`, build
`_481094f-20260618`).

**The 1.2 image (2026-12-04).** Built with `apptainer build --fakeroot` on a
cluster node (Apptainer 1.5.3, 48 cores) from the tree of commit `f9a134c`:
23 minutes, 919 MB, OpenFOAM `2606.0~rc2-1` inside. `apptainer test`
passes, and `tests/Alltest -full` inside the image (with an empty home,
see below) passes 13 of 13 jobs in 15 minutes, the encryption and all 37
codec checks included. The first run had shown two problems, both fixed
since: an old resimFoam build in the node's home shadowed the image's tools
(see "A resimFoam build in your home shadows the image's"), and the
`mode3-shell` test case could stop silently after its source run (a
`ls | head` under `pipefail`, present since 1.1).

**Strict-0 at production resolution in the 1.2 image (2026-12-06).** The
`mode1-strict0` test case copied out of the image, `TEND=0.001` at dx=0.001
(3.3 M cells), run with `apptainer run --home <empty dir>` on the same node
(serial, OpenMP 1): **exact 0.0 on all 455,394 U values** and on p and nut
(151,798 each), pair and chain gates, in 89 minutes with a peak of 11.2 GB
— the same verdict as the July image.

**Provenance note (RC2).** The openfoam.com apt repository currently resolves
the `openfoam2606` metapackages to `2606.0~rc2-1` — a v2606
**release-candidate** build (build string `_481094f-20260618`). The definition
pins only the metapackage names, so the image follows whatever the repository
ships; cite the exact build string from the solver log header in any store
provenance that matters.

**Threading note — a resolved false alarm, and a hardware lesson.** An
intermittent 1-ULP divergence (k/nut, 2 band-adjacent cells) once observed
in SST-SAS strict-0 pairs at `OMP_NUM_THREADS=4` on this image was traced,
via known-answer memory testing, to a **flaky DRAM bit on the test
workstation** (one 64-bit word flipping bit 5 at ~55% duty under load) —
NOT to OpenMP, the compiler, OpenBLAS, or OpenFOAM (which contains no
OpenMP in any equation path). The width correlation was a sampling
coincidence: run-to-run wobble occurred at OMP=1 too. Replication on an
ECC cluster node with the identical solver sources: 0 failures in 6 pairs,
every iteration bit-identical on both members, ~480 memory-test passes
clean. **All thread widths are strict-0-safe.** The recommended operating
point stays `OMP_NUM_THREADS=1` + `OPENBLAS_NUM_THREADS=4` on both pair
members purely as the measured speed optimum (pair legs ~2x faster than
all-serial: the speed lives in threaded OpenBLAS under sequential MUMPS,
none in the solver-loop threads).
The durable lesson for bit-exact work on non-ECC hardware: a memory
bit-flip can never forge a bit-equality, so strict-0 **PASS verdicts
remain sound anywhere** — but an unexplained strict-0 FAIL on non-ECC
hardware warrants replication on ECC hardware before blaming the code.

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
apptainer run --bind $PWD:/work --pwd /work resimFoam.sif \
    bash -c 'cd tutorials/squareCylinderFace/testcases/mode1-strict0 && COARSE=1 ./Allrun'
```

Expect roughly 5 minutes and ~1 GB of scratch at `COARSE`. Measured at 4 min 27 s
on a 4-core workstation, verdict exact 0.0 on U/p/nut (pair + chain gates).

**`run`, not `exec`.** Only `%runscript` sources the OpenFOAM environment, and
`apptainer exec` bypasses it — every command below then dies immediately with
`blockMesh not in PATH`.

**A resimFoam build in your home shadows the image's.** Apptainer mounts your
`$HOME`, and OpenFOAM's environment puts `~/OpenFOAM/<user>-v2606/platforms/
.../bin` and `.../lib` ahead of the image's `FOAM_APPBIN` / `FOAM_LIBBIN`. If
you ever built resimFoam (any version) for OpenFOAM 2606 on that machine, the
image then runs *your* old tools and library, silently. Seen on 2026-12-04 on
a cluster node holding a 1.1 build: 5 of 13 `tests/Alltest -full` jobs failed
and the encryption looked compiled out; with an empty home they passed. Give
the image an empty home, and check which tools it sees:

```sh
mkdir -p /tmp/rf-home
apptainer run --home /tmp/rf-home --bind $PWD:/work --pwd /work resimFoam.sif \
    bash -c 'which resimInit'    # must print /usr/lib/openfoam/openfoam2606/...
```

(`--no-home` works too, but then `$HOME` does not exist inside the image.)

**Building from a tree you have worked in.** `%files` copies the build
directory verbatim; there is no `.dockerignore` equivalent, and `%post` cleans
up only *after* the copy. A development tree carrying tool state (worktrees of past feature
branches, 14 GB here) therefore fills `/tmp` and the build dies with `No space left on device`.
Build from a fresh clone, or point the scratch elsewhere:
`export APPTAINER_TMPDIR=/some/big/disk`.

### Strict-0 at production resolution, without the overnight wait

`COARSE` changes the mesh, so it cannot tell you whether bit-exactness holds at
dx=0.001. `TEND` shortens the *window* instead and leaves the mesh alone:

```sh
apptainer run --bind $PWD:/work --pwd /work resimFoam.sif \
    bash -c 'cd tutorials/squareCylinderFace/testcases/mode1-strict0 && TEND=0.001 ./Allrun'
```

Measured on a 24-core node: **54 min, peak 6.5 GB RSS**, verdict exact 0.0 on
455,394 values at dx=0.001. The full 100-step window is 8–24 h; the shortened
one is sound because strict-0 is a congruence property and the gate already
compares every step (see the `Allrun` header).

### The statistical campaign (modes 2 and 3)

```sh
apptainer run --bind $PWD:/work --pwd /work resimFoam.sif \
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
docker build -f container/Dockerfile -t resimfoam:2606 .
docker run --rm resimfoam:2606 pimpleFoamPrecise -help
```

Status: **built and validated** before 1.2 (image `resimfoam:2512`, 2.65 GB,
when the base was `opencfd/openfoam-dev:2512`): mode-1 strict-0 passes inside
it at OMP=1 and OMP=4 — exact 0.0, sequential MUMPS confirmed.

**The 1.2 image (2026-12-05)** was built with rootless Podman 5.4.2 on a
cluster node (`podman build -f container/Dockerfile -t resimfoam:2606 .`,
the same command as `docker build`): 21 minutes, 3.26 GB, OpenFOAM
`2606.0~rc2-1`. `tests/Alltest -full` inside it passes 13 of 13 jobs in 14
minutes, the encryption and the 37 codec checks included. Two defects of the
`Dockerfile`, both present in 1.1, were found and fixed on the way:

- the `ENTRYPOINT` sourced OpenFOAM's `etc/bashrc` with the user's command
  still in `"$@"`; the bashrc sources every argument that is an existing
  file, so `docker run ... ./Allrun` ran `Allrun` twice (measured with a
  counter: 2 runs with the 1.1 `ENTRYPOINT`, 1 with the fixed one). It now
  stashes the arguments first, as the `.def`'s `%runscript` has done since
  2026-08-03;
- the image runs as root, and Open MPI's `mpirun` refuses root: every
  parallel part of the tests stopped at once. The `Dockerfile` now sets
  `OMPI_ALLOW_RUN_AS_ROOT=1` and `OMPI_ALLOW_RUN_AS_ROOT_CONFIRM=1`.

Running a case (the image runs as root by default; use your uid to keep output
yours):

```sh
docker run --rm --user "$(id -u):$(id -g)" -e HOME=/tmp \
  -v /etc/passwd:/etc/passwd:ro -v /etc/group:/etc/group:ro \
  -e OMP_NUM_THREADS=1 -e OPENBLAS_NUM_THREADS=1 \
  -v "$PWD":/work -w /work/tutorials/squareCylinderFace/testcases/mode1-strict0 \
  resimfoam:2606 bash -c 'COARSE=1 ./Allrun'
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
:2606` (or straight from a registry with `docker://`). Threading (two knobs,
`OMP_NUM_THREADS` + `OPENBLAS_NUM_THREADS`, both default 1) is set in the
`Dockerfile`'s `ENV` exactly as in the `.def`'s `%environment`.
