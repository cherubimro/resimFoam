# resimFoam

**Minimal boundary-data extraction and re-simulation of 4D flow regions of
interest** for OpenFOAM (v2606). GPLv3.

Record the boundary data of a space-time window of a running simulation once;
re-simulate the window interior at will — with the same or a different turbulence
model, schemes, or interior mesh — at a small fraction of the source's storage and
compute. Companion paper: *"Minimal boundary-data extraction for re-simulation of
4D flow regions of interest"* (in preparation).

## Status

**v1.0** — box AND cylinder windows, both reconstruction modes, compile-verified.
Runtime regression (R1: square-cylinder reference results; R2: swirl-generator
showcase with a cylindrical window) is scheduled and pending cluster availability;
until R1 passes, treat this tree as code-complete but not yet certified.
The rotating-machinery showcase lives in the companion package resimFoamSwirl.

## Components

| piece | type | purpose |
|---|---|---|
| `resimExtract` | functionObject | per-step extraction: window cut-surface values + normal gradients (face mode) and/or a 3-cell-layer band incl. interface flux (band mode); box or cylinder region |
| `resimValue` | fvPatchField (all types) | face-mode BC: table value + gradient arm, Catmull-Rom time interpolation, static-field support |
| `resimPressure` | fvPatchScalarField | face-mode coupled pressure BC |
| `resimTable`, `resimInletOutlet` | fvPatchFields | plain table / inlet-outlet variants (used by `resimInit`-generated cases) |
| `resimBandConstraint` | fvOption (scalar+vector) | band mode: distance-based sponge constraint over the band-cell zone |
| `resimInit` | application | builds the window (subset) case from the source mesh + store |
| `resimQuantize` | application | block-float quantization of a stored extraction table, in place |
| `resimStatic` | application | replace a stored table's frames by their time mean, in place |
| `resimCompare` | application | strict-0 verdict and statistics comparator for G3 chains |
| `pimpleFoamPrecise` | application | mode-1 strict-0 congruent solver (needs PETSc with MUMPS) |
| `resimPotential` | application | mode-2 cell-layers-band vector-potential codec (needs PETSc) |
| `resimCryptoTest` | application | round-trip self-test for the optional sodiumCrypto store encryption, and `-genkey` keypair generation (built only with `FOAM_USE_SODIUM=1`) |
| `tools/` | shell + recipes | g3-parallel helpers, the validated quantization / vector-potential recipes, and the validators `validate-recipes.sh` (codec winners) + `validate-crypto.sh` (encryption) |

`resimQuantize` and `resimStatic` are bit-exact replacements for the retired
Python reference scripts; see `tools/README.md`. The numerical/store pipeline is
C++/shell (no Python); plotting may use matplotlib or xmgrace (see
`tutorials/squareCylinderFace/validation-12s/`).

## Build

```bash
source <OpenFOAM-v2606>/etc/bashrc
./Allwmake
```

`Allwmake` builds the library and every utility above, and checks its
preconditions first — compilers, the OpenFOAM environment, and, when
`PETSC_DIR` is set, that PETSc actually carries what the solvers need. It
reports what is missing instead of letting the compiler fail obscurely later.

Without `PETSC_DIR` it builds everything except `pimpleFoamPrecise` and
`resimPotential`, and says so. That is enough for modes 1-functional/2/3.

Solver linkage (recommended): add `-lresimFoam` (+ `-L$(FOAM_USER_LIBBIN)`) to your
solver's `Make/options` and rebuild — this loads the library on every MPI rank at
exec time. `libs (resimFoam)` in controlDict also works for serial/quick use; do
not combine it with `LD_PRELOAD` of the same library (duplicate runtime-table
registration).

## Extraction example (controlDict.functions)

```
resimWindow
{
    type            resimExtract;
    box             ( (x0 y0 z0) (x1 y1 z1) );
    // or: cylinder ( (p1x p1y p1z) (p2x p2y p2z) R );  // axis p1->p2 + radius
    fields          ( U p k omega );
    gradientFields  ( p k omega );
    extractGradients true;
    extractVectorGradients true;
    vectorGradientFields ( U );
    extractGhostCells true;    // band mode data (3 layers + phi)
    nGhostLayers    3;
    initialFields   ( );       // default; resim ICs come from source checkpoints
    outputDir       "<store path>";
    writeFormat     binary;
    writeControl    timeStep;
    writeInterval   1;
    timeStart       <t0>;
    timeEnd         <t1>;
}
```

Keep **all** source checkpoints in the extraction interval (`purgeWrite 0`): they
are the re-simulation initial conditions and the interior ground truth.

## Provenance and robustness

This tree is a clean import of the *validated* subset of a research codebase
(space-time window studies on a square-cylinder LES at Re=22000, validated against
Lyn 1995 LDV and Trias 2015 DNS; face mode to 22.2×/142× interior compression,
band mode to 24.2×/48.4×). Hard-won parallel/AMI robustness rules are baked in —
notably: initial-field extraction never constructs a live submesh as a side effect
(on AMI-bearing meshes that corrupts cyclicAMI state and crashes later boundary
evaluations); master-gathers use `globalIndex`; processor-cyclic patches are
excluded from window exchanges; CI must smoke at production-like rank counts.

## License

resimFoam is free software under the **GNU GPL v3** — see [`COPYING`](COPYING).
Copyright (C) 2024-2026 Alin-Adrian Anton <alin.anton@upt.ro>.

It builds on **OpenFOAM** (GPLv3), and a few files in
`applications/pimpleFoamPrecise/` derive from OpenFOAM's `pimpleFoam` and keep
its copyright alongside ours. It links PETSc (BSD-2), MUMPS (CeCILL-C), OpenBLAS
and ScaLAPACK (BSD), and optionally libsodium (ISC) — all GPLv3-compatible. See
[`THIRD-PARTY-NOTICES.md`](THIRD-PARTY-NOTICES.md) for the full acknowledgments.

## API reference (Doxygen)

`doxygen` at the repo root builds the API reference into
`doc/doxygen/html/index.html` (class pages with inheritance graphs, source
browser; the OpenFOAM-style Description/Usage header blocks appear on each
class page). Requires doxygen + graphviz.

## Quick start on a fresh machine

```sh
# 1) OpenFOAM v2606 (openfoam.com line), Ubuntu/Debian:
curl -s https://dl.openfoam.com/add-debian-repo.sh | sudo bash
sudo apt install openfoam2606-dev            # -dev = wmake toolchain included
source /usr/lib/openfoam/openfoam2606/etc/bashrc

# 2) clone + build (no PETSc needed unless you want mode-1 strict-0)
git clone --branch main-total https://github.com/cherubimro/resimFoam.git
cd resimFoam && ./Allwmake

# 3) run the one-command functional test (~10-20 min, serial)
cd tutorials/squareCylinderFace && ./Alltest
```

**Take `main-updated`, not `main`.** The statistical validation campaign
(`tutorials/squareCylinderFace/validation-12s/`) and the reference-data helper
live only on `main-updated`; `main` carries the functional testcases alone.

## Reproducing the validation, stage by stage

Everything below runs from the scripts. Nothing needs editing, and each stage
is independent of the next.

```sh
# STAGE 0 — environment.  Either the container (turnkey, ~19 min, 807 MB)
apptainer build container/resimFoam.sif container/resimFoam.def
# ...or a host install: OpenFOAM v2606 as above, plus PETSc if you want mode 1
#    (see "PETSc, for mode-1 strict-0" below, or spack/ for the PETSc-only env --
#     note spack does NOT build OpenFOAM: it is registered as an external)
./Allwmake

# STAGE 1 — functional smoke, all three modes, minutes
cd tutorials/squareCylinderFace && ./Alltest

# STAGE 2 — modes 2 and 3, statistical validation against RSTOL.
#           ONE source run feeds both; each replay is parallel by default;
#           the Lyn/Trias reference data is fetched automatically so the
#           profile figures carry the experiment and DNS comparison.
cd validation-12s && ./Allrun-campaign          # COARSE=1 for a minutes-scale pass
                                                # NPROCS=96 on a multi-node cluster
                                                # SKIP_REFDATA=1 if air-gapped

# STAGE 3 — mode 1, strict-0 (bit-exact).  Needs PETSc/MUMPS.
cd ../testcases/mode1-strict0
TEND=0.001 ./Allrun        # 10 steps at production dx=0.001 -- verdict in ~1 h
./Allrun                   # the full 100-step window -- 8-24 h

# STAGE 4 — the reference data, if you want it on its own (STAGE 2 already
#           fetches it; this is for re-verifying or fetching before going offline)
cd ../../reference-data && ./fetch-reference-data.sh
```

Mode 2 and mode 3 need no PETSc. Only mode-1 strict-0 does, because its
congruent pair is solved with exact MUMPS direct solves.

`TEND` shortens the strict-0 *window* without touching the mesh, which is sound
because bit-exactness is a congruence property and the gate already compares
every step — see the header of `testcases/mode1-strict0/Allrun`. `COARSE=1`
trades the opposite way: full window, coarser mesh, so it cannot tell you
whether bit-exactness survives at production resolution.

### PETSc, for mode-1 strict-0

`pimpleFoamPrecise` and `resimPotential` need PETSc; only the former needs
MUMPS. `bootstrapPetsc.sh` builds a suitable one (~40 min):

```sh
git clone -b release https://gitlab.com/petsc/petsc ~/petsc
export PETSC_DIR=~/petsc
./bootstrapPetsc.sh                     # takes PETSC_ARCH, default arch-linux-c-opt
export PETSC_ARCH=arch-linux-c-opt      # add both exports to your shell profile
./Allwmake
```

Re-running it is safe: an arch that already has what is needed is left alone.

If you configure PETSc by hand instead, the flags are not optional:

```sh
./configure PETSC_ARCH=arch-linux-c-opt --with-debugging=0 \
    --with-mpi-dir=$MPI_ARCH_PATH \
    --download-openblas --download-openblas-use-pthreads \
    --download-mumps --download-scalapack
```

**No `--with-openmp` — this is the key choice.** mode-1 strict-0 (the gold
law) is byte-exact only when MUMPS runs single-threaded; `--with-openmp` builds
MUMPS threaded, which silently breaks strict-0 at `OMP_NUM_THREADS>1` (~1e-14).
MUMPS is used only for strict-0 here, so threaded MUMPS has no upside. Omitting
`--with-openmp` makes it sequential, and strict-0 then holds at **any** thread
count.

`--with-mpi-dir` must be OpenFOAM's own MPI, otherwise PETSc downloads its own
and you get two MPI implementations in one binary — undefined in parallel, and
nothing reports it. That flag assumes a unified MPI prefix (SUSE HPC, Spack,
most clusters); on Debian/Ubuntu's split OpenMPI it fails at `mpi_init() could
not be located`, so replace it with `--with-cc=mpicc --with-cxx=mpicxx
--with-fc=mpif90`. `bootstrapPetsc.sh` detects the layout automatically.

`--download-openblas-use-pthreads` threads OpenBLAS on its own
`OPENBLAS_NUM_THREADS` knob (separate from `OMP_NUM_THREADS`), speeding MUMPS's
dense kernels without breaking strict-0. **Two knobs:** `OMP_NUM_THREADS`
(solver loops) and `OPENBLAS_NUM_THREADS` (BLAS) — set the latter explicitly or
pthreads OpenBLAS grabs every core. `Allwmake` checks all of this and explains
what it finds. Verified against PETSc 3.25.

RPM systems: the same script exists as add-openSUSE-repo.sh / dnf repo on
dl.openfoam.com. macOS / Windows: use the official Docker images
(`docker run -it opencfd/openfoam-dev:2606`) or WSL2 + the Ubuntu steps.
Mode-1 strict-0 additionally needs PETSc — see the PETSc section above.

### Clusters

Two routes:

* `container/` — Apptainer image, **built and validated** (mode-1 strict-0
  passes inside it at OMP=1 and OMP=4). Freezes the whole stack into one `.sif`;
  strict-0 replay is single-process, so it needs no host-MPI binding.
* `spack/` — Spack environment for **PETSc** (build C: sequential MUMPS,
  pthreads OpenBLAS). The PETSc spec is verified to concretize; OpenFOAM v2606
  is an **external** because spack 0.23.1 has no 2606 package. `unify: true`
  keeps PETSc and the external OpenFOAM on one openmpi. `./Allwmake` still
  builds resimFoam.

They compose — Spack can build the PETSc that goes into an image. Whichever you
use, `Allwmake`'s checks and the mode-1 testcase (`COARSE=1 ./Allrun`, gating on
exact 0.0) are what tell you the result is sound.

## Citing this work and license

resimFoam implements the space-time window method developed in the references
below; the companion paper, *"resimFoam: Minimal boundary-data extraction for
re-simulation of 4D flow regions of interest"*, is in preparation. Until it
appears, if you publish please consider citing the references below alongside
the repository URL:

* A.-A. Anton, *Space-Time Window Reconstruction in High-Performance Numeric
  Simulations: Application for CFD*. PhD thesis, Universitatea Politehnica
  Timișoara, Editura Politehnica, Timișoara, Romania, November 2011.
  <https://dspace.upt.ro/jspui/handle/123456789/643>
* A.-A. Anton, "A Method for Submodelling Inside Transient Flows", *2011 13th
  International Symposium on Symbolic and Numeric Algorithms for Scientific
  Computing (SYNASC)*, 2011, pp. 75–82. doi:10.1109/SYNASC.2011.48
* A.-A. Anton, V. Cretu, A. Ruprecht, S. Muntean, "Traffic Replay Compression
  (TRC): a highly efficient method for handling parallel numerical simulation
  data", *Proceedings of the Romanian Academy – Series A: Mathematics, Physics,
  Technical Sciences, Information Science* 14 (2013) 385–392.

resimFoam is free software under the GNU GPL v3 (see `COPYING` at the
repository root); it builds on OpenFOAM (GPLv3) and links PETSc (BSD-2), MUMPS
(CeCILL-C), OpenBLAS and ScaLAPACK (BSD), and optionally libsodium (ISC). The
user manual (`doc/docs/user-manual.pdf`) is licensed CC BY-SA 4.0. OPENFOAM®
is a registered trademark of OpenCFD Limited; this offering is not approved or
endorsed by OpenCFD Limited.

This work is based on the PhD thesis *Space-Time Window Reconstruction in
High-Performance Numeric Simulations: Application for CFD*, where the ideas
were first demonstrated and explored. Life depends on water, and modern life
depends on moving it — computational fluid dynamics is the science that makes
that movement efficient, safe, and possible at scale. Made with ❤️ at
Politehnica University of Timișoara, Romania, as libre software. A warm thank
you goes to The Institute of Fluid Mechanics and Hydraulic Machinery,
University of Stuttgart.
