# resimFoam Docker image — OpenFOAM v2606 + PETSc 3.25.3, build C (sequential
# MUMPS + pthreads OpenBLAS).  Line-for-line mirror of resimFoam.def.
#
# BUILD FROM THE REPOSITORY ROOT (COPY context must be the repo root):
#     docker build -f container/Dockerfile -t resimfoam:2606 .
#
# For the cluster, convert to an Apptainer .sif:
#     apptainer build resimFoam.sif docker-daemon://resimfoam:2606
#
# Base note: OpenCFD has no prebuilt v2606 Docker image yet (newest is :2512), so
# this installs ESI's official v2606 binaries from openfoam.com's own apt repo
# onto a plain ubuntu:24.04 base (same Ubuntu 24.04 / gcc 13 the :2512 image
# uses).  When opencfd ships openfoam-dev:2606, this can revert to a one-line
# FROM.  Docker needs a root daemon (HPC nodes forbid it) -> local-dev/CI/
# registry artifact; the .sif is what runs on the cluster.
#------------------------------------------------------------------------------
FROM ubuntu:24.04

# OpenFOAM v2606 from openfoam.com's apt repo + the PETSc build dependencies.
#   openfoam2606-{default,dev,tools}  ESI v2606: libs, wmake/headers, utilities
#   python3  PETSc configure is Python;  cmake  --download-scalapack (24.04 has
#   3.28 >= 3.26, so no --download-cmake);  git  --download-openblas clones;
#   gfortran MUMPS + OpenBLAS LAPACK;  patch/bzip2 PETSc package builds;
#   libopenmpi-dev  the OpenMPI HEADERS (mpi.h) -- openfoam2606 pulls the MPI
#   runtime but not the dev headers resimFoam needs to compile (petscsys.h
#   includes mpi.h); the prebuilt opencfd image bundled them, a plain base does not.
#   python3-numpy python3-matplotlib  the validation plotters.  PLOTTER defaults
#   to `auto`, and gnuplot/xmgrace are absent from this image, so without these
#   the campaign silently writes .dat only and produces NO figures at all.
#   wget      reference-data/fetch-reference-data.sh prefers it; without it the
#             script silently takes its curl fallback, a different code path
#             (the ERCOFTAC host refuses curl's DEFAULT agent -- the script
#             passes a browser one, verified working, but wget is the tested path)
#   util-linux  lscpu, which run-validation.sh uses to derive PHYSICAL cores for
#             the NPROCS/RPROCS defaults.  Without it the fallback chain ends at
#             the LOGICAL count and silently oversubscribes 2x on SMT hosts.
RUN export DEBIAN_FRONTEND=noninteractive; \
    apt-get update && apt-get install -y --no-install-recommends \
        ca-certificates curl wget gnupg gfortran git make python3 cmake patch bzip2 \
        python3-numpy python3-matplotlib util-linux \
        libopenmpi-dev libsodium-dev; \
    curl -s https://dl.openfoam.com/add-debian-repo.sh | bash; \
    apt-get update && apt-get install -y --no-install-recommends \
        openfoam2606-default openfoam2606-dev openfoam2606-tools; \
    rm -rf /var/lib/apt/lists/*

# Copy the working tree (a repo-root .dockerignore keeps out the .sif, build
# artifacts and testcase run output).
COPY . /opt/resimFoam

# Pin PETSc to the verified version -- resimFoam has no PETSC_VERSION guards.
ARG PETSC_VERSION=v3.25.3

# Build PETSc (build C via bootstrapPetsc.sh) + resimFoam, then relocate the
# binaries and libresimFoam.so into the system FOAM_APPBIN/FOAM_LIBBIN so they
# are found regardless of the run-time $HOME.
RUN set -e; \
    git clone --depth 1 --branch "${PETSC_VERSION}" \
        https://gitlab.com/petsc/petsc.git /opt/petsc; \
    export PETSC_DIR=/opt/petsc; \
    export PETSC_ARCH=arch-linux-c-opt; \
    set +e; . /usr/lib/openfoam/openfoam2606/etc/bashrc; set -e; \
    cd /opt/resimFoam; \
    ./bootstrapPetsc.sh "$PETSC_ARCH"; \
    # apt OpenFOAM sets MPI_ARCH_PATH=/usr, but Ubuntu keeps mpi.h in the
    # openmpi multiarch subdir; point Make/options' PETSC_MPI_INC at the real
    # dir (it honours an exported value via ?=) so petscsys.h finds mpi.h.
    export PETSC_MPI_INC="$(dirname "$(find /usr -name mpi.h -path '*openmpi*' 2>/dev/null | head -1)")"; \
    export FOAM_USE_SODIUM=1; \
    ./Allwmake; \
    cp -a "$FOAM_USER_APPBIN"/. "$FOAM_APPBIN"/; \
    cp -a "$FOAM_USER_LIBBIN"/. "$FOAM_LIBBIN"/; \
    for a in pimpleFoamPrecise resimPotential resimInit resimCompare; do \
        [ -x "$FOAM_APPBIN/$a" ] || { echo "Dockerfile: $a missing after relocate" 1>&2; exit 1; }; \
    done; \
    [ -e "$FOAM_LIBBIN/libresimFoam.so" ] || { echo "Dockerfile: libresimFoam.so missing" 1>&2; exit 1; }; \
    grep -qE "PETSC_HAVE_OPENMP\b" /opt/petsc/arch-linux-c-opt/include/petscconf.h \
        && { echo "Dockerfile: MUMPS is threaded -- strict-0 unsafe" 1>&2; exit 1; } || true

# Runtime: sequential-MUMPS build -> two threading knobs, both default 1 (the
# strict-0 baseline).  MUMPS is sequential, so strict-0 holds at any values;
# these defaults just avoid a silent parallel run.  OPENBLAS_NUM_THREADS unset
# would let pthreads OpenBLAS grab every core.
ENV PETSC_DIR=/opt/petsc \
    PETSC_ARCH=arch-linux-c-opt \
    OMP_NUM_THREADS=1 \
    OPENBLAS_NUM_THREADS=1 \
    OMPI_ALLOW_RUN_AS_ROOT=1 \
    OMPI_ALLOW_RUN_AS_ROOT_CONFIRM=1
# The two OMPI_ variables: the image runs as root by default, and Open MPI's
# mpirun refuses root without them (every parallel run of the tests and the
# tutorials then stops at once).  Under rootless Podman, root in the container
# is the calling user; with `docker run --user ...` they are simply unused.

# Source the OpenFOAM environment for every command, then run it.  As in the
# .def's %runscript: OpenFOAM's etc/bashrc PARSES the positional parameters it
# is sourced with, and here those are the user's command -- sourced with them,
# the bashrc runs the command once itself and `exec` runs it again.  So stash
# the arguments, source with an empty "$@", then restore them.  `|| true`: the
# bashrc is not safe under a caller's set -e.
ENTRYPOINT ["/bin/bash", "-c", \
    "resim_argv=(\"$@\"); set --; . /usr/lib/openfoam/openfoam2606/etc/bashrc || true; exec \"${resim_argv[@]}\"", "bash"]
CMD ["pimpleFoamPrecise", "-help"]
