# resimFoam Docker image — build C (sequential MUMPS + pthreads OpenBLAS).
# Line-for-line mirror of resimFoam.def; see that file and container/README.md
# for the reasoning behind every step.
#
# BUILD FROM THE REPOSITORY ROOT (COPY context must be the repo root, like the
# .def's %files):
#     docker build -f container/Dockerfile -t resimfoam:2512 .
#
# For the cluster, convert to an Apptainer .sif (no second recipe to maintain):
#     apptainer build resimFoam.sif docker-daemon://resimfoam:2512
#
# Docker needs a root daemon (HPC compute nodes do not allow it), so this is a
# local-dev / CI / registry artifact; the .sif is what runs on the cluster.
#------------------------------------------------------------------------------
FROM opencfd/openfoam-dev:2512

# PETSc build dependencies the OpenFOAM image lacks (see resimFoam.def):
#   python3 (configure is Python), cmake (--download-scalapack), git
#   (--download-openblas clones), gfortran (MUMPS + OpenBLAS LAPACK), patch,
#   bzip2.  Ubuntu 24.04's cmake is 3.28, new enough for ScaLAPACK.
RUN apt-get update \
 && apt-get install -y --no-install-recommends \
      gfortran git ca-certificates make python3 cmake patch bzip2 \
 && rm -rf /var/lib/apt/lists/*

# Copy the working tree (a .dockerignore at the repo root keeps out the .sif,
# build artifacts and testcase run output).
COPY . /opt/resimFoam

# Pin PETSc to the verified version -- resimFoam has no PETSC_VERSION guards.
ARG PETSC_VERSION=v3.25.3

# Build PETSc (build C, via bootstrapPetsc.sh) + resimFoam, then relocate the
# binaries and libresimFoam.so into the system FOAM_APPBIN/FOAM_LIBBIN so they
# are found regardless of the run-time $HOME (see resimFoam.def for why).
RUN set -e; \
    git clone --depth 1 --branch "${PETSC_VERSION}" \
        https://gitlab.com/petsc/petsc.git /opt/petsc; \
    export PETSC_DIR=/opt/petsc; \
    export PETSC_ARCH=arch-linux-c-opt; \
    set +e; . /usr/lib/openfoam/openfoam2512/etc/bashrc; set -e; \
    cd /opt/resimFoam; \
    ./bootstrapPetsc.sh "$PETSC_ARCH"; \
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
    OPENBLAS_NUM_THREADS=1

# Source the OpenFOAM environment for every command, then run it.
ENTRYPOINT ["/bin/bash", "-c", \
    ". /usr/lib/openfoam/openfoam2512/etc/bashrc; exec \"$@\"", "bash"]
CMD ["pimpleFoamPrecise", "-help"]
