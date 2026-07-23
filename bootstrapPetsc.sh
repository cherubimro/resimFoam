#!/bin/sh
#
# Copyright (C) 2024-2026 Alin-Adrian Anton <alin.anton@upt.ro>
# Part of resimFoam (GPLv3, see COPYING), built on OpenFOAM.
#
#------------------------------------------------------------------------------
# resimFoam: build a PETSc that pimpleFoamPrecise can link against.
#
# Allwmake only checks PETSc and reports what is wrong with it; this builds a
# correct one.  Run it once from a shell with the OpenFOAM environment sourced,
# then export the PETSC_ARCH it reports and run ./Allwmake.
#
# Usage:
#     . /path/to/openfoam/etc/bashrc
#     export PETSC_DIR=/path/to/petsc-source
#     ./bootstrapPetsc.sh [PETSC_ARCH]        # default arch: arch-linux-c-opt
#
# Re-running is safe: if the arch already has MUMPS and OpenMP it reports that
# and exits without rebuilding.  Pass a new PETSC_ARCH to build alongside an
# existing one rather than over it.
#
# The configure line and the reasoning behind each flag are documented at the
# top of Allwmake's PETSc section.  Keep the two in step.
#------------------------------------------------------------------------------
cd "${0%/*}" || exit 1

petscArch=${1:-${PETSC_ARCH:-arch-linux-c-opt}}

# --- Preconditions -----------------------------------------------------------
[ -n "$WM_PROJECT_DIR" ] || {
    echo "bootstrapPetsc: OpenFOAM environment not set -- source etc/bashrc first" 1>&2
    echo "                (e.g. . /usr/lib/openfoam/openfoam2512/etc/bashrc)" 1>&2
    exit 1
}

# PETSc must use OpenFOAM's MPI: the two are linked into one binary.
[ -n "$MPI_ARCH_PATH" ] && [ -d "$MPI_ARCH_PATH" ] || {
    echo "bootstrapPetsc: MPI_ARCH_PATH not set or not a directory." 1>&2
    echo "                OpenFOAM should export it (WM_MPLIB=${WM_MPLIB:-unset})." 1>&2
    echo "                PETSc must be built against that same MPI." 1>&2
    exit 1
}

# How PETSc is told which MPI to use depends on the distro's OpenMPI layout.
#
#   Unified prefix (SUSE HPC, Spack, most clusters): bin/, include/ and lib/
#   all sit under MPI_ARCH_PATH.  --with-mpi-dir works and is what the strict-0
#   validation on the development machine used.
#
#   Split layout (Debian/Ubuntu): MPI_ARCH_PATH holds only include/ and lib/;
#   the wrappers live in /usr/bin and the Fortran bindings under a separate
#   multiarch path.  --with-mpi-dir then finds the C parts but not the Fortran
#   ones and configure dies with "mpi_init() could not be located".  The MPI
#   compiler wrappers know all of it, so use them instead.
#
# On both, the wrappers OpenFOAM put on PATH are OpenFOAM's own MPI, so either
# form keeps PETSc and OpenFOAM on the same MPI.
if [ -x "$MPI_ARCH_PATH/bin/mpicc" ]
then
    mpiConfigure="--with-mpi-dir=$MPI_ARCH_PATH"
    mpiKind="unified prefix ($MPI_ARCH_PATH)"
else
    for _w in mpicc mpicxx mpif90
    do
        command -v "$_w" >/dev/null 2>&1 || {
            echo "bootstrapPetsc: MPI_ARCH_PATH ($MPI_ARCH_PATH) has no bin/mpicc" 1>&2
            echo "                and '$_w' is not on PATH either -- cannot locate" 1>&2
            echo "                OpenFOAM's MPI compiler wrappers.  Install the MPI" 1>&2
            echo "                development package (libopenmpi-dev on Debian/Ubuntu)." 1>&2
            exit 1
        }
    done
    mpiConfigure="--with-cc=mpicc --with-cxx=mpicxx --with-fc=mpif90"
    mpiKind="split layout via wrappers ($(command -v mpicc))"
fi

[ -n "$PETSC_DIR" ] && [ -d "$PETSC_DIR" ] || {
    echo "bootstrapPetsc: set PETSC_DIR to a PETSc source tree first" 1>&2
    echo "                (git clone -b release https://gitlab.com/petsc/petsc)" 1>&2
    exit 1
}

[ -x "$PETSC_DIR/configure" ] || {
    echo "bootstrapPetsc: no executable configure in $PETSC_DIR" 1>&2
    echo "                PETSC_DIR must be a PETSc source tree, not an install." 1>&2
    exit 1
}

# All hard dependencies of the configure below, each of which otherwise fails
# deep in PETSc rather than here:
#   gfortran  MUMPS is Fortran, and OpenBLAS ships the Fortran LAPACK layer
#   python3   PETSc's configure interpreter (bare "env: python3" without it)
#   cmake     PETSc builds --download-scalapack with CMake
for _cc in gcc g++ gfortran make python3 cmake
do
    command -v "$_cc" >/dev/null 2>&1 || {
        echo "bootstrapPetsc: '$_cc' not found -- install it and rerun" 1>&2
        exit 1
    }
done

# CMake >= 3.26: newer PETSc bundles a ScaLAPACK whose CMakeLists requires it
# (PETSc 3.25 does; 3.22 did not).  If the system cmake is older, have PETSc
# download and build its own rather than failing configure.
cmakeDownload=
cmVer=$(cmake --version 2>/dev/null | sed -n 's/.*version \([0-9][0-9]*\.[0-9][0-9]*\).*/\1/p' | head -1)
cmMaj=${cmVer%%.*}; cmMin=${cmVer#*.}
if [ -n "$cmMaj" ] && { [ "$cmMaj" -lt 3 ] || { [ "$cmMaj" -eq 3 ] && [ "$cmMin" -lt 26 ]; }; }
then
    echo "bootstrapPetsc: system cmake $cmVer < 3.26 -- adding --download-cmake" 1>&2
    cmakeDownload="--download-cmake"
fi

# --- Already built? ----------------------------------------------------------
petscConf="$PETSC_DIR/$petscArch/include/petscconf.h"
if [ -f "$petscConf" ] \
&& grep -q "PETSC_HAVE_MUMPS" "$petscConf" \
&& grep -q "PETSC_HAVE_OPENMP" "$petscConf"
then
    echo "bootstrapPetsc: $PETSC_DIR/$petscArch already has MUMPS and OpenMP."
    echo "                Nothing to do.  To use it:"
    echo "                  export PETSC_DIR=$PETSC_DIR"
    echo "                  export PETSC_ARCH=$petscArch"
    echo "                  ./Allwmake"
    echo "                Pass a different PETSC_ARCH to build a separate one."
    exit 0
fi

if [ -d "$PETSC_DIR/$petscArch" ]
then
    echo "bootstrapPetsc: WARNING -- $PETSC_DIR/$petscArch exists but lacks MUMPS" 1>&2
    echo "                and/or OpenMP.  It will be rebuilt in place, replacing" 1>&2
    echo "                the libraries currently there.  Interrupt now and pass a" 1>&2
    echo "                different PETSC_ARCH if you want to keep it." 1>&2
fi

# --- Configure and build -----------------------------------------------------
# Flags are explained at the top of Allwmake's PETSc section.  In short:
# OpenFOAM's MPI (never a downloaded one), MUMPS with its mandatory ScaLAPACK,
# and -- the load-bearing choice -- MUMPS built SEQUENTIAL (no --with-openmp).
# mode-1 strict-0 is the gold law and needs MUMPS on one thread; MUMPS is only
# ever used for strict-0 here, so threaded MUMPS has no use case and can only
# break bit-exactness at OMP>1.  OpenBLAS is threaded via pthreads
# (--download-openblas-use-pthreads, OPENBLAS_NUM_THREADS) so the dense kernels
# inside MUMPS's serial factorization still parallelize.
echo "bootstrapPetsc: configuring PETSc in $PETSC_DIR"
echo "                arch: $petscArch"
echo "                mpi:  $mpiKind"
echo "                mumps: sequential; openblas: pthreads"

cd "$PETSC_DIR" || exit 1

# shellcheck disable=SC2086  # $mpiConfigure and $cmakeDownload are intentionally word-split
./configure \
    PETSC_ARCH="$petscArch" \
    --with-debugging=0 \
    $mpiConfigure \
    --download-openblas --download-openblas-use-pthreads \
    --download-mumps \
    --download-scalapack \
    $cmakeDownload \
|| {
    echo "bootstrapPetsc: configure failed -- see $PETSC_DIR/configure.log" 1>&2
    exit 1
}

make PETSC_DIR="$PETSC_DIR" PETSC_ARCH="$petscArch" all || {
    echo "bootstrapPetsc: build failed -- see $PETSC_DIR/$petscArch/lib/petsc/conf/make.log" 1>&2
    exit 1
}

# --- Verify what was produced ------------------------------------------------
# Configure can succeed while silently omitting a package, so check the result
# rather than the exit status.
rc=0
grep -q "PETSC_HAVE_MUMPS" "$petscConf" || {
    echo "bootstrapPetsc: built, but MUMPS is missing from $petscConf" 1>&2
    rc=1
}
# Deliberately NOT requiring PETSC_HAVE_OPENMP: this build omits --with-openmp
# so MUMPS stays sequential (strict-0 at any OMP width).  The absence of OpenMP
# is intended, not a defect.
[ -f "$PETSC_DIR/$petscArch/include/mpi.h" ] && {
    echo "bootstrapPetsc: built, but PETSc installed its own mpi.h -- it did not" 1>&2
    echo "                use $MPI_ARCH_PATH and will clash with OpenFOAM's MPI" 1>&2
    rc=1
}
[ "$rc" -eq 0 ] || exit 1

echo
echo "bootstrapPetsc: done.  To build resimFoam against it:"
echo "                  export PETSC_DIR=$PETSC_DIR"
echo "                  export PETSC_ARCH=$petscArch"
echo "                  ./Allwmake"
echo "                Add those two exports to your shell profile to make it stick."
