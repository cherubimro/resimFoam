#!/bin/sh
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

[ -f "$MPI_ARCH_PATH/include/mpi.h" ] || {
    echo "bootstrapPetsc: no mpi.h under $MPI_ARCH_PATH" 1>&2
    echo "                The MPI runtime is installed but its development" 1>&2
    echo "                headers are not.  Install the matching -devel package" 1>&2
    echo "                (find it with: rpm -qf \$MPI_ARCH_PATH/bin/mpirun," 1>&2
    echo "                 or dpkg -S on Debian derivatives) and rerun." 1>&2
    exit 1
}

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

# gfortran is not optional: MUMPS is Fortran, and OpenBLAS ships the Fortran
# LAPACK layer.  Both are built below.
for _cc in gcc g++ gfortran make
do
    command -v "$_cc" >/dev/null 2>&1 || {
        echo "bootstrapPetsc: '$_cc' not found -- install it and rerun" 1>&2
        exit 1
    }
done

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
# OpenFOAM's MPI (never a downloaded one), OpenBLAS built USE_OPENMP=1 so
# OMP_NUM_THREADS is the only threading knob, and MUMPS with its mandatory
# ScaLAPACK dependency.
echo "bootstrapPetsc: configuring PETSc in $PETSC_DIR"
echo "                arch: $petscArch"
echo "                mpi:  $MPI_ARCH_PATH"

cd "$PETSC_DIR" || exit 1

./configure \
    PETSC_ARCH="$petscArch" \
    --with-debugging=0 \
    --with-openmp \
    --with-mpi-dir="$MPI_ARCH_PATH" \
    --download-openblas \
    --download-mumps \
    --download-scalapack \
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
grep -q "PETSC_HAVE_OPENMP" "$petscConf" || {
    echo "bootstrapPetsc: built, but OpenMP is missing -- BLAS threading would" 1>&2
    echo "                then need a separate OPENBLAS_NUM_THREADS knob" 1>&2
    rc=1
}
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
