/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | resimFoam: 4D simulation-window reconstruction
   \\    /   O peration     | built on OpenFOAM
    \\  /    A nd           | https://dev.cs.upt.ro/alin.anton/resimFoam
     \\/     M anipulation  |
-------------------------------------------------------------------------------
    Copyright (C) 2024-2026 Alin-Adrian Anton <alin.anton@upt.ro>
-------------------------------------------------------------------------------
License
    This file is part of resimFoam, which builds on OpenFOAM.

    resimFoam is free software: you can redistribute it and/or modify it
    under the terms of the GNU General Public License as published by
    the Free Software Foundation, either version 3 of the License, or
    (at your option) any later version.

    resimFoam is distributed in the hope that it will be useful, but
    WITHOUT ANY WARRANTY; without even the implied warranty of
    MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the GNU
    General Public License for more details.

    You should have received a copy of the GNU General Public License
    along with resimFoam.  If not, see <http://www.gnu.org/licenses/>.

Description
    Direct solver wrapper using PETSc MUMPS for OpenFOAM's lduMatrix.
    Converts ldu format to PETSc AIJ and solves with MUMPS direct factorization.
    Ghost cells are pinned as Dirichlet (identity rows).

    Supports both serial (PETSC_COMM_SELF) and MPI-parallel MUMPS.
    In parallel mode, rank 0 owns all matrix rows and provides all data;
    MUMPS distributes the factorization across ranks via ScaLAPACK.

\*---------------------------------------------------------------------------*/

#ifndef directSolve_H
#define directSolve_H

#include <petscksp.h>
#include <fenv.h>
#include "lduMatrix.H"
#include "lduAddressing.H"
#include "scalarField.H"
#include "labelList.H"
#include "boolList.H"

namespace Foam
{

// Bitwise equality of two doubles (memcmp semantics).
// Used by the factor-reuse gate: numeric factor reuse is valid ONLY when
// the matrix is bit-identical to the factored one.  +0.0 vs -0.0 and
// differing NaN payloads compare UNEQUAL (conservative: forces refactor).
inline bool mumpsBitEq(const double a, const double b)
{
    unsigned long long ua, ub;
    __builtin_memcpy(&ua, &a, sizeof(double));
    __builtin_memcpy(&ub, &b, sizeof(double));
    return ua == ub;
}

// Concrete lduAddressing with stored owner/neighbour lists.
// Used to create a reduced-size addressing from source mesh faces
// that connect cells within the sourceCellMap subset.
class ReducedAddressing
:
    public lduAddressing
{
    labelList lower_;
    labelList upper_;

public:

    ReducedAddressing
    (
        label nCells,
        const labelList& lower,
        const labelList& upper
    )
    :
        lduAddressing(nCells),
        lower_(lower),
        upper_(upper)
    {}

    virtual ~ReducedAddressing() = default;

    const labelUList& lowerAddr() const { return lower_; }
    const labelUList& upperAddr() const { return upper_; }

    const labelUList& patchAddr(const label) const
    {
        static const labelList empty;
        return empty;
    }

    const lduSchedule& patchSchedule() const
    {
        static const lduSchedule empty;
        return empty;
    }
};


class DirectSolver
{
    Mat A_;
    KSP ksp_;
    Vec b_, x_;
    bool initialized_;
    bool symmetric_;
    bool matrixDirty_;  // true when matrix values changed, needs re-factorization
    label nRows_;

    // MPI communicator and rank info
    MPI_Comm comm_;
    PetscMPIInt commRank_;
    PetscMPIInt commSize_;

    // Per-row non-zero counts for preallocation
    labelList dNnz_;  // diagonal block
    labelList oNnz_;  // off-diagonal block (always 0 for sequential)

    // Direct CSR index maps (avoid MatSetValues overhead)
    labelList diagIdx_;       // CSR value index for diagonal of each row
    labelList faceUpperIdx_;  // CSR value index for upper[f] (row=owner, col=neighbour)
    labelList faceLowerIdx_;  // CSR value index for lower[f] (row=neighbour, col=owner)

    word tag_;

    // Threaded-MUMPS evidence (g3-parallel-port): wall time spent inside
    // KSPSolve, split into calls that include a numerical refactorization
    // (matrix values changed) and back/forward-solve-only calls. Printed
    // once by destroy(). Timing is log-only: no effect on field bytes.
    double tFactorSolve_ = 0.0;   // seconds, KSPSolve incl. refactorization
    double tSolveOnly_ = 0.0;     // seconds, KSPSolve reusing factors
    label nFactorSolve_ = 0;
    label nSolveOnly_ = 0;
    bool firstFactorReported_ = false;

    // Exactness-safe factor reuse (perf-mumps-reuse): when the candidate
    // matrix passed to solve() is BIT-IDENTICAL (memcmp semantics on every
    // pattern slot, ghost masking included) to the matrix currently loaded
    // and factored, skip the value refill / assembly / KSPSetOperators so
    // PETSc keeps the existing MUMPS factors and KSPSolve performs the
    // back/forward substitution only (JOB=3).  Reuse is gated on exact
    // bitwise equality — never on a tolerance — so the solve output is
    // the one the factored matrix defines either way.  Both members of a
    // congruent pair run this same code on bit-identical streams, hence
    // make identical reuse decisions (pair-symmetric by construction).
    bool reuseFactor_ = true;     // opt-out via setFactorReuse(false)
    bool haveFactor_ = false;     // KSP holds factors of the live CSR values
    double tReuse_ = 0.0;         // seconds, KSPSolve on reused factors
    label nReuse_ = 0;            // solve() calls that reused the factors

    // Per-call census printing (perf-census-gate): the per-call
    // "factor+solve #N" / "reused factor #N" / first-factor stats lines
    // are opt-in (PIMPLE { directSolverCensus true; }) — on a production
    // window they amount to ~10 log lines per time step.  The counters
    // and timers above stay live regardless; the end-of-run timing
    // summary in destroy() is always printed.
    bool census_ = false;         // opt-in via setCensus(true)

public:

    DirectSolver(bool symmetric, MPI_Comm comm = PETSC_COMM_SELF)
    :
        A_(nullptr),
        ksp_(nullptr),
        b_(nullptr),
        x_(nullptr),
        initialized_(false),
        symmetric_(symmetric),
        matrixDirty_(true),
        nRows_(0),
        comm_(comm),
        commRank_(0),
        commSize_(1),
        tag_("unknown")
    {
        MPI_Comm_rank(comm_, &commRank_);
        MPI_Comm_size(comm_, &commSize_);
    }

    ~DirectSolver()
    {
        destroy();
    }

    void setTag(const word& t) { tag_ = t; }

    // Enable/disable the bit-identical-matrix factor reuse (default on).
    void setFactorReuse(bool b) { reuseFactor_ = b; }

    // Enable/disable per-call census log lines (default off).
    void setCensus(bool b) { census_ = b; }

    // A failed direct solve must abort the run: continuing fills the
    // field with invalid values (NaN) that a bit-exactness workflow
    // would silently propagate.  Typical cause is MUMPS out of
    // workspace/memory, INFOG(1) = -9 or -19.
    void checkConverged(const char* phase)
    {
        KSPConvergedReason reason;
        KSPGetConvergedReason(ksp_, &reason);
        if (reason >= 0) return;

        // Best-effort MUMPS diagnostics from the factored matrix
        PetscInt ig1 = 0, ig2 = 0;
        {
            PC pc = nullptr;
            Mat F = nullptr;
            if (!KSPGetPC(ksp_, &pc) && pc && !PCFactorGetMatrix(pc, &F) && F)
            {
                MatMumpsGetInfog(F, 1, &ig1);
                MatMumpsGetInfog(F, 2, &ig2);
            }
        }

        FatalErrorInFunction
            << "MUMPS[" << tag_ << "] direct solve FAILED (" << phase
            << "): KSPConvergedReason = " << int(reason)
            << ", MUMPS INFOG(1) = " << int(ig1)
            << ", INFOG(2) = " << int(ig2) << nl
            << "Negative INFOG(1) (-9/-19) means MUMPS ran out of"
            << " workspace/memory." << nl
            << "Remedies: more memory headroom (one pair member per"
            << " node), fewer concurrent jobs, or a larger ICNTL(14)"
            << " workspace margin." << nl
            << "Aborting instead of continuing with invalid fields."
            << exit(FatalError);
    }

    // Explicit cleanup (call before PetscFinalize)
    void destroy()
    {
        if (initialized_ && (nFactorSolve_ + nSolveOnly_ + nReuse_) > 0)
        {
            // Threaded-MUMPS evidence (log-only)
            Info<< "MUMPS[" << tag_ << "] timing summary: "
                << nFactorSolve_ << " factor+solve calls ("
                << tFactorSolve_ << " s), "
                << nSolveOnly_ << " solve-only calls ("
                << tSolveOnly_ << " s), "
                << nReuse_ << " reused-factor calls ("
                << tReuse_ << " s)" << endl;
            nFactorSolve_ = 0;
            nSolveOnly_ = 0;
            nReuse_ = 0;
        }
        if (ksp_) { KSPDestroy(&ksp_); ksp_ = nullptr; }
        if (A_) { MatDestroy(&A_); A_ = nullptr; }
        if (b_) { VecDestroy(&b_); b_ = nullptr; }
        if (x_) { VecDestroy(&x_); x_ = nullptr; }
        initialized_ = false;
    }

    // Build sparsity pattern and configure MUMPS solver.
    // Called once at startup (or when mesh changes).
    // For parallel mode (commSize_ > 1): addr and nCells must be the
    // full (non-decomposed) mesh data on rank 0.  nCells must be the
    // same global value on all ranks.
    void initPattern(
        const lduAddressing& addr,
        label nCells
    )
    {
        nRows_ = nCells;

        if (commSize_ == 1)
        {
            // ============================================================
            // Serial path (unchanged)
            // ============================================================
            const labelUList& owner = addr.lowerAddr();
            const labelUList& neighbour = addr.upperAddr();
            const label nFaces = owner.size();

            // Count non-zeros per row: 1 (diagonal) + off-diag connections
            dNnz_.setSize(nRows_, 1);  // at least the diagonal
            for (label f = 0; f < nFaces; f++)
            {
                dNnz_[owner[f]]++;
                dNnz_[neighbour[f]]++;
            }

            // Create matrix
            MatCreate(PETSC_COMM_SELF, &A_);
            MatSetSizes(A_, nRows_, nRows_, nRows_, nRows_);
            MatSetType(A_, MATSEQAIJ);
            MatSeqAIJSetPreallocation(A_, 0, dNnz_.cdata());
            MatSetOption(A_, MAT_NEW_NONZERO_ALLOCATION_ERR, PETSC_FALSE);

            // Preallocate with zero values to establish sparsity pattern
            for (label row = 0; row < nRows_; row++)
            {
                PetscInt r = row;
                PetscScalar v = 0.0;
                MatSetValues(A_, 1, &r, 1, &r, &v, INSERT_VALUES);
            }
            for (label f = 0; f < nFaces; f++)
            {
                PetscInt o = owner[f];
                PetscInt n = neighbour[f];
                PetscScalar v = 0.0;
                MatSetValues(A_, 1, &o, 1, &n, &v, INSERT_VALUES);
                MatSetValues(A_, 1, &n, 1, &o, &v, INSERT_VALUES);
            }
            MatAssemblyBegin(A_, MAT_FINAL_ASSEMBLY);
            MatAssemblyEnd(A_, MAT_FINAL_ASSEMBLY);

            // Create vectors
            VecCreateSeq(PETSC_COMM_SELF, nRows_, &b_);
            VecCreateSeq(PETSC_COMM_SELF, nRows_, &x_);

            // Create KSP with PREONLY + MUMPS
            KSPCreate(PETSC_COMM_SELF, &ksp_);
            KSPSetOperators(ksp_, A_, A_);
            KSPSetType(ksp_, KSPPREONLY);

            PC pc;
            KSPGetPC(ksp_, &pc);

            if (symmetric_)
            {
                PCSetType(pc, PCCHOLESKY);
            }
            else
            {
                PCSetType(pc, PCLU);
            }
            PCFactorSetMatSolverType(pc, MATSOLVERMUMPS);

            // MUMPS ordering/reproducibility discipline (g3-parallel-port):
            // ICNTL(13)=1 disables ScaLAPACK on the root front. At one MPI
            // rank the root is processed locally anyway, but the law of the
            // ported execution model pins this explicitly on the path the
            // single-process threaded pair actually runs (previously only
            // the multi-rank path set it). Verified against the serial
            // baseline: byte-identical results at OMP_NUM_THREADS=1.
            PCFactorSetUpMatSolverType(pc);
            {
                Mat F;
                PCFactorGetMatrix(pc, &F);
                MatMumpsSetIcntl(F, 13, 1);
            }

            // Don't call KSPSetUp here — the matrix has zero values at this point.
            // KSPSetUp will be called automatically by the first KSPSolve after
            // actual matrix values are set.

            // --- Build CSR index maps for direct array access ---
            // This avoids per-element MatSetValues (hash lookups + debug assertions)
            const PetscInt* ia;   // row pointers
            const PetscInt* ja;   // column indices
            PetscBool done;
            MatGetRowIJ(A_, 0, PETSC_FALSE, PETSC_FALSE, nullptr, &ia, &ja, &done);

            // Map diagonal entries
            diagIdx_.setSize(nRows_);
            for (label row = 0; row < nRows_; row++)
            {
                for (PetscInt k = ia[row]; k < ia[row + 1]; k++)
                {
                    if (ja[k] == row)
                    {
                        diagIdx_[row] = k;
                        break;
                    }
                }
            }

            // Map face entries: upper[f] at (owner, neighbour), lower[f] at (neighbour, owner)
            faceUpperIdx_.setSize(nFaces);
            faceLowerIdx_.setSize(nFaces);
            for (label f = 0; f < nFaces; f++)
            {
                PetscInt o = owner[f];
                PetscInt n = neighbour[f];

                // Find column n in row o
                for (PetscInt k = ia[o]; k < ia[o + 1]; k++)
                {
                    if (ja[k] == n)
                    {
                        faceUpperIdx_[f] = k;
                        break;
                    }
                }
                // Find column o in row n
                for (PetscInt k = ia[n]; k < ia[n + 1]; k++)
                {
                    if (ja[k] == o)
                    {
                        faceLowerIdx_[f] = k;
                        break;
                    }
                }
            }

            MatRestoreRowIJ(A_, 0, PETSC_FALSE, PETSC_FALSE, nullptr, &ia, &ja, &done);

            initialized_ = true;
            haveFactor_ = false;

            Info<< "DirectSolver::initPattern: " << nRows_ << " rows, "
                << nFaces << " internal faces, "
                << (symmetric_ ? "Cholesky" : "LU") << " + MUMPS" << endl;
        }
        else
        {
            // ============================================================
            // Parallel MUMPS path: rank 0 owns all rows, others own 0.
            // MUMPS distributes factorization across all ranks.
            // ============================================================
            const PetscInt localRows = (commRank_ == 0) ? nRows_ : 0;

            // Count non-zeros per row (rank 0 only)
            label nFaces = 0;
            const labelUList* ownerPtr = nullptr;
            const labelUList* neighbourPtr = nullptr;
            if (commRank_ == 0)
            {
                ownerPtr = &addr.lowerAddr();
                neighbourPtr = &addr.upperAddr();
                nFaces = ownerPtr->size();

                dNnz_.setSize(nRows_, 1);
                for (label f = 0; f < nFaces; f++)
                {
                    dNnz_[(*ownerPtr)[f]]++;
                    dNnz_[(*neighbourPtr)[f]]++;
                }
            }

            // Create distributed matrix (collective)
            MatCreate(comm_, &A_);
            MatSetSizes(A_, localRows, localRows, nRows_, nRows_);
            MatSetType(A_, MATAIJ);

            if (commRank_ == 0)
            {
                MatMPIAIJSetPreallocation(A_, 0, dNnz_.cdata(), 0, nullptr);
            }
            else
            {
                MatMPIAIJSetPreallocation(A_, 0, nullptr, 0, nullptr);
            }
            MatSetOption(A_, MAT_NEW_NONZERO_ALLOCATION_ERR, PETSC_FALSE);

            // Rank 0: fill sparsity pattern via MatSetValues
            if (commRank_ == 0)
            {
                const labelUList& owner = *ownerPtr;
                const labelUList& neighbour = *neighbourPtr;

                for (label row = 0; row < nRows_; row++)
                {
                    PetscInt r = row;
                    PetscScalar v = 0.0;
                    MatSetValues(A_, 1, &r, 1, &r, &v, INSERT_VALUES);
                }
                for (label f = 0; f < nFaces; f++)
                {
                    PetscInt o = owner[f];
                    PetscInt n = neighbour[f];
                    PetscScalar v = 0.0;
                    MatSetValues(A_, 1, &o, 1, &n, &v, INSERT_VALUES);
                    MatSetValues(A_, 1, &n, 1, &o, &v, INSERT_VALUES);
                }
            }

            // Collective assembly
            MatAssemblyBegin(A_, MAT_FINAL_ASSEMBLY);
            MatAssemblyEnd(A_, MAT_FINAL_ASSEMBLY);

            // Create distributed vectors (collective)
            VecCreateMPI(comm_, localRows, nRows_, &b_);
            VecCreateMPI(comm_, localRows, nRows_, &x_);

            // Create KSP with PREONLY + MUMPS (collective)
            KSPCreate(comm_, &ksp_);
            KSPSetOperators(ksp_, A_, A_);
            KSPSetType(ksp_, KSPPREONLY);

            PC pc;
            KSPGetPC(ksp_, &pc);

            if (symmetric_)
            {
                PCSetType(pc, PCCHOLESKY);
            }
            else
            {
                PCSetType(pc, PCLU);
            }
            PCFactorSetMatSolverType(pc, MATSOLVERMUMPS);

            // Set MUMPS ICNTL parameters for reproducibility.
            // Must call PCFactorSetUpMatSolverType first to create
            // the MUMPS factor matrix, then set ICNTLs on it.
            PCFactorSetUpMatSolverType(pc);
            {
                Mat F;
                PCFactorGetMatrix(pc, &F);
                // ICNTL(13)=1: disable ScaLAPACK on root node.
                // Forces sequential dense factorization of the root
                // front, eliminating non-determinism from parallel
                // dense operations.
                MatMumpsSetIcntl(F, 13, 1);
            }

            // --- Build CSR index maps on rank 0 (from diagonal block) ---
            // Since rank 0 owns all rows, the diagonal block of the
            // MPIAIJ matrix IS the full matrix.
            if (commRank_ == 0)
            {
                const labelUList& owner = *ownerPtr;
                const labelUList& neighbour = *neighbourPtr;

                Mat Ad;
                MatMPIAIJGetSeqAIJ(A_, &Ad, NULL, NULL);

                const PetscInt* ia;
                const PetscInt* ja;
                PetscBool done;
                MatGetRowIJ(Ad, 0, PETSC_FALSE, PETSC_FALSE, nullptr, &ia, &ja, &done);

                // Map diagonal entries
                diagIdx_.setSize(nRows_);
                for (label row = 0; row < nRows_; row++)
                {
                    for (PetscInt k = ia[row]; k < ia[row + 1]; k++)
                    {
                        if (ja[k] == row)
                        {
                            diagIdx_[row] = k;
                            break;
                        }
                    }
                }

                // Map face entries
                faceUpperIdx_.setSize(nFaces);
                faceLowerIdx_.setSize(nFaces);
                for (label f = 0; f < nFaces; f++)
                {
                    PetscInt o = owner[f];
                    PetscInt n = neighbour[f];

                    for (PetscInt k = ia[o]; k < ia[o + 1]; k++)
                    {
                        if (ja[k] == n)
                        {
                            faceUpperIdx_[f] = k;
                            break;
                        }
                    }
                    for (PetscInt k = ia[n]; k < ia[n + 1]; k++)
                    {
                        if (ja[k] == o)
                        {
                            faceLowerIdx_[f] = k;
                            break;
                        }
                    }
                }

                MatRestoreRowIJ(Ad, 0, PETSC_FALSE, PETSC_FALSE, nullptr, &ia, &ja, &done);
            }

            initialized_ = true;
            haveFactor_ = false;

            if (commRank_ == 0)
            {
                Info<< "DirectSolver::initPattern: " << nRows_ << " rows, "
                    << nFaces << " internal faces, "
                    << (symmetric_ ? "Cholesky" : "LU") << " + MUMPS"
                    << " (MPI-parallel, " << commSize_ << " ranks)" << endl;
            }
        }
    }

    // Solve A*x = b with ghost rows as Dirichlet.
    // Ghost cells get identity rows; interior cells get ldu coefficients.
    // The RHS for interior rows is: source - sum(A_IG * x_G)
    // (ghost coupling moved to RHS).
    void solve(
        const scalarField& diag,
        const scalarField& upper,
        const scalarField& lower,
        const scalarField& source,
        scalarField& psi,
        const labelList& ghostCellIds,
        const boolList& isGhost,
        const lduAddressing& addr,
        label nCells
    )
    {
        if (!initialized_)
        {
            FatalErrorInFunction
                << "DirectSolver not initialized. Call initPattern() first."
                << exit(FatalError);
        }

        const labelUList& owner = addr.lowerAddr();
        const labelUList& neighbour = addr.upperAddr();
        const label nFaces = owner.size();

        if (commSize_ == 1)
        {
            // ============================================================
            // Serial path
            // ============================================================

            // --- Factor-reuse gate: is the candidate matrix bit-identical
            // to the one currently loaded (and factored)?  Every slot of
            // the sparsity pattern is exactly one of {diag, faceUpper,
            // faceLower}, so comparing those three families (with the same
            // ghost masking the fill would apply) covers the whole matrix.
            // Read-only access: must NOT bump the Mat state counter.
            bool sameMatrix = false;
            if (reuseFactor_ && haveFactor_)
            {
                const PetscScalar* aRead;
                MatSeqAIJGetArrayRead(A_, &aRead);
                sameMatrix = true;
                for (label row = 0; row < nCells; row++)
                {
                    const double cand = isGhost[row] ? 1.0 : diag[row];
                    if (!mumpsBitEq(aRead[diagIdx_[row]], cand))
                    {
                        sameMatrix = false;
                        break;
                    }
                }
                if (sameMatrix)
                {
                    for (label f = 0; f < nFaces; f++)
                    {
                        const bool interior =
                            !isGhost[owner[f]] && !isGhost[neighbour[f]];
                        const double candU = interior ? upper[f] : 0.0;
                        const double candL = interior ? lower[f] : 0.0;
                        if
                        (
                            !mumpsBitEq(aRead[faceUpperIdx_[f]], candU)
                         || !mumpsBitEq(aRead[faceLowerIdx_[f]], candL)
                        )
                        {
                            sameMatrix = false;
                            break;
                        }
                    }
                }
                MatSeqAIJRestoreArrayRead(A_, &aRead);
            }

            if (!sameMatrix)
            {
            // --- Direct CSR array access (avoid MatSetValues overhead) ---
            PetscScalar* aArray;
            MatSeqAIJGetArray(A_, &aArray);

            // Zero all entries
            const PetscInt* ia;
            const PetscInt* ja;
            PetscBool done;
            MatGetRowIJ(A_, 0, PETSC_FALSE, PETSC_FALSE, nullptr, &ia, &ja, &done);
            const PetscInt nnz = ia[nCells];
            for (PetscInt k = 0; k < nnz; k++)
            {
                aArray[k] = 0.0;
            }
            MatRestoreRowIJ(A_, 0, PETSC_FALSE, PETSC_FALSE, nullptr, &ia, &ja, &done);

            // Set diagonal entries
            for (label row = 0; row < nCells; row++)
            {
                aArray[diagIdx_[row]] = isGhost[row] ? 1.0 : diag[row];
            }

            // Set off-diagonal entries for interior-interior faces
            for (label f = 0; f < nFaces; f++)
            {
                if (!isGhost[owner[f]] && !isGhost[neighbour[f]])
                {
                    aArray[faceUpperIdx_[f]] = upper[f];
                    aArray[faceLowerIdx_[f]] = lower[f];
                }
            }

            MatSeqAIJRestoreArray(A_, &aArray);

            // Signal that values changed (but pattern is same)
            MatAssemblyBegin(A_, MAT_FINAL_ASSEMBLY);
            MatAssemblyEnd(A_, MAT_FINAL_ASSEMBLY);
            matrixDirty_ = true;
            }

            // --- Set RHS ---
            PetscScalar* bArray;
            VecGetArray(b_, &bArray);

            for (label row = 0; row < nCells; row++)
            {
                if (isGhost[row])
                {
                    // Ghost: RHS = ghost value (Dirichlet)
                    bArray[row] = psi[row];
                }
                else
                {
                    // Interior: source - A_IG * x_G
                    bArray[row] = source[row];
                }
            }

            // Move ghost coupling to RHS for interior cells
            for (label f = 0; f < nFaces; f++)
            {
                label o = owner[f];
                label n = neighbour[f];

                if (!isGhost[o] && isGhost[n])
                {
                    // Owner is interior, neighbour is ghost
                    bArray[o] -= upper[f] * psi[n];
                }
                else if (isGhost[o] && !isGhost[n])
                {
                    // Owner is ghost, neighbour is interior
                    bArray[n] -= lower[f] * psi[o];
                }
            }

            VecRestoreArray(b_, &bArray);

            // --- Set initial guess from psi ---
            PetscScalar* xArray;
            VecGetArray(x_, &xArray);
            for (label i = 0; i < nCells; i++)
            {
                xArray[i] = psi[i];
            }
            VecRestoreArray(x_, &xArray);

            // --- Solve ---
            // Only signal matrix change when values were actually updated.
            // This avoids re-factorization when solving multiple RHS with same matrix.
            if (matrixDirty_)
            {
                KSPSetOperators(ksp_, A_, A_);
                matrixDirty_ = false;
            }

            // --- Solve ---
            {
                PetscLogDouble t0, t1;
                PetscTime(&t0);
                int savedFPE = fedisableexcept(FE_ALL_EXCEPT);
                KSPSolve(ksp_, b_, x_);
                feclearexcept(FE_ALL_EXCEPT);
                if (savedFPE >= 0) feenableexcept(savedFPE);
                PetscTime(&t1);
                if (sameMatrix)
                {
                    tReuse_ += (t1 - t0);
                    nReuse_++;
                    if (census_)
                    {
                        Info<< "MUMPS[" << tag_ << "] reused factor #"
                            << nReuse_ << ": " << (t1 - t0)
                            << " s (matrix bit-identical)" << endl;
                    }
                }
                else
                {
                    tFactorSolve_ += (t1 - t0);
                    nFactorSolve_++;
                    // Per-call factor timing (log-only census evidence;
                    // opt-in: PIMPLE { directSolverCensus true; })
                    if (census_)
                    {
                        Info<< "MUMPS[" << tag_ << "] factor+solve #"
                            << nFactorSolve_ << ": " << (t1 - t0)
                            << " s" << endl;
                    }
                    if (census_ && !firstFactorReported_)
                    {
                        Info<< "MUMPS[" << tag_ << "] first factor+solve: "
                            << (t1 - t0) << " s (" << nRows_ << " rows)"
                            << endl;
                        // MUMPS cost model evidence (log-only): flops and
                        // factor sizes from the analysis/factorization.
                        PC pcStats;
                        KSPGetPC(ksp_, &pcStats);
                        Mat Fstats;
                        PCFactorGetMatrix(pcStats, &Fstats);
                        PetscReal rg1 = 0, rg3 = 0;
                        PetscInt ig20 = 0, ig29 = 0;
                        MatMumpsGetRinfog(Fstats, 1, &rg1);
                        MatMumpsGetRinfog(Fstats, 3, &rg3);
                        MatMumpsGetInfog(Fstats, 20, &ig20);
                        MatMumpsGetInfog(Fstats, 29, &ig29);
                        Info<< "MUMPS[" << tag_ << "] stats: RINFOG(1)="
                            << rg1 << " RINFOG(3)=" << rg3
                            << " INFOG(20)=" << ig20
                            << " INFOG(29)=" << ig29 << endl;
                        firstFactorReported_ = true;
                    }
                }
                haveFactor_ = true;
            }

            // A failed solve is fatal (NaN fields otherwise)
            checkConverged("solve, serial");

            // --- Copy solution back ---
            const PetscScalar* xResult;
            VecGetArrayRead(x_, &xResult);
            for (label i = 0; i < nCells; i++)
            {
                psi[i] = xResult[i];
            }
            VecRestoreArrayRead(x_, &xResult);
        }
        else
        {
            // ============================================================
            // Parallel MUMPS path
            // ============================================================

            // --- Factor-reuse gate (collective): rank 0 owns all rows, so
            // it alone compares the candidate values (ghost masking
            // included) bitwise against the live diagonal block; the
            // decision is broadcast so every rank takes the same branch.
            int sameMatrixInt = 0;
            if (reuseFactor_ && haveFactor_)
            {
                if (commRank_ == 0)
                {
                    Mat Ad;
                    MatMPIAIJGetSeqAIJ(A_, &Ad, NULL, NULL);

                    const PetscScalar* aRead;
                    MatSeqAIJGetArrayRead(Ad, &aRead);
                    sameMatrixInt = 1;
                    for (label row = 0; row < nCells; row++)
                    {
                        const double cand = isGhost[row] ? 1.0 : diag[row];
                        if (!mumpsBitEq(aRead[diagIdx_[row]], cand))
                        {
                            sameMatrixInt = 0;
                            break;
                        }
                    }
                    if (sameMatrixInt)
                    {
                        for (label f = 0; f < nFaces; f++)
                        {
                            const bool interior =
                                !isGhost[owner[f]] && !isGhost[neighbour[f]];
                            const double candU = interior ? upper[f] : 0.0;
                            const double candL = interior ? lower[f] : 0.0;
                            if
                            (
                                !mumpsBitEq(aRead[faceUpperIdx_[f]], candU)
                             || !mumpsBitEq(aRead[faceLowerIdx_[f]], candL)
                            )
                            {
                                sameMatrixInt = 0;
                                break;
                            }
                        }
                    }
                    MatSeqAIJRestoreArrayRead(Ad, &aRead);
                }
                MPI_Bcast(&sameMatrixInt, 1, MPI_INT, 0, comm_);
            }
            const bool sameMatrix = (sameMatrixInt == 1);

            if (!sameMatrix)
            {
            // Rank 0: fill matrix via CSR on diagonal block
            if (commRank_ == 0)
            {
                Mat Ad;
                MatMPIAIJGetSeqAIJ(A_, &Ad, NULL, NULL);

                PetscScalar* aArray;
                MatSeqAIJGetArray(Ad, &aArray);

                // Zero all entries
                const PetscInt* ia;
                const PetscInt* ja;
                PetscBool done;
                MatGetRowIJ(Ad, 0, PETSC_FALSE, PETSC_FALSE, nullptr, &ia, &ja, &done);
                const PetscInt nnz = ia[nCells];
                for (PetscInt k = 0; k < nnz; k++)
                {
                    aArray[k] = 0.0;
                }
                MatRestoreRowIJ(Ad, 0, PETSC_FALSE, PETSC_FALSE, nullptr, &ia, &ja, &done);

                // Set diagonal entries
                for (label row = 0; row < nCells; row++)
                {
                    aArray[diagIdx_[row]] = isGhost[row] ? 1.0 : diag[row];
                }

                // Set off-diagonal entries for interior-interior faces
                for (label f = 0; f < nFaces; f++)
                {
                    if (!isGhost[owner[f]] && !isGhost[neighbour[f]])
                    {
                        aArray[faceUpperIdx_[f]] = upper[f];
                        aArray[faceLowerIdx_[f]] = lower[f];
                    }
                }

                MatSeqAIJRestoreArray(Ad, &aArray);
            }

            // Signal that values changed (collective)
            MatAssemblyBegin(A_, MAT_FINAL_ASSEMBLY);
            MatAssemblyEnd(A_, MAT_FINAL_ASSEMBLY);
            matrixDirty_ = true;
            }

            // Rank 0: set RHS
            if (commRank_ == 0)
            {
                PetscScalar* bArray;
                VecGetArray(b_, &bArray);

                for (label row = 0; row < nCells; row++)
                {
                    if (isGhost[row])
                    {
                        bArray[row] = psi[row];
                    }
                    else
                    {
                        bArray[row] = source[row];
                    }
                }

                // Move ghost coupling to RHS for interior cells
                for (label f = 0; f < nFaces; f++)
                {
                    label o = owner[f];
                    label n = neighbour[f];

                    if (!isGhost[o] && isGhost[n])
                    {
                        bArray[o] -= upper[f] * psi[n];
                    }
                    else if (isGhost[o] && !isGhost[n])
                    {
                        bArray[n] -= lower[f] * psi[o];
                    }
                }

                VecRestoreArray(b_, &bArray);
            }

            // Rank 0: set initial guess from psi
            if (commRank_ == 0)
            {
                PetscScalar* xArray;
                VecGetArray(x_, &xArray);
                for (label i = 0; i < nCells; i++)
                {
                    xArray[i] = psi[i];
                }
                VecRestoreArray(x_, &xArray);
            }

            // All ranks: signal matrix change
            if (matrixDirty_)
            {
                KSPSetOperators(ksp_, A_, A_);
                matrixDirty_ = false;
            }

            // All ranks: solve
            {
                PetscLogDouble t0, t1;
                PetscTime(&t0);
                int savedFPE = fedisableexcept(FE_ALL_EXCEPT);
                KSPSolve(ksp_, b_, x_);
                feclearexcept(FE_ALL_EXCEPT);
                if (savedFPE >= 0) feenableexcept(savedFPE);
                PetscTime(&t1);
                if (sameMatrix)
                {
                    tReuse_ += (t1 - t0);
                    nReuse_++;
                    if (census_ && commRank_ == 0)
                    {
                        Info<< "MUMPS[" << tag_ << "] reused factor #"
                            << nReuse_ << ": " << (t1 - t0)
                            << " s (matrix bit-identical)" << endl;
                    }
                }
                else
                {
                    tFactorSolve_ += (t1 - t0);
                    nFactorSolve_++;
                    if (census_ && commRank_ == 0)
                    {
                        Info<< "MUMPS[" << tag_ << "] factor+solve #"
                            << nFactorSolve_ << ": " << (t1 - t0)
                            << " s" << endl;
                    }
                }
                haveFactor_ = true;
            }

            // A failed solve is fatal (NaN fields otherwise); the
            // reason is collective, so every rank aborts together
            checkConverged("solve, parallel");

            // Rank 0: copy solution back
            if (commRank_ == 0)
            {
                const PetscScalar* xResult;
                VecGetArrayRead(x_, &xResult);
                for (label i = 0; i < nCells; i++)
                {
                    psi[i] = xResult[i];
                }
                VecRestoreArrayRead(x_, &xResult);
            }

            // Broadcast solution to all ranks so callers on every
            // process see the same result (needed when all ranks run
            // the full OpenFOAM code with the same non-decomposed mesh).
            MPI_Bcast(psi.data(), nCells, MPI_DOUBLE, 0, comm_);
        }
    }

    // Solve with the SAME matrix (no re-assembly, no re-factorization).
    // Only the RHS (source) and initial guess (psi) change.
    // Used for per-component momentum solve where A is the same for Ux, Uy, Uz.
    void solveRHSOnly(
        const scalarField& source,
        scalarField& psi,
        const boolList& isGhost,
        label nCells
    )
    {
        if (commSize_ == 1)
        {
            // ============================================================
            // Serial path (unchanged)
            // ============================================================

            // --- Set RHS ---
            PetscScalar* bArray;
            VecGetArray(b_, &bArray);
            for (label row = 0; row < nCells; row++)
            {
                if (isGhost[row])
                    bArray[row] = psi[row];
                else
                    bArray[row] = source[row];
            }
            VecRestoreArray(b_, &bArray);

            // --- Set initial guess ---
            PetscScalar* xArray;
            VecGetArray(x_, &xArray);
            for (label i = 0; i < nCells; i++)
                xArray[i] = psi[i];
            VecRestoreArray(x_, &xArray);

            // --- Solve (no re-factorization needed) ---
            PetscLogDouble t0, t1;
            PetscTime(&t0);
            int savedFPE = fedisableexcept(FE_ALL_EXCEPT);
            KSPSolve(ksp_, b_, x_);
            feclearexcept(FE_ALL_EXCEPT);
            if (savedFPE >= 0) feenableexcept(savedFPE);
            PetscTime(&t1);
            tSolveOnly_ += (t1 - t0);
            nSolveOnly_++;

            // A failed solve is fatal (NaN fields otherwise)
            checkConverged("solveRHSOnly, serial");

            // --- Copy solution back ---
            const PetscScalar* xResult;
            VecGetArrayRead(x_, &xResult);
            for (label i = 0; i < nCells; i++)
                psi[i] = xResult[i];
            VecRestoreArrayRead(x_, &xResult);
        }
        else
        {
            // ============================================================
            // Parallel MUMPS path
            // ============================================================

            // Rank 0: set RHS
            if (commRank_ == 0)
            {
                PetscScalar* bArray;
                VecGetArray(b_, &bArray);
                for (label row = 0; row < nCells; row++)
                {
                    if (isGhost[row])
                        bArray[row] = psi[row];
                    else
                        bArray[row] = source[row];
                }
                VecRestoreArray(b_, &bArray);
            }

            // Rank 0: set initial guess
            if (commRank_ == 0)
            {
                PetscScalar* xArray;
                VecGetArray(x_, &xArray);
                for (label i = 0; i < nCells; i++)
                    xArray[i] = psi[i];
                VecRestoreArray(x_, &xArray);
            }

            // All ranks: solve (no re-factorization needed)
            int savedFPE = fedisableexcept(FE_ALL_EXCEPT);
            KSPSolve(ksp_, b_, x_);
            feclearexcept(FE_ALL_EXCEPT);
            if (savedFPE >= 0) feenableexcept(savedFPE);

            // A failed solve is fatal (NaN fields otherwise); the
            // reason is collective, so every rank aborts together
            checkConverged("solveRHSOnly, parallel");

            // Rank 0: copy solution back
            if (commRank_ == 0)
            {
                const PetscScalar* xResult;
                VecGetArrayRead(x_, &xResult);
                for (label i = 0; i < nCells; i++)
                    psi[i] = xResult[i];
                VecRestoreArrayRead(x_, &xResult);
            }

            // Broadcast solution to all ranks
            MPI_Bcast(psi.data(), nCells, MPI_DOUBLE, 0, comm_);
        }
    }
};

} // End namespace Foam

#endif

// ************************************************************************* //
