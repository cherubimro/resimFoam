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

\*---------------------------------------------------------------------------*/

#ifndef directSolve_H
#define directSolve_H

#include <petscksp.h>
#include <fenv.h>
#include <sys/time.h>
#include "lduMatrix.H"
#include "lduAddressing.H"
#include "scalarField.H"
#include "labelList.H"
#include "boolList.H"

namespace Foam
{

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

    // Per-row non-zero counts for preallocation
    labelList dNnz_;  // diagonal block
    labelList oNnz_;  // off-diagonal block (always 0 for sequential)

    // Direct CSR index maps (avoid MatSetValues overhead)
    labelList diagIdx_;       // CSR value index for diagonal of each row
    labelList faceUpperIdx_;  // CSR value index for upper[f] (row=owner, col=neighbour)
    labelList faceLowerIdx_;  // CSR value index for lower[f] (row=neighbour, col=owner)

public:

    DirectSolver(bool symmetric)
    :
        A_(nullptr),
        ksp_(nullptr),
        b_(nullptr),
        x_(nullptr),
        initialized_(false),
        symmetric_(symmetric),
        matrixDirty_(true),
        nRows_(0)
    {}

    ~DirectSolver()
    {
        destroy();
    }

    // Explicit cleanup (call before PetscFinalize)
    void destroy()
    {
        if (ksp_) { KSPDestroy(&ksp_); ksp_ = nullptr; }
        if (A_) { MatDestroy(&A_); A_ = nullptr; }
        if (b_) { VecDestroy(&b_); b_ = nullptr; }
        if (x_) { VecDestroy(&x_); x_ = nullptr; }
        initialized_ = false;
    }

    // Build sparsity pattern and configure MUMPS solver.
    // Called once at startup (or when mesh changes).
    void initPattern(
        const lduAddressing& addr,
        label nCells
    )
    {
        nRows_ = nCells;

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

        // Don't call KSPSetUp here — the matrix has zero values at this point.
        // KSPSetUp will be called automatically by the first KSPSolve after
        // actual matrix values are set.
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

        Info<< "DirectSolver::initPattern: " << nRows_ << " rows, "
            << nFaces << " internal faces, "
            << (symmetric_ ? "Cholesky" : "LU") << " + MUMPS" << endl;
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

        // --- Direct CSR array access (avoid MatSetValues overhead) ---
        struct timeval tv0, tv1, tv2, tv3;
        gettimeofday(&tv0, nullptr);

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

        gettimeofday(&tv1, nullptr);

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

        gettimeofday(&tv2, nullptr);

        // Separate KSPSetUp (MUMPS analysis+factorization) from
        // KSPSolve (triangular solve) for timing diagnostics.
        struct timeval tvSetup;
        {
            int savedFPE = fedisableexcept(FE_ALL_EXCEPT);
            KSPSetUp(ksp_);
            feclearexcept(FE_ALL_EXCEPT);
            if (savedFPE >= 0) feenableexcept(savedFPE);
        }
        gettimeofday(&tvSetup, nullptr);

        // Query MUMPS diagnostics after setup
        {
            PC pc;
            KSPGetPC(ksp_, &pc);
            Mat F;
            PCFactorGetMatrix(pc, &F);

            PetscInt infog7 = -1, infog14 = -1, infog29 = -1;
            PetscInt infog15 = -1, infog16 = -1, infog17 = -1;
            MatMumpsGetInfog(F, 7, &infog7);   // ordering used
            MatMumpsGetInfog(F, 14, &infog14);  // estimated workspace MB
            MatMumpsGetInfog(F, 15, &infog15);  // estimated memory for factorization (MB)
            MatMumpsGetInfog(F, 16, &infog16);  // effective memory for factorization (MB)
            MatMumpsGetInfog(F, 17, &infog17);  // estimated memory for solution (MB)
            MatMumpsGetInfog(F, 29, &infog29);  // effective space in MB

            PetscInt info11 = -1, info27 = -1;
            MatMumpsGetInfo(F, 11, &info11);  // order of largest frontal matrix
            MatMumpsGetInfo(F, 27, &info27);  // effective number of entries in factors

            Info<< "  MUMPS info: ordering=" << infog7
                << " estWorkMB=" << infog14
                << " estFactMB=" << infog15
                << " effFactMB=" << infog16
                << " estSolveMB=" << infog17
                << " effSpaceMB=" << infog29
                << " maxFront=" << info11
                << " factEntries=" << info27
                << endl;
        }

        // Triangular solve only
        {
            int savedFPE = fedisableexcept(FE_ALL_EXCEPT);
            KSPSolve(ksp_, b_, x_);
            feclearexcept(FE_ALL_EXCEPT);
            if (savedFPE >= 0) feenableexcept(savedFPE);
        }

        gettimeofday(&tv3, nullptr);

        double assemblyMs = (tv1.tv_sec - tv0.tv_sec)*1000.0
            + (tv1.tv_usec - tv0.tv_usec)/1000.0;
        double rhsMs = (tv2.tv_sec - tv1.tv_sec)*1000.0
            + (tv2.tv_usec - tv1.tv_usec)/1000.0;
        double setupMs = (tvSetup.tv_sec - tv2.tv_sec)*1000.0
            + (tvSetup.tv_usec - tv2.tv_usec)/1000.0;
        double triangMs = (tv3.tv_sec - tvSetup.tv_sec)*1000.0
            + (tv3.tv_usec - tvSetup.tv_usec)/1000.0;
        Info<< "  MUMPS timing: assembly=" << assemblyMs
            << "ms, rhs=" << rhsMs << "ms, setup=" << setupMs
            << "ms, triangSolve=" << triangMs << "ms" << endl;

        // Check convergence
        KSPConvergedReason reason;
        KSPGetConvergedReason(ksp_, &reason);
        if (reason < 0)
        {
            Info<< "  WARNING: KSP diverged, reason = " << reason << endl;
        }

        // --- Copy solution back ---
        const PetscScalar* xResult;
        VecGetArrayRead(x_, &xResult);
        for (label i = 0; i < nCells; i++)
        {
            psi[i] = xResult[i];
        }
        VecRestoreArrayRead(x_, &xResult);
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
        int savedFPE = fedisableexcept(FE_ALL_EXCEPT);
        KSPSolve(ksp_, b_, x_);
        feclearexcept(FE_ALL_EXCEPT);
        if (savedFPE >= 0) feenableexcept(savedFPE);

        KSPConvergedReason reason;
        KSPGetConvergedReason(ksp_, &reason);
        if (reason < 0)
        {
            Info<< "  WARNING: KSP diverged (RHS-only), reason = "
                << reason << endl;
        }

        // --- Copy solution back ---
        const PetscScalar* xResult;
        VecGetArrayRead(x_, &xResult);
        for (label i = 0; i < nCells; i++)
            psi[i] = xResult[i];
        VecRestoreArrayRead(x_, &xResult);
    }
};

} // End namespace Foam

#endif

// ************************************************************************* //
