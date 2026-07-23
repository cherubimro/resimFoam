/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | www.openfoam.com
     \\/     M anipulation  |
-------------------------------------------------------------------------------
    Copyright (C) 2011-2017 OpenFOAM Foundation
    Copyright (C) 2019 OpenCFD Ltd.
    Copyright (C) 2024-2026 Alin-Adrian Anton <alin.anton@upt.ro>
-------------------------------------------------------------------------------
License
    This file is a derivative of OpenFOAM's pimpleFoam, modified as part of
    resimFoam.  It remains part of OpenFOAM.

    OpenFOAM is free software: you can redistribute it and/or modify it
    under the terms of the GNU General Public License as published by
    the Free Software Foundation, either version 3 of the License, or
    (at your option) any later version.

    OpenFOAM is distributed in the hope that it will be useful, but
    WITHOUT ANY WARRANTY; without even the implied warranty of
    MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the GNU
    General Public License for more details.

    You should have received a copy of the GNU General Public License
    along with OpenFOAM.  If not, see <http://www.gnu.org/licenses/>.

\*---------------------------------------------------------------------------*/

volScalarField rAU(1.0/UEqn.A());

// Mode-3 single-layer ghost (2026-06-19): the lone ghost cell's rAU is
// polluted by the zeroGradient OIF outer boundary (spurious UEqn.A()
// diagonal). With a single layer there is no buffered inner layer, so the
// ghost-interior face Laplacian coefficient is corrupted → singular pEqn
// → NaN at the first pressure solve. Fix: overwrite each ghost cell's rAU
// with the average of its adjacent INTERIOR (non-ghost) neighbours' rAU,
// across both internal and processor-boundary faces. Default off ⇒ the
// multi-layer mode-2 path is byte-for-byte unchanged.
if (useGhostCells
 && pimple.dict().getOrDefault<bool>("ghostRAUFromInterior", false))
{
    const labelList& gcz = mesh.cellZones()["ghostCells"];
    boolList isGhost(mesh.nCells(), false);
    forAll(gcz, i) isGhost[gcz[i]] = true;

    scalarField sumR(mesh.nCells(), 0.0);
    labelList   cnt(mesh.nCells(), 0);

    // Internal faces: ghost on one side, interior on the other.
    const labelUList& own = mesh.owner();
    const labelUList& nei = mesh.neighbour();
    forAll(nei, f)
    {
        const label o = own[f], n = nei[f];
        if (isGhost[o] && !isGhost[n]) { sumR[o] += rAU[n]; ++cnt[o]; }
        else if (isGhost[n] && !isGhost[o]) { sumR[n] += rAU[o]; ++cnt[n]; }
    }

    // Processor faces: a ghost-flag volField lets each coupled patch read the
    // REMOTE cell's ghost flag (patchNeighbourField), so a ghost cell whose
    // interior neighbour lives on another rank still gets a clean rAU.
    volScalarField ghostMarker
    (
        IOobject
        (
            "ghostMarker", runTime.timeName(), mesh,
            IOobject::NO_READ, IOobject::NO_WRITE
        ),
        mesh,
        dimensionedScalar(dimless, Zero)
    );
    forAll(gcz, i) ghostMarker[gcz[i]] = 1.0;
    ghostMarker.correctBoundaryConditions();

    forAll(mesh.boundary(), patchi)
    {
        const fvPatch& pp = mesh.boundary()[patchi];
        if (!pp.coupled()) continue;
        const labelUList& fc = pp.faceCells();
        scalarField nbrR(rAU.boundaryField()[patchi].patchNeighbourField());
        scalarField nbrG(ghostMarker.boundaryField()[patchi].patchNeighbourField());
        forAll(fc, i)
        {
            const label c = fc[i];
            // local ghost, remote interior ⇒ accumulate remote rAU
            if (isGhost[c] && nbrG[i] < 0.5) { sumR[c] += nbrR[i]; ++cnt[c]; }
        }
    }

    label nFixed = 0;
    forAll(gcz, i)
    {
        const label c = gcz[i];
        if (cnt[c] > 0) { rAU[c] = sumR[c]/cnt[c]; ++nFixed; }
    }
    rAU.correctBoundaryConditions();
    Info<< "  ghostRAUFromInterior: fixed rAU at "
        << returnReduce(nFixed, sumOp<label>()) << " of "
        << returnReduce(gcz.size(), sumOp<label>())
        << " ghost cells" << endl;
}

// --- Ghost row elimination mode ---
// When true: pin ghost cells via identity equations (Dirichlet).
//   Faster convergence (245 iters) but different solver path from source (573).
// When false: keep natural Laplacian equations at ghost cells, only set
//   initial guess to exact values.  Solver iterates on all cells freely.
const bool eliminateGhostRows = true;

// Restore exact ghost U before computing H(U), so that interior cells
// adjacent to the ghost layer use correct neighbour values in H(U).
// In per-iteration mode, use U_predicted (momentum-predicted U after
// UEqn.solve, before pressure correction) since that's what the source
// has at this algorithmic stage.  Falls back to U if U_predicted missing.
if (useGhostCells)
{
    const labelList& ghostCellIds = mesh.cellZones()["ghostCells"];
    const fileName& ghostDir = currentGhostDir;

    // Phase-2: when ghostTimeInterpolation != "exact" and the exact-step
    // file is missing (sparse-N source dump), fall back to Catmull-Rom
    // interp from bracketing dumps.
    const word ghostTimeInterp_pEqn = pimple.dict()
        .getOrDefault<word>("ghostTimeInterpolation", "exact");
    const bool phase2InterpEnabled = (ghostTimeInterp_pEqn != "exact");
    const word iterSubdir_pEqn = ghostDir.name();

    // Minimal-dump mode: when source ran with dumpAuxiliaryGhostFields
    // false, the HbyA/rAU/U_predicted files don't exist in any dump dir.
    // Subset's local UEqn-derived values at ghost cells then stand (the
    // OIF-induced ~1e-3 error is comparable to the Catmull-Rom temporal
    // interp error anyway).  Default true preserves bit-exact behaviour.
    const bool useAuxGhostFields = pimple.dict()
        .getOrDefault<bool>("useAuxiliaryGhostFields", true);

    // Clean mode-2: skip the U/U_predicted/rAU overwrites and let the
    // subset's local pEqn enforce continuity at the ghost-interior boundary
    // from the HbyA overwrite below (line ~440). The bitExactGhostOverwrite
    // flag is read once in pimpleFoamPrecise.C, default true.
    if (useAuxGhostFields && bitExactGhostOverwrite)
    {

    // Try U_predicted first (per-iteration mode), fall back to U
    fileName uFile = ghostDir / "U_predicted";
    if (!isFile(uFile))
    {
        uFile = ghostDir / "U";
    }
    IFstream isU(uFile);
    if (isU.good())
    {
        token firstToken(isU);
        if (firstToken.isWord() && firstToken.wordToken() == "FoamFile")
        {
            dictionary headerDict(isU);
            word fmt = headerDict.getOrDefault<word>("format", "ascii");
            if (fmt == "binary")
            {
                isU.format(IOstreamOption::BINARY);
            }
        }
        else
        {
            isU.putBack(firstToken);
        }

        vectorField ghostU(isU);
        forAll(ghostCellIds, i)
        {
            // Sponge blend (U_predicted is treated as an aux field here).
            // ghostSpongeWeight[i]=1 ⇒ legacy hard overwrite.
            const scalar w = ghostSpongeWeight[i];
            U[ghostCellIds[i]] =
                w * ghostU[ghostDataIndex[i]]
              + (1.0 - w) * U[ghostCellIds[i]];
        }
    }
    else if (phase2InterpEnabled)
    {
        // Sparse-N: U_predicted/U not available at this exact time.
        // Catmull-Rom interp from bracket dumps.
        vectorField gU;
        const bool okUpred = phase2_interpVec(
            ghostBasePath, iterSubdir_pEqn, "U_predicted",
            runTime.value(), gU
        );
        const bool ok = okUpred || phase2_interpVec(
            ghostBasePath, iterSubdir_pEqn, "U",
            runTime.value(), gU
        );
        if (ok && gU.size() > 0)
        {
            forAll(ghostCellIds, i)
            {
                // Sponge blend (see comment above).
                const scalar w = ghostSpongeWeight[i];
                U[ghostCellIds[i]] =
                    w * gU[ghostDataIndex[i]]
                  + (1.0 - w) * U[ghostCellIds[i]];
            }
        }
        else
        {
            WarningInFunction
                << "phase-2: U_predicted/U interp failed at "
                << runTime.timeName() << " for " << iterSubdir_pEqn
                << endl;
        }
    }

    // Overwrite ghost rAU from source to fix laplacian coefficient at
    // ghost-interior faces.  Ghost UEqn.A() is wrong because the outer
    // zeroGradient boundary adds spurious diagonal contributions.
    IFstream isRAU(ghostDir / "rAU");
    if (isRAU.good())
    {
        token firstToken(isRAU);
        if (firstToken.isWord() && firstToken.wordToken() == "FoamFile")
        {
            dictionary headerDict(isRAU);
            word fmt = headerDict.getOrDefault<word>("format", "ascii");
            if (fmt == "binary")
            {
                isRAU.format(IOstreamOption::BINARY);
            }
        }
        else
        {
            isRAU.putBack(firstToken);
        }

        scalarField ghostRAU(isRAU);
        forAll(ghostCellIds, i)
        {
            // Sponge blend.
            const scalar w = ghostSpongeWeight[i];
            rAU[ghostCellIds[i]] =
                w * ghostRAU[ghostDataIndex[i]]
              + (1.0 - w) * rAU[ghostCellIds[i]];
        }
    }
    else if (phase2InterpEnabled)
    {
        scalarField gR;
        if (phase2_interpSca(
                ghostBasePath, iterSubdir_pEqn, "rAU",
                runTime.value(), gR
            ) && gR.size() > 0)
        {
            forAll(ghostCellIds, i)
            {
                // Sponge blend.
                const scalar w = ghostSpongeWeight[i];
                rAU[ghostCellIds[i]] =
                    w * gR[ghostDataIndex[i]]
                  + (1.0 - w) * rAU[ghostCellIds[i]];
            }
        }
        else
        {
            WarningInFunction
                << "phase-2: rAU interp failed at "
                << runTime.timeName() << " for " << iterSubdir_pEqn
                << endl;
        }
    }

    }  // end if (useAuxGhostFields)
}

// Source re-run ghost Dirichlet: overwrite ghost rAU from stored data.
// Ghost rAU must match the original source run's rAU so that the
// pressure Laplacian at ghost-interior faces is identical.
if (sourceGhostDirichlet && sourceGhostCells.size() > 0)
{
    IFstream isRAU(currentSourceGhostDir / "rAU");
    if (isRAU.good())
    {
        token t(isRAU);
        if (t.isWord() && t.wordToken() == "FoamFile")
        {
            dictionary hdr(isRAU);
            if (hdr.getOrDefault<word>("format", "ascii") == "binary")
                isRAU.format(IOstreamOption::BINARY);
        }
        else
            isRAU.putBack(t);
        scalarField ghostRAU(isRAU);
        forAll(sourceGhostCells, i)
            rAU[sourceGhostCells[i]] = ghostRAU[i];
    }
}

// Kahan-summed momentum diagonal for order-independent rAU.
// The momentum diagonal D[c] = V/dt + sum(-lower[f],-upper[f]) + sum(iC)
// accumulates face contributions in mesh-dependent order, giving ~eps error
// between different meshes (source parallel vs subset serial).  Kahan
// summation makes the result order-independent to ~n*eps^2 (~1e-31).
// This fixes pressure upper coefficients (which depend on face-interpolated
// rAU) and eliminates the ~2e-14 pressure error from rAU ordering.
// Only overwrites non-ghost cells; ghost rAU already set from extracted data.
if (useDirectSolver)
{
    const scalarField& upperU = UEqn.upper();
    const bool asymmU = UEqn.asymmetric();
    const scalarField& lowerU = asymmU ? UEqn.lower() : upperU;
    const scalarField& VI = mesh.V();
    const scalar rDeltaT = 1.0 / runTime.deltaTValue();
    const label nCells = mesh.nCells();
    const labelUList& ownU = mesh.faceOwner();
    const labelUList& neiU = mesh.faceNeighbour();

    // ddt diagonal: scheme-aware coefficient (Euler=1/dt, backward=1.5/dt).
    // Bug fix 2026-06-07: previously hardcoded rDeltaT*V[c] = Euler only.
    const scalarField ddtDiag(fvm::ddt(U)().diag());

    // Kahan-sum: ddt diag + internal face diag + ALL boundary iC
    scalarField kahanDenom(nCells);
    scalarField comp(nCells, 0);
    forAll(kahanDenom, c)
        kahanDenom[c] = ddtDiag[c];

    // Internal face diagonal contributions: -lower for owner, -upper for nei
    for (label f = 0; f < mesh.nInternalFaces(); f++)
    {
        {
            scalar y = -lowerU[f] - comp[ownU[f]];
            scalar t = kahanDenom[ownU[f]] + y;
            comp[ownU[f]] = (t - kahanDenom[ownU[f]]) - y;
            kahanDenom[ownU[f]] = t;
        }
        {
            scalar y = -upperU[f] - comp[neiU[f]];
            scalar t = kahanDenom[neiU[f]] + y;
            comp[neiU[f]] = (t - kahanDenom[neiU[f]]) - y;
            kahanDenom[neiU[f]] = t;
        }
    }

    // ALL boundary patch internalCoeffs (wall, inlet, outlet, processor, etc.)
    // UEqn.A() = D()/V where D() = diag + addCmptAvBoundaryDiag.
    // addCmptAvBoundaryDiag uses cmptAv(iC) = (iC.x+iC.y+iC.z)/3, NOT
    // iC[0], because wall/symmetry BCs can have different iC per component
    // (e.g. slip: iC_normal = large, iC_tangential ≈ 0).
    forAll(mesh.boundary(), patchi)
    {
        const vectorField& iC = UEqn.internalCoeffs()[patchi];
        const labelUList& fc = mesh.boundary()[patchi].faceCells();
        forAll(fc, fi)
        {
            scalar val = cmptAv(iC[fi]);
            scalar y = val - comp[fc[fi]];
            scalar t = kahanDenom[fc[fi]] + y;
            comp[fc[fi]] = (t - kahanDenom[fc[fi]]) - y;
            kahanDenom[fc[fi]] = t;
        }
    }

    // Diagnostic: compare Kahan rAU vs standard rAU
    {
        scalar maxDiff = 0;
        label maxCell = -1;
        forAll(rAU, c)
        {
            if (!isGhost[c])
            {
                scalar kahanRAU = VI[c] / kahanDenom[c];
                scalar diff = mag(kahanRAU - rAU[c]);
                if (diff > maxDiff)
                {
                    maxDiff = diff;
                    maxCell = c;
                }
            }
        }
        Info<< "  Kahan rAU diff: max=" << maxDiff
            << " at cell " << maxCell << endl;

        // === BEGIN DIAG: dump the decomposition for max-diff cell ===
        // Only emit when diff is significant (not sub-ULP) to keep log focused.
        if (maxCell >= 0 && maxDiff > 1e-10)
        {
            const label c = maxCell;
            const scalar natural_D = VI[c] / rAU[c];     // UEqn.A()[c] * V[c]
            const scalar kahan_D   = kahanDenom[c];      // Kahan reconstruction
            const point& cc = mesh.C()[c];

            Info<< "  DIAG/maxDiff cell " << c
                << " at (" << cc.x() << ", " << cc.y() << ", " << cc.z() << ")"
                << " V=" << VI[c] << nl;
            Info<< "  DIAG natural D=" << natural_D
                << "  kahan D=" << kahan_D
                << "  D_natural - D_kahan = " << (natural_D - kahan_D) << nl;

            // Per-patch boundary contribution at this cell
            scalar bcSum = 0;
            forAll(mesh.boundary(), patchi)
            {
                const vectorField& iC = UEqn.internalCoeffs()[patchi];
                const labelUList& fc = mesh.boundary()[patchi].faceCells();
                scalar patchSum = 0;
                label patchHits = 0;
                forAll(fc, fi)
                {
                    if (fc[fi] == c)
                    {
                        patchSum += cmptAv(iC[fi]);
                        ++patchHits;
                    }
                }
                if (patchHits > 0)
                {
                    Info<< "    DIAG patch '" << mesh.boundary()[patchi].name()
                        << "' type=" << mesh.boundary()[patchi].type()
                        << " coupled=" << mesh.boundary()[patchi].coupled()
                        << " hits=" << patchHits
                        << " sumIC=" << patchSum << nl;
                    bcSum += patchSum;
                }
            }

            // Internal-face contribution at this cell (matching OpenFOAM negSumDiag)
            scalar intFaceSum = 0;
            label nIFhits = 0;
            for (label f = 0; f < mesh.nInternalFaces(); f++)
            {
                if (ownU[f] == c)
                {
                    intFaceSum += -lowerU[f]; // OWNER gets -Lower
                    ++nIFhits;
                }
                else if (neiU[f] == c)
                {
                    intFaceSum += -upperU[f]; // NEIGHBOUR gets -Upper
                    ++nIFhits;
                }
            }

            const scalar VdT = rDeltaT * VI[c];
            const scalar reconstructed = VdT + intFaceSum + bcSum;
            Info<< "  DIAG V/dt=" << VdT
                << "  intFaceSum=" << intFaceSum
                << "  bcSum=" << bcSum
                << "  recon=V/dt+intFace+bc=" << reconstructed << nl;
            Info<< "  DIAG D_natural - reconstructed = "
                << (natural_D - reconstructed) << nl;
            Info<< "  DIAG nIntFaceHits=" << nIFhits << nl;
        }
        // === END DIAG ===
    }

    // Overwrite rAU at non-ghost cells with Kahan-summed value
    forAll(rAU, c)
    {
        if (!isGhost[c])
        {
            rAU[c] = VI[c] / kahanDenom[c];
        }
    }

    Info<< "  Kahan rAU applied to non-ghost cells" << endl;
}

// Store rAU after all overwrites (ghost + Kahan) for ghost data extraction.
rAU_stored = rAU;

// Compute H(U) with Kahan correction for order-independent off-diagonal
// face accumulation.  lduMatrix::H(psi) sums -lower*psi[nei] (owner) and
// -upper*psi[own] (neighbour) per cell in mesh face order.  Different
// decompositions give different order, hence ~eps error per cell.  Kahan
// summation makes this order-independent to ~n*eps^2.  Also includes
// processor boundary contributions (coupled patches) in the same Kahan
// accumulator, since these replace internal faces in decomposed mode.
// Correction = (Kahan - Standard) / V is added to the standard H(U).
tmp<volVectorField> tH_U(UEqn.H());
if (useDirectSolver)
{
    volVectorField& H_U = tH_U.ref();
    const scalarField& upperH = UEqn.upper();
    const bool asymmH = UEqn.asymmetric();
    const scalarField& lowerH = asymmH ? UEqn.lower() : upperH;
    const labelUList& ownH = mesh.faceOwner();
    const labelUList& neiH = mesh.faceNeighbour();
    const label nIntFaces = mesh.nInternalFaces();
    const scalarField& VI = mesh.V();
    const vectorField& Uprim = U.primitiveField();

    // Pre-fetch processor neighbour U (triggers MPI if parallel)
    List<vectorField> procPnf(mesh.boundary().size());
    forAll(mesh.boundary(), patchi)
    {
        if (mesh.boundary()[patchi].coupled())
        {
            procPnf[patchi] =
                U.boundaryField()[patchi].patchNeighbourField()();
        }
    }

    scalar maxHcorr = 0;
    label maxHcorrCell = -1;

    for (direction cmpt = 0; cmpt < 3; cmpt++)
    {
        scalarField stdOff(mesh.nCells(), scalar(0));
        scalarField kahanOff(mesh.nCells(), scalar(0));
        scalarField compH(mesh.nCells(), scalar(0));

        // Internal face contributions
        for (label f = 0; f < nIntFaces; f++)
        {
            scalar valOwn = -lowerH[f] * Uprim[neiH[f]][cmpt];
            scalar valNei = -upperH[f] * Uprim[ownH[f]][cmpt];

            stdOff[ownH[f]] += valOwn;
            stdOff[neiH[f]] += valNei;

            {
                scalar y = valOwn - compH[ownH[f]];
                scalar t = kahanOff[ownH[f]] + y;
                compH[ownH[f]] = (t - kahanOff[ownH[f]]) - y;
                kahanOff[ownH[f]] = t;
            }
            {
                scalar y = valNei - compH[neiH[f]];
                scalar t = kahanOff[neiH[f]] + y;
                compH[neiH[f]] = (t - kahanOff[neiH[f]]) - y;
                kahanOff[neiH[f]] = t;
            }
        }

        // Coupled (processor) boundary: bC[cmpt]*pnf[cmpt] = -upper*psi[nei]
        forAll(mesh.boundary(), patchi)
        {
            if (mesh.boundary()[patchi].coupled())
            {
                const vectorField& bC =
                    UEqn.boundaryCoeffs()[patchi];
                const vectorField& pnf = procPnf[patchi];
                const labelUList& fc =
                    mesh.boundary()[patchi].faceCells();
                forAll(fc, fi)
                {
                    scalar val = bC[fi][cmpt] * pnf[fi][cmpt];
                    stdOff[fc[fi]] += val;
                    {
                        scalar y = val - compH[fc[fi]];
                        scalar t = kahanOff[fc[fi]] + y;
                        compH[fc[fi]] = (t - kahanOff[fc[fi]]) - y;
                        kahanOff[fc[fi]] = t;
                    }
                }
            }
        }

        // Apply correction to H(U)
        forAll(H_U, c)
        {
            if (!isGhost[c])
            {
                scalar corr = (kahanOff[c] - stdOff[c]) / VI[c];
                if (mag(corr) > maxHcorr)
                {
                    maxHcorr = mag(corr);
                    maxHcorrCell = c;
                }
                H_U[c][cmpt] += corr;
            }
        }
    }

    Info<< "  Kahan H(U) corr: max=" << maxHcorr
        << " at cell " << maxHcorrCell << endl;
}
volVectorField HbyA(constrainHbyA(rAU * tH_U(), U, p));

// Overwrite ghost HbyA from extracted source data, so that phiHbyA
// and the pressure equation use exact intermediate velocity in ghost cells.
// In clean mode-2 (bitExactGhostOverwrite=false), HbyA is ESSENTIAL —
// it is the only ghost-cell anchor that drives the subset's local pEqn
// to continuity-consistent U. So we fire unconditionally in clean mode;
// in bit-exact mode we keep the legacy useAuxiliaryGhostFields gate.
if (useGhostCells
    && (!bitExactGhostOverwrite
        || pimple.dict().getOrDefault<bool>("useAuxiliaryGhostFields", true)))
{
    const labelList& ghostCellIds = mesh.cellZones()["ghostCells"];
    const fileName& ghostDir = currentGhostDir;

    const word ghostTimeInterp_HbyA = pimple.dict()
        .getOrDefault<word>("ghostTimeInterpolation", "exact");
    const bool phase2InterpEnabled_HbyA = (ghostTimeInterp_HbyA != "exact");
    const word iterSubdir_HbyA = ghostDir.name();

    IFstream isH(ghostDir / "HbyA");
    if (isH.good())
    {
        token firstToken(isH);
        if (firstToken.isWord() && firstToken.wordToken() == "FoamFile")
        {
            dictionary headerDict(isH);
            word fmt = headerDict.getOrDefault<word>("format", "ascii");
            if (fmt == "binary")
            {
                isH.format(IOstreamOption::BINARY);
            }
        }
        else
        {
            isH.putBack(firstToken);
        }

        vectorField ghostHbyA(isH);
        forAll(ghostCellIds, i)
        {
            // Sponge blend.
            const scalar w = ghostSpongeWeight[i];
            HbyA[ghostCellIds[i]] =
                w * ghostHbyA[ghostDataIndex[i]]
              + (1.0 - w) * HbyA[ghostCellIds[i]];
        }
    }
    else if (phase2InterpEnabled_HbyA)
    {
        vectorField gH;
        if (phase2_interpVec(
                ghostBasePath, iterSubdir_HbyA, "HbyA",
                runTime.value(), gH
            ) && gH.size() > 0)
        {
            forAll(ghostCellIds, i)
            {
                // Sponge blend.
                const scalar w = ghostSpongeWeight[i];
                HbyA[ghostCellIds[i]] =
                    w * gH[ghostDataIndex[i]]
                  + (1.0 - w) * HbyA[ghostCellIds[i]];
            }
        }
        else
        {
            WarningInFunction
                << "phase-2: HbyA interp failed at "
                << runTime.timeName() << " for " << iterSubdir_HbyA
                << endl;
        }
    }
    else
    {
        WarningInFunction
            << "Ghost cell HbyA data not found at " << ghostDir / "HbyA"
            << endl;
    }
}

// Source re-run ghost Dirichlet: overwrite ghost HbyA from stored data.
if (sourceGhostDirichlet && sourceGhostCells.size() > 0)
{
    IFstream isH(currentSourceGhostDir / "HbyA");
    if (isH.good())
    {
        token t(isH);
        if (t.isWord() && t.wordToken() == "FoamFile")
        {
            dictionary hdr(isH);
            if (hdr.getOrDefault<word>("format", "ascii") == "binary")
                isH.format(IOstreamOption::BINARY);
        }
        else
            isH.putBack(t);
        vectorField ghostHbyA(isH);
        forAll(sourceGhostCells, i)
            HbyA[sourceGhostCells[i]] = ghostHbyA[i];
    }
}


// Canonical rAU and HbyA for interior cells (canonical mode only).
// Recomputes using canonical face ordering to match source mesh assembly.
if (krylovGhostInject && canonicalAssembly)
{
    const scalarField& upperU = UEqn.upper();
    const bool asymmU = UEqn.asymmetric();
    const scalarField& lowerU = asymmU ? UEqn.lower() : upperU;
    const scalarField& VI = mesh.V();
    const scalar rDeltaT = 1.0 / runTime.deltaTValue();
    const label nCells = mesh.nCells();

    // Bug fix 2026-06-07: scheme-aware ddt diag (was hardcoded Euler 1/dt).
    const scalarField ddtDiag(fvm::ddt(U)().diag());

    // 1. Canonical unrelaxed diagonal
    scalarField canonUnrelaxedDiag(nCells, scalar(0));
    for (label c = 0; c < nCells; c++)
    {
        scalar d = ddtDiag[c];
        for (label i = canonOffset[c]; i < canonOffset[c+1]; i++)
        {
            if (canonIsOwner[i])
                d -= lowerU[canonFace[i]];
            else
                d -= upperU[canonFace[i]];
        }
        canonUnrelaxedDiag[c] = d;
    }

    // 2. Canonical sumMagOffDiag
    scalarField canonSumOff(nCells, scalar(0));
    for (label c = 0; c < nCells; c++)
    {
        for (label i = canonOffset[c]; i < canonOffset[c+1]; i++)
        {
            if (canonIsOwner[i])
                canonSumOff[c] += mag(upperU[canonFace[i]]);
            else
                canonSumOff[c] += mag(lowerU[canonFace[i]]);
        }
    }

    // 3. Relaxation (same formula as UEqn.H canonical mode)
    word eqnName = U.select(pimple.finalIter());
    scalar alphaU = scalar(1);
    mesh.relaxEquation(eqnName, alphaU);

    scalarField canonRelaxedDiag(nCells);
    forAll(canonRelaxedDiag, c)
    {
        canonRelaxedDiag[c] =
            max(mag(canonUnrelaxedDiag[c]), canonSumOff[c]) / alphaU;
    }

    // diagDelta: correction from local to canonical relaxation
    scalarField localUnrelaxedDiag(nCells, scalar(0));
    {
        const labelUList& lPtr = UEqn.lduAddr().lowerAddr();
        const labelUList& uPtr = UEqn.lduAddr().upperAddr();
        for (label f = 0; f < mesh.nInternalFaces(); f++)
        {
            localUnrelaxedDiag[lPtr[f]] -= lowerU[f];
            localUnrelaxedDiag[uPtr[f]] -= upperU[f];
        }
        forAll(localUnrelaxedDiag, c)
            localUnrelaxedDiag[c] += rDeltaT * VI[c];
    }
    scalarField diagDeltaP(nCells);
    forAll(diagDeltaP, c)
    {
        diagDeltaP[c] =
            (canonRelaxedDiag[c] - canonUnrelaxedDiag[c])
          - (UEqn.diag()[c] - localUnrelaxedDiag[c]);
    }

    // 4. Canonical rAU for interior cells
    for (label c = 0; c < nCells; c++)
    {
        if (!isGhost[c])
            rAU[c] = VI[c] / canonRelaxedDiag[c];
    }

    // 5. Canonical H(U) off-diagonal product and HbyA
    // H(U) = (source + sum(coeff * U[nb])) / V  (OpenFOAM lduMatrix::H sign)
    // canonSource = UEqn.source + diagDelta*U
    // NOTE: grad(p) is NOT in UEqn.source() — krylov mode solves on a copy.
    // grad(p) is handled separately in velocity correction at end of pEqn.
    for (label c = 0; c < nCells; c++)
    {
        if (isGhost[c]) continue;
        vector h(Zero);
        for (label i = canonOffset[c]; i < canonOffset[c+1]; i++)
        {
            const label f = canonFace[i];
            if (canonIsOwner[i])
                h += upperU[f] * U[canonNeighbor[i]];
            else
                h += lowerU[f] * U[canonNeighbor[i]];
        }
        vector canonSrc = UEqn.source()[c]
            + diagDeltaP[c] * U[c];
        // H = (source - Amul_offdiag) / V, so HbyA = (source - h) / diag
        // ldu::H returns -offdiag, so canonical h (= +offdiag) enters with minus sign
        HbyA[c] = (canonSrc - h) / canonRelaxedDiag[c];
    }

    Info<< "  Canonical rAU, HbyA for interior cells" << endl;
}

// Debug: U range + max-|U| cell location (proc, cell centre, ghost/interior tag)
{
    vector uMin = vector::max, uMax = vector::min;
    scalar magMax = -1;
    label magMaxCell = -1;
    forAll(U, ci)
    {
        for (int c = 0; c < 3; c++)
        {
            uMin[c] = min(uMin[c], U[ci][c]);
            uMax[c] = max(uMax[c], U[ci][c]);
        }
        scalar m = Foam::mag(U[ci]);
        if (m > magMax) { magMax = m; magMaxCell = ci; }
    }
    reduce(uMin, minOp<vector>());
    reduce(uMax, maxOp<vector>());

    scalar globalMagMax = magMax;
    reduce(globalMagMax, maxOp<scalar>());

    label localTagProc = -1;
    vector localTagCc(0,0,0);
    label localTagIsGhost = 0;
    if (magMaxCell >= 0 && magMax == globalMagMax)
    {
        localTagProc = Pstream::myProcNo();
        localTagCc = mesh.C()[magMaxCell];
        if (mesh.cellZones().findZoneID("ghostCells") >= 0)
        {
            const labelList& gz = mesh.cellZones()["ghostCells"];
            forAll(gz, gi)
            {
                if (gz[gi] == magMaxCell) { localTagIsGhost = 1; break; }
            }
        }
    }
    reduce(localTagProc, maxOp<label>());
    reduce(localTagCc, sumOp<vector>());
    reduce(localTagIsGhost, maxOp<label>());

    Info<< "  DBG U range: ["
        << uMin[0] << "," << uMin[1] << "," << uMin[2]
        << "] to ["
        << uMax[0] << "," << uMax[1] << "," << uMax[2]
        << "]" << endl;
    Info<< "  DBG U |U|max=" << globalMagMax
        << " proc=" << localTagProc
        << " cc=(" << localTagCc[0] << " " << localTagCc[1] << " " << localTagCc[2] << ")"
        << " ghost=" << localTagIsGhost << endl;
}

surfaceScalarField phiHbyA("phiHbyA", fvc::flux(HbyA));

// Update persistent HbyA field for function object access.
// HbyA_stored lives in createFields.H and persists across the time loop.
HbyA_stored = HbyA;

if (false && pimple.ddtCorr() && !useGhostCells)
{
    phiHbyA += MRF.zeroFilter(fvc::interpolate(rAU)*fvc::ddtCorr(U, phi, Uf));
}


MRF.makeRelative(phiHbyA);

// Ghost cells provide the pressure reference, so skip adjustPhi which
// would modify face fluxes and change the pressure equation RHS.
// Also skip when using direct solver with reduced system: MUMPS doesn't
// need adjustPhi (handles any RHS), and both source reduced and subset
// must see the same un-adjusted phiHbyA for bitwise identity.
if (!useGhostCells && p.needReference()
    && !(useDirectSolver && reducedAddrPtr.valid()))
{
    fvc::makeRelative(phiHbyA, U);
    adjustPhi(phiHbyA, U, p);
    fvc::makeAbsolute(phiHbyA, U);
}

tmp<volScalarField> rAtU(rAU);

if (pimple.consistent())
{
    rAtU = 1.0/max(1.0/rAU - UEqn.H1(), 0.1/rAU);
    phiHbyA +=
        fvc::interpolate(rAtU() - rAU)*fvc::snGrad(p)*mesh.magSf();
    HbyA -= (rAU - rAtU())*fvc::grad(p);
}

if (pimple.nCorrPISO() <= 1)
{
    tUEqn.clear();
}

// Update the pressure BCs to ensure flux consistency.
// Skip for krylov modes (both source/subset must see identical system).
// Skip when ghost cells are pinned (eliminateGhostRows mode): ghost
// Dirichlet BCs handle singularity, and source mesh applies this to
// domain boundary patches not present in subset mesh.
if (
    !krylovGhostExtract
 && !krylovGhostInject
 && (!useGhostCells || !eliminateGhostRows)
)
{
    constrainPressure(p, U, phiHbyA, rAtU(), MRF);
}

// Read ghost p for constraining the pressure equation.
// setValues eliminates ghost cell rows and pins them to exact values,
// so that interior cells see correct ghost p through off-diagonal coupling.
scalarField ghostPValues;
if (useGhostCells)
{
    const labelList& ghostCellIds = mesh.cellZones()["ghostCells"];
    const fileName& ghostDir = currentGhostDir;

    const word ghostTimeInterp_p = pimple.dict()
        .getOrDefault<word>("ghostTimeInterpolation", "exact");
    const bool phase2InterpEnabled_p = (ghostTimeInterp_p != "exact");
    const word iterSubdir_p = ghostDir.name();

    IFstream isP(ghostDir / "p");
    if (isP.good())
    {
        token firstToken(isP);
        if (firstToken.isWord() && firstToken.wordToken() == "FoamFile")
        {
            dictionary headerDict(isP);
            word fmt = headerDict.getOrDefault<word>("format", "ascii");
            if (fmt == "binary")
            {
                isP.format(IOstreamOption::BINARY);
            }
        }
        else
        {
            isP.putBack(firstToken);
        }

        ghostPValues.setSize(ghostCellIds.size());
        scalarField ghostPRaw(isP);
        forAll(ghostCellIds, i)
        {
            ghostPValues[i] = ghostPRaw[ghostDataIndex[i]];
        }
    }
    else if (phase2InterpEnabled_p)
    {
        scalarField gP;
        if (phase2_interpSca(
                ghostBasePath, iterSubdir_p, "p",
                runTime.value(), gP
            ) && gP.size() > 0)
        {
            ghostPValues.setSize(ghostCellIds.size());
            forAll(ghostCellIds, i)
            {
                ghostPValues[i] = gP[ghostDataIndex[i]];
            }
        }
        else
        {
            WarningInFunction
                << "phase-2: p interp failed at "
                << runTime.timeName() << " for " << iterSubdir_p
                << endl;
        }
    }
    else
    {
        WarningInFunction
            << "Ghost cell p data not found at " << ghostDir / "p"
            << endl;
    }
}

// Set ghost p as initial guess (regardless of elimination mode).
// Skip when krylovGhostInject: subset PCG must start from same initial guess as source.
// Skip when useDirectSolver: ghost p must NOT be set before pEqn assembly because
// the source mesh has old-time p at all cells during assembly.  Setting post-solve
// ghost p corrupts the non-orthogonal correction in fvm::laplacian(rAtU, p), causing
// ~1e-7 source term differences.  Ghost p is used only as Dirichlet BC in the MUMPS solve.
if (useGhostCells && ghostPValues.size() > 0 && !krylovGhostInject
    && !useDirectSolver)
{
    const labelList& ghostCellIds = mesh.cellZones()["ghostCells"];
    forAll(ghostCellIds, i)
    {
        p[ghostCellIds[i]] = ghostPValues[i];
    }
}

// Non-orthogonal pressure corrector loop
while (pimple.correctNonOrthogonal())
{
    fvScalarMatrix pEqn
    (
        fvm::laplacian(rAtU(), p) == fvc::div(phiHbyA)
    );

    // Set pressure reference when needed.
    // Skip for krylov modes: both source and subset must solve the SAME
    // raw system. setReference modifies the diagonal at pRefCell, which
    // differs between source (110k mesh) and subset (62k mesh), making
    // alpha/beta replay produce wrong results.
    // Skip for ghost cells with direct solver: ghost Dirichlet BCs already
    // make the system non-singular, and the source mesh has needReference()
    // = false (fixedValue outlet), so setReference does nothing there.
    // Calling it on the subset (where needReference() = true because no
    // fixedValue patch exists) creates an asymmetry.
    if (
        !krylovGhostExtract
     && !krylovGhostInject
     && (!useGhostCells || !eliminateGhostRows)
    )
    {
        pEqn.setReference(pRefCell, pRefValue);
    }
    fvOptions.constrain(pEqn);

    // Kahan-summed fvc::div(phiHbyA) for direct solver paths.
    // Compensated summation eliminates FP accumulation order
    // dependence → identical values on serial / parallel / subset.
    scalarField kahanDivPhiHbyA;
    if (useDirectSolver)
    {
        kahanDivPhiHbyA.setSize(mesh.nCells(), 0);
        scalarField kahanComp(mesh.nCells(), 0);

        const labelList& own = mesh.faceOwner();
        const labelList& nei = mesh.faceNeighbour();
        for (label f = 0; f < mesh.nInternalFaces(); f++)
        {
            scalar val = phiHbyA[f];
            {
                scalar y = val - kahanComp[own[f]];
                scalar t = kahanDivPhiHbyA[own[f]] + y;
                kahanComp[own[f]] =
                    (t - kahanDivPhiHbyA[own[f]]) - y;
                kahanDivPhiHbyA[own[f]] = t;
            }
            {
                scalar y = -val - kahanComp[nei[f]];
                scalar t = kahanDivPhiHbyA[nei[f]] + y;
                kahanComp[nei[f]] =
                    (t - kahanDivPhiHbyA[nei[f]]) - y;
                kahanDivPhiHbyA[nei[f]] = t;
            }
        }

        // Canonical boundary order (strict-0, 2026-07-07)
        labelList liftOrdKD;
        {
            wordList pnKD(mesh.boundaryMesh().names());
            liftOrdKD = sortedOrder(pnKD);
        }
        forAll(liftOrdKD, poiKD)
        {
            const label patchi = liftOrdKD[poiKD];
            const scalarField& phib =
                phiHbyA.boundaryField()[patchi];
            const labelUList& fc =
                mesh.boundary()[patchi].faceCells();
            forAll(fc, fi)
            {
                scalar y = phib[fi] - kahanComp[fc[fi]];
                scalar t = kahanDivPhiHbyA[fc[fi]] + y;
                kahanComp[fc[fi]] =
                    (t - kahanDivPhiHbyA[fc[fi]]) - y;
                kahanDivPhiHbyA[fc[fi]] = t;
            }
        }
    }

    // Kahan-summed Laplacian diagonal for direct solver paths.
    // diag[c] = -sum(upper[f]) for internal faces + internalCoeffs
    scalarField kahanLapDiag;
    if (useDirectSolver)
    {
        kahanLapDiag.setSize(mesh.nCells(), 0);
        scalarField kahanDComp(mesh.nCells(), 0);

        const scalarField& upperP = pEqn.upper();
        const labelList& ownD = mesh.faceOwner();
        const labelList& neiD = mesh.faceNeighbour();
        for (label f = 0; f < mesh.nInternalFaces(); f++)
        {
            scalar val = -upperP[f];
            {
                scalar y = val - kahanDComp[ownD[f]];
                scalar t = kahanLapDiag[ownD[f]] + y;
                kahanDComp[ownD[f]] =
                    (t - kahanLapDiag[ownD[f]]) - y;
                kahanLapDiag[ownD[f]] = t;
            }
            {
                scalar y = val - kahanDComp[neiD[f]];
                scalar t = kahanLapDiag[neiD[f]] + y;
                kahanDComp[neiD[f]] =
                    (t - kahanLapDiag[neiD[f]]) - y;
                kahanLapDiag[neiD[f]] = t;
            }
        }

        // Include boundary internalCoeffs via Kahan.
        // In parallel, processor patch iC replaces internal face
        // upper for decomposed faces. Kahan-summing ALL contributions
        // (internal upper + ALL boundary iC) makes the result
        // order-independent between serial and parallel meshes.
        // Canonical boundary order (strict-0, 2026-07-07)
        labelList liftOrdKL;
        {
            wordList pnKL(mesh.boundaryMesh().names());
            liftOrdKL = sortedOrder(pnKL);
        }
        forAll(liftOrdKL, poiKL)
        {
            const label patchi = liftOrdKL[poiKL];
            const scalarField& iC =
                pEqn.internalCoeffs()[patchi];
            const labelUList& fc =
                mesh.boundary()[patchi].faceCells();
            forAll(fc, fi)
            {
                scalar y = iC[fi] - kahanDComp[fc[fi]];
                scalar t = kahanLapDiag[fc[fi]] + y;
                kahanDComp[fc[fi]] =
                    (t - kahanLapDiag[fc[fi]]) - y;
                kahanLapDiag[fc[fi]] = t;
            }
        }
    }

    scalarField savedGhostFaceCoeffs;

    // --- KRYLOV GAMG EXTRACT MODE (source side) ---
    // Manual PCG with GAMG preconditioner.
    // Extracts agglomeration, coarse matrices, and per-iteration
    // ghost data (coarse ghost source + finest outermost ghost psi).
    if (krylovGhostExtract && krylovGAMG)
    {
        // Matrix data with boundary contributions
        scalarField diagBC_g(pEqn.diag());
        scalarField sourceBC_g(pEqn.source());
        // Canonical boundary-lift order (strict-0, 2026-07-07)
        labelList liftOrd1;
        {
            wordList pn1(mesh.boundaryMesh().names());
            liftOrd1 = sortedOrder(pn1);
        }
        forAll(liftOrd1, poi1)
        {
            const label patchi = liftOrd1[poi1];
            const scalarField& iC = pEqn.internalCoeffs()[patchi];
            const scalarField& bC = pEqn.boundaryCoeffs()[patchi];
            const labelList& fc =
                mesh.boundary()[patchi].faceCells();
            forAll(fc, fi)
            {
                diagBC_g[fc[fi]] += iC[fi];
                sourceBC_g[fc[fi]] += bC[fi];
            }
        }
        const scalarField& upperK_g = pEqn.upper();
        const label nCells_g = mesh.nCells();

        // Build GAMG agglomeration (first time only)
        if (!gamgInitialized)
        {
            dictionary gamgDict;
            gamgDict.add("solver", "GAMG");
            gamgDict.add("smoother", "GaussSeidel");
            gamgDict.add("nCellsInCoarsestLevel", label(10));
            gamgDict.add("agglomerator", "faceAreaPair");
            gamgDict.add("mergeLevels", label(1));

            const GAMGAgglomeration& agglom =
                GAMGAgglomeration::New(pEqn, gamgDict);

            gamgNLevels = agglom.size();
            Info<< "GAMG agglomeration: " << gamgNLevels
                << " coarse levels" << endl;

            gamgRestrictAddr.setSize(gamgNLevels);
            gamgNCoarseCellsPerLevel.setSize(gamgNLevels);
            gamgNCoarseFacesPerLevel.setSize(gamgNLevels);
            gamgCoarseOwner.setSize(gamgNLevels);
            gamgCoarseNeighbour.setSize(gamgNLevels);
            gamgCoarseOffset.setSize(gamgNLevels);
            gamgCoarseFaceIdx.setSize(gamgNLevels);
            gamgCoarseNb.setSize(gamgNLevels);
            gamgCoarseGhostCells.setSize(gamgNLevels);
            gamgFaceRestrictAddr.setSize(gamgNLevels);
            gamgFaceFlipMap.setSize(gamgNLevels);

            boolList prevLvlGhost(nCells_g);
            forAll(prevLvlGhost, c)
                prevLvlGhost[c] = !srcCellInSubset[c];

            for (label L = 0; L < gamgNLevels; L++)
            {
                Info<< "  Extracting level " << L << flush;
                const labelField& rAddr = agglom.restrictAddressing(L);
                gamgRestrictAddr[L] = rAddr;

                gamgFaceRestrictAddr[L] =
                    agglom.faceRestrictAddressing(L);
                gamgFaceFlipMap[L] = agglom.faceFlipMap(L);

                // meshLevel(0) = fine mesh; meshLevel(L+1) = coarse level L
                const lduMesh& cMesh = agglom.meshLevel(L + 1);
                const labelUList& cOwn =
                    cMesh.lduAddr().lowerAddr();
                const labelUList& cNei =
                    cMesh.lduAddr().upperAddr();

                label nC = agglom.nCells(L);
                label nCF = cOwn.size();
                Info<< " rAddr=" << rAddr.size()
                    << " nC=" << nC << " nCF=" << nCF
                    << " (agglom.nFaces=" << agglom.nFaces(L)
                    << ")" << flush;
                gamgNCoarseCellsPerLevel[L] = nC;
                gamgNCoarseFacesPerLevel[L] = nCF;

                gamgCoarseOwner[L] = labelList(cOwn);
                gamgCoarseNeighbour[L] = labelList(cNei);

                // Per-cell adjacency sorted by neighbor index
                labelList nFPC(nC, 0);
                for (label f = 0; f < nCF; f++)
                {
                    nFPC[cOwn[f]]++;
                    nFPC[cNei[f]]++;
                }
                gamgCoarseOffset[L].setSize(nC + 1);
                gamgCoarseOffset[L][0] = 0;
                for (label c = 0; c < nC; c++)
                    gamgCoarseOffset[L][c+1] =
                        gamgCoarseOffset[L][c] + nFPC[c];

                label totE = gamgCoarseOffset[L][nC];
                gamgCoarseFaceIdx[L].setSize(totE);
                gamgCoarseNb[L].setSize(totE);
                labelList cPos(nC);
                forAll(cPos, c) cPos[c] = gamgCoarseOffset[L][c];
                for (label f = 0; f < nCF; f++)
                {
                    label o = cOwn[f], n = cNei[f];
                    gamgCoarseFaceIdx[L][cPos[o]] = f;
                    gamgCoarseNb[L][cPos[o]] = n;
                    cPos[o]++;
                    gamgCoarseFaceIdx[L][cPos[n]] = f;
                    gamgCoarseNb[L][cPos[n]] = o;
                    cPos[n]++;
                }
                // Insertion sort per cell by neighbor index
                for (label c = 0; c < nC; c++)
                {
                    label s = gamgCoarseOffset[L][c];
                    label e = gamgCoarseOffset[L][c+1];
                    for (label ii = s + 1; ii < e; ii++)
                    {
                        label keyN = gamgCoarseNb[L][ii];
                        label keyF = gamgCoarseFaceIdx[L][ii];
                        label jj = ii;
                        while (jj > s
                            && gamgCoarseNb[L][jj-1] > keyN)
                        {
                            gamgCoarseNb[L][jj] =
                                gamgCoarseNb[L][jj-1];
                            gamgCoarseFaceIdx[L][jj] =
                                gamgCoarseFaceIdx[L][jj-1];
                            jj--;
                        }
                        gamgCoarseNb[L][jj] = keyN;
                        gamgCoarseFaceIdx[L][jj] = keyF;
                    }
                }

                // Coarse ghost = cells with >=1 non-subset fine cell
                boolList isCGhost(nC, false);
                label nFine = rAddr.size();
                for (label c = 0; c < nFine; c++)
                    if (prevLvlGhost[c])
                        isCGhost[rAddr[c]] = true;

                DynamicList<label> gList;
                for (label c = 0; c < nC; c++)
                    if (isCGhost[c]) gList.append(c);
                gamgCoarseGhostCells[L] = gList;

                Info<< "  Level " << L << ": " << nC << " cells, "
                    << nCF << " faces, " << gList.size()
                    << " ghost" << endl;

                prevLvlGhost = isCGhost;
            }

            // Outermost ghost at finest level
            {
                DynamicList<label> outermost;
                forAll(sourceGhostCells, gi)
                {
                    label c = sourceGhostCells[gi];
                    bool isOuter = false;
                    for (label facei : mesh.cells()[c])
                    {
                        if (facei < mesh.nInternalFaces())
                        {
                            label own = mesh.owner()[facei];
                            label nei = mesh.neighbour()[facei];
                            label nb = (own == c) ? nei : own;
                            if (!srcCellInSubset[nb])
                            { isOuter = true; break; }
                        }
                    }
                    if (isOuter) outermost.append(c);
                }
                gamgOutermostGhost = outermost;
                Info<< "  Outermost ghost: " << outermost.size()
                    << endl;
            }

            // Write agglomeration file
            {
                label iterNum = pimple.corr();
                fileName kryDir =
                    ghostPerIterDir / runTime.timeName()
                  / ("pimple_" + Foam::name(iterNum));
                mkDir(kryDir);
                fileName agFile = kryDir / "gamg_agglomeration_p";
                std::ofstream ofs(agFile.c_str(), std::ios::binary);
                ofs.write(reinterpret_cast<const char*>(
                    &gamgNLevels), sizeof(label));
                label nOG = gamgOutermostGhost.size();
                ofs.write(reinterpret_cast<const char*>(&nOG),
                    sizeof(label));
                ofs.write(reinterpret_cast<const char*>(
                    gamgOutermostGhost.cdata()),
                    nOG * sizeof(label));
                for (label L = 0; L < gamgNLevels; L++)
                {
                    label nF = gamgRestrictAddr[L].size();
                    ofs.write(reinterpret_cast<const char*>(&nF),
                        sizeof(label));
                    ofs.write(reinterpret_cast<const char*>(
                        gamgRestrictAddr[L].cdata()),
                        nF * sizeof(label));
                    label nC = gamgNCoarseCellsPerLevel[L];
                    ofs.write(reinterpret_cast<const char*>(&nC),
                        sizeof(label));
                    label nCF = gamgNCoarseFacesPerLevel[L];
                    ofs.write(reinterpret_cast<const char*>(&nCF),
                        sizeof(label));
                    ofs.write(reinterpret_cast<const char*>(
                        gamgCoarseOwner[L].cdata()),
                        nCF * sizeof(label));
                    ofs.write(reinterpret_cast<const char*>(
                        gamgCoarseNeighbour[L].cdata()),
                        nCF * sizeof(label));
                    label nGh = gamgCoarseGhostCells[L].size();
                    ofs.write(reinterpret_cast<const char*>(&nGh),
                        sizeof(label));
                    ofs.write(reinterpret_cast<const char*>(
                        gamgCoarseGhostCells[L].cdata()),
                        nGh * sizeof(label));
                }
                Info<< "  Written gamg_agglomeration_p" << endl;
            }

            gamgInitialized = true;
        }

        // Build coarse matrices from fine matrix + agglomeration
        label coarsestLvl = gamgNLevels - 1;
        List<scalarField> cDiag(gamgNLevels);
        List<scalarField> cUpper(gamgNLevels);
        {
            // Level 0: restrict fine diag, agglomerate fine upper
            label nC0 = gamgNCoarseCellsPerLevel[0];
            label nCF0 = gamgNCoarseFacesPerLevel[0];
            cDiag[0].setSize(nC0, scalar(0));
            cUpper[0].setSize(nCF0, scalar(0));
            const labelList& rA0 = gamgRestrictAddr[0];
            forAll(diagBC_g, c)
                cDiag[0][rA0[c]] += diagBC_g[c];
            const labelList& frA0 = gamgFaceRestrictAddr[0];
            forAll(frA0, ff)
            {
                label cf = frA0[ff];
                if (cf >= 0)
                    cUpper[0][cf] += upperK_g[ff];
                else
                    cDiag[0][-1 - cf] +=
                        scalar(2) * upperK_g[ff];
            }
            // Higher levels
            for (label L = 1; L < gamgNLevels; L++)
            {
                label nCL = gamgNCoarseCellsPerLevel[L];
                label nCFL = gamgNCoarseFacesPerLevel[L];
                cDiag[L].setSize(nCL, scalar(0));
                cUpper[L].setSize(nCFL, scalar(0));
                const labelList& rAL = gamgRestrictAddr[L];
                forAll(cDiag[L-1], c)
                    cDiag[L][rAL[c]] += cDiag[L-1][c];
                const labelList& frAL = gamgFaceRestrictAddr[L];
                forAll(frAL, ff)
                {
                    label cf = frAL[ff];
                    if (cf >= 0)
                        cUpper[L][cf] += cUpper[L-1][ff];
                    else
                        cDiag[L][-1 - cf] +=
                            scalar(2) * cUpper[L-1][ff];
                }
            }
        }

        // Write coarse matrices and fine matrix data
        if (sourceCellMap.size() > 0)
        {
            label iterNum = pimple.corr();
            fileName kryDir =
                ghostPerIterDir / runTime.timeName()
              / ("pimple_" + Foam::name(iterNum));
            mkDir(kryDir);

            // Coarse matrices
            {
                fileName mf = kryDir / "gamg_matrices_p";
                std::ofstream mo(mf.c_str(), std::ios::binary);
                mo.write(reinterpret_cast<const char*>(
                    &gamgNLevels), sizeof(label));
                for (label L = 0; L < gamgNLevels; L++)
                {
                    label nC = gamgNCoarseCellsPerLevel[L];
                    mo.write(reinterpret_cast<const char*>(&nC),
                        sizeof(label));
                    mo.write(reinterpret_cast<const char*>(
                        cDiag[L].cdata()), nC * sizeof(scalar));
                    label nCF = gamgNCoarseFacesPerLevel[L];
                    mo.write(reinterpret_cast<const char*>(&nCF),
                        sizeof(label));
                    mo.write(reinterpret_cast<const char*>(
                        cUpper[L].cdata()),
                        nCF * sizeof(scalar));
                }
            }

            // Fine matrix: diagBC + sourceBC for all subset cells
            {
                fileName mf = kryDir / "krylov_matrix_p";
                std::ofstream mo(mf.c_str(), std::ios::binary);
                label n = sourceCellMap.size();
                mo.write(reinterpret_cast<const char*>(&n),
                    sizeof(label));
                forAll(sourceCellMap, si)
                {
                    scalar d = diagBC_g[sourceCellMap[si]];
                    mo.write(reinterpret_cast<const char*>(&d),
                        sizeof(scalar));
                }
                forAll(sourceCellMap, si)
                {
                    scalar s = sourceBC_g[sourceCellMap[si]];
                    mo.write(reinterpret_cast<const char*>(&s),
                        sizeof(scalar));
                }
            }

            Info<< "  Written gamg_matrices_p + krylov_matrix_p"
                << endl;
        }

        // --- Manual PCG with GAMG preconditioner ---
        {
            scalarField x_g(p.primitiveField());
            scalarField rA_g(nCells_g);
            scalarField wA_g(nCells_g);
            scalarField pA_g(nCells_g, scalar(0));

            // Initial A*x (canonical)
            for (label c = 0; c < nCells_g; c++)
            {
                scalar s = diagBC_g[c] * x_g[c];
                for (label i = canonOffset[c];
                    i < canonOffset[c+1]; i++)
                    s += upperK_g[canonFace[i]]
                       * x_g[canonNeighbor[i]];
                wA_g[c] = s;
            }
            forAll(rA_g, c) rA_g[c] = sourceBC_g[c] - wA_g[c];

            const scalar kryTol_g =
                pimple.dict().getOrDefault<scalar>(
                    "krylovTolerance", scalar(1e-06));
            const scalar kryRelTol_g =
                pimple.dict().getOrDefault<scalar>(
                    "krylovRelTol", scalar(0));
            const label kryMaxIter_g =
                pimple.dict().getOrDefault<label>(
                    "krylovMaxIter", 20000);
            const label nVcycles = 2;
            const label nFinestSweeps = 2;
            const label nPostSweeps = 2;

            scalar normFactor_g =
                Foam::sumMag(rA_g)
              + Foam::sumMag(sourceBC_g) + SMALL;
            scalar initRes_g =
                Foam::sumMag(rA_g) / normFactor_g;

            DynamicList<scalar> kryAlpha_g;
            DynamicList<scalar> kryBeta_g;
            label nGhostR = gamgCoarseGhostCells[0].size();
            label nOuter = gamgOutermostGhost.size();
            DynamicList<scalar> kryVcData;

            // V-cycle scratch
            List<scalarField> cSrc(gamgNLevels);
            List<scalarField> cCorr(gamgNLevels);
            for (label L = 0; L < gamgNLevels; L++)
            {
                cSrc[L].setSize(
                    gamgNCoarseCellsPerLevel[L], scalar(0));
                cCorr[L].setSize(
                    gamgNCoarseCellsPerLevel[L], scalar(0));
            }
            scalarField fCorr(nCells_g, scalar(0));
            scalarField fRes(nCells_g);
            scalarField Aps(nCells_g);

            scalar wArA_g = GREAT;
            label nIt = 0;

            do
            {
                scalar wArAold_g = wArA_g;

                // === GAMG preconditioner: wA = M^{-1} * rA ===
                wA_g = scalar(0);
                fRes = rA_g;

                for (label cyc = 0; cyc < nVcycles; cyc++)
                {
                    // Restrict to level 0
                    cSrc[0] = scalar(0);
                    const labelList& rA0 = gamgRestrictAddr[0];
                    forAll(fRes, c)
                        cSrc[0][rA0[c]] += fRes[c];
                    // Extract coarse ghost source
                    forAll(gamgCoarseGhostCells[0], gi)
                        kryVcData.append(
                            cSrc[0][gamgCoarseGhostCells[0][gi]]);

                    // Restrict to coarser levels
                    for (label L = 1; L < gamgNLevels; L++)
                    {
                        cSrc[L] = scalar(0);
                        const labelList& rAL = gamgRestrictAddr[L];
                        forAll(cSrc[L-1], c)
                            cSrc[L][rAL[c]] += cSrc[L-1][c];
                    }

                    // Coarsest solve (GS sweeps)
                    cCorr[coarsestLvl] = scalar(0);
                    for (label sw = 0; sw < 4; sw++)
                    {
                        label nCC =
                            gamgNCoarseCellsPerLevel[coarsestLvl];
                        for (label c = 0; c < nCC; c++)
                        {
                            scalar ps = cSrc[coarsestLvl][c];
                            for (label i =
                                gamgCoarseOffset[coarsestLvl][c];
                                i < gamgCoarseOffset
                                    [coarsestLvl][c+1]; i++)
                            {
                                ps -= cUpper[coarsestLvl]
                                    [gamgCoarseFaceIdx
                                        [coarsestLvl][i]]
                                  * cCorr[coarsestLvl]
                                    [gamgCoarseNb
                                        [coarsestLvl][i]];
                            }
                            cCorr[coarsestLvl][c] =
                                ps / cDiag[coarsestLvl][c];
                        }
                    }

                    // Prolongation + post-smooth (going down)
                    for (label L = coarsestLvl - 1; L >= 0; L--)
                    {
                        label nCL = gamgNCoarseCellsPerLevel[L];
                        // Prolong: inject
                        const labelList& rAL1 =
                            gamgRestrictAddr[L+1];
                        forAll(cCorr[L], c)
                            cCorr[L][c] = cCorr[L+1][rAL1[c]];

                        // Scale
                        if (L < coarsestLvl - 1)
                        {
                            scalarField Acf(nCL, scalar(0));
                            for (label c = 0; c < nCL; c++)
                            {
                                scalar s = cDiag[L][c]
                                    * cCorr[L][c];
                                for (label i =
                                    gamgCoarseOffset[L][c];
                                    i < gamgCoarseOffset[L]
                                        [c+1]; i++)
                                {
                                    s += cUpper[L]
                                      [gamgCoarseFaceIdx[L][i]]
                                      * cCorr[L]
                                      [gamgCoarseNb[L][i]];
                                }
                                Acf[c] = s;
                            }
                            scalar num = 0, den = 0;
                            for (label c = 0; c < nCL; c++)
                            {
                                num += cCorr[L][c]
                                     * cSrc[L][c];
                                den += cCorr[L][c] * Acf[c];
                            }
                            scalar sf = num / (den + VSMALL);
                            for (label c = 0; c < nCL; c++)
                                cCorr[L][c] =
                                    sf * cCorr[L][c]
                                  + (cSrc[L][c] - sf * Acf[c])
                                  / cDiag[L][c];
                        }

                        // Post-smooth (GS)
                        for (label sw = 0; sw < nPostSweeps;
                            sw++)
                        {
                            for (label c = 0; c < nCL; c++)
                            {
                                scalar ps = cSrc[L][c];
                                for (label i =
                                    gamgCoarseOffset[L][c];
                                    i < gamgCoarseOffset[L]
                                        [c+1]; i++)
                                {
                                    ps -= cUpper[L]
                                      [gamgCoarseFaceIdx[L][i]]
                                      * cCorr[L]
                                      [gamgCoarseNb[L][i]];
                                }
                                cCorr[L][c] =
                                    ps / cDiag[L][c];
                            }
                        }
                    }

                    // Prolong to finest
                    const labelList& rA0p = gamgRestrictAddr[0];
                    for (label c = 0; c < nCells_g; c++)
                        fCorr[c] = cCorr[0][rA0p[c]];

                    // Scale at finest
                    scalar sf_finest = scalar(1);
                    {
                        for (label c = 0; c < nCells_g; c++)
                        {
                            scalar s = diagBC_g[c] * fCorr[c];
                            for (label i = canonOffset[c];
                                i < canonOffset[c+1]; i++)
                                s += upperK_g[canonFace[i]]
                                   * fCorr[canonNeighbor[i]];
                            Aps[c] = s;
                        }
                        scalar num = 0, den = 0;
                        for (label c = 0; c < nCells_g; c++)
                        {
                            num += fCorr[c] * fRes[c];
                            den += fCorr[c] * Aps[c];
                        }
                        sf_finest = num / (den + VSMALL);
                        for (label c = 0; c < nCells_g; c++)
                            fCorr[c] = sf_finest * fCorr[c]
                              + (fRes[c] - sf_finest * Aps[c])
                              / diagBC_g[c];
                    }
                    kryVcData.append(sf_finest);

                    // Add correction
                    forAll(wA_g, c) wA_g[c] += fCorr[c];

                    // Finest smooth (canonical GS)
                    for (label sw = 0; sw < nFinestSweeps; sw++)
                    {
                        for (label c = 0; c < nCells_g; c++)
                        {
                            scalar ps = rA_g[c];
                            for (label i = canonOffset[c];
                                i < canonOffset[c+1]; i++)
                                ps -= upperK_g[canonFace[i]]
                                    * wA_g[canonNeighbor[i]];
                            wA_g[c] = ps / diagBC_g[c];
                        }
                        // Extract outermost ghost psi
                        forAll(gamgOutermostGhost, gi)
                            kryVcData.append(
                                wA_g[gamgOutermostGhost[gi]]);
                    }

                    // Between V-cycles: recompute residual
                    if (cyc < nVcycles - 1)
                    {
                        for (label c = 0; c < nCells_g; c++)
                        {
                            scalar s = diagBC_g[c] * wA_g[c];
                            for (label i = canonOffset[c];
                                i < canonOffset[c+1]; i++)
                                s += upperK_g[canonFace[i]]
                                   * wA_g[canonNeighbor[i]];
                            Aps[c] = s;
                        }
                        forAll(fRes, c)
                            fRes[c] = rA_g[c] - Aps[c];
                    }
                }
                // === End GAMG preconditioner ===

                wArA_g = scalar(0);
                forAll(wA_g, c) wArA_g += wA_g[c] * rA_g[c];

                scalar beta_g;
                if (nIt == 0)
                {
                    beta_g = scalar(0);
                    forAll(pA_g, c) pA_g[c] = wA_g[c];
                }
                else
                {
                    beta_g = wArA_g / wArAold_g;
                    forAll(pA_g, c)
                        pA_g[c] = wA_g[c] + beta_g * pA_g[c];
                }

                // Amul: wA = A * pA (canonical)
                for (label c = 0; c < nCells_g; c++)
                {
                    scalar s = diagBC_g[c] * pA_g[c];
                    for (label i = canonOffset[c];
                        i < canonOffset[c+1]; i++)
                        s += upperK_g[canonFace[i]]
                           * pA_g[canonNeighbor[i]];
                    wA_g[c] = s;
                }

                scalar wApA_g = scalar(0);
                forAll(wA_g, c)
                    wApA_g += wA_g[c] * pA_g[c];
                scalar alpha_g = wArA_g / (wApA_g + VSMALL);

                forAll(x_g, c) x_g[c] += alpha_g * pA_g[c];
                forAll(rA_g, c) rA_g[c] -= alpha_g * wA_g[c];

                kryAlpha_g.append(alpha_g);
                kryBeta_g.append(beta_g);

                nIt++;
                scalar finRes = Foam::sumMag(rA_g) / normFactor_g;

                if (nIt % 50 == 0)
                    Info<< "  Krylov GAMG-PCG iter " << nIt
                        << " residual = " << finRes << endl;

                if (nIt >= kryMaxIter_g)
                {
                    Info<< "Krylov GAMG-PCG: maxIter "
                        << kryMaxIter_g << ", residual = "
                        << finRes << endl;
                    break;
                }
                if (nIt > 0 && finRes < kryTol_g
                    && (kryRelTol_g <= 0
                     || finRes < kryRelTol_g * initRes_g))
                {
                    Info<< "Krylov GAMG-PCG: converged in "
                        << nIt << " iters, final = " << finRes
                        << endl;
                    break;
                }
            } while (true);

            p.primitiveFieldRef() = x_g;

            // Write krylov data
            {
                label iterNum = pimple.corr();
                fileName kryDir =
                    ghostPerIterDir / runTime.timeName()
                  / ("pimple_" + Foam::name(iterNum));
                mkDir(kryDir);
                fileName kf = kryDir / "krylov_p";
                std::ofstream ko(kf.c_str(), std::ios::binary);

                label nI = kryAlpha_g.size();
                label nV = nVcycles;
                label nL = gamgNLevels;
                label nO = nOuter;
                label nGR = nGhostR;
                label nFS = nFinestSweeps;
                ko.write(reinterpret_cast<const char*>(&nI),
                    sizeof(label));
                ko.write(reinterpret_cast<const char*>(&nV),
                    sizeof(label));
                ko.write(reinterpret_cast<const char*>(&nL),
                    sizeof(label));
                ko.write(reinterpret_cast<const char*>(&nO),
                    sizeof(label));
                ko.write(reinterpret_cast<const char*>(&nGR),
                    sizeof(label));
                ko.write(reinterpret_cast<const char*>(&nFS),
                    sizeof(label));

                label vcPer =
                    nVcycles * (nGR + 1 + nFS * nO);
                label vcPos = 0;
                for (label i = 0; i < nI; i++)
                {
                    scalar a = kryAlpha_g[i];
                    scalar b = kryBeta_g[i];
                    ko.write(reinterpret_cast<const char*>(&a),
                        sizeof(scalar));
                    ko.write(reinterpret_cast<const char*>(&b),
                        sizeof(scalar));
                    ko.write(reinterpret_cast<const char*>(
                        &kryVcData[vcPos]),
                        vcPer * sizeof(scalar));
                    vcPos += vcPer;
                }

                Info<< "  Written krylov_p (GAMG): " << nI
                    << " iters, " << nO << " outermost, "
                    << nGR << " coarse ghost" << endl;
            }
        }
    }
    // --- KRYLOV DIC/JACOBI EXTRACT MODE (source side) ---
    // Manual PCG with diagonal (Jacobi) preconditioner.
    // Extract alpha, beta, x[ghostCells] per iteration for subset replay.
    else if (krylovGhostExtract)
    {
        // Get matrix data with boundary contributions
        // (same as fvMatrix::solve() does internally via addBoundaryDiag/Source)
        scalarField diagBC(pEqn.diag());
        scalarField sourceBC(pEqn.source());
        // Canonical boundary-lift order (strict-0, 2026-07-07)
        labelList liftOrd2;
        {
            wordList pn2(mesh.boundaryMesh().names());
            liftOrd2 = sortedOrder(pn2);
        }
        forAll(liftOrd2, poi2)
        {
            const label patchi = liftOrd2[poi2];
            const scalarField& iC = pEqn.internalCoeffs()[patchi];
            const scalarField& bC = pEqn.boundaryCoeffs()[patchi];
            const labelList& fc =
                mesh.boundary()[patchi].faceCells();
            forAll(fc, fi)
            {
                diagBC[fc[fi]] += iC[fi];
                sourceBC[fc[fi]] += bC[fi];
            }
        }
        const scalarField& upperK = pEqn.upper();
        const label nCells = mesh.nCells();

        // Write matrix data
        if (sourceCellMap.size() > 0)
        {
            label iterNum = pimple.corr();
            fileName kryDir =
                ghostPerIterDir / runTime.timeName()
              / ("pimple_" + Foam::name(iterNum));
            mkDir(kryDir);
            fileName matFile = kryDir / "krylov_matrix_p";
            std::ofstream matOfs(matFile.c_str(), std::ios::binary);

            if (canonicalAssembly)
            {
                // All-cell diagBC + sourceBC in sourceCellMap order
                // (inject side needs exact source assembly values
                // since accumulation order differs between meshes).
                // Plus ghost-only rD_dic for DIC preconditioner.
                label n = sourceCellMap.size();
                matOfs.write(
                    reinterpret_cast<const char*>(&n),
                    sizeof(label));

                // diagBC in sourceCellMap order
                forAll(sourceCellMap, si)
                {
                    scalar d = diagBC[sourceCellMap[si]];
                    matOfs.write(
                        reinterpret_cast<const char*>(&d),
                        sizeof(scalar));
                }
                // sourceBC in sourceCellMap order
                forAll(sourceCellMap, si)
                {
                    scalar s = sourceBC[sourceCellMap[si]];
                    matOfs.write(
                        reinterpret_cast<const char*>(&s),
                        sizeof(scalar));
                }

                label nCanonUpper = 0;
                if (krylovDIC)
                {
                    const labelUList& lPtr =
                        pEqn.lduAddr().lowerAddr();
                    const labelUList& uPtr =
                        pEqn.lduAddr().upperAddr();
                    const label nFacesM = upperK.size();

                    scalarField rD_dic(diagBC);
                    for (label face = 0; face < nFacesM; face++)
                    {
                        rD_dic[uPtr[face]] -=
                            upperK[face] * upperK[face]
                          / rD_dic[lPtr[face]];
                    }

                    // Invert rD_dic
                    forAll(rD_dic, c)
                    {
                        rD_dic[c] = scalar(1)
                          / (rD_dic[c] + VSMALL);
                    }

                    // All-cell rD_dic (post-inversion) in
                    // sourceCellMap order
                    forAll(sourceCellMap, si)
                    {
                        scalar rd =
                            rD_dic[sourceCellMap[si]];
                        matOfs.write(
                            reinterpret_cast<const char*>(&rd),
                            sizeof(scalar));
                    }

                    // Outermost ghost source indices
                    label nOuter = outermostGhostCells.size();
                    matOfs.write(
                        reinterpret_cast<const char*>(&nOuter),
                        sizeof(label));
                    matOfs.write(
                        reinterpret_cast<const char*>(
                            outermostGhostCells.cdata()),
                        nOuter * sizeof(label));

                    // Source upper coefficients in canonical
                    // face order (subset-internal faces only).
                    // The inject side needs these because local
                    // pEqn.upper() can differ by ~1 ULP from
                    // the source, causing DIC sweep errors.
                    {
                        // Count subset-internal canonical faces
                        label& nCanon = nCanonUpper;
                        for (label si = 0; si < n; si++)
                        {
                            label sc = sourceCellMap[si];
                            for (label i = canonOffset[sc];
                                 i < canonOffset[sc+1]; i++)
                            {
                                if (srcCellInSubset
                                    [canonNeighbor[i]])
                                    nCanon++;
                            }
                        }
                        matOfs.write(
                            reinterpret_cast<const char*>(
                                &nCanon),
                            sizeof(label));
                        for (label si = 0; si < n; si++)
                        {
                            label sc = sourceCellMap[si];
                            for (label i = canonOffset[sc];
                                 i < canonOffset[sc+1]; i++)
                            {
                                if (srcCellInSubset
                                    [canonNeighbor[i]])
                                {
                                    scalar u =
                                        upperK[canonFace[i]];
                                    matOfs.write(
                                        reinterpret_cast<
                                            const char*>(&u),
                                        sizeof(scalar));
                                }
                            }
                        }
                    }
                }

                Info<< "  Written krylov_matrix_p (canonical): "
                    << n << " cells"
                    << (krylovDIC ? " + rD_dic + "
                        + Foam::name(outermostGhostCells.size())
                        + " outermost + "
                        + Foam::name(nCanonUpper)
                        + " upper" : "")
                    << endl;
            }
            else
            {
                // All-cell mode (Mode 5 backward compat)
                label n = sourceCellMap.size();
                matOfs.write(
                    reinterpret_cast<const char*>(&n),
                    sizeof(label));

                forAll(sourceCellMap, si)
                {
                    scalar d = diagBC[sourceCellMap[si]];
                    matOfs.write(
                        reinterpret_cast<const char*>(&d),
                        sizeof(scalar));
                }
                forAll(sourceCellMap, si)
                {
                    scalar s = sourceBC[sourceCellMap[si]];
                    matOfs.write(
                        reinterpret_cast<const char*>(&s),
                        sizeof(scalar));
                }

                // Off-diagonal coefficients in canonical order
                labelList exOffP(n + 1);
                exOffP[0] = 0;
                {
                    label cnt = 0;
                    forAll(sourceCellMap, si)
                    {
                        label sc = sourceCellMap[si];
                        for (label i = canonOffset[sc];
                             i < canonOffset[sc+1]; i++)
                        {
                            if (srcCellInSubset[canonNeighbor[i]])
                                cnt++;
                        }
                        exOffP[si+1] = cnt;
                    }
                }
                label nCoeffP = exOffP[n];
                matOfs.write(
                    reinterpret_cast<const char*>(&nCoeffP),
                    sizeof(label));
                matOfs.write(
                    reinterpret_cast<const char*>(exOffP.cdata()),
                    (n + 1) * sizeof(label));

                scalarField exCoeffP(nCoeffP);
                {
                    label pos = 0;
                    forAll(sourceCellMap, si)
                    {
                        label sc = sourceCellMap[si];
                        for (label i = canonOffset[sc];
                             i < canonOffset[sc+1]; i++)
                        {
                            if (srcCellInSubset[canonNeighbor[i]])
                                exCoeffP[pos++] =
                                    upperK[canonFace[i]];
                        }
                    }
                }
                matOfs.write(
                    reinterpret_cast<const char*>(exCoeffP.cdata()),
                    nCoeffP * sizeof(scalar));

                if (krylovDIC)
                {
                    const labelUList& lPtr =
                        pEqn.lduAddr().lowerAddr();
                    const labelUList& uPtr =
                        pEqn.lduAddr().upperAddr();
                    const label nFacesM = upperK.size();

                    scalarField rD_dic(diagBC);
                    for (label face = 0; face < nFacesM; face++)
                    {
                        rD_dic[uPtr[face]] -=
                            upperK[face] * upperK[face]
                          / rD_dic[lPtr[face]];
                    }
                    forAll(rD_dic, c)
                    {
                        rD_dic[c] = scalar(1)
                          / (rD_dic[c] + VSMALL);
                    }

                    forAll(sourceCellMap, si)
                    {
                        scalar rd = rD_dic[sourceCellMap[si]];
                        matOfs.write(
                            reinterpret_cast<const char*>(&rd),
                            sizeof(scalar));
                    }
                }

                Info<< "  Written krylov_matrix_p: " << n
                    << " cells, " << nCoeffP << " coeff"
                    << (krylovDIC ? " + rD_dic" : "") << endl;
            }
        }

        // DIC factorization for PCG loop (source mesh face ordering)
        scalarField rD(nCells);
        if (krylovDIC)
        {
            const labelUList& lPtr = pEqn.lduAddr().lowerAddr();
            const labelUList& uPtr = pEqn.lduAddr().upperAddr();
            const label nFacesM = upperK.size();

            rD = diagBC;
            for (label face = 0; face < nFacesM; face++)
            {
                rD[uPtr[face]] -=
                    upperK[face] * upperK[face] / rD[lPtr[face]];
            }
            forAll(rD, c)
            {
                rD[c] = scalar(1) / (rD[c] + VSMALL);
            }
            Info<< "  DIC factorization: nFaces=" << nFacesM
                << ", nCells=" << nCells << endl;
        }
        else
        {
            // Jacobi: rD = 1/diag
            forAll(rD, c) rD[c] = scalar(1) / diagBC[c];
        }

        scalarField x(p.primitiveField());
        scalarField rA(nCells);
        scalarField wA(nCells);
        scalarField pA(nCells, scalar(0));

        // Initial A*x (canonical order for deterministic FP)
        for (label c = 0; c < nCells; c++)
        {
            scalar s = diagBC[c] * x[c];
            for (label i = canonOffset[c]; i < canonOffset[c+1]; i++)
                s += upperK[canonFace[i]] * x[canonNeighbor[i]];
            wA[c] = s;
        }

        // Initial residual: rA = source - A*x
        forAll(rA, c) rA[c] = sourceBC[c] - wA[c];

        // Convergence settings from PIMPLE dict
        const scalar kryTol =
            pimple.dict().getOrDefault<scalar>(
                "krylovTolerance", scalar(1e-06));
        const scalar kryRelTol =
            pimple.dict().getOrDefault<scalar>(
                "krylovRelTol", scalar(0));
        const label kryMaxIter =
            pimple.dict().getOrDefault<label>(
                "krylovMaxIter", 20000);

        scalar normFactor =
            Foam::sumMag(rA) + Foam::sumMag(sourceBC) + SMALL;
        scalar initResidual =
            Foam::sumMag(rA) / normFactor;

        // Extraction buffers
        DynamicList<scalar> kryAlpha;
        DynamicList<scalar> kryBeta;
        // DIC mode: extract wA at outermost ghost only (inner
        // ghosts compute correctly when using source upper coeffs).
        // Jacobi mode: extract x[ghost] and pA[ghost] (all ghost).
        const label nGhostK = krylovDIC
            ? outermostGhostCells.size()
            : sourceGhostCells.size();
        DynamicList<scalarField> kryGhost1;
        DynamicList<scalarField> kryGhost2;

        scalar wArA = GREAT;
        label nIter = 0;

        // DIC sweep references (source mesh face ordering)
        const labelUList& dicLPtr = pEqn.lduAddr().lowerAddr();
        const labelUList& dicUPtr = pEqn.lduAddr().upperAddr();
        const label dicNFaces = upperK.size();

        do
        {
            scalar wArAold = wArA;

            // --- Preconditioner ---
            if (krylovDIC)
            {
                // DIC init
                forAll(wA, c) wA[c] = rD[c] * rA[c];

                // Forward sweep (source mesh face order)
                for (label face = 0; face < dicNFaces; face++)
                {
                    wA[dicUPtr[face]] -= rD[dicUPtr[face]]
                        * upperK[face] * wA[dicLPtr[face]];
                }

                // Extract wA at outermost ghost cells after fwd sweep
                scalarField wg_fwd(nGhostK);
                forAll(outermostGhostCells, i)
                    wg_fwd[i] = wA[outermostGhostCells[i]];

                // Backward sweep (reverse face order)
                for (label face = dicNFaces - 1; face >= 0; face--)
                {
                    wA[dicLPtr[face]] -= rD[dicLPtr[face]]
                        * upperK[face] * wA[dicUPtr[face]];
                }

                // Extract wA at outermost ghost cells after bwd sweep
                scalarField wg_bwd(nGhostK);
                forAll(outermostGhostCells, i)
                    wg_bwd[i] = wA[outermostGhostCells[i]];

                kryGhost1.append(wg_fwd);
                kryGhost2.append(wg_bwd);
            }
            else
            {
                // Standard Jacobi
                forAll(wA, c) wA[c] = rD[c] * rA[c];

                // Jacobi: will extract x[ghost], pA[ghost] after update
            }

            // wArA = dot(wA, rA)
            wArA = scalar(0);
            forAll(wA, c) wArA += wA[c] * rA[c];

            // Update search direction (matches OpenFOAM PCG ordering)
            scalar beta;
            if (nIter == 0)
            {
                beta = scalar(0);
                forAll(pA, c) pA[c] = wA[c];
            }
            else
            {
                beta = wArA / wArAold;
                forAll(pA, c) pA[c] = wA[c] + beta * pA[c];
            }

            // Amul: wA = A * pA (canonical order)
            for (label c = 0; c < nCells; c++)
            {
                scalar s = diagBC[c] * pA[c];
                for (label i = canonOffset[c]; i < canonOffset[c+1]; i++)
                    s += upperK[canonFace[i]] * pA[canonNeighbor[i]];
                wA[c] = s;
            }

            scalar wApA = scalar(0);
            forAll(wA, c) wApA += wA[c] * pA[c];

            scalar alpha = wArA / (wApA + VSMALL);

            // Update solution and residual
            forAll(x, c) x[c] += alpha * pA[c];
            forAll(rA, c) rA[c] -= alpha * wA[c];

            // EXTRACT: buffer alpha, beta, ghost data
            kryAlpha.append(alpha);
            kryBeta.append(beta);

            if (!krylovDIC)
            {
                // Jacobi mode: extract x[ghost] and pA[ghost]
                scalarField xg(nGhostK);
                scalarField pg(nGhostK);
                forAll(sourceGhostCells, i)
                {
                    xg[i] = x[sourceGhostCells[i]];
                    pg[i] = pA[sourceGhostCells[i]];
                }
                kryGhost1.append(xg);
                kryGhost2.append(pg);
            }

            nIter++;
            scalar finalResidual =
                Foam::sumMag(rA) / normFactor;

            if (nIter % 500 == 0)
            {
                Info<< "  Krylov PCG iter " << nIter
                    << " residual = " << finalResidual << endl;
            }

            if (nIter >= kryMaxIter)
            {
                Info<< "Krylov PCG (extract): reached maxIter "
                    << kryMaxIter << ", residual = "
                    << finalResidual << endl;
                break;
            }
            if (
                nIter > 0
             && finalResidual < kryTol
             && (
                    kryRelTol <= 0
                 || finalResidual < kryRelTol * initResidual
                )
            )
            {
                Info<< "Krylov PCG (extract): converged in "
                    << nIter << " iterations"
                    << ", init residual = " << initResidual
                    << ", final residual = " << finalResidual
                    << endl;
                break;
            }

        } while (true);

        // Copy solution back to p
        p.primitiveFieldRef() = x;

        // Write krylov data as raw binary
        // Format per iter: [alpha][beta][ghost1*nG][ghost2*nG]
        //   DIC mode: ghost1=wA_fwd_ghost, ghost2=wA_bwd_ghost
        //   Jacobi mode: ghost1=x_ghost, ghost2=pA_ghost
        {
            label iterNum = pimple.corr();
            fileName kryDir =
                ghostPerIterDir / runTime.timeName()
              / ("pimple_" + Foam::name(iterNum));
            mkDir(kryDir);

            fileName kryFile = kryDir / "krylov_p";
            std::ofstream ofs(kryFile.c_str(), std::ios::binary);

            label nI = kryAlpha.size();
            label nG = nGhostK;
            ofs.write(
                reinterpret_cast<const char*>(&nI), sizeof(label)
            );
            ofs.write(
                reinterpret_cast<const char*>(&nG), sizeof(label)
            );

            for (label i = 0; i < nI; i++)
            {
                scalar a = kryAlpha[i];
                scalar b = kryBeta[i];
                ofs.write(
                    reinterpret_cast<const char*>(&a),
                    sizeof(scalar)
                );
                ofs.write(
                    reinterpret_cast<const char*>(&b),
                    sizeof(scalar)
                );
                ofs.write(
                    reinterpret_cast<const char*>(
                        kryGhost1[i].cdata()
                    ),
                    nG * sizeof(scalar)
                );
                ofs.write(
                    reinterpret_cast<const char*>(
                        kryGhost2[i].cdata()
                    ),
                    nG * sizeof(scalar)
                );
            }

            Info<< "  Written krylov_p ("
                << (krylovDIC ? "DIC" : "Jacobi") << "): "
                << nI << " iters, " << nG << " ghost cells, "
                << (nI * (2 + 2*nG) * label(sizeof(scalar))
                  + 2 * label(sizeof(label)))
                << " bytes" << endl;
        }
    }
    // --- KRYLOV GAMG INJECT MODE (subset side) ---
    // Manual PCG replaying source alpha/beta with GAMG preconditioner.
    // Reads agglomeration, coarse matrices, and per-iteration ghost data
    // (coarse ghost source after restriction + outermost ghost psi in GS).
    else if (krylovGhostInject && krylovGAMG)
    {
        const label nCells = mesh.nCells();

        // --- One-time init: read agglomeration, build mappings ---
        if (!gamgInitialized)
        {
            fileName kryDir0 =
                currentGhostDir;  // first timestep's pimple dir
            fileName agFile = kryDir0 / "gamg_agglomeration_p";
            std::ifstream ifs(agFile.c_str(), std::ios::binary);
            if (!ifs.good())
            {
                FatalErrorInFunction
                    << "Cannot read " << agFile
                    << exit(FatalError);
            }
            ifs.read(reinterpret_cast<char*>(&gamgNLevels),
                sizeof(label));
            label nOG;
            ifs.read(reinterpret_cast<char*>(&nOG),
                sizeof(label));
            gamgOutermostGhost.setSize(nOG);
            ifs.read(reinterpret_cast<char*>(
                gamgOutermostGhost.data()),
                nOG * sizeof(label));

            gamgRestrictAddr.setSize(gamgNLevels);
            gamgNCoarseCellsPerLevel.setSize(gamgNLevels);
            gamgNCoarseFacesPerLevel.setSize(gamgNLevels);
            gamgCoarseOwner.setSize(gamgNLevels);
            gamgCoarseNeighbour.setSize(gamgNLevels);
            gamgCoarseOffset.setSize(gamgNLevels);
            gamgCoarseFaceIdx.setSize(gamgNLevels);
            gamgCoarseNb.setSize(gamgNLevels);
            gamgCoarseGhostCells.setSize(gamgNLevels);

            for (label L = 0; L < gamgNLevels; L++)
            {
                label nF;
                ifs.read(reinterpret_cast<char*>(&nF),
                    sizeof(label));
                gamgRestrictAddr[L].setSize(nF);
                ifs.read(reinterpret_cast<char*>(
                    gamgRestrictAddr[L].data()),
                    nF * sizeof(label));

                label nC, nCF;
                ifs.read(reinterpret_cast<char*>(&nC),
                    sizeof(label));
                ifs.read(reinterpret_cast<char*>(&nCF),
                    sizeof(label));
                gamgNCoarseCellsPerLevel[L] = nC;
                gamgNCoarseFacesPerLevel[L] = nCF;

                gamgCoarseOwner[L].setSize(nCF);
                gamgCoarseNeighbour[L].setSize(nCF);
                ifs.read(reinterpret_cast<char*>(
                    gamgCoarseOwner[L].data()),
                    nCF * sizeof(label));
                ifs.read(reinterpret_cast<char*>(
                    gamgCoarseNeighbour[L].data()),
                    nCF * sizeof(label));

                label nGh;
                ifs.read(reinterpret_cast<char*>(&nGh),
                    sizeof(label));
                gamgCoarseGhostCells[L].setSize(nGh);
                ifs.read(reinterpret_cast<char*>(
                    gamgCoarseGhostCells[L].data()),
                    nGh * sizeof(label));

                // Build per-cell adjacency for GS
                gamgCoarseOffset[L].setSize(nC + 1, 0);
                gamgCoarseFaceIdx[L].setSize(2 * nCF);
                gamgCoarseNb[L].setSize(2 * nCF);
                for (label fi = 0; fi < nCF; fi++)
                {
                    gamgCoarseOffset[L]
                        [gamgCoarseOwner[L][fi] + 1]++;
                    gamgCoarseOffset[L]
                        [gamgCoarseNeighbour[L][fi] + 1]++;
                }
                for (label c = 1; c <= nC; c++)
                    gamgCoarseOffset[L][c] +=
                        gamgCoarseOffset[L][c-1];
                labelList tmp(nC, 0);
                for (label fi = 0; fi < nCF; fi++)
                {
                    label o = gamgCoarseOwner[L][fi];
                    label n = gamgCoarseNeighbour[L][fi];
                    label posO = gamgCoarseOffset[L][o]
                        + tmp[o]++;
                    gamgCoarseFaceIdx[L][posO] = fi;
                    gamgCoarseNb[L][posO] = n;
                    label posN = gamgCoarseOffset[L][n]
                        + tmp[n]++;
                    gamgCoarseFaceIdx[L][posN] = fi;
                    gamgCoarseNb[L][posN] = o;
                }
                for (label c = 0; c < nC; c++)
                {
                    label s = gamgCoarseOffset[L][c];
                    label e = gamgCoarseOffset[L][c+1];
                    for (label i = s; i < e; i++)
                        for (label j = i+1; j < e; j++)
                            if (gamgCoarseNb[L][j]
                                < gamgCoarseNb[L][i])
                            {
                                std::swap(gamgCoarseNb[L][i],
                                    gamgCoarseNb[L][j]);
                                std::swap(
                                    gamgCoarseFaceIdx[L][i],
                                    gamgCoarseFaceIdx[L][j]);
                            }
                }

                Info<< "  GAMG inject level " << L << ": "
                    << nC << " cells, " << nCF << " faces, "
                    << nGh << " ghost" << endl;
            }

            // Map outermost ghost source→subset indices
            // Build inverse sourceCellMap for lookup
            HashTable<label, label> srcToSubset;
            forAll(sourceCellMap, i)
                srcToSubset.insert(sourceCellMap[i], i);

            gamgOutermostGhostSubIdx.setSize(nOG);
            gamgOutermostDataMap.setSize(nCells, -1);
            forAll(gamgOutermostGhost, gi)
            {
                label srcIdx = gamgOutermostGhost[gi];
                auto it = srcToSubset.find(srcIdx);
                if (it != srcToSubset.end())
                {
                    gamgOutermostGhostSubIdx[gi] = it.val();
                    gamgOutermostDataMap[it.val()] = gi;
                }
                else
                {
                    FatalErrorInFunction
                        << "Outermost ghost source cell "
                        << srcIdx << " not in subset"
                        << exit(FatalError);
                }
            }

            // Build cellBySrc (subset cells sorted by source idx)
            gamgCellBySrc.setSize(nCells);
            forAll(gamgCellBySrc, i) gamgCellBySrc[i] = i;
            std::sort(
                gamgCellBySrc.begin(), gamgCellBySrc.end(),
                [&](label a, label b)
                { return sourceCellMap[a] < sourceCellMap[b]; }
            );

            Info<< "  GAMG inject: " << nOG
                << " outermost ghost, "
                << gamgNLevels << " levels" << endl;

            gamgInitialized = true;
        }

        // --- Per-step: read coarse matrices ---
        label coarsestLvl = gamgNLevels - 1;
        List<scalarField> cDiag(gamgNLevels);
        List<scalarField> cUpper(gamgNLevels);
        {
            fileName matFile =
                currentGhostDir / "gamg_matrices_p";
            std::ifstream mifs(
                matFile.c_str(), std::ios::binary);
            if (!mifs.good())
            {
                FatalErrorInFunction
                    << "Cannot read " << matFile
                    << exit(FatalError);
            }
            label nL;
            mifs.read(reinterpret_cast<char*>(&nL),
                sizeof(label));
            for (label L = 0; L < nL; L++)
            {
                label nC;
                mifs.read(reinterpret_cast<char*>(&nC),
                    sizeof(label));
                cDiag[L].setSize(nC);
                mifs.read(reinterpret_cast<char*>(
                    cDiag[L].data()), nC * sizeof(scalar));
                label nCF;
                mifs.read(reinterpret_cast<char*>(&nCF),
                    sizeof(label));
                cUpper[L].setSize(nCF);
                mifs.read(reinterpret_cast<char*>(
                    cUpper[L].data()),
                    nCF * sizeof(scalar));
            }
        }

        // --- Per-step: read fine matrix (diagBC, sourceBC) ---
        scalarField diagBC(nCells);
        scalarField sourceBC(nCells);
        {
            fileName matFile =
                currentGhostDir / "krylov_matrix_p";
            std::ifstream mifs(
                matFile.c_str(), std::ios::binary);
            if (!mifs.good())
            {
                FatalErrorInFunction
                    << "Cannot read " << matFile
                    << exit(FatalError);
            }
            label n;
            mifs.read(reinterpret_cast<char*>(&n),
                sizeof(label));
            mifs.read(reinterpret_cast<char*>(diagBC.data()),
                n * sizeof(scalar));
            mifs.read(reinterpret_cast<char*>(sourceBC.data()),
                n * sizeof(scalar));
        }

        // --- Per-step: read krylov data ---
        fileName kryFile = currentGhostDir / "krylov_p";
        std::ifstream kifs(kryFile.c_str(), std::ios::binary);
        if (!kifs.good())
        {
            FatalErrorInFunction
                << "Cannot read krylov_p at " << kryFile
                << exit(FatalError);
        }
        label nIters, nVcycles, nLevelsK, nOuterK, nGhostRK,
            nFinestSweeps;
        kifs.read(reinterpret_cast<char*>(&nIters),
            sizeof(label));
        kifs.read(reinterpret_cast<char*>(&nVcycles),
            sizeof(label));
        kifs.read(reinterpret_cast<char*>(&nLevelsK),
            sizeof(label));
        kifs.read(reinterpret_cast<char*>(&nOuterK),
            sizeof(label));
        kifs.read(reinterpret_cast<char*>(&nGhostRK),
            sizeof(label));
        kifs.read(reinterpret_cast<char*>(&nFinestSweeps),
            sizeof(label));

        label vcPer = nVcycles * (nGhostRK + 1 + nFinestSweeps * nOuterK);
        List<scalar> kryAlpha(nIters);
        List<scalar> kryBeta(nIters);
        List<scalarField> kryVcData(nIters);
        for (label i = 0; i < nIters; i++)
        {
            kifs.read(reinterpret_cast<char*>(&kryAlpha[i]),
                sizeof(scalar));
            kifs.read(reinterpret_cast<char*>(&kryBeta[i]),
                sizeof(scalar));
            kryVcData[i].setSize(vcPer);
            kifs.read(reinterpret_cast<char*>(
                kryVcData[i].data()),
                vcPer * sizeof(scalar));
        }

        Info<< "  Read krylov_p (GAMG): "
            << nIters << " iters, " << nVcycles << " vcycles, "
            << nOuterK << " outermost, "
            << nGhostRK << " coarse ghost" << endl;

        // Fine-level canonical off-diag coefficients
        const scalarField& upperK = pEqn.upper();

        // --- PCG replay with GAMG V-cycle ---
        scalarField x(p.primitiveField());
        scalarField rA(nCells);
        scalarField wA(nCells);
        scalarField pA(nCells, scalar(0));

        // Initial A*x (canonical)
        for (label c = 0; c < nCells; c++)
        {
            scalar s = diagBC[c] * x[c];
            for (label i = canonOffset[c];
                i < canonOffset[c+1]; i++)
                s += upperK[canonFace[i]]
                   * x[canonNeighbor[i]];
            wA[c] = s;
        }
        forAll(rA, c) rA[c] = sourceBC[c] - wA[c];

        // V-cycle scratch
        List<scalarField> cSrc(gamgNLevels);
        List<scalarField> cCorr(gamgNLevels);
        for (label L = 0; L < gamgNLevels; L++)
        {
            cSrc[L].setSize(
                gamgNCoarseCellsPerLevel[L], scalar(0));
            cCorr[L].setSize(
                gamgNCoarseCellsPerLevel[L], scalar(0));
        }
        scalarField fCorr(nCells, scalar(0));
        scalarField fRes(nCells);
        scalarField Aps(nCells);

        const label nPostSweeps = 2;

        // PCG loop
        for (label iter = 0; iter < nIters; iter++)
        {
            // === GAMG preconditioner: wA = M^{-1} * rA ===
            wA = scalar(0);
            fRes = rA;

            label vcPos = 0;
            for (label cyc = 0; cyc < nVcycles; cyc++)
            {
                // Restrict to level 0 (subset cells)
                cSrc[0] = scalar(0);
                const labelList& rA0 = gamgRestrictAddr[0];
                for (label i = 0; i < nCells; i++)
                    cSrc[0][rA0[sourceCellMap[i]]] += fRes[i];
                // Inject coarse ghost source
                forAll(gamgCoarseGhostCells[0], gi)
                    cSrc[0][gamgCoarseGhostCells[0][gi]] =
                        kryVcData[iter][vcPos + gi];
                vcPos += nGhostRK;

                // Restrict to coarser levels
                for (label L = 1; L < gamgNLevels; L++)
                {
                    cSrc[L] = scalar(0);
                    const labelList& rAL = gamgRestrictAddr[L];
                    forAll(cSrc[L-1], c)
                        cSrc[L][rAL[c]] += cSrc[L-1][c];
                }

                // Coarsest solve (GS sweeps)
                cCorr[coarsestLvl] = scalar(0);
                for (label sw = 0; sw < 4; sw++)
                {
                    label nCC =
                        gamgNCoarseCellsPerLevel[coarsestLvl];
                    for (label c = 0; c < nCC; c++)
                    {
                        scalar ps = cSrc[coarsestLvl][c];
                        for (label i =
                            gamgCoarseOffset[coarsestLvl][c];
                            i < gamgCoarseOffset
                                [coarsestLvl][c+1]; i++)
                        {
                            ps -= cUpper[coarsestLvl]
                                [gamgCoarseFaceIdx
                                    [coarsestLvl][i]]
                              * cCorr[coarsestLvl]
                                [gamgCoarseNb
                                    [coarsestLvl][i]];
                        }
                        cCorr[coarsestLvl][c] =
                            ps / cDiag[coarsestLvl][c];
                    }
                }

                // Prolongation + post-smooth (going down)
                for (label L = coarsestLvl - 1; L >= 0; L--)
                {
                    label nCL =
                        gamgNCoarseCellsPerLevel[L];
                    // Prolong
                    const labelList& rAL1 =
                        gamgRestrictAddr[L+1];
                    forAll(cCorr[L], c)
                        cCorr[L][c] = cCorr[L+1][rAL1[c]];

                    // Scale
                    if (L < coarsestLvl - 1)
                    {
                        scalarField Acf(nCL, scalar(0));
                        for (label c = 0; c < nCL; c++)
                        {
                            scalar s = cDiag[L][c]
                                * cCorr[L][c];
                            for (label i =
                                gamgCoarseOffset[L][c];
                                i < gamgCoarseOffset[L]
                                    [c+1]; i++)
                            {
                                s += cUpper[L]
                                  [gamgCoarseFaceIdx[L][i]]
                                  * cCorr[L]
                                  [gamgCoarseNb[L][i]];
                            }
                            Acf[c] = s;
                        }
                        scalar num = 0, den = 0;
                        for (label c = 0; c < nCL; c++)
                        {
                            num += cCorr[L][c]
                                 * cSrc[L][c];
                            den += cCorr[L][c] * Acf[c];
                        }
                        scalar sf = num / (den + VSMALL);
                        for (label c = 0; c < nCL; c++)
                            cCorr[L][c] =
                                sf * cCorr[L][c]
                              + (cSrc[L][c] - sf * Acf[c])
                              / cDiag[L][c];
                    }

                    // Post-smooth (GS)
                    for (label sw = 0; sw < nPostSweeps;
                        sw++)
                    {
                        for (label c = 0; c < nCL; c++)
                        {
                            scalar ps = cSrc[L][c];
                            for (label i =
                                gamgCoarseOffset[L][c];
                                i < gamgCoarseOffset[L]
                                    [c+1]; i++)
                            {
                                ps -= cUpper[L]
                                  [gamgCoarseFaceIdx[L][i]]
                                  * cCorr[L]
                                  [gamgCoarseNb[L][i]];
                            }
                            cCorr[L][c] =
                                ps / cDiag[L][c];
                        }
                    }
                }

                // Prolong to finest
                const labelList& rA0p = gamgRestrictAddr[0];
                for (label i = 0; i < nCells; i++)
                    fCorr[i] =
                        cCorr[0][rA0p[sourceCellMap[i]]];

                // Scale at finest (use extracted sf)
                scalar sf_finest =
                    kryVcData[iter][vcPos];
                vcPos += 1;
                {
                    for (label c = 0; c < nCells; c++)
                    {
                        scalar s = diagBC[c] * fCorr[c];
                        for (label i = canonOffset[c];
                            i < canonOffset[c+1]; i++)
                            s += upperK[canonFace[i]]
                               * fCorr[canonNeighbor[i]];
                        Aps[c] = s;
                    }
                    for (label c = 0; c < nCells; c++)
                        fCorr[c] = sf_finest * fCorr[c]
                          + (fRes[c] - sf_finest * Aps[c])
                          / diagBC[c];
                }

                // Add correction
                forAll(wA, c) wA[c] += fCorr[c];

                // Finest smooth (canonical GS with injection)
                for (label sw = 0; sw < nFinestSweeps; sw++)
                {
                    for (label ci = 0; ci < nCells; ci++)
                    {
                        label c = gamgCellBySrc[ci];
                        // Inject outermost ghost
                        label ogdi =
                            gamgOutermostDataMap[c];
                        if (ogdi >= 0)
                        {
                            wA[c] = kryVcData[iter]
                                [vcPos + sw * nOuterK + ogdi];
                            continue;
                        }
                        scalar ps = rA[c];
                        for (label i = canonOffset[c];
                            i < canonOffset[c+1]; i++)
                            ps -= upperK[canonFace[i]]
                                * wA[canonNeighbor[i]];
                        wA[c] = ps / diagBC[c];
                    }
                }
                vcPos += nFinestSweeps * nOuterK;

                // Between V-cycles: recompute residual
                if (cyc < nVcycles - 1)
                {
                    for (label c = 0; c < nCells; c++)
                    {
                        scalar s = diagBC[c] * wA[c];
                        for (label i = canonOffset[c];
                            i < canonOffset[c+1]; i++)
                            s += upperK[canonFace[i]]
                               * wA[canonNeighbor[i]];
                        Aps[c] = s;
                    }
                    forAll(fRes, c)
                        fRes[c] = rA[c] - Aps[c];
                }
            }
            // === End GAMG preconditioner ===

            // Update search direction
            scalar beta = kryBeta[iter];
            if (iter == 0)
            {
                forAll(pA, c) pA[c] = wA[c];
            }
            else
            {
                forAll(pA, c)
                    pA[c] = wA[c] + beta * pA[c];
            }

            // Amul: wA = A * pA (canonical)
            for (label c = 0; c < nCells; c++)
            {
                scalar s = diagBC[c] * pA[c];
                for (label i = canonOffset[c];
                    i < canonOffset[c+1]; i++)
                    s += upperK[canonFace[i]]
                       * pA[canonNeighbor[i]];
                wA[c] = s;
            }

            // Update using source alpha
            scalar alpha = kryAlpha[iter];
            forAll(x, c) x[c] += alpha * pA[c];
            forAll(rA, c) rA[c] -= alpha * wA[c];

            if (iter == 0 || iter == nIters - 1
                || (iter > 0 && iter % 50 == 0))
            {
                scalar rMag = Foam::sumMag(rA);
                Info<< "  GAMG-PCG inject iter " << iter
                    << ": |rA|=" << rMag << endl;
            }
        }

        // Copy solution back to p
        p.primitiveFieldRef() = x;

        Info<< "Krylov PCG (inject, GAMG): "
            << nIters << " iterations replayed" << endl;
    }
    // --- KRYLOV DIC/JACOBI INJECT MODE (subset side) ---
    // Manual PCG replaying source alpha/beta with ghost injection.
    // DIC mode: inject wA at ghost cells during forward/backward sweeps.
    // Jacobi mode: inject x[ghost] and pA[ghost] per iteration.
    // Uses extracted matrix data (diagBC, sourceBC, off-diag coefficients)
    // and canonical Amul for deterministic FP accumulation.
    else if (krylovGhostInject)
    {
        const labelList& ghostCellIds =
            mesh.cellZones()["ghostCells"];
        const label nCells = mesh.nCells();

        // Matrix data for pressure PCG
        const scalarField& upperK = pEqn.upper();
        scalarField diagBC(nCells);
        scalarField sourceBC(nCells);
        scalarField canonCoeffLocalP(canonOffset[nCells]);
        scalarField exCoeffP;
        labelList exOffP;
        boolList useExtractedP;
        scalarField rD_dic;
        scalarField rD_dic_ghost;
        // Outermost ghost data map: subsetCell -> outermost data
        // index, -1 if not an outermost ghost cell.
        // Only used in DIC + canonical mode.
        labelList outermostDataMap_;

        // Build canonical off-diag coefficients (always needed)
        for (label c = 0; c < nCells; c++)
            for (label i = canonOffset[c]; i < canonOffset[c+1]; i++)
                canonCoeffLocalP[i] = upperK[canonFace[i]];

        if (canonicalAssembly)
        {
            // Read all-cell diagBC + sourceBC + ghost rD_dic
            // from krylov_matrix_p. We must use the source's
            // exact assembled values because even with identical
            // face coefficients, different accumulation order
            // between source and subset mesh causes ~1 ULP
            // differences that diverge the PCG with replayed
            // alpha/beta.
            {
                fileName matFile =
                    currentGhostDir / "krylov_matrix_p";
                std::ifstream matIfs(
                    matFile.c_str(), std::ios::binary);
                if (!matIfs.good())
                {
                    FatalErrorInFunction
                        << "Cannot read " << matFile
                        << exit(FatalError);
                }
                label n;
                matIfs.read(reinterpret_cast<char*>(&n),
                    sizeof(label));
                scalarField srcDiagBC(n);
                scalarField srcSourceBC(n);
                matIfs.read(
                    reinterpret_cast<char*>(srcDiagBC.data()),
                    n * sizeof(scalar));
                matIfs.read(
                    reinterpret_cast<char*>(srcSourceBC.data()),
                    n * sizeof(scalar));
                // Use source values
                diagBC = srcDiagBC;
                sourceBC = srcSourceBC;

                if (krylovDIC)
                {
                    // Read all-cell rD_dic (post-inversion)
                    // directly from source. Store in
                    // rD_dic_ghost temporarily; assigned to
                    // rD in the DIC setup block below.
                    rD_dic_ghost.setSize(n);
                    matIfs.read(
                        reinterpret_cast<char*>(
                            rD_dic_ghost.data()),
                        n * sizeof(scalar));

                    // Read outermost ghost source indices
                    label nOuter;
                    matIfs.read(
                        reinterpret_cast<char*>(&nOuter),
                        sizeof(label));
                    labelList outermostSrcIdx(nOuter);
                    matIfs.read(
                        reinterpret_cast<char*>(
                            outermostSrcIdx.data()),
                        nOuter * sizeof(label));

                    // Build outermostDataMap:
                    // subsetCell -> outermost data index,
                    // -1 if not outermost ghost
                    outermostDataMap_.setSize(nCells, -1);
                    Map<label> srcToData(2 * nOuter);
                    forAll(outermostSrcIdx, i)
                        srcToData.insert(
                            outermostSrcIdx[i], i);
                    label nMapped = 0;
                    forAll(sourceCellMap, si)
                    {
                        auto iter =
                            srcToData.find(sourceCellMap[si]);
                        if (iter.good())
                        {
                            outermostDataMap_[si] =
                                iter.val();
                            nMapped++;
                        }
                    }
                    Info<< "  Outermost ghost mapping: "
                        << nMapped << " of " << nOuter
                        << " mapped to subset cells"
                        << endl;

                    // Read source upper coefficients
                    // Read source upper coefficients
                    // and compare with local values
                    {
                        label nCanon;
                        matIfs.read(
                            reinterpret_cast<char*>(&nCanon),
                            sizeof(label));
                        if (nCanon != canonOffset[nCells])
                        {
                            FatalErrorInFunction
                                << "Canon coeff count mismatch: "
                                << "file=" << nCanon
                                << " local=" << canonOffset[nCells]
                                << exit(FatalError);
                        }
                        // Read into temp for comparison
                        scalarField sourceUpper(nCanon);
                        matIfs.read(
                            reinterpret_cast<char*>(
                                sourceUpper.data()),
                            nCanon * sizeof(scalar));
                        // Compare local vs source upper
                        scalar maxDiffP = 0;
                        label nDiffP = 0;
                        for (label i = 0; i < nCanon; i++)
                        {
                            scalar d = mag(
                                canonCoeffLocalP[i]
                              - sourceUpper[i]);
                            if (d > 0)
                            {
                                nDiffP++;
                                maxDiffP = max(maxDiffP, d);
                            }
                        }
                        Info<< "  P upper: "
                            << nDiffP << "/" << nCanon
                            << " differ, maxDiff="
                            << maxDiffP << endl;
                        // Must use source values for bitwise identity
                        canonCoeffLocalP = sourceUpper;
                    }

                    Info<< "  Read krylov_matrix_p (canonical): "
                        << n << " cells + rD_dic + "
                        << nOuter << " outermost + upper"
                        << endl;
                }
                else
                {
                    Info<< "  Read krylov_matrix_p (canonical): "
                        << n << " cells" << endl;
                }
            }
        }
        else
        {
            // Non-canonical: read all-cell matrix data
            {
                fileName matFile =
                    currentGhostDir / "krylov_matrix_p";
                std::ifstream matIfs(
                    matFile.c_str(), std::ios::binary);
                if (!matIfs.good())
                {
                    FatalErrorInFunction
                        << "Cannot read " << matFile
                        << exit(FatalError);
                }
                label n;
                matIfs.read(reinterpret_cast<char*>(&n),
                    sizeof(label));
                matIfs.read(
                    reinterpret_cast<char*>(diagBC.data()),
                    n * sizeof(scalar));
                matIfs.read(
                    reinterpret_cast<char*>(sourceBC.data()),
                    n * sizeof(scalar));

                label nCoeffP;
                matIfs.read(
                    reinterpret_cast<char*>(&nCoeffP),
                    sizeof(label));
                exOffP.setSize(n + 1);
                matIfs.read(
                    reinterpret_cast<char*>(exOffP.data()),
                    (n + 1) * sizeof(label));
                exCoeffP.setSize(nCoeffP);
                matIfs.read(
                    reinterpret_cast<char*>(exCoeffP.data()),
                    nCoeffP * sizeof(scalar));

                if (krylovDIC)
                {
                    rD_dic.setSize(n);
                    matIfs.read(
                        reinterpret_cast<char*>(rD_dic.data()),
                        n * sizeof(scalar));
                    Info<< "  Read krylov_matrix_p: " << n
                        << " cells, " << nCoeffP << " coeff"
                        << " + rD_dic" << endl;
                }
                else
                {
                    Info<< "  Read krylov_matrix_p: " << n
                        << " cells, " << nCoeffP << " coeff"
                        << endl;
                }
            }

            // Determine which cells use extracted coeff
            useExtractedP.setSize(nCells, false);
            forAll(useExtractedP, c)
            {
                label exN = exOffP[c+1] - exOffP[c];
                label lcN = canonOffset[c+1] - canonOffset[c];
                if (exN == lcN) useExtractedP[c] = true;
            }

        }

        // Read krylov data
        // Format per iter: [alpha][beta][ghost1*nG][ghost2*nG]
        //   DIC mode: ghost1=wA_fwd_ghost, ghost2=wA_bwd_ghost
        //   Jacobi mode: ghost1=x_ghost, ghost2=pA_ghost
        fileName kryFile = currentGhostDir / "krylov_p";
        std::ifstream ifs(kryFile.c_str(), std::ios::binary);
        if (!ifs.good())
        {
            FatalErrorInFunction
                << "Cannot read krylov_p at " << kryFile
                << exit(FatalError);
        }

        label nIters, nGhostK;
        ifs.read(
            reinterpret_cast<char*>(&nIters), sizeof(label)
        );
        ifs.read(
            reinterpret_cast<char*>(&nGhostK), sizeof(label)
        );

        List<scalar> kryAlpha(nIters);
        List<scalar> kryBeta(nIters);
        List<scalarField> kryGhost1(nIters);
        List<scalarField> kryGhost2(nIters);
        for (label i = 0; i < nIters; i++)
        {
            ifs.read(
                reinterpret_cast<char*>(&kryAlpha[i]),
                sizeof(scalar)
            );
            ifs.read(
                reinterpret_cast<char*>(&kryBeta[i]),
                sizeof(scalar)
            );
            kryGhost1[i].setSize(nGhostK);
            ifs.read(
                reinterpret_cast<char*>(kryGhost1[i].data()),
                nGhostK * sizeof(scalar)
            );
            kryGhost2[i].setSize(nGhostK);
            ifs.read(
                reinterpret_cast<char*>(kryGhost2[i].data()),
                nGhostK * sizeof(scalar)
            );
        }

        Info<< "  Read krylov_p ("
            << (krylovDIC ? "DIC" : "Jacobi") << "): "
            << nIters << " iters, "
            << nGhostK << " ghost cells" << endl;

        // Preconditioner setup
        scalarField rD(nCells);
        if (krylovDIC)
        {
            if (canonicalAssembly)
            {
                // All-cell rD_dic already read from source
                // (post-inversion, exact match). No local
                // DIC factorization needed.
                rD = rD_dic_ghost;
            }
            else
            {
                // Use source-extracted rD_dic for all cells
                rD = rD_dic;
            }
        }
        else
        {
            // Jacobi: rD = 1/diag
            forAll(rD, i)
            {
                rD[i] = (mag(diagBC[i]) > VSMALL)
                      ? scalar(1) / diagBC[i]
                      : scalar(1);
            }
        }

        // DIC: build cell-by-source-index permutation for sweep order
        // and ghost cell lookup table
        labelList cellBySrc;
        labelList cellToGhostData(nCells, -1);
        if (krylovDIC)
        {
            cellBySrc.setSize(nCells);
            forAll(cellBySrc, i) cellBySrc[i] = i;
            std::sort(
                cellBySrc.begin(), cellBySrc.end(),
                [&](label a, label b)
                {
                    return sourceCellMap[a] < sourceCellMap[b];
                }
            );

            // Map: subset cell -> ghost data index (-1 if not ghost)
            forAll(ghostCellIds, gi)
            {
                cellToGhostData[ghostCellIds[gi]] =
                    ghostDataIndex[gi];
            }
        }

        // Use local p as initial guess (bitwise identical from
        // previous step)
        scalarField x(p.primitiveField());
        scalarField rA(nCells);
        scalarField wA(nCells);
        scalarField pA(nCells, scalar(0));

        // Initial A*x (canonical Amul)
        for (label c = 0; c < nCells; c++)
        {
            scalar s = diagBC[c] * x[c];
            if (useExtractedP.size() && useExtractedP[c])
            {
                label nF = exOffP[c+1] - exOffP[c];
                for (label j = 0; j < nF; j++)
                    s += exCoeffP[exOffP[c] + j]
                       * x[canonNeighbor[canonOffset[c] + j]];
            }
            else
            {
                for (label i = canonOffset[c]; i < canonOffset[c+1]; i++)
                    s += canonCoeffLocalP[i] * x[canonNeighbor[i]];
            }
            wA[c] = s;
        }

        // Initial residual: rA = source - A*x
        forAll(rA, c) rA[c] = sourceBC[c] - wA[c];

        // Ghost lookup: outermost-only in canonical DIC mode
        // (with source upper coeffs, inner ghosts compute exactly).
        // All-ghost in non-canonical/Jacobi mode.
        const labelList& ghostLookup =
            (canonicalAssembly && outermostDataMap_.size() > 0)
            ? outermostDataMap_
            : cellToGhostData;

        // PCG loop replaying source alpha/beta
        for (label iter = 0; iter < nIters; iter++)
        {
            // --- Preconditioner ---
            if (krylovDIC)
            {
                // DIC init
                forAll(wA, c) wA[c] = rD[c] * rA[c];

                // Forward sweep: cells in increasing source index.
                // For each cell c, apply contributions from neighbors
                // with lower source index.  Ghost neighbors that
                // are outermost (in canonical mode) or any ghost
                // (in non-canonical mode) use injected fwd values.
                // Inner ghost cells compute correctly since all
                // their neighbors are in the subset.
                for (label ci = 0; ci < nCells; ci++)
                {
                    label c = cellBySrc[ci];
                    label cSrc = sourceCellMap[c];

                    for (label i = canonOffset[c];
                         i < canonOffset[c+1]; i++)
                    {
                        label nb = canonNeighbor[i];
                        label nbSrc = sourceCellMap[nb];
                        if (nbSrc >= cSrc) break;

                        label j = i - canonOffset[c];
                        scalar coeff;
                        if (useExtractedP.size()
                            && useExtractedP[c])
                            coeff = exCoeffP[exOffP[c] + j];
                        else
                            coeff = canonCoeffLocalP[i];

                        scalar wA_nb;
                        label gdi = ghostLookup[nb];
                        if (gdi >= 0)
                            wA_nb = kryGhost1[iter][gdi];
                        else
                            wA_nb = wA[nb];

                        wA[c] -= rD[c] * coeff * wA_nb;
                    }
                }

                // Backward sweep: cells in decreasing source index.
                for (label ci = nCells - 1; ci >= 0; ci--)
                {
                    label c = cellBySrc[ci];
                    label cSrc = sourceCellMap[c];

                    for (label i = canonOffset[c+1] - 1;
                         i >= canonOffset[c]; i--)
                    {
                        label nb = canonNeighbor[i];
                        label nbSrc = sourceCellMap[nb];
                        if (nbSrc <= cSrc) break;

                        label j = i - canonOffset[c];
                        scalar coeff;
                        if (useExtractedP.size()
                            && useExtractedP[c])
                            coeff = exCoeffP[exOffP[c] + j];
                        else
                            coeff = canonCoeffLocalP[i];

                        scalar wA_nb;
                        label gdi = ghostLookup[nb];
                        if (gdi >= 0)
                            wA_nb = kryGhost2[iter][gdi];
                        else
                            wA_nb = wA[nb];

                        wA[c] -= rD[c] * coeff * wA_nb;
                    }
                }

                // Overwrite outermost ghost wA with backward-sweep
                // values so pA = wA + beta*pA is correct.
                // Inner ghosts computed correctly (source upper
                // coefficients ensure bitwise identity).
                if (outermostDataMap_.size() > 0)
                {
                    for (label c = 0; c < nCells; c++)
                    {
                        label gdi = outermostDataMap_[c];
                        if (gdi >= 0)
                            wA[c] = kryGhost2[iter][gdi];
                    }
                }
                else
                {
                    forAll(ghostCellIds, gi)
                    {
                        wA[ghostCellIds[gi]] =
                            kryGhost2[iter][ghostDataIndex[gi]];
                    }
                }
            }
            else
            {
                // Standard Jacobi
                forAll(wA, c) wA[c] = rD[c] * rA[c];
            }

            // Update search direction using source beta
            scalar beta = kryBeta[iter];
            if (iter == 0)
            {
                forAll(pA, c) pA[c] = wA[c];
            }
            else
            {
                forAll(pA, c) pA[c] = wA[c] + beta * pA[c];
            }

            if (!krylovDIC)
            {
                // Jacobi mode: INJECT pA[ghost] from source
                forAll(ghostCellIds, gi)
                {
                    pA[ghostCellIds[gi]] =
                        kryGhost2[iter][ghostDataIndex[gi]];
                }
            }

            // Amul: wA = A * pA (canonical)
            for (label c = 0; c < nCells; c++)
            {
                scalar s = diagBC[c] * pA[c];
                if (useExtractedP.size() && useExtractedP[c])
                {
                    label nF = exOffP[c+1] - exOffP[c];
                    for (label j = 0; j < nF; j++)
                        s += exCoeffP[exOffP[c] + j]
                           * pA[canonNeighbor[canonOffset[c] + j]];
                }
                else
                {
                    for (label i = canonOffset[c]; i < canonOffset[c+1]; i++)
                        s += canonCoeffLocalP[i] * pA[canonNeighbor[i]];
                }
                wA[c] = s;
            }

            // Update using source alpha
            scalar alpha = kryAlpha[iter];
            forAll(x, c) x[c] += alpha * pA[c];
            forAll(rA, c) rA[c] -= alpha * wA[c];

            if (!krylovDIC)
            {
                // Jacobi mode: INJECT x[ghost] from source
                forAll(ghostCellIds, gi)
                {
                    x[ghostCellIds[gi]] =
                        kryGhost1[iter][ghostDataIndex[gi]];
                }

                // Recompute residual at ghost cells
                forAll(ghostCellIds, gi)
                {
                    label c = ghostCellIds[gi];
                    scalar s = diagBC[c] * x[c];
                    for (label i = canonOffset[c];
                         i < canonOffset[c+1]; i++)
                        s += canonCoeffLocalP[i]
                           * x[canonNeighbor[i]];
                    rA[c] = sourceBC[c] - s;
                }
            }

        }

        // Copy solution back to p
        p.primitiveFieldRef() = x;

        Info<< "Krylov PCG (inject, "
            << (krylovDIC ? "DIC" : "Jacobi") << "): "
            << nIters << " iterations replayed" << endl;
    }
    // --- DIRECT SOLVER MODE (subset side) ---
    // PETSc MUMPS direct solve. Ghost cells are Dirichlet (identity rows).
    // No iterative scalars, no extracted matrix coefficients needed.
    else if (useDirectSolver && useGhostCells && ghostPValues.size() > 0
             && !g3SourceReduced)
    {
        const labelList& ghostCellIds =
            mesh.cellZones()["ghostCells"];
        const label nCells = mesh.nCells();

        // Build diagBC and sourceBC from local pEqn assembly.
        // Use Kahan-summed diagonal (includes all iC via Kahan)
        // and Kahan-summed source for order-independent assembly.
        scalarField diagBC(kahanLapDiag);
        scalarField sourceBC(kahanDivPhiHbyA);
        {
            // Only add boundaryCoeffs (Laplacian RHS) to source.
            // Diagonal iC is already in kahanLapDiag via Kahan.
            // Canonical boundary-lift order (strict-0, 2026-07-07):
            // iterate patches sorted by NAME so corner cells accumulate
            // contributions in the same order on source and subset meshes
            // (their patch lists differ).
            labelList liftOrder;
            {
                wordList pn(mesh.boundaryMesh().names());
                liftOrder = sortedOrder(pn);
            }
            forAll(liftOrder, poi)
            {
                const label patchi = liftOrder[poi];
                const scalarField& bC = pEqn.boundaryCoeffs()[patchi];
                const labelList& fc =
                    mesh.boundary()[patchi].faceCells();
                forAll(fc, fi)
                {
                    sourceBC[fc[fi]] += bC[fi];
                }
            }
        }

        const scalarField& upperK = pEqn.upper();
        // Pressure matrix is symmetric: lower = upper
        const scalarField& lowerK = upperK;

        // Set ghost p values as Dirichlet
        forAll(ghostCellIds, i)
        {
            p[ghostCellIds[i]] = ghostPValues[i];
        }

        // Dump MUMPS system for comparison (step 1 only)
        if (runTime.timeIndex() == 1)
        {
            mkDir("mumps_debug");
            static int g3sysc = 0;
            ++g3sysc;
            {
                std::ofstream of(("mumps_debug/phihbya_" + std::to_string(g3sysc) + ".bin").c_str(), std::ios::binary);
                of.write(reinterpret_cast<const char*>(phiHbyA.primitiveField().cdata()),
                    phiHbyA.primitiveField().size()*sizeof(scalar));
            }
            {
                std::ofstream of("mumps_debug/weights_red.bin", std::ios::binary);
                of.write(reinterpret_cast<const char*>(
                    mesh.weights().primitiveField().cdata()),
                    mesh.weights().primitiveField().size()*sizeof(scalar));
            }
            {
                std::ofstream of("mumps_debug/rau_full.bin", std::ios::binary);
                of.write(reinterpret_cast<const char*>(rAU.primitiveField().cdata()),
                    rAU.primitiveField().size()*sizeof(scalar));
            }
            {
                std::ofstream of(("mumps_debug/hbya_full_" + std::to_string(g3sysc) + ".bin").c_str(), std::ios::binary);
                of.write(reinterpret_cast<const char*>(HbyA.primitiveField().cdata()),
                    HbyA.primitiveField().size()*3*sizeof(scalar));
            }
            {
                std::ofstream of(("mumps_debug/p_diag_" + std::to_string(g3sysc) + ".bin").c_str(),
                    std::ios::binary);
                of.write(reinterpret_cast<const char*>(
                    diagBC.cdata()),
                    nCells * sizeof(scalar));
            }
            {
                std::ofstream of(("mumps_debug/p_source_" + std::to_string(g3sysc) + ".bin").c_str(),
                    std::ios::binary);
                of.write(reinterpret_cast<const char*>(
                    sourceBC.cdata()),
                    nCells * sizeof(scalar));
            }
            {
                std::ofstream of("mumps_debug/p_upper.bin",
                    std::ios::binary);
                of.write(reinterpret_cast<const char*>(
                    upperK.cdata()),
                    mesh.nInternalFaces()
                        * sizeof(scalar));
            }
            {
                std::ofstream of("mumps_debug/p_psi.bin",
                    std::ios::binary);
                of.write(reinterpret_cast<const char*>(
                    p.primitiveField().cdata()),
                    nCells * sizeof(scalar));
            }
            // Also dump addressing for comparison
            {
                std::ofstream of(
                    "mumps_debug/p_owner.bin",
                    std::ios::binary);
                of.write(reinterpret_cast<const char*>(
                    mesh.faceOwner().cdata()),
                    mesh.nInternalFaces()
                        * sizeof(label));
            }
            {
                std::ofstream of(
                    "mumps_debug/p_neighbour.bin",
                    std::ios::binary);
                of.write(reinterpret_cast<const char*>(
                    mesh.faceNeighbour().cdata()),
                    mesh.nInternalFaces()
                        * sizeof(label));
            }
            Info<< "  Dumped MUMPS P system to mumps_debug/"
                << endl;
        }

        // Solve with direct solver.
        // g3-congruent: same assembled arrays, reduced-size MUMPS solve
        // (bitwise-matching factorization tree with the subset), then
        // iterative exterior + ROI re-imposition.
        if (g3Congruent && reducedAddrPtr.valid())
        {
            const label nSub = reducedSourceCellMap.size();
            scalarField redDiag(nSub), redSource(nSub), redPsi(nSub);
            forAll(reducedSourceCellMap, i)
            {
                const label m = reducedSourceCellMap[i];
                redDiag[i]   = diagBC[m];
                redSource[i] = sourceBC[m];
                redPsi[i]    = p.primitiveField()[m];
            }
            scalarField redUpper(reducedFaceSourceFace.size());
            forAll(reducedFaceSourceFace, rf)
                redUpper[rf] = upperK[reducedFaceSourceFace[rf]];

            static bool g3PInit = false;
            if (!g3PInit)
            {
                directPReduced.initPattern(*reducedAddrPtr, nSub);
                g3PInit = true;
            }
            directPReduced.solve(
                redDiag,
                redUpper,
                redUpper,
                redSource,
                redPsi,
                reducedGhostCells,
                isGhostReduced,
                *reducedAddrPtr,
                nSub
            );
            forAll(reducedSourceCellMap, i)
                p.primitiveFieldRef()[reducedSourceCellMap[i]] = redPsi[i];
            p.correctBoundaryConditions();

            // Exterior: iterative full-mesh solve with the ROI rows
            // PINNED (they are already solved; also shields the exterior
            // solve from g3FluxReset's non-conservative band-internal phi).
            // Solve a COPY: setValues zeros ROI off-diagonals and the
            // phi update below needs pEqn's original coefficients.
            {
                fvScalarMatrix pEqnExt(pEqn);
                scalarField roiVals(reducedSourceCellMap.size());
                forAll(reducedSourceCellMap, i)
                    roiVals[i] =
                        p.primitiveField()[reducedSourceCellMap[i]];
                pEqnExt.setValues(reducedSourceCellMap, roiVals);
                pEqnExt.solve();
            }
            forAll(reducedSourceCellMap, i)
                p.primitiveFieldRef()[reducedSourceCellMap[i]] = redPsi[i];
            Info<< "Direct solver (MUMPS LU, g3-congruent) pressure: "
                << nSub << " cells (+iterative exterior)" << endl;
        }
        else
        {
            directP.solve(
                diagBC,
                upperK,
                lowerK,
                sourceBC,
                p.primitiveFieldRef(),
                ghostCellIds,
                isGhost,
                mesh.lduAddr(),
                nCells
            );
        }

        // Debug: check solution
        {
            scalar pMin = GREAT, pMax = -GREAT;
            label nanCount = 0;
            forAll(p, i)
            {
                if (std::isnan(p[i])) nanCount++;
                else { pMin = min(pMin, p[i]); pMax = max(pMax, p[i]); }
            }
            Info<< "  Direct P result: [" << pMin << ", " << pMax
                << "], NaN=" << nanCount << endl;
        }

        // Update boundary face values from the new interior solution
        p.correctBoundaryConditions();

        Info<< "Direct solver (MUMPS LU) pressure: "
            << nCells << " cells" << endl;
    }
    // --- DIRECT SOLVER MODE (source side, reduced matrix) ---
    // Build and solve the EXACT same PETSc matrix as the subset (same
    // 160,736-row system via sourceCellMap).  Identical METIS ordering
    // and LU factorization gives bitwise-identical interior results.
    else if (useDirectSolver && sourceGhostDirichlet
             && reducedAddrPtr.valid())
    {
        const label nSubsetCells = reducedSourceCellMap.size();
        const label nReducedFaces = reducedFaceSourceFace.size();

        // Read ghost p values from first-run data
        scalarField srcGhostP;
        {
            IFstream isP(currentSourceGhostDir / "p");
            if (isP.good())
            {
                token t(isP);
                if (t.isWord() && t.wordToken() == "FoamFile")
                {
                    dictionary hdr(isP);
                    if (hdr.getOrDefault<word>("format", "ascii")
                        == "binary")
                        isP.format(IOstreamOption::BINARY);
                }
                else
                    isP.putBack(t);
                srcGhostP = scalarField(isP);
            }
        }

        // Full-mesh diag and source with boundary contributions.
        // Kahan-summed diagonal (kahanLapDiag) already includes all
        // boundary iC via Kahan. Only add bC (Laplacian RHS) to source.
        scalarField fullDiag(kahanLapDiag);
        scalarField fullSource(kahanDivPhiHbyA);
        // Canonical boundary-lift order (strict-0, 2026-07-07)
        labelList liftOrd3;
        {
            wordList pn3(mesh.boundaryMesh().names());
            liftOrd3 = sortedOrder(pn3);
        }
        forAll(liftOrd3, poi3)
        {
            const label patchi = liftOrd3[poi3];
            const scalarField& bC = pEqn.boundaryCoeffs()[patchi];
            const labelList& fc =
                mesh.boundary()[patchi].faceCells();
            forAll(fc, fi)
            {
                fullSource[fc[fi]] += bC[fi];
            }
        }
        const scalarField& fullUpper = pEqn.upper();

        // Map to reduced arrays via sourceCellMap
        scalarField redDiag(nSubsetCells);
        scalarField redSource(nSubsetCells);
        scalarField redPsi(nSubsetCells);
        forAll(reducedSourceCellMap, i)
        {
            redDiag[i] = fullDiag[reducedSourceCellMap[i]];
            redSource[i] = fullSource[reducedSourceCellMap[i]];
            redPsi[i] = p[reducedSourceCellMap[i]];
        }

        // Set ghost psi values from first-run data
        if (srcGhostP.size() > 0)
        {
            forAll(reducedGhostCells, i)
                redPsi[reducedGhostCells[i]] = srcGhostP[i];
        }

        // Map upper/lower to reduced face ordering
        // Pressure is symmetric: upper = lower, no need to handle flip
        scalarField redUpper(nReducedFaces);
        forAll(reducedFaceSourceFace, rf)
            redUpper[rf] = fullUpper[reducedFaceSourceFace[rf]];

        // Dump MUMPS system for comparison (step 1 only)
        if (runTime.timeIndex() == 1)
        {
            mkDir("mumps_debug");
            static int g3sysc = 0;
            ++g3sysc;
            {
                std::ofstream of(("mumps_debug/phihbya_" + std::to_string(g3sysc) + ".bin").c_str(), std::ios::binary);
                of.write(reinterpret_cast<const char*>(phiHbyA.primitiveField().cdata()),
                    phiHbyA.primitiveField().size()*sizeof(scalar));
            }
            {
                std::ofstream of("mumps_debug/weights_red.bin", std::ios::binary);
                of.write(reinterpret_cast<const char*>(
                    mesh.weights().primitiveField().cdata()),
                    mesh.weights().primitiveField().size()*sizeof(scalar));
            }
            {
                std::ofstream of("mumps_debug/rau_full.bin", std::ios::binary);
                of.write(reinterpret_cast<const char*>(rAU.primitiveField().cdata()),
                    rAU.primitiveField().size()*sizeof(scalar));
            }
            {
                std::ofstream of(("mumps_debug/hbya_full_" + std::to_string(g3sysc) + ".bin").c_str(), std::ios::binary);
                of.write(reinterpret_cast<const char*>(HbyA.primitiveField().cdata()),
                    HbyA.primitiveField().size()*3*sizeof(scalar));
            }
            {
                std::ofstream of(("mumps_debug/p_diag_" + std::to_string(g3sysc) + ".bin").c_str(),
                    std::ios::binary);
                of.write(reinterpret_cast<const char*>(
                    redDiag.cdata()),
                    nSubsetCells * sizeof(scalar));
            }
            {
                std::ofstream of(("mumps_debug/p_source_" + std::to_string(g3sysc) + ".bin").c_str(),
                    std::ios::binary);
                of.write(reinterpret_cast<const char*>(
                    redSource.cdata()),
                    nSubsetCells * sizeof(scalar));
            }
            {
                std::ofstream of("mumps_debug/p_upper.bin",
                    std::ios::binary);
                of.write(reinterpret_cast<const char*>(
                    redUpper.cdata()),
                    nReducedFaces * sizeof(scalar));
            }
            {
                std::ofstream of("mumps_debug/p_psi.bin",
                    std::ios::binary);
                of.write(reinterpret_cast<const char*>(
                    redPsi.cdata()),
                    nSubsetCells * sizeof(scalar));
            }
            Info<< "  Dumped MUMPS P system to mumps_debug/"
                << endl;
        }

        // Solve reduced system
        directPReduced.solve(
            redDiag,
            redUpper,
            redUpper,  // symmetric: lower = upper
            redSource,
            redPsi,
            reducedGhostCells,
            isGhostReduced,
            *reducedAddrPtr,
            nSubsetCells
        );

        // Copy interior results back to source mesh
        forAll(reducedSourceCellMap, i)
        {
            if (!isGhostReduced[i])
                p[reducedSourceCellMap[i]] = redPsi[i];
        }
        // Set ghost p from first-run data
        if (srcGhostP.size() > 0)
        {
            forAll(sourceGhostCells, i)
                p[sourceGhostCells[i]] = srcGhostP[i];
        }

        // Debug: check solution
        {
            scalar pMin = GREAT, pMax = -GREAT;
            label nanCount = 0;
            for (label i = 0; i < nSubsetCells; i++)
            {
                if (!isGhostReduced[i])
                {
                    if (std::isnan(redPsi[i])) nanCount++;
                    else
                    {
                        pMin = min(pMin, redPsi[i]);
                        pMax = max(pMax, redPsi[i]);
                    }
                }
            }
            Info<< "  Direct P result (reduced): [" << pMin
                << ", " << pMax << "], NaN=" << nanCount << endl;
        }

        p.correctBoundaryConditions();

        Info<< "Direct solver (MUMPS LU, source reduced) pressure: "
            << nSubsetCells << " cells" << endl;
    }
    // --- DIRECT SOLVER MODE (source side, first-run) ---
    // When reduced system is available: iterative PCG for full mesh (gets
    // ghost values for extraction), then MUMPS for reduced system (gets
    // bitwise-identical interior values). Using iterative for the full mesh
    // avoids MUMPS state contamination — both first-run and re-run only
    // call MUMPS on the reduced system, ensuring identical PETSc state.
    // When no reduced system: pure MUMPS full-mesh solve.
    else if (useDirectSolver)
    {
        const label nCells = mesh.nCells();

        if (reducedAddrPtr.valid())
        {
            // --- First-run with reduced system ---
            const label nSubsetCells = reducedSourceCellMap.size();
            const label nReducedFaces =
                reducedAddrPtr->lowerAddr().size();

            // Save old p at non-subset cells (only if restoring)
            scalarField old_p_nonsubset;
            if (restoreNonSubset && nonSubsetCells.size() > 0)
            {
                old_p_nonsubset.setSize(nonSubsetCells.size());
                forAll(nonSubsetCells, i)
                    old_p_nonsubset[i] = p[nonSubsetCells[i]];
            }

            // Iterative PCG solve for full mesh (gets ghost values)
            // Must happen BEFORE coefficient extraction in parallel
            // because phiHbyA's processor boundary values need to be
            // exchanged first (the solve triggers this).
            // In serial, we extract coefficients before solve (same
            // result since there are no processor boundaries).

            // Extract upper before solve (face-local, no exchange needed)
            const scalarField& fullUpper = pEqn.upper();

            if (!Pstream::parRun())
            {
                // --- Serial first-run ---
                const label nRedFacesSer =
                    reducedFaceSourceFace.size();

                // Extract coefficients BEFORE solve.
                // Kahan-summed diagonal (kahanLapDiag) already
                // includes all boundary iC via Kahan.
                // Only add bC (Laplacian RHS) to source.
                scalarField fullDiag(kahanLapDiag);
                scalarField fullSource(kahanDivPhiHbyA);
                // Canonical boundary-lift order (strict-0, 2026-07-07)
                labelList liftOrd4;
                {
                    wordList pn4(mesh.boundaryMesh().names());
                    liftOrd4 = sortedOrder(pn4);
                }
                forAll(liftOrd4, poi4)
                {
                    const label patchi = liftOrd4[poi4];
                    const scalarField& bC =
                        pEqn.boundaryCoeffs()[patchi];
                    const labelList& fc =
                        mesh.boundary()[patchi].faceCells();
                    forAll(fc, fi)
                    {
                        fullSource[fc[fi]] += bC[fi];
                    }
                }

                scalarField redUpper(nRedFacesSer);
                forAll(reducedFaceSourceFace, rf)
                    redUpper[rf] =
                        fullUpper[reducedFaceSourceFace[rf]];

                scalarField redDiag(nSubsetCells);
                scalarField redSource(nSubsetCells);
                forAll(reducedSourceCellMap, i)
                {
                    redDiag[i] =
                        fullDiag[reducedSourceCellMap[i]];
                    redSource[i] =
                        fullSource[reducedSourceCellMap[i]];
                }

                pEqn.solve();
                Info<< "Iterative PCG pressure (full mesh): "
                    << nCells << " cells" << endl;

                scalarField redPsi(nSubsetCells);
                forAll(reducedSourceCellMap, i)
                    redPsi[i] = p[reducedSourceCellMap[i]];

                // Debug: print serial reduced system stats
                {
                    scalar dMin = GREAT, dMax = -GREAT, dSum = 0;
                    scalar sMin = GREAT, sMax = -GREAT, sSum = 0;
                    label nGhost = 0;
                    for (label i = 0; i < nSubsetCells; i++)
                    {
                        if (isGhostReduced[i]) nGhost++;
                        dMin = min(dMin, redDiag[i]);
                        dMax = max(dMax, redDiag[i]);
                        dSum += redDiag[i];
                        sMin = min(sMin, redSource[i]);
                        sMax = max(sMax, redSource[i]);
                        sSum += redSource[i];
                    }
                    scalar uMin = GREAT, uMax = -GREAT, uSum = 0;
                    forAll(redUpper, fi)
                    {
                        uMin = min(uMin, redUpper[fi]);
                        uMax = max(uMax, redUpper[fi]);
                        uSum += redUpper[fi];
                    }
                    Info<< "  SERIAL MUMPS diag: ["
                        << dMin << ", " << dMax << "] sum="
                        << dSum << " nGhost=" << nGhost
                        << nl
                        << "  SERIAL MUMPS source: ["
                        << sMin << ", " << sMax << "] sum="
                        << sSum << nl
                        << "  SERIAL MUMPS upper: ["
                        << uMin << ", " << uMax << "] sum="
                        << uSum << " nFaces="
                        << redUpper.size() << endl;
                }

                // Dump MUMPS system (serial first-run)
                if (runTime.timeIndex() == 1)
                {
                    mkDir("mumps_debug");
                    {
                        scalarField redPhiH(reducedFaceSourceFace.size());
                        forAll(reducedFaceSourceFace, rf)
                            redPhiH[rf] =
                                phiHbyA.primitiveField()
                                [reducedFaceSourceFace[rf]];
                        std::ofstream of("mumps_debug/phihbya.bin", std::ios::binary);
                        of.write(reinterpret_cast<const char*>(redPhiH.cdata()),
                            redPhiH.size()*sizeof(scalar));
                    }
                    {
                        const scalarField& wI2 = mesh.weights().primitiveField();
                        scalarField redW(reducedFaceSourceFace.size());
                        forAll(reducedFaceSourceFace, rf)
                            redW[rf] = wI2[reducedFaceSourceFace[rf]];
                        std::ofstream of("mumps_debug/weights_red.bin", std::ios::binary);
                        of.write(reinterpret_cast<const char*>(redW.cdata()),
                            redW.size()*sizeof(scalar));
                    }
                    {
                        std::ofstream of("mumps_debug/rau_full.bin", std::ios::binary);
                        of.write(reinterpret_cast<const char*>(rAU.primitiveField().cdata()),
                            rAU.primitiveField().size()*sizeof(scalar));
                    }
                    {
                        std::ofstream of("mumps_debug/hbya_full.bin", std::ios::binary);
                        of.write(reinterpret_cast<const char*>(HbyA.primitiveField().cdata()),
                            HbyA.primitiveField().size()*3*sizeof(scalar));
                    }
                    {
                        std::ofstream of(
                            "mumps_debug/p_diag.bin",
                            std::ios::binary);
                        of.write(
                            reinterpret_cast<const char*>(
                                redDiag.cdata()),
                            nSubsetCells * sizeof(scalar));
                    }
                    {
                        std::ofstream of(
                            "mumps_debug/p_source.bin",
                            std::ios::binary);
                        of.write(
                            reinterpret_cast<const char*>(
                                redSource.cdata()),
                            nSubsetCells * sizeof(scalar));
                    }
                    {
                        std::ofstream of(
                            "mumps_debug/p_upper.bin",
                            std::ios::binary);
                        of.write(
                            reinterpret_cast<const char*>(
                                redUpper.cdata()),
                            nRedFacesSer * sizeof(scalar));
                    }
                    Info<< "  Dumped serial MUMPS P system"
                        << " to mumps_debug/" << endl;
                }

                directPReduced.solve(
                    redDiag,
                    redUpper,
                    redUpper,
                    redSource,
                    redPsi,
                    reducedGhostCells,
                    isGhostReduced,
                    *reducedAddrPtr,
                    nSubsetCells
                );

                label nOverwritten = 0;
                forAll(reducedSourceCellMap, i)
                {
                    if (!isGhostReduced[i])
                    {
                        p[reducedSourceCellMap[i]] = redPsi[i];
                        nOverwritten++;
                    }
                }

                {
                    scalar pMin = GREAT, pMax = -GREAT;
                    label nanCount = 0;
                    for (label i = 0; i < nSubsetCells; i++)
                    {
                        if (!isGhostReduced[i])
                        {
                            if (std::isnan(redPsi[i]))
                                nanCount++;
                            else
                            {
                                pMin = min(pMin, redPsi[i]);
                                pMax = max(pMax, redPsi[i]);
                            }
                        }
                    }
                    Info<< "  Reduced P result: [" << pMin
                        << ", " << pMax << "], NaN="
                        << nanCount << ", overwritten "
                        << nOverwritten << " cells" << endl;
                }
            }
            else
            {
                // --- Parallel first-run ---
                // Each rank extracts local face/cell data,
                // gathers to rank 0. Rank 0 reconstructs the
                // reduced system in canonical face order and
                // solves with MUMPS. Results scattered back.

                // 1. Extract per-cell data: diagonal, source,
                //    rAU, HbyA (for face coefficient recomputation).
                const label nMyCells = parRedCells.size();
                scalarList myFullDiag(nMyCells);
                scalarList myFullSource(nMyCells);
                scalarList myPsi(nMyCells);
                scalarList myRAU(nMyCells);
                List<vector> myHbyA(nMyCells);

                // Build full diagonal and source with BC.
                // Kahan-summed diagonal (kahanLapDiag) already
                // includes all boundary iC (incl. processor) via
                // Kahan. Only add bC for uncoupled (physical) patches.
                {
                    scalarField localDiag(kahanLapDiag);
                    scalarField localSource(kahanDivPhiHbyA);
                    // Canonical boundary-lift order (strict-0, 2026-07-07)
                    labelList liftOrd5;
                    {
                        wordList pn5(mesh.boundaryMesh().names());
                        liftOrd5 = sortedOrder(pn5);
                    }
                    forAll(liftOrd5, poi5)
                    {
                        const label patchi = liftOrd5[poi5];
                        const scalarField& bC =
                            pEqn.boundaryCoeffs()[patchi];
                        const labelList& fc =
                            mesh.boundary()[patchi].faceCells();
                        bool isCoupled =
                            mesh.boundaryMesh()[patchi].coupled();
                        forAll(fc, fi)
                        {
                            if (!isCoupled)
                                localSource[fc[fi]] += bC[fi];
                        }
                    }
                    forAll(parRedCells, ci)
                    {
                        label cell = parRedCells[ci];
                        myFullDiag[ci] = localDiag[cell];
                        myFullSource[ci] = localSource[cell];
                        myRAU[ci] = rAU[cell];
                        myHbyA[ci] = HbyA[cell];
                    }
                }

                // Iterative solve (all ranks participate)
                pEqn.solve();
                Info<< "Iterative PCG pressure (full mesh): "
                    << nCells << " cells" << endl;

                // Extract psi after iterative solve
                forAll(parRedCells, ci)
                    myPsi[ci] = p[parRedCells[ci]];

                // 2. Gather cell data to rank 0
                List<scalarList> allFullDiag(
                    Pstream::nProcs());
                List<scalarList> allFullSource(
                    Pstream::nProcs());
                List<scalarList> allPsi(
                    Pstream::nProcs());
                List<labelList> allCellSubIdx(
                    Pstream::nProcs());
                List<scalarList> allRAU(
                    Pstream::nProcs());
                List<List<vector>> allHbyA(
                    Pstream::nProcs());
                allFullDiag[Pstream::myProcNo()] =
                    myFullDiag;
                allFullSource[Pstream::myProcNo()] =
                    myFullSource;
                allPsi[Pstream::myProcNo()] = myPsi;
                allCellSubIdx[Pstream::myProcNo()] =
                    parRedCellSubIdx;
                allRAU[Pstream::myProcNo()] = myRAU;
                allHbyA[Pstream::myProcNo()] = myHbyA;
                Pstream::gatherList(allFullDiag);
                Pstream::gatherList(allFullSource);
                Pstream::gatherList(allPsi);
                Pstream::gatherList(allCellSubIdx);
                Pstream::gatherList(allRAU);
                Pstream::gatherList(allHbyA);

                // 3. Rank 0: recompute face coefficients from
                //    serial geometry + gathered cell values, then
                //    assemble and solve reduced system.
                scalarField redPsi(nSubsetCells, 0);
                if (Pstream::master())
                {
                    const labelUList& redOwnL =
                        reducedAddrPtr->lowerAddr();
                    const labelUList& redNeiL =
                        reducedAddrPtr->upperAddr();

                    scalarField redUpper(nReducedFaces);
                    scalarField redDiag(nSubsetCells);
                    scalarField redSource(nSubsetCells);

                    // Check: constrained decomposition
                    // (all reduced faces internal on rank 0)?
                    bool allLocalFaces =
                        (parRedInternalFaces.size()
                         == nReducedFaces);

                    if (allLocalFaces)
                    {
                        // Constrained decomposition: all
                        // reduced faces are internal on
                        // rank 0. Extract upper directly
                        // from pEqn (matches serial/subset
                        // path exactly — no recomputation).
                        labelList canonToLocalFace(
                            nReducedFaces, -1);
                        forAll(parRedInternalFaceRedIdx, i)
                        {
                            canonToLocalFace
                                [parRedInternalFaceRedIdx[i]]
                              = parRedInternalFaces[i];
                        }
                        for (label rf = 0;
                             rf < nReducedFaces; rf++)
                        {
                            redUpper[rf] =
                                fullUpper
                                    [canonToLocalFace[rf]];
                        }

                        // Use gathered fullDiag/fullSource
                        // for ALL cells. With constrained
                        // decomp, subset cells have no
                        // processor boundary faces, so
                        // rank 0's Kahan accumulation
                        // matches serial exactly.
                        forAll(allCellSubIdx, pi)
                        {
                            forAll(allCellSubIdx[pi], ci)
                            {
                                label si =
                                    allCellSubIdx[pi][ci];
                                redDiag[si] =
                                    allFullDiag[pi][ci];
                                redSource[si] =
                                    allFullSource[pi][ci];
                            }
                        }

                        Info<< "  Constrained decomp: "
                            << "direct extraction from "
                            << "pEqn.upper()" << endl;
                    }
                    else
                    {
                        // General parallel: recompute
                        // upper from serial face geometry
                        // + gathered cell values.
                        scalarField gathRAU(
                            nSubsetCells, 0);
                        vectorField gathHbyA(
                            nSubsetCells, vector::zero);
                        forAll(allCellSubIdx, pi)
                        {
                            forAll(allCellSubIdx[pi], ci)
                            {
                                label si =
                                    allCellSubIdx[pi][ci];
                                gathRAU[si] =
                                    allRAU[pi][ci];
                                gathHbyA[si] =
                                    allHbyA[pi][ci];
                            }
                        }

                        scalarField redPhiHbyA(
                            nReducedFaces);
                        for (label rf = 0;
                             rf < nReducedFaces; rf++)
                        {
                            label o = redOwnL[rf];
                            label n = redNeiL[rf];
                            scalar w =
                                serialReducedW[rf];
                            bool flip =
                                serialReducedFlip[rf];
                            label wCell = flip ? n : o;
                            label omwCell = flip ? o : n;
                            scalar gamma_f =
                                w * gathRAU[wCell]
                              + (1.0 - w)
                                * gathRAU[omwCell];
                            scalar gammaMagSf =
                                gamma_f
                              * serialReducedMagSf[rf];
                            redUpper[rf] =
                                serialReducedNonOrthDC[rf]
                              * gammaMagSf;
                            vector HbyA_f =
                                w * gathHbyA[wCell]
                              + (1.0 - w)
                                * gathHbyA[omwCell];
                            scalar phi =
                                serialReducedSf[rf]
                              & HbyA_f;
                            redPhiHbyA[rf] =
                                flip ? -phi : phi;
                        }

                        // Kahan-summed diagonal
                        redDiag = 0;
                        scalarField kahanCompD(
                            nSubsetCells, 0);
                        for (label rf = 0;
                             rf < nReducedFaces; rf++)
                        {
                            label o = redOwnL[rf];
                            label n = redNeiL[rf];
                            scalar val = -redUpper[rf];
                            {
                                scalar y =
                                    val - kahanCompD[o];
                                scalar t =
                                    redDiag[o] + y;
                                kahanCompD[o] =
                                    (t - redDiag[o]) - y;
                                redDiag[o] = t;
                            }
                            {
                                scalar y =
                                    val - kahanCompD[n];
                                scalar t =
                                    redDiag[n] + y;
                                kahanCompD[n] =
                                    (t - redDiag[n]) - y;
                                redDiag[n] = t;
                            }
                        }

                        // Kahan-summed source
                        redSource = 0;
                        scalarField kahanCompS(
                            nSubsetCells, 0);
                        for (label rf = 0;
                             rf < nReducedFaces; rf++)
                        {
                            label o = redOwnL[rf];
                            label n = redNeiL[rf];
                            {
                                scalar y =
                                    redPhiHbyA[rf]
                                  - kahanCompS[o];
                                scalar t =
                                    redSource[o] + y;
                                kahanCompS[o] =
                                    (t - redSource[o])
                                  - y;
                                redSource[o] = t;
                            }
                            {
                                scalar y =
                                    -redPhiHbyA[rf]
                                  - kahanCompS[n];
                                scalar t =
                                    redSource[n] + y;
                                kahanCompS[n] =
                                    (t - redSource[n])
                                  - y;
                                redSource[n] = t;
                            }
                        }

                        // Ghost cells: use gathered
                        // fullDiag/fullSource directly
                        forAll(allCellSubIdx, pi)
                        {
                            forAll(allCellSubIdx[pi], ci)
                            {
                                label si =
                                    allCellSubIdx[pi][ci];
                                if (isGhostReduced[si])
                                {
                                    redDiag[si] =
                                        allFullDiag
                                            [pi][ci];
                                    redSource[si] =
                                        allFullSource
                                            [pi][ci];
                                }
                            }
                        }
                    }

                    // Place psi values
                    forAll(allCellSubIdx, pi)
                    {
                        forAll(allCellSubIdx[pi], ci)
                        {
                            label si =
                                allCellSubIdx[pi][ci];
                            redPsi[si] = allPsi[pi][ci];
                        }
                    }

                    // Debug: print parallel reduced system stats
                    {
                        scalar dMin = GREAT, dMax = -GREAT;
                        scalar dSum = 0;
                        scalar sMin = GREAT, sMax = -GREAT;
                        scalar sSum = 0;
                        label nGhost = 0, nZeroDiag = 0;
                        for (label i = 0; i < nSubsetCells; i++)
                        {
                            if (isGhostReduced[i]) nGhost++;
                            if (mag(redDiag[i]) < SMALL)
                                nZeroDiag++;
                            dMin = min(dMin, redDiag[i]);
                            dMax = max(dMax, redDiag[i]);
                            dSum += redDiag[i];
                            sMin = min(sMin, redSource[i]);
                            sMax = max(sMax, redSource[i]);
                            sSum += redSource[i];
                        }
                        scalar uMin = GREAT, uMax = -GREAT;
                        scalar uSum = 0;
                        label nZeroUpper = 0;
                        forAll(redUpper, fi)
                        {
                            if (mag(redUpper[fi]) < SMALL)
                                nZeroUpper++;
                            uMin = min(uMin, redUpper[fi]);
                            uMax = max(uMax, redUpper[fi]);
                            uSum += redUpper[fi];
                        }
                        Info<< "  PAR MUMPS diag: ["
                            << dMin << ", " << dMax
                            << "] sum=" << dSum
                            << " nGhost=" << nGhost
                            << " nZeroDiag=" << nZeroDiag
                            << nl
                            << "  PAR MUMPS source: ["
                            << sMin << ", " << sMax
                            << "] sum=" << sSum << nl
                            << "  PAR MUMPS upper: ["
                            << uMin << ", " << uMax
                            << "] sum=" << uSum
                            << " nFaces="
                            << redUpper.size()
                            << " nZeroUpper="
                            << nZeroUpper << endl;
                    }

                    // Dump addressing for comparison
                    // (step 1 only)
                    if (runTime.timeIndex() == 1)
                    {
                        const labelUList& rOwnD =
                            reducedAddrPtr->lowerAddr();
                        const labelUList& rNeiD =
                            reducedAddrPtr->upperAddr();
                        mkDir("mumps_debug");
                        {
                            std::ofstream of(
                                "mumps_debug/p_owner.bin",
                                std::ios::binary);
                            of.write(
                                reinterpret_cast<
                                    const char*>(
                                    rOwnD.cdata()),
                                nReducedFaces
                                    * sizeof(label));
                        }
                        {
                            std::ofstream of(
                                "mumps_debug/p_neighbour.bin",
                                std::ios::binary);
                            of.write(
                                reinterpret_cast<
                                    const char*>(
                                    rNeiD.cdata()),
                                nReducedFaces
                                    * sizeof(label));
                        }
                    }

                    // Dump MUMPS system for comparison
                    // (step 1 only)
                    if (runTime.timeIndex() == 1)
                    {
                        mkDir("mumps_debug");
                        {
                            std::ofstream of(
                                "mumps_debug/p_diag.bin",
                                std::ios::binary);
                            of.write(
                                reinterpret_cast<const char*>(
                                    redDiag.cdata()),
                                nSubsetCells
                                    * sizeof(scalar));
                        }
                        {
                            std::ofstream of(
                                "mumps_debug/p_source.bin",
                                std::ios::binary);
                            of.write(
                                reinterpret_cast<const char*>(
                                    redSource.cdata()),
                                nSubsetCells
                                    * sizeof(scalar));
                        }
                        {
                            std::ofstream of(
                                "mumps_debug/p_upper.bin",
                                std::ios::binary);
                            of.write(
                                reinterpret_cast<const char*>(
                                    redUpper.cdata()),
                                nReducedFaces
                                    * sizeof(scalar));
                        }
                        {
                            std::ofstream of(
                                "mumps_debug/p_psi.bin",
                                std::ios::binary);
                            of.write(
                                reinterpret_cast<const char*>(
                                    redPsi.cdata()),
                                nSubsetCells
                                    * sizeof(scalar));
                        }
                        Info<< "  Dumped MUMPS P system"
                            << " to mumps_debug/" << endl;
                    }

                    // MUMPS reduced solve
                    directPReduced.solve(
                        redDiag,
                        redUpper,
                        redUpper,  // symmetric
                        redSource,
                        redPsi,
                        reducedGhostCells,
                        isGhostReduced,
                        *reducedAddrPtr,
                        nSubsetCells
                    );

                    // Debug
                    {
                        scalar pMin = GREAT, pMax = -GREAT;
                        label nanCount = 0;
                        for (label i = 0; i < nSubsetCells;
                             i++)
                        {
                            if (!isGhostReduced[i])
                            {
                                if (std::isnan(redPsi[i]))
                                    nanCount++;
                                else
                                {
                                    pMin =
                                        min(pMin, redPsi[i]);
                                    pMax =
                                        max(pMax, redPsi[i]);
                                }
                            }
                        }
                        Info<< "  Reduced P result: ["
                            << pMin << ", " << pMax
                            << "], NaN=" << nanCount
                            << endl;
                    }
                }

                // 5. Scatter interior results back
                // Broadcast full redPsi, each rank extracts
                Pstream::broadcast(redPsi);

                // Overwrite local interior cells
                forAll(parRedCells, ci)
                {
                    label subI = parRedCellSubIdx[ci];
                    if (!isGhostReduced[subI])
                        p[parRedCells[ci]] = redPsi[subI];
                }

                Info<< "Direct solver (MUMPS LU, parallel "
                    << "reduced) pressure: "
                    << nSubsetCells << " cells" << endl;
            }

            p.correctBoundaryConditions();

            // Restore non-subset p
            if (old_p_nonsubset.size() > 0)
            {
                forAll(nonSubsetCells, i)
                    p[nonSubsetCells[i]] = old_p_nonsubset[i];
            }
        }
        else
        {
            // --- Pure MUMPS full-mesh solve (no reduced system) ---
            // Kahan-summed diagonal already includes all boundary iC.
            scalarField diagBC(kahanLapDiag);
            scalarField sourceBC(kahanDivPhiHbyA);
            // Canonical boundary-lift order (strict-0, 2026-07-07):
            // iterate patches sorted by NAME so corner cells accumulate
            // contributions in the same order on source and subset meshes
            // (their patch lists differ).
            labelList liftOrder;
            {
                wordList pn(mesh.boundaryMesh().names());
                liftOrder = sortedOrder(pn);
            }
            forAll(liftOrder, poi)
            {
                const label patchi = liftOrder[poi];
                const scalarField& bC = pEqn.boundaryCoeffs()[patchi];
                const labelList& fc =
                    mesh.boundary()[patchi].faceCells();
                forAll(fc, fi)
                {
                    sourceBC[fc[fi]] += bC[fi];
                }
            }

            const scalarField& upperK = pEqn.upper();
            const scalarField& lowerK = upperK;  // symmetric

            labelList emptyGhostCells;
            boolList noGhost(nCells, false);

            directP.solve(
                diagBC,
                upperK,
                lowerK,
                sourceBC,
                p.primitiveFieldRef(),
                emptyGhostCells,
                noGhost,
                mesh.lduAddr(),
                nCells
            );

            Info<< "Direct solver (MUMPS LU) pressure: "
                << nCells << " cells" << endl;
        }

        p.correctBoundaryConditions();
    }
    // --- STANDARD MODE: optional row elimination + solve ---
    else
    {
        // Manual matrix row elimination for ghost cells.
        // Equivalent to fvMatrix::setValues but skips boundary faces
        // (which crash because subset mesh has minimal boundary structure).
        if (eliminateGhostRows && useGhostCells && ghostPValues.size() > 0)
        {
            const labelList& ghostCellIds =
                mesh.cellZones()["ghostCells"];
            const cellList& cells = mesh.cells();
            const labelList& own = mesh.owner();
            const labelList& nei = mesh.neighbour();
            scalarField& Diag = pEqn.diag();
            scalarField& Source = pEqn.source();
            scalarField& Upper = pEqn.upper();

            // Save ghost-interior face coefficients before zeroing.
            savedGhostFaceCoeffs.setSize(ghostInteriorFaces.size());
            forAll(ghostInteriorFaces, i)
            {
                savedGhostFaceCoeffs[i] =
                    Upper[ghostInteriorFaces[i]];
            }

            // Zero off-diagonal entries and move ghost coupling to source.
            forAll(ghostCellIds, i)
            {
                const label celli = ghostCellIds[i];
                const scalar value = ghostPValues[i];

                for (const label facei : cells[celli])
                {
                    if (facei < mesh.nInternalFaces())
                    {
                        if (celli == own[facei])
                        {
                            Source[nei[facei]] -=
                                Upper[facei] * value;
                        }
                        else
                        {
                            Source[own[facei]] -=
                                Upper[facei] * value;
                        }
                        Upper[facei] = scalar(0);
                    }
                }
            }

            // Pin ghost cells: diag*p = diag*value
            forAll(ghostCellIds, i)
            {
                const label celli = ghostCellIds[i];
                p[celli] = ghostPValues[i];
                Source[celli] =
                    ghostPValues[i] * Diag[celli];
            }
        }

        pEqn.solve(p.select(pimple.finalInnerIter()));
    }

    if (pimple.finalNonOrthogonalIter())
    {
        phi = phiHbyA - pEqn.flux();

        // Correct ghost-interior faces (only in standard row
        // elimination mode where upper was zeroed).
        if (
            !krylovGhostExtract
         && !krylovGhostInject
         && eliminateGhostRows
         && useGhostCells
         && savedGhostFaceCoeffs.size() > 0
        )
        {
            const labelList& own = mesh.owner();
            const labelList& nei = mesh.neighbour();
            forAll(ghostInteriorFaces, i)
            {
                label facei = ghostInteriorFaces[i];
                phi[facei] -=
                    savedGhostFaceCoeffs[i]
                  * (p[nei[facei]] - p[own[facei]]);
            }
        }
    }
}

#include "continuityErrs.H"

// Explicitly relax pressure for momentum corrector
p.relax();

// Re-overwrite ghost p before velocity correction, so that grad(p) at
// interior cells adjacent to ghost cells uses exact ghost pressure.
if (useGhostCells && ghostPValues.size() > 0)
{
    const labelList& ghostCellIds = mesh.cellZones()["ghostCells"];
    forAll(ghostCellIds, i)
    {
        p[ghostCellIds[i]] = ghostPValues[i];
    }
}

// Velocity correction: U = HbyA - rAtU * grad(p)
// Direct solver mode: use standard grad(p) — the direct solver already
// produces the correct p field (no iterative scalar replay needed).
// The ~1e-12 error vs source is from direct solver residual, not FP ordering.
if (useDirectSolver && useGhostCells)
{
    if (runTime.timeIndex() == 1)
    {
        static int g3pcnt = 0;
        ++g3pcnt;
        mkDir("mumps_debug");
        {
            std::ofstream of(
                ("mumps_debug/psolved_" + std::to_string(g3pcnt) + ".bin").c_str(),
                std::ios::binary);
            of.write(reinterpret_cast<const char*>(p.primitiveField().cdata()),
                p.primitiveField().size()*sizeof(scalar));
        }
        if (g3pcnt == 1)
        {
            std::ofstream of("mumps_debug/mesh_Sf.bin", std::ios::binary);
            of.write(reinterpret_cast<const char*>(
                mesh.Sf().primitiveField().cdata()),
                mesh.Sf().primitiveField().size()*3*sizeof(scalar));
        }
    }
    volVectorField g3GradP("g3GradP", fvc::grad(p));
    U = HbyA - rAtU()*g3GradP;
    if (runTime.timeIndex() == 1)
    {
        static int g3gcnt = 0;
        ++g3gcnt;
        mkDir("mumps_debug");
        {
            std::ofstream of(
                ("mumps_debug/gradp_" + std::to_string(g3gcnt) + ".bin").c_str(),
                std::ios::binary);
            of.write(reinterpret_cast<const char*>(
                g3GradP.primitiveField().cdata()),
                g3GradP.primitiveField().size()*3*sizeof(scalar));
        }
        if (g3gcnt == 1)
        {
            std::ofstream of("mumps_debug/mesh_C.bin", std::ios::binary);
            of.write(reinterpret_cast<const char*>(
                mesh.C().primitiveField().cdata()),
                mesh.C().primitiveField().size()*3*sizeof(scalar));
        }
    }
}
// When krylov mode is active, extract/inject grad(p) to ensure bitwise identity.
// Mesh geometry (V, weights) differs between source and subset due to face
// summation order during mesh construction, so computing the gradient locally
// (even with canonical face ordering) does not produce identical results.
else if (krylovGhostExtract && sourceCellMap.size() > 0)
{
    // Source: compute canonical grad(p) and write for subset
    const vectorField& SfI = mesh.Sf().primitiveField();
    const scalarField& wI = mesh.weights().primitiveField();
    const scalarField& pI = p.primitiveField();
    const scalarField& VI = mesh.V();
    const label nIF = mesh.nInternalFaces();

    vectorField canonGradP(mesh.nCells(), Zero);
    for (label c = 0; c < mesh.nCells(); c++)
    {
        vector gp(Zero);
        for (label i = canonOffset[c]; i < canonOffset[c+1]; i++)
        {
            const label f = canonFace[i];
            if (f < nIF)
            {
                const label own = mesh.owner()[f];
                const label nei = mesh.neighbour()[f];
                const vector Sfssf =
                    SfI[f] * (wI[f]*pI[own] + (1.0 - wI[f])*pI[nei]);
                if (canonIsOwner[i])
                    gp += Sfssf;
                else
                    gp -= Sfssf;
            }
        }
        canonGradP[c] = gp / VI[c];
    }

    U.primitiveFieldRef() =
        HbyA.primitiveField() - rAtU().primitiveField() * canonGradP;
}
else
{
    U = HbyA - rAtU*fvc::grad(p);
}
U.correctBoundaryConditions();
fvOptions.correct(U);

// G3 forensics: per-corrector corrected-U dump + one-time mesh V/weights
if (runTime.timeIndex() == 1)
{
    static int g3ucnt = 0;
    ++g3ucnt;
    mkDir("mumps_debug");
    {
        std::ofstream of(
            ("mumps_debug/u_corr_" + std::to_string(g3ucnt) + ".bin").c_str(),
            std::ios::binary);
        of.write(reinterpret_cast<const char*>(U.primitiveField().cdata()),
            U.primitiveField().size()*3*sizeof(scalar));
    }
    if (g3ucnt == 1)
    {
        {
            std::ofstream of("mumps_debug/mesh_V.bin", std::ios::binary);
            of.write(reinterpret_cast<const char*>(mesh.V().field().cdata()),
                mesh.V().field().size()*sizeof(scalar));
        }
        {
            std::ofstream of("mumps_debug/mesh_w.bin", std::ios::binary);
            of.write(reinterpret_cast<const char*>(
                mesh.weights().primitiveField().cdata()),
                mesh.weights().primitiveField().size()*sizeof(scalar));
        }
    }
}

// Re-overwrite ghost U after velocity correction.
// fvc::grad(p) at outermost ghost cells uses zeroGradient face values,
// producing a wrong gradient and corrupting ghost U.  If left uncorrected,
// turbulence->correct() sees wrong ghost U -> wrong grad(U) at
// ghost-interior faces -> wrong interior nut -> feeds back into rAU and p.
// In clean mode-2 (bitExactGhostOverwrite=false), this post-pressure
// U overwrite is skipped — the subset's local pEqn correction yields
// continuity-consistent U at the ghost-interior boundary directly from
// the HbyA constraint, and nut is independently overwritten at ghost
// cells (downstream of turbulence->correct) so the comment's "feedback
// into nut" concern doesn't apply.
if (useGhostCells && bitExactGhostOverwrite)
{
    const labelList& ghostCellIds = mesh.cellZones()["ghostCells"];
    const fileName& ghostDir = currentGhostDir;

    IFstream isU(ghostDir / "U");
    if (isU.good())
    {
        token firstToken(isU);
        if (firstToken.isWord() && firstToken.wordToken() == "FoamFile")
        {
            dictionary headerDict(isU);
            word fmt = headerDict.getOrDefault<word>("format", "ascii");
            if (fmt == "binary")
            {
                isU.format(IOstreamOption::BINARY);
            }
        }
        else
        {
            isU.putBack(firstToken);
        }

        vectorField ghostU(isU);
        forAll(ghostCellIds, i)
        {
            // Sponge blend (post-pEqn ghost-U overwrite).
            const scalar w = ghostSpongeWeight[i];
            U[ghostCellIds[i]] =
                w * ghostU[ghostDataIndex[i]]
              + (1.0 - w) * U[ghostCellIds[i]];
        }
    }
}

// Correct Uf if the mesh is moving
fvc::correctUf(Uf, U, phi);

// Make the fluxes relative to the mesh motion
fvc::makeRelative(phi, U);
