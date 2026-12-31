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

// Solve the Momentum equation

MRF.correctBoundaryVelocity(U);

tmp<fvVectorMatrix> tUEqn
(
    fvm::ddt(U) + fvm::div(phi, U)
  + MRF.DDt(U)
  + turbulence->divDevReff(U)
 ==
    fvOptions(U)
);
fvVectorMatrix& UEqn = tUEqn.ref();

UEqn.relax();

fvOptions.constrain(UEqn);

// OPDUMP (2026-11-18): the operator dump of the first step(s), resimOpDump.H
if (resimOpDump::on(runTime.timeIndex() - runTime.startTimeIndex()) && pimple.firstIter())
{
    const label ods = runTime.timeIndex() - runTime.startTimeIndex();
    resimOpDump::geo(ods, 0, "U", U);
    resimOpDump::geo(ods, 0, "U0", U.oldTime());
    if (U.nOldTimes() >= 2) resimOpDump::geo(ods, 0, "U00", U.oldTime().oldTime());
    resimOpDump::geo(ods, 0, "p", p);
    resimOpDump::geo(ods, 0, "phi", phi);
    { const volScalarField odNu(turbulence->nuEff()); resimOpDump::geo(ods, 0, "nuEff", odNu); }
    { const volTensorField odG(fvc::grad(U)); resimOpDump::geo(ods, 0, "gradU", odG); }
    { const fvVectorMatrix odM(fvm::ddt(U)); resimOpDump::matrix(ods, 0, "ddt", odM); }
    { const fvVectorMatrix odM(fvm::div(phi, U)); resimOpDump::matrix(ods, 0, "div", odM); }
    { const tmp<fvVectorMatrix> todM(turbulence->divDevReff(U)); resimOpDump::matrix(ods, 0, "lap", todM()); }
    resimOpDump::matrix(ods, 0, "UEqn", static_cast<const fvVectorMatrix&>(UEqn));
    { const volVectorField odGp(fvc::grad(p)); resimOpDump::geo(ods, 0, "gradp", odGp); }
}

// Kahan-summed fvc::grad(p) * V for direct solver paths.
// Compensated summation eliminates FP accumulation order
// dependence → identical grad(p) on serial / parallel / subset.
vectorField kahanGradPxV;
if (useDirectSolver)
{
    kahanGradPxV.setSize(mesh.nCells(), Zero);
    vectorField kahanGPComp(mesh.nCells(), Zero);

    const vectorField& SfI = mesh.Sf().primitiveField();
    const scalarField& wI = mesh.weights().primitiveField();
    const scalarField& pI = p.primitiveField();
    const labelUList& ownGP = mesh.faceOwner();
    const labelUList& neiGP = mesh.faceNeighbour();

    for (label f = 0; f < mesh.nInternalFaces(); f++)
    {
        scalar pf = wI[f] * pI[ownGP[f]]
                   + (scalar(1) - wI[f]) * pI[neiGP[f]];
        vector Sfpf = SfI[f] * pf;
        {
            vector y = Sfpf - kahanGPComp[ownGP[f]];
            vector t = kahanGradPxV[ownGP[f]] + y;
            kahanGPComp[ownGP[f]] =
                (t - kahanGradPxV[ownGP[f]]) - y;
            kahanGradPxV[ownGP[f]] = t;
        }
        {
            vector y = -Sfpf - kahanGPComp[neiGP[f]];
            vector t = kahanGradPxV[neiGP[f]] + y;
            kahanGPComp[neiGP[f]] =
                (t - kahanGradPxV[neiGP[f]]) - y;
            kahanGradPxV[neiGP[f]] = t;
        }
    }

    forAll(mesh.boundary(), patchi)
    {
        const vectorField& Sfp =
            mesh.Sf().boundaryField()[patchi];
        const scalarField& pp =
            p.boundaryField()[patchi];
        const labelUList& fc =
            mesh.boundary()[patchi].faceCells();
        forAll(fc, fi)
        {
            vector Sfpf = Sfp[fi] * pp[fi];
            vector y = Sfpf - kahanGPComp[fc[fi]];
            vector t = kahanGradPxV[fc[fi]] + y;
            kahanGPComp[fc[fi]] =
                (t - kahanGradPxV[fc[fi]]) - y;
            kahanGradPxV[fc[fi]] = t;
        }
    }
}

if (pimple.momentumPredictor())
{
    // --- KRYLOV EXTRACT MODE (source side) ---
    // Manual PBiCGStab per component with Jacobi preconditioner.
    // Extract alpha, beta, omega, yA/zA/x at ghost cells per iteration.
    if (krylovGhostExtract)
    {
        fvVectorMatrix UEqnSolve(UEqn);
        UEqnSolve.source() -=
            fvc::grad(p)().primitiveField() * mesh.V();

        const scalarField& upperK = UEqnSolve.upper();
        const bool asymm = UEqnSolve.asymmetric();
        const scalarField& lowerK = asymm
            ? UEqnSolve.lower() : upperK;
        const label nCells = mesh.nCells();
        const label nGhostK = krylovDILU
            ? outermostGhostCells.size()
            : sourceGhostCells.size();

        const scalar kryTol = pimple.dict().getOrDefault<scalar>(
            "krylovTolerance", scalar(1e-06));
        const scalar kryRelTol = pimple.dict().getOrDefault<scalar>(
            "krylovRelTol", scalar(0));
        const label kryMaxIter = pimple.dict().getOrDefault<label>(
            "krylovMaxIter", 20000);

        const word cmptNames[3] = {"Ux", "Uy", "Uz"};

        // Build canonical coefficient array (component-independent)
        scalarField canonCoeffLocal(canonOffset[nCells]);
        for (label c = 0; c < nCells; c++)
        {
            for (label i = canonOffset[c]; i < canonOffset[c+1]; i++)
            {
                label f = canonFace[i];
                canonCoeffLocal[i] = canonIsOwner[i]
                    ? upperK[f] : lowerK[f];
            }
        }

        // Build extracted off-diagonal coefficients for subset cells
        // (filter to only include faces where both cells are in subset)
        labelList exOffset(sourceCellMap.size() + 1);
        exOffset[0] = 0;
        {
            label cnt = 0;
            forAll(sourceCellMap, si)
            {
                label sc = sourceCellMap[si];
                for (label i = canonOffset[sc]; i < canonOffset[sc+1]; i++)
                {
                    if (srcCellInSubset[canonNeighbor[i]]) cnt++;
                }
                exOffset[si+1] = cnt;
            }
        }
        scalarField exCoeffU(exOffset[sourceCellMap.size()]);
        {
            label pos = 0;
            forAll(sourceCellMap, si)
            {
                label sc = sourceCellMap[si];
                for (label i = canonOffset[sc]; i < canonOffset[sc+1]; i++)
                {
                    if (srcCellInSubset[canonNeighbor[i]])
                    {
                        exCoeffU[pos++] = canonCoeffLocal[i];
                    }
                }
            }
        }

        for (direction cmpt = 0; cmpt < 3; cmpt++)
        {
            // Component-specific diagonal and source with BC contributions
            scalarField diagBC(UEqnSolve.diag());
            scalarField sourceBC(nCells);
            {
                const vectorField& sv = UEqnSolve.source();
                forAll(sourceBC, i)
                    sourceBC[i] = sv[i].component(cmpt);
            }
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
                const vectorField& iC =
                    UEqnSolve.internalCoeffs()[patchi];
                const vectorField& bC =
                    UEqnSolve.boundaryCoeffs()[patchi];
                const labelList& fc =
                    mesh.boundary()[patchi].faceCells();
                forAll(fc, fi)
                {
                    diagBC[fc[fi]] += iC[fi].component(cmpt);
                    sourceBC[fc[fi]] += bC[fi].component(cmpt);
                }
            }

            scalarField rD(nCells);
            if (krylovDILU)
            {
                // DILU factorization (source mesh face ordering)
                const labelUList& lPtr =
                    UEqnSolve.lduAddr().lowerAddr();
                const labelUList& uPtr =
                    UEqnSolve.lduAddr().upperAddr();
                const label nFacesM = upperK.size();

                rD = diagBC;
                for (label face = 0; face < nFacesM; face++)
                {
                    rD[uPtr[face]] -=
                        upperK[face] * lowerK[face]
                      / rD[lPtr[face]];
                }
                forAll(rD, c)
                {
                    rD[c] = scalar(1) / (rD[c] + VSMALL);
                }
            }
            else
            {
                // Jacobi: rD = 1/diag
                forAll(rD, i) rD[i] = scalar(1) / diagBC[i];
            }

            // DILU sweep references (source mesh face ordering)
            const labelUList& diluLPtr =
                UEqnSolve.lduAddr().lowerAddr();
            const labelUList& diluUPtr =
                UEqnSolve.lduAddr().upperAddr();
            const label diluNFaces = upperK.size();

            scalarField x(U.primitiveField().component(cmpt));
            scalarField yAtmp(nCells);
            scalarField rA(nCells);

            // Initial A*x (canonical Amul)
            for (label c = 0; c < nCells; c++)
            {
                scalar sum = diagBC[c] * x[c];
                for (label i = canonOffset[c]; i < canonOffset[c+1]; i++)
                    sum += canonCoeffLocal[i] * x[canonNeighbor[i]];
                yAtmp[c] = sum;
            }
            forAll(rA, c) rA[c] = sourceBC[c] - yAtmp[c];

            const scalarField rA0(rA);

            scalar normFactor =
                Foam::sumMag(rA) + Foam::sumMag(sourceBC) + SMALL;
            scalar initResidual = Foam::sumMag(rA) / normFactor;

            scalarField pA(nCells, scalar(0));
            scalarField AyA(nCells, scalar(0));
            scalarField sA(nCells);
            scalarField zA(nCells);
            scalarField tA(nCells);

            DynamicList<scalar> kryAlpha, kryBeta, kryOmega;
            // Jacobi mode: yAg[allGhost], zAg[allGhost], xg[allGhost]
            // DILU mode: yg_fwd[outermost], yg_bwd[outermost],
            //            zg_fwd[outermost], zg_bwd[outermost]
            DynamicList<scalarField> kryYAG, kryZAG, kryXG;
            DynamicList<scalarField> kryYABG;  // yA bwd (DILU only)
            DynamicList<scalarField> kryZABG;  // zA bwd (DILU only)

            scalar rA0rA = 0, alpha = 0, omega = 0;
            label nIter = 0;
            bool earlyConverge = false;

            do
            {
                const scalar rA0rAold = rA0rA;
                rA0rA = scalar(0);
                forAll(rA0, c) rA0rA += rA0[c] * rA[c];

                scalar beta = scalar(0);
                if (nIter == 0)
                {
                    forAll(pA, c) pA[c] = rA[c];
                }
                else
                {
                    beta = (rA0rA / rA0rAold)
                         * (alpha / omega);
                    forAll(pA, c)
                        pA[c] = rA[c]
                              + beta * (pA[c] - omega * AyA[c]);
                }

                // DILU temporaries for this iteration
                scalarField yg_fwd_tmp, yg_bwd_tmp;

                if (krylovDILU)
                {
                    // DILU precondition pA → yA
                    // Init: yA = rD * pA
                    forAll(yAtmp, c) yAtmp[c] = rD[c] * pA[c];

                    // Forward sweep (lower[f] per DILU)
                    for (label face = 0; face < diluNFaces; face++)
                    {
                        yAtmp[diluUPtr[face]] -= rD[diluUPtr[face]]
                            * lowerK[face] * yAtmp[diluLPtr[face]];
                    }

                    // Capture outermost ghost after fwd sweep
                    yg_fwd_tmp.setSize(nGhostK);
                    forAll(outermostGhostCells, i)
                        yg_fwd_tmp[i] = yAtmp[outermostGhostCells[i]];

                    // Backward sweep (upper[f] per DILU)
                    for (label face = diluNFaces - 1; face >= 0; face--)
                    {
                        yAtmp[diluLPtr[face]] -= rD[diluLPtr[face]]
                            * upperK[face] * yAtmp[diluUPtr[face]];
                    }

                    // Capture outermost ghost after bwd sweep
                    yg_bwd_tmp.setSize(nGhostK);
                    forAll(outermostGhostCells, i)
                        yg_bwd_tmp[i] = yAtmp[outermostGhostCells[i]];
                }
                else
                {
                    // Jacobi: yA = rD * pA
                    forAll(yAtmp, c) yAtmp[c] = rD[c] * pA[c];
                }

                // Jacobi ghost extraction
                scalarField yAg(nGhostK);
                if (!krylovDILU)
                {
                    forAll(sourceGhostCells, i)
                        yAg[i] = yAtmp[sourceGhostCells[i]];
                }

                // AyA = A * yA (canonical Amul)
                for (label c = 0; c < nCells; c++)
                {
                    scalar sum = diagBC[c] * yAtmp[c];
                    for (label i = canonOffset[c]; i < canonOffset[c+1]; i++)
                        sum += canonCoeffLocal[i] * yAtmp[canonNeighbor[i]];
                    AyA[c] = sum;
                }

                scalar rA0AyA = scalar(0);
                forAll(rA0, c) rA0AyA += rA0[c] * AyA[c];
                alpha = rA0rA / (rA0AyA + VSMALL);

                forAll(sA, c) sA[c] = rA[c] - alpha * AyA[c];

                // Early convergence check on sA
                scalar sRes = Foam::sumMag(sA) / normFactor;
                if (
                    nIter > 0
                 && sRes < kryTol
                 && (kryRelTol <= 0
                     || sRes < kryRelTol * initResidual)
                )
                {
                    forAll(x, c) x[c] += alpha * yAtmp[c];
                    kryAlpha.append(alpha);
                    kryBeta.append(beta);
                    kryOmega.append(scalar(0));
                    if (krylovDILU)
                    {
                        kryYAG.append(yg_fwd_tmp);
                        kryYABG.append(yg_bwd_tmp);
                        kryZAG.append(scalarField(nGhostK, scalar(0)));
                        kryZABG.append(scalarField(nGhostK, scalar(0)));
                    }
                    else
                    {
                        kryYAG.append(yAg);
                        kryZAG.append(scalarField(nGhostK, scalar(0)));
                        scalarField xg(nGhostK);
                        forAll(sourceGhostCells, i)
                            xg[i] = x[sourceGhostCells[i]];
                        kryXG.append(xg);
                    }
                    earlyConverge = true;
                    nIter++;
                    Info<< "Krylov PBiCGStab (extract) "
                        << cmptNames[cmpt]
                        << ": early converge iter " << nIter
                        << ", sA res = " << sRes << endl;
                    break;
                }

                // zA preconditioner
                scalarField zg_fwd_tmp, zg_bwd_tmp;
                if (krylovDILU)
                {
                    // DILU precondition sA → zA
                    forAll(zA, c) zA[c] = rD[c] * sA[c];

                    // Forward sweep (lower[f] per DILU)
                    for (label face = 0; face < diluNFaces; face++)
                    {
                        zA[diluUPtr[face]] -= rD[diluUPtr[face]]
                            * lowerK[face] * zA[diluLPtr[face]];
                    }

                    // Capture outermost ghost after fwd sweep
                    zg_fwd_tmp.setSize(nGhostK);
                    forAll(outermostGhostCells, i)
                        zg_fwd_tmp[i] = zA[outermostGhostCells[i]];

                    // Backward sweep (upper[f] per DILU)
                    for (label face = diluNFaces - 1; face >= 0; face--)
                    {
                        zA[diluLPtr[face]] -= rD[diluLPtr[face]]
                            * upperK[face] * zA[diluUPtr[face]];
                    }

                    // Capture outermost ghost after bwd sweep
                    zg_bwd_tmp.setSize(nGhostK);
                    forAll(outermostGhostCells, i)
                        zg_bwd_tmp[i] = zA[outermostGhostCells[i]];
                }
                else
                {
                    // Jacobi: zA = rD * sA
                    forAll(zA, c) zA[c] = rD[c] * sA[c];
                }

                scalarField zAg(nGhostK);
                if (!krylovDILU)
                {
                    forAll(sourceGhostCells, i)
                        zAg[i] = zA[sourceGhostCells[i]];
                }

                // tA = A * zA (canonical Amul)
                for (label c = 0; c < nCells; c++)
                {
                    scalar sum = diagBC[c] * zA[c];
                    for (label i = canonOffset[c]; i < canonOffset[c+1]; i++)
                        sum += canonCoeffLocal[i] * zA[canonNeighbor[i]];
                    tA[c] = sum;
                }

                scalar tAtA = scalar(0), tAsA = scalar(0);
                forAll(tA, c)
                {
                    tAtA += tA[c] * tA[c];
                    tAsA += tA[c] * sA[c];
                }
                omega = tAsA / (tAtA + VSMALL);

                forAll(x, c)
                    x[c] += alpha * yAtmp[c] + omega * zA[c];
                forAll(rA, c) rA[c] = sA[c] - omega * tA[c];

                kryAlpha.append(alpha);
                kryBeta.append(beta);
                kryOmega.append(omega);
                if (krylovDILU)
                {
                    kryYAG.append(yg_fwd_tmp);
                    kryYABG.append(yg_bwd_tmp);
                    kryZAG.append(zg_fwd_tmp);
                    kryZABG.append(zg_bwd_tmp);
                }
                else
                {
                    kryYAG.append(yAg);
                    kryZAG.append(zAg);
                    scalarField xg(nGhostK);
                    forAll(sourceGhostCells, i)
                        xg[i] = x[sourceGhostCells[i]];
                    kryXG.append(xg);
                }

                nIter++;
                scalar finalRes = Foam::sumMag(rA) / normFactor;

                if (nIter % 100 == 0)
                {
                    Info<< "  Krylov PBiCGStab "
                        << cmptNames[cmpt] << " iter "
                        << nIter << " res = "
                        << finalRes << endl;
                }
                if (nIter >= kryMaxIter)
                {
                    Info<< "Krylov PBiCGStab (extract) "
                        << cmptNames[cmpt] << ": maxIter "
                        << kryMaxIter << ", res = "
                        << finalRes << endl;
                    break;
                }
                if (
                    finalRes < kryTol
                 && (kryRelTol <= 0
                     || finalRes < kryRelTol * initResidual)
                )
                {
                    Info<< "Krylov PBiCGStab (extract) "
                        << cmptNames[cmpt] << ": converged "
                        << nIter << " iters, init = "
                        << initResidual << ", final = "
                        << finalRes << endl;
                    break;
                }
            } while (true);

            // Copy solution back
            U.primitiveFieldRef().replace(cmpt, x);

            // Write krylov data as raw binary
            {
                label iterNum = pimple.corr();
                fileName kryDir =
                    ghostPerIterDir / runTime.timeName()
                  / ("pimple_" + Foam::name(iterNum));
                mkDir(kryDir);

                fileName kryFile =
                    kryDir / ("krylov_" + cmptNames[cmpt]);
                std::ofstream ofs(
                    kryFile.c_str(), std::ios::binary);

                label nI = kryAlpha.size();
                label nG = nGhostK;
                label early = earlyConverge ? 1 : 0;
                ofs.write(reinterpret_cast<const char*>(&nI),
                    sizeof(label));
                ofs.write(reinterpret_cast<const char*>(&nG),
                    sizeof(label));
                ofs.write(reinterpret_cast<const char*>(&early),
                    sizeof(label));

                for (label i = 0; i < nI; i++)
                {
                    scalar a = kryAlpha[i];
                    scalar b = kryBeta[i];
                    scalar o = kryOmega[i];
                    ofs.write(reinterpret_cast<const char*>(&a),
                        sizeof(scalar));
                    ofs.write(reinterpret_cast<const char*>(&b),
                        sizeof(scalar));
                    ofs.write(reinterpret_cast<const char*>(&o),
                        sizeof(scalar));
                    if (krylovDILU)
                    {
                        // 4 ghost arrays: yg_fwd, yg_bwd, zg_fwd, zg_bwd
                        ofs.write(reinterpret_cast<const char*>(
                            kryYAG[i].cdata()),
                            nG * sizeof(scalar));
                        ofs.write(reinterpret_cast<const char*>(
                            kryYABG[i].cdata()),
                            nG * sizeof(scalar));
                        ofs.write(reinterpret_cast<const char*>(
                            kryZAG[i].cdata()),
                            nG * sizeof(scalar));
                        ofs.write(reinterpret_cast<const char*>(
                            kryZABG[i].cdata()),
                            nG * sizeof(scalar));
                    }
                    else
                    {
                        // 3 ghost arrays: yAg, zAg, xg
                        ofs.write(reinterpret_cast<const char*>(
                            kryYAG[i].cdata()),
                            nG * sizeof(scalar));
                        ofs.write(reinterpret_cast<const char*>(
                            kryZAG[i].cdata()),
                            nG * sizeof(scalar));
                        ofs.write(reinterpret_cast<const char*>(
                            kryXG[i].cdata()),
                            nG * sizeof(scalar));
                    }
                }

                label nGhostArrays = krylovDILU ? 4 : 3;
                Info<< "  Written krylov_"
                    << cmptNames[cmpt] << ": " << nI
                    << " iters, " << nG
                    << (krylovDILU ? " outermost" : "")
                    << " ghost, "
                    << (nI * (3 + nGhostArrays*nG)
                        * label(sizeof(scalar))
                      + 3 * label(sizeof(label)))
                    << " bytes" << endl;
            }

            // Write per-component matrix data
            if (canonicalAssembly)
            {
                // Ghost-only: write diagBC/sourceBC for ghost cells only
                label iterNum2 = pimple.corr();
                fileName matDir =
                    ghostPerIterDir / runTime.timeName()
                  / ("pimple_" + Foam::name(iterNum2));
                fileName matFile =
                    matDir / ("matrix_" + cmptNames[cmpt]);
                std::ofstream mofs(
                    matFile.c_str(), std::ios::binary);
                label nG = sourceGhostCells.size();
                mofs.write(reinterpret_cast<const char*>(&nG),
                    sizeof(label));

                forAll(sourceGhostCells, gi)
                {
                    scalar d = diagBC[sourceGhostCells[gi]];
                    mofs.write(reinterpret_cast<const char*>(&d),
                        sizeof(scalar));
                }
                forAll(sourceGhostCells, gi)
                {
                    scalar s = sourceBC[sourceGhostCells[gi]];
                    mofs.write(reinterpret_cast<const char*>(&s),
                        sizeof(scalar));
                }

                if (krylovDILU)
                {
                    // All-cell rD_dilu in sourceCellMap order
                    label nSub = sourceCellMap.size();
                    mofs.write(reinterpret_cast<const char*>(&nSub),
                        sizeof(label));
                    forAll(sourceCellMap, si)
                    {
                        scalar rd = rD[sourceCellMap[si]];
                        mofs.write(
                            reinterpret_cast<const char*>(&rd),
                            sizeof(scalar));
                    }
                }

                Info<< "  Written matrix_"
                    << cmptNames[cmpt] << " (ghost-only): "
                    << nG << " cells"
                    << (krylovDILU
                        ? " + rD_dilu(" + Foam::name(sourceCellMap.size()) + ")"
                        : "")
                    << endl;
            }
            else
            {
                // All-cell mode (Mode 5 backward compat)
                label iterNum2 = pimple.corr();
                fileName matDir =
                    ghostPerIterDir / runTime.timeName()
                  / ("pimple_" + Foam::name(iterNum2));
                fileName matFile =
                    matDir / ("matrix_" + cmptNames[cmpt]);
                std::ofstream mofs(
                    matFile.c_str(), std::ios::binary);
                label nSub = sourceCellMap.size();
                mofs.write(reinterpret_cast<const char*>(&nSub),
                    sizeof(label));

                forAll(sourceCellMap, si)
                {
                    scalar d = diagBC[sourceCellMap[si]];
                    mofs.write(reinterpret_cast<const char*>(&d),
                        sizeof(scalar));
                }
                forAll(sourceCellMap, si)
                {
                    scalar s = sourceBC[sourceCellMap[si]];
                    mofs.write(reinterpret_cast<const char*>(&s),
                        sizeof(scalar));
                }
                Info<< "  Written matrix_"
                    << cmptNames[cmpt] << ": " << nSub
                    << " cells" << endl;
            }
        } // end component loop

        // Write off-diagonal coefficients (component-independent)
        // Skip in canonical mode: inject side uses local upper/lower
        if (!canonicalAssembly)
        {
            label iterNum = pimple.corr();
            fileName kryDir =
                ghostPerIterDir / runTime.timeName()
              / ("pimple_" + Foam::name(iterNum));

            fileName coeffFile = kryDir / "matrix_U_coeff";
            std::ofstream cofs(
                coeffFile.c_str(), std::ios::binary);
            label nSub = sourceCellMap.size();
            label nCoeff = exOffset[nSub];
            cofs.write(reinterpret_cast<const char*>(&nSub),
                sizeof(label));
            cofs.write(reinterpret_cast<const char*>(&nCoeff),
                sizeof(label));
            cofs.write(reinterpret_cast<const char*>(
                exOffset.cdata()),
                (nSub + 1) * sizeof(label));
            cofs.write(reinterpret_cast<const char*>(
                exCoeffU.cdata()),
                nCoeff * sizeof(scalar));
            Info<< "  Written matrix_U_coeff: " << nCoeff
                << " entries for " << nSub << " cells" << endl;
        }

        // Write DILU data (component-independent):
        // outermost ghost indices + source canonical coefficients
        if (krylovDILU && canonicalAssembly)
        {
            label iterNum = pimple.corr();
            fileName kryDir =
                ghostPerIterDir / runTime.timeName()
              / ("pimple_" + Foam::name(iterNum));

            fileName diluFile = kryDir / "matrix_U_dilu";
            std::ofstream dofs(
                diluFile.c_str(), std::ios::binary);

            // Outermost ghost source indices
            label nOuter = outermostGhostCells.size();
            dofs.write(reinterpret_cast<const char*>(&nOuter),
                sizeof(label));
            dofs.write(reinterpret_cast<const char*>(
                outermostGhostCells.cdata()),
                nOuter * sizeof(label));

            // Source canonical coefficients for subset-internal
            // faces (exCoeffU already built above)
            label nSub = sourceCellMap.size();
            label nCoeff = exOffset[nSub];
            dofs.write(reinterpret_cast<const char*>(&nCoeff),
                sizeof(label));
            dofs.write(reinterpret_cast<const char*>(
                exCoeffU.cdata()),
                nCoeff * sizeof(scalar));

            Info<< "  Written matrix_U_dilu: "
                << nOuter << " outermost, "
                << nCoeff << " coefficients" << endl;
        }
    }
    // --- KRYLOV INJECT MODE (subset side) ---
    // Manual PBiCGStab replaying source scalars with ghost injection.
    // Uses extracted matrix data (diagBC, sourceBC, off-diag coefficients)
    // and canonical Amul for deterministic FP accumulation.
    else if (krylovGhostInject)
    {
        const labelList& ghostCellIds =
            mesh.cellZones()["ghostCells"];

        // Still assemble UEqn for later use (rAU, H(U) etc.)
        fvVectorMatrix UEqnSolve(UEqn);

        const label nCells = mesh.nCells();
        const word cmptNames[3] = {"Ux", "Uy", "Uz"};

        // Off-diagonal coefficients (component-independent,
        // not modified by relax())
        const scalarField& upperK = UEqnSolve.upper();
        const bool asymm = UEqnSolve.asymmetric();
        const scalarField& lowerK = asymm
            ? UEqnSolve.lower() : upperK;

        // Build canonical off-diagonal coefficients for all cells.
        scalarField canonCoeffLocal(canonOffset[nCells]);
        for (label c = 0; c < nCells; c++)
        {
            for (label i = canonOffset[c]; i < canonOffset[c+1]; i++)
            {
                label f = canonFace[i];
                canonCoeffLocal[i] = canonIsOwner[i]
                    ? upperK[f] : lowerK[f];
            }
        }

        // --- Mode-specific pre-component-loop setup ---
        scalarField exCoeffU;
        labelList exOffset;
        boolList useExtracted;

        // Canonical assembly fields
        scalarField canonRelaxedDiag;
        scalarField diagDelta;
        vectorField canonGradP;

        if (canonicalAssembly)
        {
            // Canonical mode: compute diagonal, relaxation
            // correction, and grad(p) using canonical face ordering.
            const scalar rDeltaT = 1.0/runTime.deltaTValue();
            const scalarField& VI = mesh.V();

            // Bug fix 2026-06-07: scheme-aware ddt diag (was hardcoded Euler 1/dt).
            const scalarField ddtDiag(fvm::ddt(U)().diag());

            // Canonical unrelaxed diagonal
            scalarField canonUnrelaxedDiag(nCells, scalar(0));
            for (label c = 0; c < nCells; c++)
            {
                scalar sum = ddtDiag[c];
                for (label i = canonOffset[c];
                     i < canonOffset[c+1]; i++)
                {
                    label f = canonFace[i];
                    if (canonIsOwner[i])
                        sum -= lowerK[f];
                    else
                        sum -= upperK[f];
                }
                canonUnrelaxedDiag[c] = sum;
            }

            // Canonical sumMagOffDiag
            scalarField canonSumOff(nCells, scalar(0));
            for (label c = 0; c < nCells; c++)
            {
                for (label i = canonOffset[c];
                     i < canonOffset[c+1]; i++)
                    canonSumOff[c] += mag(canonCoeffLocal[i]);
            }

            // Relaxation factor
            word eqnName = U.select(pimple.finalIter());
            scalar alpha = scalar(1);
            mesh.relaxEquation(eqnName, alpha);

            // Canonical relaxed diagonal
            canonRelaxedDiag.setSize(nCells);
            forAll(canonRelaxedDiag, c)
            {
                canonRelaxedDiag[c] =
                    max(mag(canonUnrelaxedDiag[c]),
                        canonSumOff[c])
                  / alpha;
            }

            // Local unrelaxed diagonal (natural face order)
            scalarField localUnrelaxedDiag(nCells, scalar(0));
            {
                const labelUList& lPtr =
                    UEqnSolve.lduAddr().lowerAddr();
                const labelUList& uPtr =
                    UEqnSolve.lduAddr().upperAddr();
                for (label f = 0; f < mesh.nInternalFaces(); f++)
                {
                    localUnrelaxedDiag[lPtr[f]] -= lowerK[f];
                    localUnrelaxedDiag[uPtr[f]] -= upperK[f];
                }
                // Bug fix 2026-06-07: scheme-aware ddt diag (was rDeltaT*V).
                forAll(localUnrelaxedDiag, c)
                    localUnrelaxedDiag[c] += ddtDiag[c];
            }

            // Source correction: delta between canonical and local
            // relaxation.  diagDelta corrects from local to
            // canonical relaxation ordering.
            diagDelta.setSize(nCells);
            forAll(diagDelta, c)
            {
                diagDelta[c] =
                    (canonRelaxedDiag[c] - canonUnrelaxedDiag[c])
                  - (UEqnSolve.diag()[c] - localUnrelaxedDiag[c]);
            }

            // Canonical grad(p)
            {
                const vectorField& SfI =
                    mesh.Sf().primitiveField();
                const scalarField& wI =
                    mesh.weights().primitiveField();
                const scalarField& pI = p.primitiveField();
                const label nIF = mesh.nInternalFaces();

                canonGradP.setSize(nCells, Zero);
                for (label c = 0; c < nCells; c++)
                {
                    vector gp(Zero);
                    for (label i = canonOffset[c];
                         i < canonOffset[c+1]; i++)
                    {
                        const label f = canonFace[i];
                        if (f < nIF)
                        {
                            const label o = mesh.owner()[f];
                            const label n = mesh.neighbour()[f];
                            const vector Sfpf = SfI[f]
                                * (wI[f]*pI[o]
                                 + (scalar(1) - wI[f])*pI[n]);
                            if (canonIsOwner[i])
                                gp += Sfpf;
                            else
                                gp -= Sfpf;
                        }
                    }
                    canonGradP[c] = gp / VI[c];
                }
            }

            Info<< "  Canonical U assembly: alpha=" << alpha
                << endl;
        }

        // DILU data (component-independent): outermost ghost
        // mapping + source canonical coefficients
        labelList outermostDataMap_U;
        if (krylovDILU && canonicalAssembly)
        {
            fileName diluFile =
                currentGhostDir / "matrix_U_dilu";
            std::ifstream difs(
                diluFile.c_str(), std::ios::binary);
            if (!difs.good())
            {
                FatalErrorInFunction
                    << "Cannot read " << diluFile
                    << exit(FatalError);
            }

            // Read outermost ghost source indices
            label nOuter;
            difs.read(reinterpret_cast<char*>(&nOuter),
                sizeof(label));
            labelList outermostSrcIdx(nOuter);
            difs.read(reinterpret_cast<char*>(
                outermostSrcIdx.data()),
                nOuter * sizeof(label));

            // Build outermostDataMap_U
            outermostDataMap_U.setSize(nCells, -1);
            Map<label> srcToData(2 * nOuter);
            forAll(outermostSrcIdx, i)
                srcToData.insert(outermostSrcIdx[i], i);
            label nMapped = 0;
            forAll(sourceCellMap, si)
            {
                auto iter =
                    srcToData.find(sourceCellMap[si]);
                if (iter.good())
                {
                    outermostDataMap_U[si] = iter.val();
                    nMapped++;
                }
            }
            Info<< "  U outermost ghost mapping: "
                << nMapped << " of " << nOuter
                << " mapped" << endl;

            // Read source canonical coefficients and compare
            label nCanon;
            difs.read(reinterpret_cast<char*>(&nCanon),
                sizeof(label));
            if (nCanon != canonOffset[nCells])
            {
                FatalErrorInFunction
                    << "U canon coeff mismatch: file="
                    << nCanon << " local="
                    << canonOffset[nCells]
                    << exit(FatalError);
            }
            scalarField sourceUpperU(nCanon);
            difs.read(reinterpret_cast<char*>(
                sourceUpperU.data()),
                nCanon * sizeof(scalar));
            // Compare local vs source
            scalar maxDiffU = 0;
            label nDiffU = 0;
            for (label i = 0; i < nCanon; i++)
            {
                scalar d = mag(
                    canonCoeffLocal[i] - sourceUpperU[i]);
                if (d > 0)
                {
                    nDiffU++;
                    maxDiffU = max(maxDiffU, d);
                }
            }
            Info<< "  U upper: "
                << nDiffU << "/" << nCanon
                << " differ, maxDiff="
                << maxDiffU << endl;
            // Overwrite with source values
            canonCoeffLocal = sourceUpperU;
        }

        // Build cellBySrc (subset cells sorted by source index)
        // and cellToGhostData (cell -> ghost data index, -1 if not ghost)
        // Needed for DILU canonical sweeps.
        labelList cellBySrc;
        labelList cellToGhostData;
        if (krylovDILU)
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

            cellToGhostData.setSize(nCells, -1);
            forAll(ghostCellIds, gi)
            {
                cellToGhostData[ghostCellIds[gi]] =
                    ghostDataIndex[gi];
            }
        }

        if (!canonicalAssembly)
        {
            // Non-canonical mode (Mode 5 backward compat)
            UEqnSolve.source() -=
                fvc::grad(p)().primitiveField() * mesh.V();

            // Read off-diagonal coefficients
            {
                fileName coeffFile =
                    currentGhostDir / "matrix_U_coeff";
                std::ifstream cifs(
                    coeffFile.c_str(), std::ios::binary);
                if (!cifs.good())
                {
                    FatalErrorInFunction
                        << "Cannot read " << coeffFile
                        << exit(FatalError);
                }
                label nSub, nCoeff;
                cifs.read(reinterpret_cast<char*>(&nSub),
                    sizeof(label));
                cifs.read(reinterpret_cast<char*>(&nCoeff),
                    sizeof(label));
                exOffset.setSize(nSub + 1);
                cifs.read(reinterpret_cast<char*>(
                    exOffset.data()),
                    (nSub + 1) * sizeof(label));
                exCoeffU.setSize(nCoeff);
                cifs.read(reinterpret_cast<char*>(
                    exCoeffU.data()),
                    nCoeff * sizeof(scalar));
                Info<< "  Read matrix_U_coeff: " << nCoeff
                    << " entries for " << nSub
                    << " cells" << endl;
            }

            // Determine which cells use extracted vs local
            useExtracted.setSize(nCells, false);
            forAll(useExtracted, c)
            {
                label exN = exOffset[c+1] - exOffset[c];
                label lcN = canonOffset[c+1] - canonOffset[c];
                if (exN == lcN) useExtracted[c] = true;
            }
        }

        for (direction cmpt = 0; cmpt < 3; cmpt++)
        {
            // Read krylov data
            fileName kryFile =
                currentGhostDir / ("krylov_" + cmptNames[cmpt]);
            std::ifstream ifs(
                kryFile.c_str(), std::ios::binary);
            if (!ifs.good())
            {
                FatalErrorInFunction
                    << "Cannot read " << kryFile
                    << exit(FatalError);
            }

            label nIters, nGhostK, earlyFlag;
            ifs.read(reinterpret_cast<char*>(&nIters),
                sizeof(label));
            ifs.read(reinterpret_cast<char*>(&nGhostK),
                sizeof(label));
            ifs.read(reinterpret_cast<char*>(&earlyFlag),
                sizeof(label));
            bool earlyConverge = (earlyFlag != 0);

            List<scalar> kryAlpha(nIters);
            List<scalar> kryBeta(nIters);
            List<scalar> kryOmega(nIters);
            // DILU: yg_fwd, yg_bwd, zg_fwd, zg_bwd
            // Jacobi: yAg, zAg, xg
            List<scalarField> kryYAG(nIters);
            List<scalarField> kryYABG(nIters);  // yA bwd (DILU)
            List<scalarField> kryZAG(nIters);
            List<scalarField> kryZABG(nIters);  // zA bwd (DILU)
            List<scalarField> kryXG(nIters);    // x (Jacobi)
            for (label i = 0; i < nIters; i++)
            {
                ifs.read(reinterpret_cast<char*>(
                    &kryAlpha[i]), sizeof(scalar));
                ifs.read(reinterpret_cast<char*>(
                    &kryBeta[i]), sizeof(scalar));
                ifs.read(reinterpret_cast<char*>(
                    &kryOmega[i]), sizeof(scalar));
                if (krylovDILU)
                {
                    kryYAG[i].setSize(nGhostK);
                    ifs.read(reinterpret_cast<char*>(
                        kryYAG[i].data()),
                        nGhostK * sizeof(scalar));
                    kryYABG[i].setSize(nGhostK);
                    ifs.read(reinterpret_cast<char*>(
                        kryYABG[i].data()),
                        nGhostK * sizeof(scalar));
                    kryZAG[i].setSize(nGhostK);
                    ifs.read(reinterpret_cast<char*>(
                        kryZAG[i].data()),
                        nGhostK * sizeof(scalar));
                    kryZABG[i].setSize(nGhostK);
                    ifs.read(reinterpret_cast<char*>(
                        kryZABG[i].data()),
                        nGhostK * sizeof(scalar));
                }
                else
                {
                    kryYAG[i].setSize(nGhostK);
                    ifs.read(reinterpret_cast<char*>(
                        kryYAG[i].data()),
                        nGhostK * sizeof(scalar));
                    kryZAG[i].setSize(nGhostK);
                    ifs.read(reinterpret_cast<char*>(
                        kryZAG[i].data()),
                        nGhostK * sizeof(scalar));
                    kryXG[i].setSize(nGhostK);
                    ifs.read(reinterpret_cast<char*>(
                        kryXG[i].data()),
                        nGhostK * sizeof(scalar));
                }
            }

            Info<< "  Read krylov_" << cmptNames[cmpt]
                << ": " << nIters << " iters, " << nGhostK
                << (krylovDILU ? " outermost" : "")
                << " ghost, early=" << earlyConverge << endl;

            // --- Build diagBC and sourceBC ---
            scalarField diagBC(nCells);
            scalarField sourceBC(nCells);
            scalarField rD_dilu_read;  // DILU rD from source

            if (canonicalAssembly)
            {
                // Canonical: compute for all cells, overwrite ghost
                const scalarField& VI = mesh.V();
                forAll(diagBC, c)
                {
                    diagBC[c] = canonRelaxedDiag[c];
                    sourceBC[c] =
                        UEqnSolve.source()[c].component(cmpt)
                      + diagDelta[c]
                          * U[c].component(cmpt)
                      - canonGradP[c].component(cmpt) * VI[c];
                }

                // Read ghost-only extracted data
                {
                    fileName matFile = currentGhostDir
                        / ("matrix_" + cmptNames[cmpt]);
                    std::ifstream mifs(
                        matFile.c_str(), std::ios::binary);
                    if (!mifs.good())
                    {
                        FatalErrorInFunction
                            << "Cannot read " << matFile
                            << exit(FatalError);
                    }
                    label nGhost;
                    mifs.read(reinterpret_cast<char*>(&nGhost),
                        sizeof(label));
                    scalarField ghDiag(nGhost);
                    scalarField ghSource(nGhost);
                    mifs.read(
                        reinterpret_cast<char*>(ghDiag.data()),
                        nGhost * sizeof(scalar));
                    mifs.read(
                        reinterpret_cast<char*>(ghSource.data()),
                        nGhost * sizeof(scalar));

                    forAll(ghostCellIds, gi)
                    {
                        diagBC[ghostCellIds[gi]] =
                            ghDiag[ghostDataIndex[gi]];
                        sourceBC[ghostCellIds[gi]] =
                            ghSource[ghostDataIndex[gi]];
                    }

                    // Read rD_dilu if present
                    if (krylovDILU)
                    {
                        label nSub;
                        mifs.read(
                            reinterpret_cast<char*>(&nSub),
                            sizeof(label));
                        rD_dilu_read.setSize(nSub);
                        mifs.read(
                            reinterpret_cast<char*>(
                                rD_dilu_read.data()),
                            nSub * sizeof(scalar));
                        Info<< "  Read rD_dilu: "
                            << nSub << " cells" << endl;
                    }

                    Info<< "  Read matrix_"
                        << cmptNames[cmpt]
                        << " (ghost-only): " << nGhost
                        << " cells" << endl;
                }
            }
            else
            {
                // Non-canonical: read all-cell extracted data
                {
                    fileName matFile = currentGhostDir
                        / ("matrix_" + cmptNames[cmpt]);
                    std::ifstream mifs(
                        matFile.c_str(), std::ios::binary);
                    if (!mifs.good())
                    {
                        FatalErrorInFunction
                            << "Cannot read " << matFile
                            << exit(FatalError);
                    }
                    label nSub;
                    mifs.read(reinterpret_cast<char*>(&nSub),
                        sizeof(label));
                    mifs.read(
                        reinterpret_cast<char*>(diagBC.data()),
                        nSub * sizeof(scalar));
                    mifs.read(
                        reinterpret_cast<char*>(sourceBC.data()),
                        nSub * sizeof(scalar));
                    Info<< "  Read matrix_"
                        << cmptNames[cmpt]
                        << ": " << nSub << " cells" << endl;
                }
            }

            // Preconditioner diagonal
            scalarField rD(nCells);
            if (krylovDILU && rD_dilu_read.size() > 0)
            {
                // Use extracted DILU rD from source
                rD = rD_dilu_read;
            }
            else
            {
                // Jacobi (guard zero diagonal at outermost ghost)
                forAll(rD, i)
                {
                    rD[i] = (mag(diagBC[i]) > VSMALL)
                          ? scalar(1) / diagBC[i]
                          : scalar(1);
                }
            }

            scalarField x(U.primitiveField().component(cmpt));
            scalarField yAtmp(nCells);
            scalarField rA(nCells);

            // Initial A*x (canonical Amul)
            for (label c = 0; c < nCells; c++)
            {
                scalar sum = diagBC[c] * x[c];
                if (!canonicalAssembly && useExtracted[c])
                {
                    label nF = exOffset[c+1] - exOffset[c];
                    for (label j = 0; j < nF; j++)
                        sum += exCoeffU[exOffset[c] + j]
                             * x[canonNeighbor[canonOffset[c] + j]];
                }
                else
                {
                    for (label i = canonOffset[c]; i < canonOffset[c+1]; i++)
                        sum += canonCoeffLocal[i] * x[canonNeighbor[i]];
                }
                yAtmp[c] = sum;
            }
            forAll(rA, c) rA[c] = sourceBC[c] - yAtmp[c];

            scalarField pA(nCells, scalar(0));
            scalarField AyA(nCells, scalar(0));
            scalarField sA(nCells);
            scalarField zA(nCells);
            scalarField tA(nCells);

            scalar omega = 0;

            // Ghost lookup: outermost-only in DILU mode,
            // all-ghost in Jacobi mode
            const labelList& ghostLookupU =
                (krylovDILU && outermostDataMap_U.size() > 0)
                ? outermostDataMap_U
                : cellToGhostData;

            for (label iter = 0; iter < nIters; iter++)
            {
                scalar beta = kryBeta[iter];
                if (iter == 0)
                {
                    forAll(pA, c) pA[c] = rA[c];
                }
                else
                {
                    forAll(pA, c)
                        pA[c] = rA[c]
                              + beta * (pA[c] - omega * AyA[c]);
                }

                // --- yA preconditioner ---
                if (krylovDILU)
                {
                    // DILU: canonical fwd+bwd sweep
                    forAll(yAtmp, c) yAtmp[c] = rD[c] * pA[c];

                    // Forward sweep (increasing source index)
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

                            scalar yA_nb;
                            label gdi = ghostLookupU[nb];
                            if (gdi >= 0)
                                yA_nb = kryYAG[iter][gdi];
                            else
                                yA_nb = yAtmp[nb];

                            yAtmp[c] -= rD[c]
                                * canonCoeffLocal[i] * yA_nb;
                        }
                    }

                    // Backward sweep (decreasing source index)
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

                            scalar yA_nb;
                            label gdi = ghostLookupU[nb];
                            if (gdi >= 0)
                                yA_nb = kryYABG[iter][gdi];
                            else
                                yA_nb = yAtmp[nb];

                            yAtmp[c] -= rD[c]
                                * canonCoeffLocal[i] * yA_nb;
                        }
                    }

                    // Overwrite outermost ghost with bwd values
                    if (outermostDataMap_U.size() > 0)
                    {
                        for (label c = 0; c < nCells; c++)
                        {
                            label gdi = outermostDataMap_U[c];
                            if (gdi >= 0)
                                yAtmp[c] = kryYABG[iter][gdi];
                        }
                    }
                }
                else
                {
                    // Jacobi: yA = rD * pA
                    forAll(yAtmp, c) yAtmp[c] = rD[c] * pA[c];

                    // INJECT yA[ghost] from source
                    forAll(ghostCellIds, gi)
                    {
                        yAtmp[ghostCellIds[gi]] =
                            kryYAG[iter][ghostDataIndex[gi]];
                    }
                }

                // Early convergence: last iter, only alpha*yA
                if (earlyConverge && iter == nIters - 1)
                {
                    scalar alpha = kryAlpha[iter];
                    forAll(x, c) x[c] += alpha * yAtmp[c];
                    if (!krylovDILU)
                    {
                        forAll(ghostCellIds, gi)
                        {
                            x[ghostCellIds[gi]] =
                                kryXG[iter][ghostDataIndex[gi]];
                        }
                    }
                    break;
                }

                // AyA = A * yA (canonical Amul)
                for (label c = 0; c < nCells; c++)
                {
                    scalar sum = diagBC[c] * yAtmp[c];
                    if (!canonicalAssembly && useExtracted[c])
                    {
                        label nF = exOffset[c+1] - exOffset[c];
                        for (label j = 0; j < nF; j++)
                            sum += exCoeffU[exOffset[c] + j]
                                 * yAtmp[canonNeighbor[canonOffset[c] + j]];
                    }
                    else
                    {
                        for (label i = canonOffset[c]; i < canonOffset[c+1]; i++)
                            sum += canonCoeffLocal[i] * yAtmp[canonNeighbor[i]];
                    }
                    AyA[c] = sum;
                }

                scalar alpha = kryAlpha[iter];
                forAll(sA, c)
                    sA[c] = rA[c] - alpha * AyA[c];

                // --- zA preconditioner ---
                if (krylovDILU)
                {
                    // DILU: canonical fwd+bwd sweep
                    forAll(zA, c) zA[c] = rD[c] * sA[c];

                    // Forward sweep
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

                            scalar zA_nb;
                            label gdi = ghostLookupU[nb];
                            if (gdi >= 0)
                                zA_nb = kryZAG[iter][gdi];
                            else
                                zA_nb = zA[nb];

                            zA[c] -= rD[c]
                                * canonCoeffLocal[i] * zA_nb;
                        }
                    }

                    // Backward sweep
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

                            scalar zA_nb;
                            label gdi = ghostLookupU[nb];
                            if (gdi >= 0)
                                zA_nb = kryZABG[iter][gdi];
                            else
                                zA_nb = zA[nb];

                            zA[c] -= rD[c]
                                * canonCoeffLocal[i] * zA_nb;
                        }
                    }

                    // Overwrite outermost ghost with bwd values
                    if (outermostDataMap_U.size() > 0)
                    {
                        for (label c = 0; c < nCells; c++)
                        {
                            label gdi = outermostDataMap_U[c];
                            if (gdi >= 0)
                                zA[c] = kryZABG[iter][gdi];
                        }
                    }
                }
                else
                {
                    // Jacobi: zA = rD * sA
                    forAll(zA, c) zA[c] = rD[c] * sA[c];

                    // INJECT zA[ghost] from source
                    forAll(ghostCellIds, gi)
                    {
                        zA[ghostCellIds[gi]] =
                            kryZAG[iter][ghostDataIndex[gi]];
                    }
                }

                // tA = A * zA (canonical Amul)
                for (label c = 0; c < nCells; c++)
                {
                    scalar sum = diagBC[c] * zA[c];
                    if (!canonicalAssembly && useExtracted[c])
                    {
                        label nF = exOffset[c+1] - exOffset[c];
                        for (label j = 0; j < nF; j++)
                            sum += exCoeffU[exOffset[c] + j]
                                 * zA[canonNeighbor[canonOffset[c] + j]];
                    }
                    else
                    {
                        for (label i = canonOffset[c]; i < canonOffset[c+1]; i++)
                            sum += canonCoeffLocal[i] * zA[canonNeighbor[i]];
                    }
                    tA[c] = sum;
                }

                omega = kryOmega[iter];

                forAll(x, c)
                    x[c] += alpha * yAtmp[c] + omega * zA[c];
                forAll(rA, c) rA[c] = sA[c] - omega * tA[c];

                if (!krylovDILU)
                {
                    // INJECT x[ghost] (Jacobi mode only)
                    forAll(ghostCellIds, gi)
                    {
                        x[ghostCellIds[gi]] =
                            kryXG[iter][ghostDataIndex[gi]];
                    }

                    // Recompute rA at ghost
                    forAll(ghostCellIds, gi)
                    {
                        label c = ghostCellIds[gi];
                        scalar sum = diagBC[c] * x[c];
                        for (label i = canonOffset[c]; i < canonOffset[c+1]; i++)
                            sum += canonCoeffLocal[i] * x[canonNeighbor[i]];
                        rA[c] = sourceBC[c] - sum;
                    }
                }
            } // end iteration loop

            // Copy solution back
            U.primitiveFieldRef().replace(cmpt, x);

            Info<< "Krylov PBiCGStab (inject) "
                << cmptNames[cmpt] << ": " << nIters
                << " iterations replayed" << endl;
        } // end component loop
    }
    // --- DIRECT SOLVER MODE (subset side) ---
    // PETSc MUMPS direct solve per velocity component.
    // Ghost cells are Dirichlet (identity rows).
    // No iterative scalars or extracted matrix data needed.
    else if (useDirectSolver && useGhostCells && !g3SourceReduced)
    {
        const labelList& ghostCellIds =
            mesh.cellZones()["ghostCells"];
        const label nCells = mesh.nCells();

        // Read ghost U_predicted values
        vectorField ghostUValues(ghostCellIds.size());
        if (perIterationGhost)
        {
            fileName uFile = currentGhostDir / "U_predicted";
            if (!isFile(uFile))
            {
                uFile = currentGhostDir / "U";
            }
            IFstream isU(uFile);
            if (isU.good())
            {
                token firstToken(isU);
                if (
                    firstToken.isWord()
                 && firstToken.wordToken() == "FoamFile"
                )
                {
                    dictionary headerDict(isU);
                    word fmt = headerDict.getOrDefault<word>(
                        "format", "ascii"
                    );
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
                    ghostUValues[i] = ghostU[ghostDataIndex[i]];
                    U[ghostCellIds[i]] = ghostUValues[i];
                }
            }
            else
            {
                forAll(ghostCellIds, i)
                {
                    ghostUValues[i] = U[ghostCellIds[i]];
                }
            }
        }
        else
        {
            forAll(ghostCellIds, i)
            {
                ghostUValues[i] = U[ghostCellIds[i]];
            }
        }

        // Build UEqn with -grad(p) on source
        fvVectorMatrix UEqnSolve(UEqn);

        // Subtract Kahan-summed grad(p)*V for order-independent assembly
        UEqnSolve.source() -= kahanGradPxV;

        // Add boundary contributions to get effective diagonal/source
        const scalarField& upperK = UEqnSolve.upper();
        const bool asymm = UEqnSolve.asymmetric();
        const scalarField& lowerK = asymm
            ? UEqnSolve.lower() : upperK;

        const word cmptNames[3] = {"Ux", "Uy", "Uz"};

        for (direction cmpt = 0; cmpt < 3; cmpt++)
        {
            // Build component-specific source with BCs
            scalarField sourceBC(nCells);
            {
                const vectorField& sv = UEqnSolve.source();
                forAll(sourceBC, i)
                    sourceBC[i] = sv[i].component(cmpt);
            }
            // Canonical boundary-lift order (strict-0, 2026-07-07)
            labelList liftOrd6;
            {
                wordList pn6(mesh.boundaryMesh().names());
                liftOrd6 = sortedOrder(pn6);
            }
            forAll(liftOrd6, poi6)
            {
                const label patchi = liftOrd6[poi6];
                const vectorField& bC =
                    UEqnSolve.boundaryCoeffs()[patchi];
                const labelList& fc =
                    mesh.boundary()[patchi].faceCells();
                forAll(fc, fi)
                {
                    sourceBC[fc[fi]] += bC[fi].component(cmpt);
                }
            }

            // Set ghost U component values
            forAll(ghostCellIds, i)
            {
                U[ghostCellIds[i]].component(cmpt) =
                    ghostUValues[i].component(cmpt);
            }

            // Extract component psi
            scalarField psi(U.primitiveField().component(cmpt));

            if (cmpt == 0)
            {
                // First component: full solve (matrix assembly + factorization)
                // Kahan-summed diagonal for order-independent
                // negSumDiag + boundary iC accumulation.
                scalarField diagBC(UEqnSolve.diag());
                {
                    scalarField stdK2(nCells, 0);
                    scalarField kahanK2(nCells, 0);
                    scalarField compK2(nCells, 0);
                    const labelUList& ownK2 =
                        mesh.faceOwner();
                    const labelUList& neiK2 =
                        mesh.faceNeighbour();
                    const label nIF2 =
                        mesh.nInternalFaces();
                    for (label f = 0; f < nIF2; f++)
                    {
                        scalar vO = -lowerK[f];
                        stdK2[ownK2[f]] += vO;
                        {
                            scalar y = vO
                                - compK2[ownK2[f]];
                            scalar t =
                                kahanK2[ownK2[f]] + y;
                            compK2[ownK2[f]] =
                                (t - kahanK2[ownK2[f]])
                                - y;
                            kahanK2[ownK2[f]] = t;
                        }
                        scalar vN = -upperK[f];
                        stdK2[neiK2[f]] += vN;
                        {
                            scalar y = vN
                                - compK2[neiK2[f]];
                            scalar t =
                                kahanK2[neiK2[f]] + y;
                            compK2[neiK2[f]] =
                                (t - kahanK2[neiK2[f]])
                                - y;
                            kahanK2[neiK2[f]] = t;
                        }
                    }
                    // Canonical boundary-lift order (strict-0, 2026-07-07)
                    labelList liftOrd7;
                    {
                        wordList pn7(mesh.boundaryMesh().names());
                        liftOrd7 = sortedOrder(pn7);
                    }
                    forAll(liftOrd7, poi7)
                    {
                        const label patchi = liftOrd7[poi7];
                        const vectorField& iC =
                            UEqnSolve.internalCoeffs()
                                [patchi];
                        const labelList& fc =
                            mesh.boundary()[patchi]
                                .faceCells();
                        forAll(fc, fi)
                        {
                            scalar icV =
                                iC[fi].component(cmpt);
                            diagBC[fc[fi]] += icV;
                            stdK2[fc[fi]] += icV;
                            {
                                scalar y = icV
                                    - compK2[fc[fi]];
                                scalar t =
                                    kahanK2[fc[fi]] + y;
                                compK2[fc[fi]] =
                                    (t - kahanK2[fc[fi]])
                                    - y;
                                kahanK2[fc[fi]] = t;
                            }
                        }
                    }
                    scalar maxKD2 = 0;
                    forAll(diagBC, c2)
                    {
                        scalar corr =
                            kahanK2[c2] - stdK2[c2];
                        diagBC[c2] += corr;
                        maxKD2 = max(maxKD2,
                            mag(corr));
                    }
                    Info<< "  Kahan UEqn diag corr: "
                        << "max=" << maxKD2 << endl;
                }

                // Dump MUMPS U0 system (step 1)
                if (runTime.timeIndex() == 1)
                {
                    mkDir("mumps_debug");
                    // Diagnostic: dump per-face internalCoeff at lowerUpper
                    {
                        const label lup =
                            mesh.boundaryMesh()
                                .findPatchID("lowerUpper");
                        if (lup >= 0)
                        {
                            const vectorField& iC =
                                UEqnSolve.internalCoeffs()[lup];
                            scalarField iCx(iC.size());
                            forAll(iC, fi)
                                iCx[fi] = iC[fi].x();
                            std::ofstream of(
                                "mumps_debug/lu_iCx.bin",
                                std::ios::binary);
                            of.write(
                                reinterpret_cast<const char*>(
                                    iCx.cdata()),
                                iCx.size() * sizeof(scalar));
                        }
                    }
                    {
                        std::ofstream of(
                            "mumps_debug/u0_diag.bin",
                            std::ios::binary);
                        of.write(
                            reinterpret_cast<const char*>(
                                diagBC.cdata()),
                            nCells * sizeof(scalar));
                    }
                    {
                        std::ofstream of(
                            "mumps_debug/u0_source.bin",
                            std::ios::binary);
                        of.write(
                            reinterpret_cast<const char*>(
                                sourceBC.cdata()),
                            nCells * sizeof(scalar));
                    }
                    {
                        std::ofstream of(
                            "mumps_debug/u0_upper.bin",
                            std::ios::binary);
                        of.write(
                            reinterpret_cast<const char*>(
                                upperK.cdata()),
                            mesh.nInternalFaces()
                                * sizeof(scalar));
                    }
                    {
                        std::ofstream of(
                            "mumps_debug/u0_lower.bin",
                            std::ios::binary);
                        of.write(
                            reinterpret_cast<const char*>(
                                lowerK.cdata()),
                            mesh.nInternalFaces()
                                * sizeof(scalar));
                    }
                    {
                        std::ofstream of(
                            "mumps_debug/u0_psi.bin",
                            std::ios::binary);
                        of.write(
                            reinterpret_cast<const char*>(
                                psi.cdata()),
                            nCells * sizeof(scalar));
                    }
                    Info<< "  Dumped MUMPS U0 system"
                        << " to mumps_debug/"
                        << endl;
                }

                if (g3Congruent && reducedAddrPtr.valid())
                {
                    const label nSub = reducedSourceCellMap.size();
                    scalarField redDiag(nSub), redSource(nSub), redPsi(nSub);
                    forAll(reducedSourceCellMap, i)
                    {
                        const label m = reducedSourceCellMap[i];
                        redDiag[i]   = diagBC[m];
                        redSource[i] = sourceBC[m];
                        redPsi[i]    = psi[m];
                    }
                    scalarField redUpper(reducedFaceSourceFace.size());
                    scalarField redLower(reducedFaceSourceFace.size());
                    forAll(reducedFaceSourceFace, rf)
                    {
                        redUpper[rf] = upperK[reducedFaceSourceFace[rf]];
                        redLower[rf] = lowerK[reducedFaceSourceFace[rf]];
                    }
                    static bool g3UInit = false;
                    if (!g3UInit)
                    {
                        directUReduced.initPattern(*reducedAddrPtr, nSub);
                        g3UInit = true;
                    }
                    directUReduced.solve(
                        redDiag,
                        redUpper,
                        redLower,
                        redSource,
                        redPsi,
                        reducedGhostCells,
                        isGhostReduced,
                        *reducedAddrPtr,
                        nSub
                    );
                    forAll(reducedSourceCellMap, i)
                        psi[reducedSourceCellMap[i]] = redPsi[i];
                }
                else
                {
                directU.solve(
                    diagBC,
                    upperK,
                    lowerK,
                    sourceBC,
                    psi,
                    ghostCellIds,
                    isGhost,
                    mesh.lduAddr(),
                    nCells
                );
                }
            }
            else
            {
                // Subsequent components: reuse factorization.
                // Must subtract ghost coupling from RHS (solve() does
                // this internally, but solveRHSOnly does not).
                {
                    const labelUList& own = mesh.lduAddr().lowerAddr();
                    const labelUList& nei = mesh.lduAddr().upperAddr();
                    for (label f = 0; f < mesh.nInternalFaces(); f++)
                    {
                        label o = own[f], n = nei[f];
                        if (!isGhost[o] && isGhost[n])
                            sourceBC[o] -= upperK[f] * psi[n];
                        else if (isGhost[o] && !isGhost[n])
                            sourceBC[n] -= lowerK[f] * psi[o];
                    }
                }

                if (g3Congruent && reducedAddrPtr.valid())
                {
                    const label nSub = reducedSourceCellMap.size();
                    scalarField redSource(nSub), redPsi(nSub);
                    forAll(reducedSourceCellMap, i)
                    {
                        const label m = reducedSourceCellMap[i];
                        redSource[i] = sourceBC[m];
                        redPsi[i]    = psi[m];
                    }
                    directUReduced.solveRHSOnly(
                        redSource,
                        redPsi,
                        isGhostReduced,
                        nSub
                    );
                    forAll(reducedSourceCellMap, i)
                        psi[reducedSourceCellMap[i]] = redPsi[i];
                }
                else
                {
                directU.solveRHSOnly(
                    sourceBC,
                    psi,
                    isGhost,
                    nCells
                );
                }
            }

            // Copy solution back
            U.primitiveFieldRef().replace(cmpt, psi);

            Info<< "Direct solver (MUMPS LU) "
                << cmptNames[cmpt] << ": "
                << nCells << " cells" << endl;
        }

        // g3-congruent: advance the exterior iteratively, re-impose ROI
        if (g3Congruent && reducedAddrPtr.valid())
        {
            vectorField g3Ukeep(U.primitiveField());
            {
                vectorField roiU(reducedSourceCellMap.size());
                forAll(reducedSourceCellMap, i)
                    roiU[i] =
                        U.primitiveField()[reducedSourceCellMap[i]];
                UEqnSolve.setValues(reducedSourceCellMap, roiU);
            }
            UEqnSolve.solve();
            forAll(reducedSourceCellMap, i)
            {
                U.primitiveFieldRef()[reducedSourceCellMap[i]] =
                    g3Ukeep[reducedSourceCellMap[i]];
            }
            Info<< "g3-congruent momentum: iterative exterior + ROI"
                << " re-imposed" << endl;
        }

        // Update boundary face values from the new interior solution
        U.correctBoundaryConditions();
    }
    // --- DIRECT SOLVER MODE (source side, reduced matrix) ---
    // Build and solve the EXACT same PETSc matrix as the subset.
    // Uses sourceCellMap to create a 160,736-row system identical
    // to the subset, giving bitwise-identical interior results.
    else if (useDirectSolver && sourceGhostDirichlet
             && reducedAddrPtr.valid())
    {
        const label nSubsetCells = reducedSourceCellMap.size();
        const label nReducedFaces = reducedFaceSourceFace.size();
        const word cmptNames[3] = {"Ux", "Uy", "Uz"};

        // Read ghost U_predicted from first-run data
        vectorField srcGhostU;
        {
            IFstream isU(currentSourceGhostDir / "U_predicted");
            if (isU.good())
            {
                token t(isU);
                if (t.isWord() && t.wordToken() == "FoamFile")
                {
                    dictionary hdr(isU);
                    if (hdr.getOrDefault<word>("format", "ascii")
                        == "binary")
                        isU.format(IOstreamOption::BINARY);
                }
                else
                    isU.putBack(t);
                srcGhostU = vectorField(isU);
                // Set ghost U on source mesh
                forAll(sourceGhostCells, i)
                    U[sourceGhostCells[i]] = srcGhostU[i];
            }
        }

        // Build full-mesh UEqn with Kahan-summed -grad(p)*V
        fvVectorMatrix UEqnSolve(UEqn);
        UEqnSolve.source() -= kahanGradPxV;

        const scalarField& fullUpper = UEqnSolve.upper();
        const bool asymm = UEqnSolve.asymmetric();
        const scalarField& fullLower = asymm
            ? UEqnSolve.lower() : fullUpper;

        // Map upper/lower to reduced face ordering
        scalarField redUpper(nReducedFaces);
        scalarField redLower(nReducedFaces);
        forAll(reducedFaceSourceFace, rf)
        {
            label sf = reducedFaceSourceFace[rf];
            if (reducedFaceFlipped[rf])
            {
                // Swapped own/nei: upper <-> lower
                redUpper[rf] = fullLower[sf];
                redLower[rf] = fullUpper[sf];
            }
            else
            {
                redUpper[rf] = fullUpper[sf];
                redLower[rf] = fullLower[sf];
            }
        }

        for (direction cmpt = 0; cmpt < 3; cmpt++)
        {
            // Build full-mesh component source with BCs
            scalarField fullSourceBC(mesh.nCells());
            {
                const vectorField& sv = UEqnSolve.source();
                forAll(fullSourceBC, i)
                    fullSourceBC[i] = sv[i].component(cmpt);
            }
            // Canonical boundary-lift order (strict-0, 2026-07-07)
            labelList liftOrd8;
            {
                wordList pn8(mesh.boundaryMesh().names());
                liftOrd8 = sortedOrder(pn8);
            }
            forAll(liftOrd8, poi8)
            {
                const label patchi = liftOrd8[poi8];
                const vectorField& bC =
                    UEqnSolve.boundaryCoeffs()[patchi];
                const labelList& fc =
                    mesh.boundary()[patchi].faceCells();
                forAll(fc, fi)
                    fullSourceBC[fc[fi]] +=
                        bC[fi].component(cmpt);
            }

            // Map to reduced arrays
            scalarField redSource(nSubsetCells);
            scalarField redPsi(nSubsetCells);
            forAll(reducedSourceCellMap, i)
            {
                redSource[i] =
                    fullSourceBC[reducedSourceCellMap[i]];
                redPsi[i] =
                    U[reducedSourceCellMap[i]].component(cmpt);
            }

            // Set ghost psi from first-run data
            if (srcGhostU.size() > 0)
            {
                forAll(reducedGhostCells, i)
                    redPsi[reducedGhostCells[i]] =
                        srcGhostU[i].component(cmpt);
            }

            if (cmpt == 0)
            {
                // First component: full solve (matrix + factorization)
                // Kahan-summed diagonal for order-independent
                // negSumDiag + boundary iC accumulation.
                scalarField fullDiagBC(UEqnSolve.diag());
                {
                    const scalarField& upK =
                        UEqnSolve.upper();
                    const bool asymK =
                        UEqnSolve.asymmetric();
                    const scalarField& loK = asymK
                        ? UEqnSolve.lower() : upK;
                    const labelUList& ownK =
                        mesh.faceOwner();
                    const labelUList& neiK =
                        mesh.faceNeighbour();
                    const label nIF =
                        mesh.nInternalFaces();
                    const label nC = mesh.nCells();
                    scalarField stdK(nC, 0);
                    scalarField kahanK(nC, 0);
                    scalarField compK(nC, 0);
                    for (label f = 0; f < nIF; f++)
                    {
                        scalar vO = -loK[f];
                        stdK[ownK[f]] += vO;
                        {
                            scalar y = vO - compK[ownK[f]];
                            scalar t = kahanK[ownK[f]] + y;
                            compK[ownK[f]] =
                                (t - kahanK[ownK[f]]) - y;
                            kahanK[ownK[f]] = t;
                        }
                        scalar vN = -upK[f];
                        stdK[neiK[f]] += vN;
                        {
                            scalar y = vN - compK[neiK[f]];
                            scalar t = kahanK[neiK[f]] + y;
                            compK[neiK[f]] =
                                (t - kahanK[neiK[f]]) - y;
                            kahanK[neiK[f]] = t;
                        }
                    }
                    // Canonical boundary-lift order (strict-0, 2026-07-07)
                    labelList liftOrd9;
                    {
                        wordList pn9(mesh.boundaryMesh().names());
                        liftOrd9 = sortedOrder(pn9);
                    }
                    forAll(liftOrd9, poi9)
                    {
                        const label patchi = liftOrd9[poi9];
                        const vectorField& iC =
                            UEqnSolve.internalCoeffs()
                                [patchi];
                        const labelList& fc =
                            mesh.boundary()[patchi]
                                .faceCells();
                        forAll(fc, fi)
                        {
                            scalar icV =
                                iC[fi].component(cmpt);
                            fullDiagBC[fc[fi]] += icV;
                            stdK[fc[fi]] += icV;
                            {
                                scalar y = icV
                                    - compK[fc[fi]];
                                scalar t =
                                    kahanK[fc[fi]] + y;
                                compK[fc[fi]] =
                                    (t - kahanK[fc[fi]])
                                    - y;
                                kahanK[fc[fi]] = t;
                            }
                        }
                    }
                    scalar maxKD = 0;
                    forAll(fullDiagBC, c2)
                    {
                        scalar corr =
                            kahanK[c2] - stdK[c2];
                        fullDiagBC[c2] += corr;
                        maxKD = max(maxKD, mag(corr));
                    }
                    Info<< "  Kahan UEqn diag corr "
                        << "(re-run): max=" << maxKD
                        << endl;
                }

                // Map diag to reduced
                scalarField redDiag(nSubsetCells);
                forAll(reducedSourceCellMap, i)
                    redDiag[i] =
                        fullDiagBC[reducedSourceCellMap[i]];

                // Dump MUMPS U0 system (step 1 only)
                if (runTime.timeIndex() == 1)
                {
                    mkDir("mumps_debug");
                    {
                        std::ofstream of(
                            "mumps_debug/u0_diag.bin",
                            std::ios::binary);
                        of.write(
                            reinterpret_cast<const char*>(
                                redDiag.cdata()),
                            nSubsetCells * sizeof(scalar));
                    }
                    {
                        std::ofstream of(
                            "mumps_debug/u0_source.bin",
                            std::ios::binary);
                        of.write(
                            reinterpret_cast<const char*>(
                                redSource.cdata()),
                            nSubsetCells * sizeof(scalar));
                    }
                    {
                        std::ofstream of(
                            "mumps_debug/u0_upper.bin",
                            std::ios::binary);
                        of.write(
                            reinterpret_cast<const char*>(
                                redUpper.cdata()),
                            nReducedFaces * sizeof(scalar));
                    }
                    {
                        std::ofstream of(
                            "mumps_debug/u0_lower.bin",
                            std::ios::binary);
                        of.write(
                            reinterpret_cast<const char*>(
                                redLower.cdata()),
                            nReducedFaces * sizeof(scalar));
                    }
                    {
                        std::ofstream of(
                            "mumps_debug/u0_psi.bin",
                            std::ios::binary);
                        of.write(
                            reinterpret_cast<const char*>(
                                redPsi.cdata()),
                            nSubsetCells * sizeof(scalar));
                    }
                    Info<< "  Dumped MUMPS U0 system"
                        << " to mumps_debug/" << endl;
                }

                directUReduced.solve(
                    redDiag,
                    redUpper,
                    redLower,
                    redSource,
                    redPsi,
                    reducedGhostCells,
                    isGhostReduced,
                    *reducedAddrPtr,
                    nSubsetCells
                );
            }
            else
            {
                // Subsequent components: reuse factorization.
                // Must subtract ghost coupling from RHS.

                {
                    const labelUList& rOwn =
                        reducedAddrPtr->lowerAddr();
                    const labelUList& rNei =
                        reducedAddrPtr->upperAddr();
                    for (label f = 0; f < nReducedFaces; f++)
                    {
                        label o = rOwn[f], n = rNei[f];
                        if (!isGhostReduced[o]
                            && isGhostReduced[n])
                            redSource[o] -=
                                redUpper[f] * redPsi[n];
                        else if (isGhostReduced[o]
                                 && !isGhostReduced[n])
                            redSource[n] -=
                                redLower[f] * redPsi[o];
                    }
                }

                directUReduced.solveRHSOnly(
                    redSource,
                    redPsi,
                    isGhostReduced,
                    nSubsetCells
                );
            }

            // Copy interior results back to source mesh
            forAll(reducedSourceCellMap, i)
            {
                if (!isGhostReduced[i])
                    U[reducedSourceCellMap[i]].component(cmpt)
                        = redPsi[i];
            }

            Info<< "Direct solver (MUMPS LU, source reduced) "
                << cmptNames[cmpt] << ": "
                << nSubsetCells << " cells" << endl;
        }

        // Set ghost U from first-run data
        if (srcGhostU.size() > 0)
        {
            forAll(sourceGhostCells, i)
                U[sourceGhostCells[i]] = srcGhostU[i];
        }

        U.correctBoundaryConditions();
    }
    // --- DIRECT SOLVER MODE (source side, first-run) ---
    // When reduced system is available: iterative PBiCGStab for full mesh
    // (gets ghost values), then MUMPS for reduced system (gets bitwise-
    // identical interior values). Using iterative for full mesh avoids
    // MUMPS state contamination between full and reduced solves.
    // When no reduced system: pure MUMPS full-mesh solve.
    else if (useDirectSolver)
    {
        const label nCells = mesh.nCells();
        const word cmptNames[3] = {"Ux", "Uy", "Uz"};

        if (reducedAddrPtr.valid())
        {
            // --- First-run with reduced system ---

            const label nSubsetCells = reducedSourceCellMap.size();
            const label nReducedFaces =
                reducedAddrPtr->lowerAddr().size();

            // Save old U at non-subset cells (only if restoring)
            vectorField old_U_nonsubset;
            if (restoreNonSubset && nonSubsetCells.size() > 0)
            {
                old_U_nonsubset.setSize(nonSubsetCells.size());
                forAll(nonSubsetCells, i)
                    old_U_nonsubset[i] = U[nonSubsetCells[i]];
            }

            // Build UEqnSolve with Kahan-summed -grad(p)*V
            fvVectorMatrix UEqnSolve(UEqn);
            UEqnSolve.source() -= kahanGradPxV;

            // Extract face coefficients before solve
            const scalarField& fullUpper = UEqnSolve.upper();
            const bool asymm = UEqnSolve.asymmetric();
            const scalarField& fullLower = asymm
                ? UEqnSolve.lower() : fullUpper;

            if (!Pstream::parRun())
            {
                // --- Serial first-run ---
                const label nRedFacesSer =
                    reducedFaceSourceFace.size();

                scalarField redUpper(nRedFacesSer);
                scalarField redLower(nRedFacesSer);
                forAll(reducedFaceSourceFace, rf)
                {
                    label sf = reducedFaceSourceFace[rf];
                    if (reducedFaceFlipped[rf])
                    {
                        redUpper[rf] = fullLower[sf];
                        redLower[rf] = fullUpper[sf];
                    }
                    else
                    {
                        redUpper[rf] = fullUpper[sf];
                        redLower[rf] = fullLower[sf];
                    }
                }

                UEqnSolve.solve();
                Info<< "Iterative PBiCGStab momentum "
                    << "(full mesh): "
                    << nCells << " cells" << endl;

                for (direction cmpt = 0; cmpt < 3; cmpt++)
                {
                    scalarField redSource(nSubsetCells);
                    {
                        scalarField fullSrcBC(nCells);
                        const vectorField& sv =
                            UEqnSolve.source();
                        forAll(fullSrcBC, i)
                            fullSrcBC[i] =
                                sv[i].component(cmpt);
                        // Canonical boundary-lift order (strict-0, 2026-07-07)
                        labelList liftOrd10;
                        {
                            wordList pn10(mesh.boundaryMesh().names());
                            liftOrd10 = sortedOrder(pn10);
                        }
                        forAll(liftOrd10, poi10)
                        {
                            const label patchi = liftOrd10[poi10];
                            const vectorField& bC =
                                UEqnSolve.boundaryCoeffs()
                                    [patchi];
                            const labelList& fc =
                                mesh.boundary()[patchi]
                                    .faceCells();
                            forAll(fc, fi)
                                fullSrcBC[fc[fi]] +=
                                    bC[fi].component(cmpt);
                        }
                        forAll(reducedSourceCellMap, i)
                            redSource[i] = fullSrcBC[
                                reducedSourceCellMap[i]];
                    }

                    scalarField redPsi(nSubsetCells);
                    forAll(reducedSourceCellMap, i)
                        redPsi[i] =
                            U[reducedSourceCellMap[i]]
                                .component(cmpt);

                    if (cmpt == 0)
                    {
                        // Kahan-summed diagonal
                        scalarField fullDiagBC(
                            UEqnSolve.diag());
                        {
                            scalarField stdK(nCells, 0);
                            scalarField kahanK(nCells, 0);
                            scalarField compK(nCells, 0);
                            const labelUList& ownK =
                                mesh.faceOwner();
                            const labelUList& neiK =
                                mesh.faceNeighbour();
                            const label nIF =
                                mesh.nInternalFaces();
                            for (label f = 0; f < nIF; f++)
                            {
                                scalar vO = -fullLower[f];
                                stdK[ownK[f]] += vO;
                                {
                                    scalar y = vO
                                        - compK[ownK[f]];
                                    scalar t =
                                        kahanK[ownK[f]] + y;
                                    compK[ownK[f]] =
                                        (t - kahanK[ownK[f]])
                                        - y;
                                    kahanK[ownK[f]] = t;
                                }
                                scalar vN = -fullUpper[f];
                                stdK[neiK[f]] += vN;
                                {
                                    scalar y = vN
                                        - compK[neiK[f]];
                                    scalar t =
                                        kahanK[neiK[f]] + y;
                                    compK[neiK[f]] =
                                        (t - kahanK[neiK[f]])
                                        - y;
                                    kahanK[neiK[f]] = t;
                                }
                            }
                            // Canonical boundary-lift order (strict-0, 2026-07-07)
                            labelList liftOrd11;
                            {
                                wordList pn11(mesh.boundaryMesh().names());
                                liftOrd11 = sortedOrder(pn11);
                            }
                            forAll(liftOrd11, poi11)
                            {
                                const label patchi = liftOrd11[poi11];
                                const vectorField& iC =
                                    UEqnSolve.internalCoeffs()
                                        [patchi];
                                const labelList& fc =
                                    mesh.boundary()[patchi]
                                        .faceCells();
                                forAll(fc, fi)
                                {
                                    scalar icV =
                                        iC[fi].component(cmpt);
                                    fullDiagBC[fc[fi]] += icV;
                                    stdK[fc[fi]] += icV;
                                    {
                                        scalar y = icV
                                            - compK[fc[fi]];
                                        scalar t =
                                            kahanK[fc[fi]]
                                            + y;
                                        compK[fc[fi]] =
                                            (t - kahanK
                                                [fc[fi]])
                                            - y;
                                        kahanK[fc[fi]] = t;
                                    }
                                }
                            }
                            scalar maxKD = 0;
                            forAll(fullDiagBC, c2)
                            {
                                scalar corr =
                                    kahanK[c2] - stdK[c2];
                                fullDiagBC[c2] += corr;
                                maxKD = max(maxKD,
                                    mag(corr));
                            }
                            Info<< "  Kahan UEqn diag corr "
                                << "(first-run): max="
                                << maxKD << endl;
                        }
                        scalarField redDiag(nSubsetCells);
                        forAll(reducedSourceCellMap, i)
                            redDiag[i] = fullDiagBC[
                                reducedSourceCellMap[i]];

                        // Debug: serial UEqn reduced stats
                        {
                            scalar dMin=GREAT,dMax=-GREAT,dSum=0;
                            scalar sMin=GREAT,sMax=-GREAT,sSum=0;
                            scalar psiSum=0;
                            label nGhostPsi=0;
                            for (label i=0;i<nSubsetCells;i++)
                            {
                                dMin=min(dMin,redDiag[i]);
                                dMax=max(dMax,redDiag[i]);
                                dSum+=redDiag[i];
                                sMin=min(sMin,redSource[i]);
                                sMax=max(sMax,redSource[i]);
                                sSum+=redSource[i];
                                psiSum+=redPsi[i];
                                if (isGhostReduced[i])
                                    nGhostPsi++;
                            }
                            scalar uSum=0,lSum=0;
                            forAll(redUpper,fi)
                            {
                                uSum+=redUpper[fi];
                                lSum+=redLower[fi];
                            }
                            // Address hash
                            const labelUList& rOwn =
                                reducedAddrPtr->lowerAddr();
                            const labelUList& rNei =
                                reducedAddrPtr->upperAddr();
                            label ownHash=0,neiHash=0;
                            label ghostHash=0;
                            for (label f=0;f<rOwn.size();f++)
                            {
                                ownHash += rOwn[f]*(f+1);
                                neiHash += rNei[f]*(f+1);
                            }
                            forAll(reducedGhostCells,i)
                                ghostHash +=
                                    reducedGhostCells[i]*(i+1);
                            Info<< "  SER MUMPS U" << cmpt
                                << " diag: [" << dMin
                                << ", " << dMax
                                << "] sum=" << dSum
                                << nl
                                << "  SER MUMPS U" << cmpt
                                << " source: [" << sMin
                                << ", " << sMax
                                << "] sum=" << sSum
                                << nl
                                << "  SER MUMPS U" << cmpt
                                << " upper sum=" << uSum
                                << " lower sum=" << lSum
                                << " nFaces="
                                << redUpper.size()
                                << nl
                                << "  SER MUMPS U" << cmpt
                                << " psi sum=" << psiSum
                                << " nGhost=" << nGhostPsi
                                << nl
                                << "  SER MUMPS U" << cmpt
                                << " ownHash=" << ownHash
                                << " neiHash=" << neiHash
                                << " ghostHash="
                                << ghostHash
                                << " nGhostCells="
                                << reducedGhostCells.size()
                                << endl;
                            // Position-weighted hash
                            double dHash=0, sHash=0,
                                   uHash2=0, lHash2=0,
                                   pHash=0;
                            for (label i=0;i<nSubsetCells;i++)
                            {
                                dHash += redDiag[i]*(i+1);
                                sHash +=
                                    redSource[i]*(i+1);
                                pHash += redPsi[i]*(i+1);
                            }
                            forAll(redUpper,fi)
                            {
                                uHash2 +=
                                    redUpper[fi]*(fi+1);
                                lHash2 +=
                                    redLower[fi]*(fi+1);
                            }
                            Info<< "  SER MUMPS U" << cmpt
                                << " dHash=" << dHash
                                << " sHash=" << sHash
                                << " pHash=" << pHash
                                << " uHash=" << uHash2
                                << " lHash=" << lHash2
                                << endl;
                            // Dump first 3 elements
                            Info<< "  SER MUMPS U" << cmpt
                                << " diag[0-2]="
                                << redDiag[0] << " "
                                << redDiag[1] << " "
                                << redDiag[2]
                                << " src[0-2]="
                                << redSource[0] << " "
                                << redSource[1] << " "
                                << redSource[2]
                                << endl;
                            // Dump face values at
                            // specific positions
                            {
                                label nF = redUpper.size();
                                labelList probes;
                                probes.append(0);
                                probes.append(1);
                                probes.append(nF/4);
                                probes.append(nF/2);
                                probes.append(3*nF/4);
                                probes.append(nF-2);
                                probes.append(nF-1);
                                for (const label fi2 : probes)
                                    Info<< "  SER u["<<fi2<<"]="
                                        << redUpper[fi2]
                                        << " l["<<fi2<<"]="
                                        << redLower[fi2]
                                        << endl;
                            }

                            // Dump source's reduced MUMPS U0 system
                            // (cold-start path) for diagnostic comparison
                            // against subset's full-mesh dump.
                            // Note: source's timeIndex inherits a non-1
                            // value from uniform/time when restarting from
                            // 10.000100. Use first-step-since-start instead.
                            if (
                                runTime.timeIndex()
                              - runTime.startTimeIndex() == 1
                            )
                            {
                                mkDir("mumps_debug");
                                // Diagnostic: dump per-face internalCoeff
                                // at lowerUpper for cmpt=0
                                {
                                    const label lup =
                                        mesh.boundaryMesh()
                                            .findPatchID("lowerUpper");
                                    if (lup >= 0)
                                    {
                                        const vectorField& iC =
                                            UEqnSolve.internalCoeffs()
                                                [lup];
                                        scalarField iCx(iC.size());
                                        forAll(iC, fi)
                                            iCx[fi] = iC[fi].x();
                                        std::ofstream of(
                                            "mumps_debug/lu_iCx.bin",
                                            std::ios::binary);
                                        of.write(
                                            reinterpret_cast<const char*>(
                                                iCx.cdata()),
                                            iCx.size() * sizeof(scalar));
                                    }
                                }
                                {
                                    std::ofstream of(
                                        "mumps_debug/u0_diag.bin",
                                        std::ios::binary);
                                    of.write(
                                        reinterpret_cast<const char*>(
                                            redDiag.cdata()),
                                        nSubsetCells * sizeof(scalar));
                                }
                                {
                                    std::ofstream of(
                                        "mumps_debug/u0_source.bin",
                                        std::ios::binary);
                                    of.write(
                                        reinterpret_cast<const char*>(
                                            redSource.cdata()),
                                        nSubsetCells * sizeof(scalar));
                                }
                                {
                                    std::ofstream of(
                                        "mumps_debug/u0_upper.bin",
                                        std::ios::binary);
                                    of.write(
                                        reinterpret_cast<const char*>(
                                            redUpper.cdata()),
                                        redUpper.size() * sizeof(scalar));
                                }
                                {
                                    std::ofstream of(
                                        "mumps_debug/u0_lower.bin",
                                        std::ios::binary);
                                    of.write(
                                        reinterpret_cast<const char*>(
                                            redLower.cdata()),
                                        redLower.size() * sizeof(scalar));
                                }
                                {
                                    std::ofstream of(
                                        "mumps_debug/u0_psi.bin",
                                        std::ios::binary);
                                    of.write(
                                        reinterpret_cast<const char*>(
                                            redPsi.cdata()),
                                        nSubsetCells * sizeof(scalar));
                                }
                                {
                                    const labelUList& rOwn =
                                        reducedAddrPtr->lowerAddr();
                                    std::ofstream of(
                                        "mumps_debug/u0_owner.bin",
                                        std::ios::binary);
                                    of.write(
                                        reinterpret_cast<const char*>(
                                            rOwn.cdata()),
                                        rOwn.size() * sizeof(label));
                                }
                                {
                                    const labelUList& rNei =
                                        reducedAddrPtr->upperAddr();
                                    std::ofstream of(
                                        "mumps_debug/u0_neighbour.bin",
                                        std::ios::binary);
                                    of.write(
                                        reinterpret_cast<const char*>(
                                            rNei.cdata()),
                                        rNei.size() * sizeof(label));
                                }
                                Info<< "  Dumped MUMPS U0 reduced "
                                    << "(cold-start) to mumps_debug/"
                                    << endl;
                            }
                        }

                        directUReduced.solve(
                            redDiag,
                            redUpper,
                            redLower,
                            redSource,
                            redPsi,
                            reducedGhostCells,
                            isGhostReduced,
                            *reducedAddrPtr,
                            nSubsetCells
                        );
                    }
                    else
                    {
                        const labelUList& rOwn =
                            reducedAddrPtr->lowerAddr();
                        const labelUList& rNei =
                            reducedAddrPtr->upperAddr();
                        for (label f = 0;
                             f < nRedFacesSer; f++)
                        {
                            label o = rOwn[f], n = rNei[f];
                            if (!isGhostReduced[o]
                                && isGhostReduced[n])
                                redSource[o] -=
                                    redUpper[f] * redPsi[n];
                            else if (isGhostReduced[o]
                                && !isGhostReduced[n])
                                redSource[n] -=
                                    redLower[f] * redPsi[o];
                        }
                        directUReduced.solveRHSOnly(
                            redSource,
                            redPsi,
                            isGhostReduced,
                            nSubsetCells
                        );
                    }

                    // Debug: serial MUMPS result
                    {
                        scalar pMin=GREAT,pMax=-GREAT;
                        scalar pSum=0; label nI=0;
                        for (label i=0;i<nSubsetCells;i++)
                        {
                            if (!isGhostReduced[i])
                            {
                                pMin=min(pMin,redPsi[i]);
                                pMax=max(pMax,redPsi[i]);
                                pSum+=redPsi[i];
                                nI++;
                            }
                        }
                        Info<< "  SER MUMPS U" << cmpt
                            << " result: ["
                            << pMin << ", " << pMax
                            << "] sum=" << pSum
                            << " nInterior=" << nI
                            << endl;
                    }

                    forAll(reducedSourceCellMap, i)
                    {
                        if (!isGhostReduced[i])
                            U[reducedSourceCellMap[i]]
                                .component(cmpt) = redPsi[i];
                    }
                    Info<< "Direct solver (MUMPS LU, reduced) "
                        << cmptNames[cmpt] << ": "
                        << nSubsetCells << " cells" << endl;
                }
            }
            else
            {
                // --- Parallel first-run ---
                // Reconstruct asymmetric reduced system from
                // per-face upper+lower in canonical order.

                // 1. Extract per-face upper and lower
                const label nMyIntF =
                    parRedInternalFaces.size();
                const label nMyOwnPF =
                    parRedProcPatch.size();
                const label nMyRevPF =
                    parRedProcPatchRev.size();
                // Owned faces: internal + owned proc
                const label nMyOwnFaces =
                    nMyIntF + nMyOwnPF;

                // Upper array: from owned faces (internal +
                // owned proc). These are the coefficients
                // of the neighbour in the owner's equation.
                scalarList myFaceUpper(nMyOwnFaces);
                scalarList myFaceLower(nMyOwnFaces);
                labelList myFaceRedIdx(nMyOwnFaces);

                // Internal reduced faces: both upper & lower
                for (label i = 0; i < nMyIntF; i++)
                {
                    label f = parRedInternalFaces[i];
                    if (parRedInternalFaceFlipped[i])
                    {
                        myFaceUpper[i] = fullLower[f];
                        myFaceLower[i] = fullUpper[f];
                    }
                    else
                    {
                        myFaceUpper[i] = fullUpper[f];
                        myFaceLower[i] = fullLower[f];
                    }
                    myFaceRedIdx[i] =
                        parRedInternalFaceRedIdx[i];
                }

                // Owned proc faces: -bC = A[local][remote]
                // is the ONLY off-diagonal coefficient
                // available on this rank. -iC is diagonal,
                // NOT off-diagonal.
                // !flip: local=can_own → -bC = upper
                //  flip: local=can_nei → -bC = lower
                // The OTHER coefficient comes from reverse.
                {
                    label nFlip = 0;
                    for (label i = 0; i < nMyOwnPF; i++)
                    {
                        label pi = parRedProcPatch[i];
                        label fi = parRedProcFace[i];
                        scalar negBC =
                            -UEqnSolve.boundaryCoeffs()
                                [pi][fi].component(0);
                        if (parRedProcFlipped[i])
                        {
                            // local=can_nei → -bC=lower
                            myFaceUpper[nMyIntF + i] = 0;
                            myFaceLower[nMyIntF + i] =
                                negBC;
                            nFlip++;
                        }
                        else
                        {
                            // local=can_own → -bC=upper
                            myFaceUpper[nMyIntF + i] =
                                negBC;
                            myFaceLower[nMyIntF + i] = 0;
                        }
                        myFaceRedIdx[nMyIntF + i] =
                            parRedProcRedIdx[i];
                    }
                    Pout<< "  PROC FACE: nOwnPF="
                        << nMyOwnPF
                        << " nFlipped=" << nFlip
                        << endl;
                }

                // Reverse proc faces: provides the OTHER
                // off-diagonal coefficient not available
                // on the owning rank. Only -bC is valid.
                // flipRev=true: local=can_nei → -bC=lower
                // flipRev=false: local=can_own → -bC=upper
                scalarList myRevUpper(nMyRevPF, 0);
                scalarList myRevLower(nMyRevPF, 0);
                labelList myRevRedIdx(nMyRevPF);
                for (label i = 0; i < nMyRevPF; i++)
                {
                    label pi = parRedProcPatchRev[i];
                    label fi = parRedProcFaceRev[i];
                    scalar negBC =
                        -UEqnSolve.boundaryCoeffs()
                            [pi][fi].component(0);
                    if (parRedProcFlippedRev[i])
                    {
                        // local=can_nei → -bC=lower
                        myRevLower[i] = negBC;
                    }
                    else
                    {
                        // local=can_own → -bC=upper
                        myRevUpper[i] = negBC;
                    }
                    myRevRedIdx[i] =
                        parRedProcRedIdxRev[i];
                }

                // Iterative solve (all ranks participate)
                UEqnSolve.solve();
                Info<< "Iterative PBiCGStab momentum "
                    << "(full mesh): "
                    << nCells << " cells" << endl;

                // 2. Per-cell data (per component)
                const label nMyCells = parRedCells.size();

                // Gather face data to rank 0
                List<scalarList> allFaceUpper(
                    Pstream::nProcs());
                List<scalarList> allFaceLower(
                    Pstream::nProcs());
                List<labelList> allFaceRedIdx(
                    Pstream::nProcs());
                allFaceUpper[Pstream::myProcNo()] =
                    myFaceUpper;
                allFaceLower[Pstream::myProcNo()] =
                    myFaceLower;
                allFaceRedIdx[Pstream::myProcNo()] =
                    myFaceRedIdx;
                Pstream::gatherList(allFaceUpper);
                Pstream::gatherList(allFaceLower);
                Pstream::gatherList(allFaceRedIdx);

                // Gather reverse coefficients (both
                // upper and lower — each face has one
                // nonzero, filling the slot the owner
                // rank couldn't provide).
                List<scalarList> allRevUpper(
                    Pstream::nProcs());
                List<scalarList> allRevLower(
                    Pstream::nProcs());
                List<labelList> allRevRedIdx(
                    Pstream::nProcs());
                allRevUpper[Pstream::myProcNo()] =
                    myRevUpper;
                allRevLower[Pstream::myProcNo()] =
                    myRevLower;
                allRevRedIdx[Pstream::myProcNo()] =
                    myRevRedIdx;
                Pstream::gatherList(allRevUpper);
                Pstream::gatherList(allRevLower);
                Pstream::gatherList(allRevRedIdx);

                // Per-component solve
                for (direction cmpt = 0; cmpt < 3; cmpt++)
                {
                    // Extract per-cell full diag + source
                    // directly (like serial path).
                    scalarList myFullDiag(nMyCells);
                    scalarList myFullSource(nMyCells);
                    scalarList myKahanNSD(nMyCells);
                    scalarList myPsi(nMyCells);

                    {
                        // Kahan-summed diagonal: negSumDiag
                        // accumulates in local face order
                        // (different between parallel and
                        // serial) → ~1 ULP error. Kahan makes
                        // it order-independent to ~nε².
                        scalarField localDiag(
                            UEqnSolve.diag());
                        scalarField localSource(
                            nCells, 0);

                        // Compute Kahan correction for
                        // negSumDiag: kahan_nsd - std_nsd.
                        // Combined with boundary iC in single
                        // Kahan accumulator per cell.
                        scalarField kahanNSD(nCells, 0);
                        scalarField stdNSD(nCells, 0);
                        scalarField compNSD(nCells, 0);
                        {
                            const labelUList& ownK =
                                mesh.faceOwner();
                            const labelUList& neiK =
                                mesh.faceNeighbour();
                            const label nIF =
                                mesh.nInternalFaces();
                            for (label f = 0; f < nIF; f++)
                            {
                                // Owner: -lower
                                scalar vO = -fullLower[f];
                                stdNSD[ownK[f]] += vO;
                                {
                                    scalar y = vO
                                        - compNSD[ownK[f]];
                                    scalar t =
                                        kahanNSD[ownK[f]] + y;
                                    compNSD[ownK[f]] =
                                        (t - kahanNSD[ownK[f]])
                                        - y;
                                    kahanNSD[ownK[f]] = t;
                                }
                                // Neighbour: -upper
                                scalar vN = -fullUpper[f];
                                stdNSD[neiK[f]] += vN;
                                {
                                    scalar y = vN
                                        - compNSD[neiK[f]];
                                    scalar t =
                                        kahanNSD[neiK[f]] + y;
                                    compNSD[neiK[f]] =
                                        (t - kahanNSD[neiK[f]])
                                        - y;
                                    kahanNSD[neiK[f]] = t;
                                }
                            }
                        }

                        // Extract source component
                        const vectorField& sv =
                            UEqnSolve.source();
                        forAll(localSource, ci2)
                            localSource[ci2] =
                                sv[ci2].component(cmpt);

                        // Add BC to diag and source.
                        // Boundary iC also Kahan-summed
                        // (combined with negSumDiag).
                        // Canonical boundary-lift order (strict-0, 2026-07-07)
                        labelList liftOrd12;
                        {
                            wordList pn12(mesh.boundaryMesh().names());
                            liftOrd12 = sortedOrder(pn12);
                        }
                        forAll(liftOrd12, poi12)
                        {
                            const label patchi = liftOrd12[poi12];
                            const vectorField& iC =
                                UEqnSolve.internalCoeffs()
                                    [patchi];
                            const vectorField& bC =
                                UEqnSolve.boundaryCoeffs()
                                    [patchi];
                            const labelList& fc =
                                mesh.boundary()[patchi]
                                    .faceCells();
                            bool isCoupled =
                                mesh.boundaryMesh()[patchi]
                                    .coupled();
                            forAll(fc, fi)
                            {
                                scalar icV =
                                    iC[fi].component(cmpt);
                                localDiag[fc[fi]] += icV;
                                // Kahan accumulate iC
                                stdNSD[fc[fi]] += icV;
                                {
                                    scalar y = icV
                                        - compNSD[fc[fi]];
                                    scalar t =
                                        kahanNSD[fc[fi]] + y;
                                    compNSD[fc[fi]] =
                                        (t - kahanNSD[fc[fi]])
                                        - y;
                                    kahanNSD[fc[fi]] = t;
                                }
                                if (!isCoupled)
                                    localSource[fc[fi]] +=
                                        bC[fi].component(
                                            cmpt);
                            }
                        }

                        // Apply Kahan correction to diagonal
                        // diag = temporal + stdNSD → replace
                        // with temporal + kahanNSD
                        scalar maxKahanD = 0;
                        forAll(localDiag, c2)
                        {
                            scalar corr =
                                kahanNSD[c2] - stdNSD[c2];
                            localDiag[c2] += corr;
                            maxKahanD = max(maxKahanD,
                                mag(corr));
                        }
                        if (cmpt == 0)
                            Info<< "  Kahan UEqn diag corr: "
                                << "max=" << maxKahanD
                                << endl;

                        forAll(parRedCells, ci)
                        {
                            label cell = parRedCells[ci];
                            myFullDiag[ci] =
                                localDiag[cell];
                            myFullSource[ci] =
                                localSource[cell];
                            myKahanNSD[ci] =
                                kahanNSD[cell];
                        }
                    }

                    // Psi after iterative solve
                    forAll(parRedCells, ci)
                        myPsi[ci] =
                            U[parRedCells[ci]]
                                .component(cmpt);

                    // Gather cell data
                    List<scalarList> allFullDiag(
                        Pstream::nProcs());
                    List<scalarList> allFullSource(
                        Pstream::nProcs());
                    List<scalarList> allPsi(
                        Pstream::nProcs());
                    List<scalarList> allKahanNSD(
                        Pstream::nProcs());
                    List<labelList> allCellSubIdx(
                        Pstream::nProcs());
                    allFullDiag[Pstream::myProcNo()] =
                        myFullDiag;
                    allFullSource[Pstream::myProcNo()] =
                        myFullSource;
                    allPsi[Pstream::myProcNo()] = myPsi;
                    allKahanNSD[Pstream::myProcNo()] =
                        myKahanNSD;
                    allCellSubIdx[Pstream::myProcNo()] =
                        parRedCellSubIdx;
                    Pstream::gatherList(allFullDiag);
                    Pstream::gatherList(allFullSource);
                    Pstream::gatherList(allPsi);
                    Pstream::gatherList(allKahanNSD);
                    Pstream::gatherList(allCellSubIdx);

                    // Rank 0: reconstruct + solve
                    scalarField redPsi(nSubsetCells, 0);
                    if (Pstream::master())
                    {
                        // Place face coefficients
                        scalarField redUpper(
                            nReducedFaces, 0);
                        scalarField redLower(
                            nReducedFaces, 0);
                        // Owned faces (internal + owned proc)
                        forAll(allFaceRedIdx, pi)
                        {
                            forAll(allFaceRedIdx[pi], fi)
                            {
                                label ri =
                                    allFaceRedIdx[pi][fi];
                                redUpper[ri] =
                                    allFaceUpper[pi][fi];
                                redLower[ri] =
                                    allFaceLower[pi][fi];
                            }
                        }
                        // Reverse proc faces fill the slot
                        // the owner couldn't provide.
                        // += works because the missing slot
                        // was set to 0 by owner; reverse adds
                        // the correct -bC value. The already-
                        // filled slot gets += 0 (no-op).
                        forAll(allRevRedIdx, pi)
                        {
                            forAll(allRevRedIdx[pi], fi)
                            {
                                label ri =
                                    allRevRedIdx[pi][fi];
                                redUpper[ri] +=
                                    allRevUpper[pi][fi];
                                redLower[ri] +=
                                    allRevLower[pi][fi];
                            }
                        }

                        // Canonical Kahan diagonal.
                        // Each rank's Kahan NSD used local
                        // face order. Recompute in canonical
                        // (reduced) face order and correct.
                        const labelUList& rOwn =
                            reducedAddrPtr->lowerAddr();
                        const labelUList& rNei =
                            reducedAddrPtr->upperAddr();

                        // Place gathered values
                        scalarField redDiag(
                            nSubsetCells, 0);
                        scalarField redSource(
                            nSubsetCells, 0);
                        scalarField gathKahan(
                            nSubsetCells, 0);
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
                                gathKahan[si] =
                                    allKahanNSD[pi][ci];
                            }
                        }

                        // Canonical Kahan NSD from reduced
                        // faces. Owner: -lower, Nei: -upper.
                        scalarField canonNSD(
                            nSubsetCells, 0);
                        scalarField compCN(
                            nSubsetCells, 0);
                        for (label rf = 0;
                             rf < nReducedFaces; rf++)
                        {
                            label o = rOwn[rf];
                            label n = rNei[rf];
                            // Owner: -lower
                            {
                                scalar v = -redLower[rf];
                                scalar y = v - compCN[o];
                                scalar t = canonNSD[o] + y;
                                compCN[o] =
                                    (t - canonNSD[o]) - y;
                                canonNSD[o] = t;
                            }
                            // Neighbour: -upper
                            {
                                scalar v = -redUpper[rf];
                                scalar y = v - compCN[n];
                                scalar t = canonNSD[n] + y;
                                compCN[n] =
                                    (t - canonNSD[n]) - y;
                                canonNSD[n] = t;
                            }
                        }

                        // Correct interior diag; ghost
                        // cells left as gathered (overwritten
                        // by DirectSolver anyway).
                        if (cmpt == 0)
                        {
                            scalar maxCorr = 0;
                            for (label i = 0;
                                 i < nSubsetCells; i++)
                            {
                                if (!isGhostReduced[i])
                                {
                                    scalar c = canonNSD[i]
                                        - gathKahan[i];
                                    redDiag[i] += c;
                                    maxCorr = max(maxCorr,
                                        mag(c));
                                }
                            }
                            Info<< "  Canon Kahan UEqn"
                                << " diag corr: max="
                                << maxCorr << endl;
                        }
                        else
                        {
                            for (label i = 0;
                                 i < nSubsetCells; i++)
                            {
                                if (!isGhostReduced[i])
                                {
                                    redDiag[i] +=
                                        canonNSD[i]
                                        - gathKahan[i];
                                }
                            }
                        }

                        // Place psi
                        forAll(allCellSubIdx, pi)
                        {
                            forAll(allCellSubIdx[pi], ci)
                            {
                                label si =
                                    allCellSubIdx[pi][ci];
                                redPsi[si] =
                                    allPsi[pi][ci];
                            }
                        }

                        // Debug: per-rank hash contributions
                        {
                            label nZeroU=0, nZeroL=0;
                            forAll(redUpper, fi)
                            {
                                if (mag(redUpper[fi])<VSMALL)
                                    nZeroU++;
                                if (mag(redLower[fi])<VSMALL)
                                    nZeroL++;
                            }
                            // Per-rank internal face hash
                            forAll(allFaceRedIdx, pi)
                            {
                                double puH=0, plH=0;
                                forAll(allFaceRedIdx[pi], fi)
                                {
                                    label ri =
                                        allFaceRedIdx[pi][fi];
                                    puH +=
                                        allFaceUpper[pi][fi]
                                      * (ri+1);
                                    plH +=
                                        allFaceLower[pi][fi]
                                      * (ri+1);
                                }
                                if (allFaceRedIdx[pi].size()>0)
                                Info<< "  FACEHASH rank "
                                    << pi
                                    << " n="
                                    << allFaceRedIdx[pi].size()
                                    << " uH=" << puH
                                    << " lH=" << plH
                                    << endl;
                            }
                            // Rev hash
                            forAll(allRevRedIdx, pi)
                            {
                                double ruH=0, rlH=0;
                                forAll(allRevRedIdx[pi], fi)
                                {
                                    label ri =
                                        allRevRedIdx[pi][fi];
                                    ruH +=
                                        allRevUpper[pi][fi]
                                      * (ri+1);
                                    rlH +=
                                        allRevLower[pi][fi]
                                      * (ri+1);
                                }
                                if (allRevRedIdx[pi].size()>0)
                                Info<< "  REVHASH rank "
                                    << pi
                                    << " n="
                                    << allRevRedIdx[pi].size()
                                    << " uH=" << ruH
                                    << " lH=" << rlH
                                    << endl;
                            }
                            Info<< "  nZeroU="<<nZeroU
                                << " nZeroL="<<nZeroL
                                << " nFaces="
                                << redUpper.size()
                                << endl;
                            // Dump face values at
                            // specific positions
                            {
                                label nF = redUpper.size();
                                labelList probes;
                                probes.append(0);
                                probes.append(1);
                                probes.append(nF/4);
                                probes.append(nF/2);
                                probes.append(3*nF/4);
                                probes.append(nF-2);
                                probes.append(nF-1);
                                for (const label fi3 : probes)
                                    Info<< "  PAR u["<<fi3<<"]="
                                        << redUpper[fi3]
                                        << " l["<<fi3<<"]="
                                        << redLower[fi3]
                                        << endl;
                            }
                        }

                        // Debug: print parallel UEqn reduced stats
                        {
                            scalar dMin=GREAT, dMax=-GREAT, dSum=0;
                            scalar sMin=GREAT, sMax=-GREAT, sSum=0;
                            scalar psiSum=0;
                            label nZeroD=0, nGhostPsi=0;
                            for (label i=0; i<nSubsetCells; i++)
                            {
                                if (mag(redDiag[i])<SMALL)
                                    nZeroD++;
                                dMin=min(dMin,redDiag[i]);
                                dMax=max(dMax,redDiag[i]);
                                dSum+=redDiag[i];
                                sMin=min(sMin,redSource[i]);
                                sMax=max(sMax,redSource[i]);
                                sSum+=redSource[i];
                                psiSum+=redPsi[i];
                                if (isGhostReduced[i])
                                    nGhostPsi++;
                            }
                            scalar uSum=0,lSum=0;
                            forAll(redUpper,fi)
                            {
                                uSum+=redUpper[fi];
                                lSum+=redLower[fi];
                            }
                            // Address hash
                            label ownHash=0,neiHash=0;
                            label ghostHash2=0;
                            for (label f=0;f<rOwn.size();f++)
                            {
                                ownHash += rOwn[f]*(f+1);
                                neiHash += rNei[f]*(f+1);
                            }
                            forAll(reducedGhostCells,i)
                                ghostHash2 +=
                                    reducedGhostCells[i]*(i+1);
                            Info<< "  PAR MUMPS U" << cmpt
                                << " diag: [" << dMin
                                << ", " << dMax
                                << "] sum=" << dSum
                                << " nZeroD=" << nZeroD
                                << nl
                                << "  PAR MUMPS U" << cmpt
                                << " source: [" << sMin
                                << ", " << sMax
                                << "] sum=" << sSum
                                << nl
                                << "  PAR MUMPS U" << cmpt
                                << " upper sum=" << uSum
                                << " lower sum=" << lSum
                                << " nFaces="
                                << redUpper.size()
                                << nl
                                << "  PAR MUMPS U" << cmpt
                                << " psi sum=" << psiSum
                                << " nGhost=" << nGhostPsi
                                << nl
                                << "  PAR MUMPS U" << cmpt
                                << " ownHash=" << ownHash
                                << " neiHash=" << neiHash
                                << " ghostHash="
                                << ghostHash2
                                << " nGhostCells="
                                << reducedGhostCells.size()
                                << endl;
                            // Position-weighted hash
                            double dHash=0, sHash=0,
                                   uHash2=0, lHash2=0,
                                   pHash=0;
                            for (label i=0;i<nSubsetCells;i++)
                            {
                                dHash += redDiag[i]*(i+1);
                                sHash +=
                                    redSource[i]*(i+1);
                                pHash += redPsi[i]*(i+1);
                            }
                            forAll(redUpper,fi)
                            {
                                uHash2 +=
                                    redUpper[fi]*(fi+1);
                                lHash2 +=
                                    redLower[fi]*(fi+1);
                            }
                            Info<< "  PAR MUMPS U" << cmpt
                                << " dHash=" << dHash
                                << " sHash=" << sHash
                                << " pHash=" << pHash
                                << " uHash=" << uHash2
                                << " lHash=" << lHash2
                                << endl;
                            // Dump first 3 elements
                            Info<< "  PAR MUMPS U" << cmpt
                                << " diag[0-2]="
                                << redDiag[0] << " "
                                << redDiag[1] << " "
                                << redDiag[2]
                                << " src[0-2]="
                                << redSource[0] << " "
                                << redSource[1] << " "
                                << redSource[2]
                                << endl;
                        }

                        if (cmpt == 0)
                        {
                            // Dump MUMPS U0 system
                            // (step 1 only)
                            if (runTime.timeIndex() == 1)
                            {
                                mkDir("mumps_debug");
                                {
                                    std::ofstream of(
                                        "mumps_debug/"
                                        "u0_diag.bin",
                                        std::ios::binary);
                                    of.write(
                                        reinterpret_cast<
                                        const char*>(
                                        redDiag.cdata()),
                                        nSubsetCells
                                        * sizeof(scalar));
                                }
                                {
                                    std::ofstream of(
                                        "mumps_debug/"
                                        "u0_source.bin",
                                        std::ios::binary);
                                    of.write(
                                        reinterpret_cast<
                                        const char*>(
                                        redSource.cdata()),
                                        nSubsetCells
                                        * sizeof(scalar));
                                }
                                {
                                    std::ofstream of(
                                        "mumps_debug/"
                                        "u0_upper.bin",
                                        std::ios::binary);
                                    of.write(
                                        reinterpret_cast<
                                        const char*>(
                                        redUpper.cdata()),
                                        nReducedFaces
                                        * sizeof(scalar));
                                }
                                {
                                    std::ofstream of(
                                        "mumps_debug/"
                                        "u0_lower.bin",
                                        std::ios::binary);
                                    of.write(
                                        reinterpret_cast<
                                        const char*>(
                                        redLower.cdata()),
                                        nReducedFaces
                                        * sizeof(scalar));
                                }
                                {
                                    std::ofstream of(
                                        "mumps_debug/"
                                        "u0_psi.bin",
                                        std::ios::binary);
                                    of.write(
                                        reinterpret_cast<
                                        const char*>(
                                        redPsi.cdata()),
                                        nSubsetCells
                                        * sizeof(scalar));
                                }
                                Info<< "  Dumped MUMPS U0"
                                    << " system to"
                                    << " mumps_debug/"
                                    << endl;
                            }

                            directUReduced.solve(
                                redDiag,
                                redUpper,
                                redLower,
                                redSource,
                                redPsi,
                                reducedGhostCells,
                                isGhostReduced,
                                *reducedAddrPtr,
                                nSubsetCells
                            );
                        }
                        else
                        {
                            // Subtract ghost coupling
                            for (label f = 0;
                                 f < nReducedFaces; f++)
                            {
                                label o = rOwn[f];
                                label n = rNei[f];
                                if (!isGhostReduced[o]
                                    && isGhostReduced[n])
                                    redSource[o] -=
                                        redUpper[f]
                                      * redPsi[n];
                                else if (
                                    isGhostReduced[o]
                                    && !isGhostReduced[n])
                                    redSource[n] -=
                                        redLower[f]
                                      * redPsi[o];
                            }
                            directUReduced.solveRHSOnly(
                                redSource,
                                redPsi,
                                isGhostReduced,
                                nSubsetCells
                            );
                        }
                    }

                    // Debug: MUMPS result on rank 0
                    if (Pstream::master())
                    {
                        scalar pMin=GREAT,pMax=-GREAT;
                        scalar pSum=0;
                        label nI=0;
                        for (label i=0;i<nSubsetCells;i++)
                        {
                            if (!isGhostReduced[i])
                            {
                                pMin=min(pMin,redPsi[i]);
                                pMax=max(pMax,redPsi[i]);
                                pSum+=redPsi[i];
                                nI++;
                            }
                        }
                        Info<< "  PAR MUMPS U" << cmpt
                            << " result: ["
                            << pMin << ", " << pMax
                            << "] sum=" << pSum
                            << " nInterior=" << nI
                            << endl;
                    }

                    // Scatter results back
                    Pstream::broadcast(redPsi);

                    // Overwrite local interior cells
                    forAll(parRedCells, ci)
                    {
                        label subI =
                            parRedCellSubIdx[ci];
                        if (!isGhostReduced[subI])
                            U[parRedCells[ci]]
                                .component(cmpt) =
                                redPsi[subI];
                    }

                    Info<< "Direct solver (MUMPS LU, "
                        << "parallel reduced) "
                        << cmptNames[cmpt] << ": "
                        << nSubsetCells << " cells"
                        << endl;
                }
            }

            U.correctBoundaryConditions();

            // Restore non-subset U
            if (old_U_nonsubset.size() > 0)
            {
                forAll(nonSubsetCells, i)
                    U[nonSubsetCells[i]] = old_U_nonsubset[i];
            }
        }
        else
        {
            // --- Pure MUMPS full-mesh solve (no reduced system) ---
            fvVectorMatrix UEqnSolve(UEqn);
            UEqnSolve.source() -= kahanGradPxV;

            const scalarField& upperK = UEqnSolve.upper();
            const bool asymm = UEqnSolve.asymmetric();
            const scalarField& lowerK = asymm
                ? UEqnSolve.lower() : upperK;

            labelList emptyGhostCells;
            boolList noGhost(nCells, false);

            for (direction cmpt = 0; cmpt < 3; cmpt++)
            {
                scalarField sourceBC(nCells);
                {
                    const vectorField& sv = UEqnSolve.source();
                    forAll(sourceBC, i)
                        sourceBC[i] = sv[i].component(cmpt);
                }
                // Canonical boundary-lift order (strict-0, 2026-07-07)
                labelList liftOrd13;
                {
                    wordList pn13(mesh.boundaryMesh().names());
                    liftOrd13 = sortedOrder(pn13);
                }
                forAll(liftOrd13, poi13)
                {
                    const label patchi = liftOrd13[poi13];
                    const vectorField& bC =
                        UEqnSolve.boundaryCoeffs()[patchi];
                    const labelList& fc =
                        mesh.boundary()[patchi].faceCells();
                    forAll(fc, fi)
                        sourceBC[fc[fi]] += bC[fi].component(cmpt);
                }

                scalarField psi(U.primitiveField().component(cmpt));

                if (cmpt == 0)
                {
                    scalarField diagBC(UEqnSolve.diag());
                    // Canonical boundary-lift order (strict-0, 2026-07-07)
                    labelList liftOrd14;
                    {
                        wordList pn14(mesh.boundaryMesh().names());
                        liftOrd14 = sortedOrder(pn14);
                    }
                    forAll(liftOrd14, poi14)
                    {
                        const label patchi = liftOrd14[poi14];
                        const vectorField& iC =
                            UEqnSolve.internalCoeffs()[patchi];
                        const labelList& fc =
                            mesh.boundary()[patchi].faceCells();
                        forAll(fc, fi)
                            diagBC[fc[fi]] +=
                                iC[fi].component(cmpt);
                    }

                    directU.solve(
                        diagBC,
                        upperK,
                        lowerK,
                        sourceBC,
                        psi,
                        emptyGhostCells,
                        noGhost,
                        mesh.lduAddr(),
                        nCells
                    );
                }
                else
                {
                    directU.solveRHSOnly(
                        sourceBC,
                        psi,
                        noGhost,
                        nCells
                    );
                }

                U.primitiveFieldRef().replace(cmpt, psi);

                Info<< "Direct solver (MUMPS LU) "
                    << cmptNames[cmpt] << ": "
                    << nCells << " cells" << endl;
            }
        }

        U.correctBoundaryConditions();
    }
    // --- STANDARD GHOST MODE: row elimination + solve ---
    else if (useGhostCells)
    {
        const labelList& ghostCellIds = mesh.cellZones()["ghostCells"];
        const cellList& cells = mesh.cells();
        const labelList& own = mesh.owner();
        const labelList& nei = mesh.neighbour();

        vectorField ghostUValues(ghostCellIds.size());
        if (perIterationGhost)
        {
            fileName uFile = currentGhostDir / "U_predicted";
            if (!isFile(uFile))
            {
                uFile = currentGhostDir / "U";
            }
            IFstream isU(uFile);
            if (isU.good())
            {
                token firstToken(isU);
                if (
                    firstToken.isWord()
                 && firstToken.wordToken() == "FoamFile"
                )
                {
                    dictionary headerDict(isU);
                    word fmt = headerDict.getOrDefault<word>(
                        "format", "ascii"
                    );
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
                    ghostUValues[i] = ghostU[ghostDataIndex[i]];
                    U[ghostCellIds[i]] = ghostUValues[i];
                }
            }
            else
            {
                forAll(ghostCellIds, i)
                {
                    ghostUValues[i] = U[ghostCellIds[i]];
                }
            }
        }
        else
        {
            forAll(ghostCellIds, i)
            {
                ghostUValues[i] = U[ghostCellIds[i]];
            }
        }

        fvVectorMatrix UEqnSolve(UEqn);
        UEqnSolve.source() -=
            fvc::grad(p)().primitiveField() * mesh.V();

        scalarField& Diag = UEqnSolve.diag();
        vectorField& Source = UEqnSolve.source();
        scalarField& Upper = UEqnSolve.upper();
        scalarField& Lower = UEqnSolve.lower();

        forAll(ghostCellIds, i)
        {
            const label celli = ghostCellIds[i];
            const vector value = ghostUValues[i];

            for (const label facei : cells[celli])
            {
                if (facei < mesh.nInternalFaces())
                {
                    if (celli == own[facei])
                    {
                        Source[nei[facei]] -= Lower[facei] * value;
                    }
                    else
                    {
                        Source[own[facei]] -= Upper[facei] * value;
                    }
                    Upper[facei] = scalar(0);
                    Lower[facei] = scalar(0);
                }
            }

            Source[celli] = Diag[celli] * value;
        }

        UEqnSolve.solve();
    }
    else
    {
        solve(UEqn == -fvc::grad(p));
    }
    fvOptions.correct(U);
}

// OPDUMP: after the momentum predictor
if (resimOpDump::on(runTime.timeIndex() - runTime.startTimeIndex()) && pimple.firstIter())
{
    resimOpDump::geo(runTime.timeIndex() - runTime.startTimeIndex(), 0, "Upred", U);
}
