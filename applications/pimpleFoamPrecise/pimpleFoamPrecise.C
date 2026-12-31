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

Application
    pimpleFoamPrecise

Group
    grpIncompressibleSolvers

Description
    Transient solver for incompressible, turbulent flow of Newtonian fluids
    on a moving mesh.

    Modified from pimpleFoam to register the intermediate velocity HbyA
    (u*) in the objectRegistry, enabling function objects to access the
    pre-pressure-correction velocity for precise subdomain boundary data
    extraction (Wu, Zaki, Meneveau, Phys. Rev. Fluids 5, 064607, 2020).

    \heading Solver details
    The solver uses the PIMPLE (merged PISO-SIMPLE) algorithm to solve the
    continuity equation:

        \f[
            \div \vec{U} = 0
        \f]

    and momentum equation:

        \f[
            \ddt{\vec{U}} + \div \left( \vec{U} \vec{U} \right) - \div \gvec{R}
          = - \grad p + \vec{S}_U
        \f]

    Where:
    \vartable
        \vec{U} | Velocity
        p       | Pressure
        \vec{R} | Stress tensor
        \vec{S}_U | Momentum source
    \endvartable

    Sub-models include:
    - turbulence modelling, i.e. laminar, RAS or LES
    - run-time selectable MRF and finite volume options, e.g. explicit porosity

    \heading Required fields
    \plaintable
        U       | Velocity [m/s]
        p       | Kinematic pressure, p/rho [m2/s2]
        \<turbulence fields\> | As required by user selection
    \endplaintable

    \heading Registered fields
    \plaintable
        HbyA    | Intermediate velocity H(U)/A (pre-pressure-correction) [m/s]
    \endplaintable

Note
   The motion frequency of this solver can be influenced by the presence
   of "updateControl" and "updateInterval" in the dynamicMeshDict.

\*---------------------------------------------------------------------------*/

// PETSc must be included before OpenFOAM headers to avoid
// pow() overload ambiguity between petscmath.h and OpenFOAM.
#include <petscksp.h>

#include "fvCFD.H"
#include "resimPressureFvPatchField.H"   // stage 45: the flux-consistent inflow gradient of the rim
#include "resimInternalFaceFvPatchVectorField.H"   // stage 52: the internal-face rim of U (the rim phiHbyA in pEqn.H)
#include "resimOpDump.H"   // OPDUMP: the operator dump of the first step(s) (RESIM_OPDUMP)
#include "resimOuterFlux.H"   // stage 54: the source flux on the outer faces of a mode-2 band (pEqn.H)
#include "corotFrame.H"       // stage 2: the co-rotating frame, variant A (createCorotFrame.H, pEqn.H)
#include "resimLegacy.H"      // v1.2: controlDict resimLegacy, the resimFoam v1.1 compatibility switch
#include "dynamicFvMesh.H"
#include "cyclicAMIPolyPatch.H"   // v1.2: a sliding interface inside a mode-3 window (replayCorrectPhi)
#include "singlePhaseTransportModel.H"
#include "turbulentTransportModel.H"
#include "pimpleControl.H"
#include "uniformDimensionedFields.H"
#include "CorrectPhi.H"
#include "fvOptions.H"
#include "localEulerDdtScheme.H"
#include "fvcSmooth.H"
#include "wallDist.H"
#include "IFstream.H"
#include "OFstream.H"
#include "labelIOList.H"
#include <tuple>
#include <cstdint>
#include <cmath>
#include <algorithm>
#include <fstream>
#include <sstream>
#include <cstdlib>
#ifdef _OPENMP
#include <omp.h>
#endif
#include "GAMGAgglomeration.H"
#include "directSolve.H"
#include "Tuple2.H"
#include "boundBox.H"
#include "extractionRegion.H"
#include "processorPolyPatch.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

int main(int argc, char *argv[])
{
    argList::addNote
    (
        "Bit-exact (strict-0) PIMPLE solver for resimFoam window replay.\n"
        "\n"
        "Transient solver for incompressible, turbulent flow of Newtonian\n"
        "fluids on a moving mesh; registers HbyA (intermediate velocity) so the\n"
        "resimExtract function object can dump it.  The 'Precise' path replaces\n"
        "PIMPLE's iterative linear solves with exact PETSc/MUMPS direct solves,\n"
        "so a windowed subset reproduces the full-domain source bit-for-bit\n"
        "(max|diff| = 0).\n"
        "\n"
        "Enabled per-run in the PIMPLE sub-dict of fvSolution:\n"
        "  directSolver        replace iterative solves with PETSc/MUMPS direct\n"
        "                      solves (the strict-0 path)\n"
        "  directFactorReuse   reuse the MUMPS factor when the candidate matrix\n"
        "                      is bitwise identical (fewer factorizations)\n"
        "  directSolverCensus  print a per-call MUMPS factor/solve census (audit)\n"
        "\n"
        "Strict-0 at OMP_NUM_THREADS>1 needs a sequential-MUMPS PETSc build; see\n"
        "TODO.md and tutorials/squareCylinderFace/testcases/mode1-strict0."
    );

    #include "postProcess.H"

    #include "addCheckCaseOptions.H"
    #include "setRootCaseLists.H"
    #include "createTime.H"
    #include "createDynamicFvMesh.H"
    #include "initContinuityErrs.H"
    #include "createDyMControls.H"

    // Ghost overwrite mode selector (PIMPLE dict key, default true = bit-exact).
    // Read EARLY so it can gate both the serial-mesh-geometry fix below and
    // the ghost-cell-geometry fix later — both are bit-exact prerequisites
    // (identical IC and ghost-layer cell centres) and are skipped in clean
    // mode-2 where the subset's local geometry is acceptable.
    //   true  → write/overwrite 6 fields per ghost step: HbyA, p, nut, U,
    //           U_predicted, rAU. Preserves mode-1 (MUMPS reduced) and mode-2
    //           bit-exact paths exactly.
    //   false → write/overwrite 3 fields per ghost step: HbyA, p, nut.
    //           Clean mode-2 statistical reconstruction: HbyA constrains the
    //           momentum predictor at ghost cells, the subset's local pEqn
    //           computes its own pressure correction, U at ghost cells follows
    //           from HbyA − rAU·∇p naturally, so continuity is preserved at the
    //           ghost-interior interface. ~50% reduction in per-iter ghost data.
    const bool bitExactGhostOverwrite =
        pimple.dict().getOrDefault<bool>("bitExactGhostOverwrite", true);

    // Initialize PETSc after OpenFOAM's MPI initialization.
    // Disable PETSc's FP exception trapping (debug build enables it by
    // default) to avoid spurious traps during MUMPS factorization.
    PetscInitializeNoArguments();
    PetscSetFPTrap(PETSC_FP_TRAP_OFF);

    // g3-parallel-port thread-width banner. The execution-model law:
    // dump on one rank only; replay single process, same OpenMP thread
    // count, same OpenMP/OpenBLAS library. Threads act in (a) the MUMPS
    // numerical phases through the threaded OpenBLAS that PETSc links
    // (openblas-pthreads reads OMP_NUM_THREADS at startup), and (b) the
    // bit-safe per-element loops marked "omp parallel for" in this code
    // base (pure copies / element-wise ops: byte-identical at any width).
#ifdef _OPENMP
    {
        const char* ompEnv = getenv("OMP_NUM_THREADS");
        Info<< "OpenMP width: max threads = " << omp_get_max_threads()
            << " (OMP_NUM_THREADS=" << (ompEnv ? ompEnv : "<unset>")
            << "); MUMPS/OpenBLAS + bit-safe per-element loops" << endl;
    }
#else
    Info<< "OpenMP width: compiled without OpenMP" << endl;
#endif

    // Save/load serial mesh cell geometry for parallel bitwise
    // reproducibility.  decomposePar changes the face ordering within
    // cells → cell centre/volume computation accumulates faces in a
    // different order → ~1 ULP differences.  These cascade through
    // deltaCoeffs, interpolation weights, matrix coefficients, rAU,
    // and finally MUMPS amplifies by the condition number (~12000)
    // giving ~2e-14 pressure error.
    //
    // Fix: serial run saves cell centres/volumes.  Parallel run reads
    // them and overwrites the decomposed mesh geometry BEFORE any
    // derived quantity (weights, deltaCoeffs) is computed.
    //
    // Gated on bitExactGhostOverwrite: bit-exact mode REQUIRES identical IC
    // cell geometry across serial/parallel; clean mode-2 statistical
    // reconstruction does not care about ULP-level geometry agreement.
    if (bitExactGhostOverwrite)
    {
        fileName geomBase =
            runTime.rootPath() / runTime.globalCaseName()
          / "constant" / "boundaryData";
        fileName ccPath = geomBase / "serialCellCentres.bin";
        fileName cvPath = geomBase / "serialCellVolumes.bin";

        if (!Pstream::parRun())
        {
            // Serial: save geometry (once, if files don't exist)
            if (!isFile(ccPath) || !isFile(cvPath))
            {
                mkDir(geomBase);
                const label nC = mesh.nCells();
                const vectorField& cc = mesh.cellCentres();
                const scalarField& cv = mesh.cellVolumes();
                {
                    std::ofstream ofs(
                        ccPath.c_str(), std::ios::binary);
                    ofs.write(
                        reinterpret_cast<const char*>(
                            cc.cdata()),
                        nC * sizeof(vector)
                    );
                }
                {
                    std::ofstream ofs(
                        cvPath.c_str(), std::ios::binary);
                    ofs.write(
                        reinterpret_cast<const char*>(
                            cv.cdata()),
                        nC * sizeof(scalar)
                    );
                }
                Info<< "Saved serial cell geometry: "
                    << nC << " cells" << endl;
            }
        }
        else
        {
            // Parallel: read serial geometry and overwrite
            if (isFile(ccPath) && isFile(cvPath))
            {
                // Read cellProcAddressing
                labelIOList cellProcAddr
                (
                    IOobject
                    (
                        "cellProcAddressing",
                        mesh.facesInstance(),
                        polyMesh::meshSubDir,
                        mesh,
                        IOobject::MUST_READ,
                        IOobject::NO_WRITE
                    )
                );

                // Determine serial cell count from file size
                const label serialNC =
                    fileSize(ccPath) / sizeof(vector);

                // Read serial geometry
                vectorField serialCC(serialNC);
                {
                    std::ifstream ifs(
                        ccPath.c_str(), std::ios::binary);
                    ifs.read(
                        reinterpret_cast<char*>(
                            serialCC.data()),
                        serialNC * sizeof(vector)
                    );
                }
                scalarField serialCV(serialNC);
                {
                    std::ifstream ifs(
                        cvPath.c_str(), std::ios::binary);
                    ifs.read(
                        reinterpret_cast<char*>(
                            serialCV.data()),
                        serialNC * sizeof(scalar)
                    );
                }

                // Trigger lazy computation so cache exists
                (void)mesh.cellCentres();
                (void)mesh.cellVolumes();

                vectorField& primC =
                    const_cast<vectorField&>(
                        mesh.cellCentres());
                scalarField& primV =
                    const_cast<scalarField&>(
                        mesh.cellVolumes());

                label nFixed = 0;
                forAll(cellProcAddr, localI)
                {
                    label serialI = cellProcAddr[localI];
                    if (primC[localI] != serialCC[serialI]
                     || primV[localI] != serialCV[serialI])
                    {
                        primC[localI] = serialCC[serialI];
                        primV[localI] = serialCV[serialI];
                        nFixed++;
                    }
                }

                Info<< "Fixed cell geometry from serial mesh: "
                    << nFixed << " / " << mesh.nCells()
                    << " cells corrected" << endl;

                // Fix processor patch deltaCoeffs and weights.
                // Processor patches compute these using split
                // half-deltas:  dp = Cf-C[own], dn = C[nei]-Cf
                // then delta = dp + dn.  This gives ~1 ULP
                // difference vs internal face delta = C[nei]-C[own].
                // Fix: exchange corrected cell centres, recompute
                // deltaCoeffs/weights using the internal-face formula.
                {
                    // Force lazy computation of caches so they
                    // exist for overwriting.
                    (void)mesh.deltaCoeffs();
                    (void)mesh.nonOrthDeltaCoeffs();
                    (void)mesh.weights();

                    const vectorField& C = mesh.cellCentres();
                    const surfaceVectorField& Sf = mesh.Sf();
                    const surfaceVectorField& Cf = mesh.Cf();
                    const surfaceScalarField& magSfF =
                        mesh.magSf();

                    surfaceScalarField& dcMut =
                        const_cast<surfaceScalarField&>(
                            mesh.deltaCoeffs());
                    surfaceScalarField& noDcMut =
                        const_cast<surfaceScalarField&>(
                            mesh.nonOrthDeltaCoeffs());
                    surfaceScalarField& wtMut =
                        const_cast<surfaceScalarField&>(
                            mesh.weights());

                    const polyBoundaryMesh& pbm =
                        mesh.boundaryMesh();

                    // Exchange corrected cell centres
                    PstreamBuffers pBufs(
                        Pstream::commsTypes::nonBlocking);
                    forAll(pbm, patchI)
                    {
                        if (isA<processorPolyPatch>(pbm[patchI]))
                        {
                            const processorPolyPatch& pp =
                                refCast<const processorPolyPatch>
                                    (pbm[patchI]);
                            const labelUList& fc =
                                mesh.boundary()[patchI]
                                    .faceCells();
                            vectorField ownC(fc.size());
                            forAll(fc, fi)
                                ownC[fi] = C[fc[fi]];
                            UOPstream toNbr(
                                pp.neighbProcNo(), pBufs);
                            toNbr << ownC;
                        }
                    }
                    pBufs.finishedSends();

                    label nProcFixed = 0;
                    forAll(pbm, patchI)
                    {
                        if (!isA<processorPolyPatch>(pbm[patchI]))
                            continue;
                        const processorPolyPatch& pp =
                            refCast<const processorPolyPatch>
                                (pbm[patchI]);
                        UIPstream fromNbr(
                            pp.neighbProcNo(), pBufs);
                        vectorField nbrC(fromNbr);

                        const labelUList& fc =
                            mesh.boundary()[patchI].faceCells();
                        fvsPatchScalarField& pDc =
                            dcMut.boundaryFieldRef()[patchI];
                        fvsPatchScalarField& pNoDc =
                            noDcMut.boundaryFieldRef()[patchI];
                        fvsPatchScalarField& pWt =
                            wtMut.boundaryFieldRef()[patchI];

                        forAll(fc, fi)
                        {
                            // Internal face formula
                            vector delta =
                                nbrC[fi] - C[fc[fi]];
                            vector sf =
                                Sf.boundaryField()[patchI][fi];
                            scalar msf =
                                magSfF.boundaryField()
                                    [patchI][fi];
                            vector nf = sf / msf;
                            vector cf =
                                Cf.boundaryField()[patchI][fi];

                            // deltaCoeffs (uncorrected)
                            scalar oldDc = pDc[fi];
                            pDc[fi] = 1.0 / max(
                                nf & delta,
                                0.05 / msf);

                            // nonOrthDeltaCoeffs (corrected)
                            scalar oldNoDc = pNoDc[fi];
                            pNoDc[fi] = 1.0 / max(
                                nf & delta,
                                0.05 * mag(delta));

                            // weights
                            scalar SfOwn = mag(
                                sf & (cf - C[fc[fi]]));
                            scalar SfNei = mag(
                                sf & (nbrC[fi] - cf));
                            scalar oldWt = pWt[fi];
                            pWt[fi] = SfNei
                                / (SfOwn + SfNei);

                            if (pDc[fi] != oldDc
                             || pNoDc[fi] != oldNoDc
                             || pWt[fi] != oldWt)
                                nProcFixed++;
                        }
                    }

                    Info<< "Fixed processor patch geometry: "
                        << nProcFixed << " faces corrected"
                        << endl;
                }
            }
        }
    }

    // Fix ghost cell geometry BEFORE createFields (which caches weights
    // via createPhi → fvc::flux → fvc::interpolate → mesh.weights()).
    // Must happen before ANY operation that triggers weight computation.
    //
    // Gated on bitExactGhostOverwrite: bit-exact mode REQUIRES identical
    // ghost-layer cell centres / volumes to source's (otherwise MUMPS or
    // PIMPLE assembly diverges at FP scale). Clean mode-2 is statistical
    // — small geometry differences at outermost ghosts are acceptable.
    //
    // Parallel-correct mapping: read the FULL global geometry file (size =
    // ghostCellMap.size() = global ghost count) and remap to local ghost
    // cells via cellProcAddressing[localCell] → serialCell → ghostCellMap
    // inverse → global geometry index. Same pattern used at line ~605 for
    // ghostDataIndex (the per-iter ghost data field mapping).
    if (bitExactGhostOverwrite)
    {
        const label ghostZoneId = mesh.cellZones().findZoneID("ghostCells");
        if (ghostZoneId >= 0)
        {
            fileName gBase =
                runTime.rootPath() / runTime.globalCaseName()
              / "constant" / "boundaryData" / "ghostCells";
            fileName ccPath  = gBase / "sourceCellCentres.bin";
            fileName cvPath  = gBase / "sourceCellVolumes.bin";
            fileName mapPath = gBase / "ghostCellMap";

            if (isFile(ccPath) && isFile(cvPath) && isFile(mapPath))
            {
                const labelList& ghostCellIds = mesh.cellZones()[ghostZoneId];
                const label nLocalGhost = ghostCellIds.size();

                // Read ghostCellMap (data index → serial cell index).
                labelList ghostCellMap;
                {
                    IFstream is(mapPath);
                    token tok(is);
                    if (tok.isWord() && tok.wordToken() == "FoamFile")
                    {
                        dictionary hdr(is);
                    }
                    else
                    {
                        is.putBack(tok);
                    }
                    is >> ghostCellMap;
                }
                const label nGlobalGhost = ghostCellMap.size();

                // Read FULL source geometry (global file).
                vectorField srcC(nGlobalGhost);
                {
                    std::ifstream ifs(ccPath.c_str(), std::ios::binary);
                    ifs.read(
                        reinterpret_cast<char*>(srcC.data()),
                        nGlobalGhost * sizeof(vector)
                    );
                }
                scalarField srcV(nGlobalGhost);
                {
                    std::ifstream ifs(cvPath.c_str(), std::ios::binary);
                    ifs.read(
                        reinterpret_cast<char*>(srcV.data()),
                        nGlobalGhost * sizeof(scalar)
                    );
                }

                // Trigger lazy computation so the cache exists to overwrite.
                (void)mesh.cellCentres();
                (void)mesh.cellVolumes();
                vectorField& primC =
                    const_cast<vectorField&>(mesh.cellCentres());
                scalarField& primV =
                    const_cast<scalarField&>(mesh.cellVolumes());

                label nFixed = 0;
                if (Pstream::parRun())
                {
                    // Build inverse: serial cell index → global ghost index.
                    Map<label> serialToGhostIdx;
                    forAll(ghostCellMap, gi)
                    {
                        serialToGhostIdx.insert(ghostCellMap[gi], gi);
                    }

                    // Read cellProcAddressing (local cell → serial cell).
                    labelIOList cellProcAddr
                    (
                        IOobject
                        (
                            "cellProcAddressing",
                            mesh.facesInstance(),
                            polyMesh::meshSubDir,
                            mesh,
                            IOobject::MUST_READ,
                            IOobject::NO_WRITE
                        )
                    );

                    forAll(ghostCellIds, i)
                    {
                        const label ci = ghostCellIds[i];
                        const label serialCell = cellProcAddr[ci];
                        auto iter = serialToGhostIdx.find(serialCell);
                        if (iter.good())
                        {
                            const label gi = iter.val();
                            if (primC[ci] != srcC[gi] || primV[ci] != srcV[gi])
                            {
                                primC[ci] = srcC[gi];
                                primV[ci] = srcV[gi];
                                nFixed++;
                            }
                        }
                    }
                }
                else
                {
                    // Serial: file order = zone order = identity mapping.
                    forAll(ghostCellIds, i)
                    {
                        const label ci = ghostCellIds[i];
                        if (primC[ci] != srcC[i] || primV[ci] != srcV[i])
                        {
                            primC[ci] = srcC[i];
                            primV[ci] = srcV[i];
                            nFixed++;
                        }
                    }
                }

                Info<< "Fixed ghost cell geometry from source: " << nFixed
                    << " / " << nLocalGhost
                    << " LOCAL ghost cells corrected (global file: "
                    << nGlobalGhost << ")"
                    << " (before createFields)" << endl;
            }
        }
    }

    #include "createFields.H"
    #include "createUfIfPresent.H"
    #include "createCorotFrame.H"
    #include "CourantNo.H"
    #include "setInitialDeltaT.H"

    // Diagnostic: dump lowerUpper wall-face geometry (Sf, magSf,
    // deltaCoeffs) and owner cellCentre for source-vs-subset diff.
    {
        const polyBoundaryMesh& bm = mesh.boundaryMesh();
        const label lupatch = bm.findPatchID("lowerUpper");
        if (lupatch >= 0)
        {
            mkDir("mumps_debug");
            const fvPatch& fvp = mesh.boundary()[lupatch];
            const vectorField& Sf =
                mesh.Sf().boundaryField()[lupatch];
            const scalarField& magSf =
                mesh.magSf().boundaryField()[lupatch];
            const scalarField& dc =
                mesh.deltaCoeffs().boundaryField()[lupatch];
            const labelUList& fc = fvp.faceCells();
            const vectorField& C = mesh.C();
            vectorField ownC(fc.size());
            forAll(fc, fi) ownC[fi] = C[fc[fi]];

            {
                std::ofstream of(
                    "mumps_debug/lu_Sf.bin",
                    std::ios::binary);
                of.write(
                    reinterpret_cast<const char*>(Sf.cdata()),
                    Sf.size() * sizeof(vector));
            }
            {
                std::ofstream of(
                    "mumps_debug/lu_magSf.bin",
                    std::ios::binary);
                of.write(
                    reinterpret_cast<const char*>(magSf.cdata()),
                    magSf.size() * sizeof(scalar));
            }
            {
                std::ofstream of(
                    "mumps_debug/lu_deltaCoeffs.bin",
                    std::ios::binary);
                of.write(
                    reinterpret_cast<const char*>(dc.cdata()),
                    dc.size() * sizeof(scalar));
            }
            {
                std::ofstream of(
                    "mumps_debug/lu_ownerCellCentres.bin",
                    std::ios::binary);
                of.write(
                    reinterpret_cast<const char*>(ownC.cdata()),
                    ownC.size() * sizeof(vector));
            }
            {
                std::ofstream of(
                    "mumps_debug/lu_faceCells.bin",
                    std::ios::binary);
                of.write(
                    reinterpret_cast<const char*>(fc.cdata()),
                    fc.size() * sizeof(label));
            }
            Info<< "Diagnostic: dumped lowerUpper geometry "
                << "(Sf/magSf/deltaCoeffs/ownerCC) for "
                << fc.size() << " faces" << endl;
        }

        // Diagnostic: dump outlet face centres for cross-mesh matching.
        // Used to map subset outlet face values ←→ source outlet face values.
        const label outpatch = bm.findPatchID("outlet");
        if (outpatch >= 0)
        {
            mkDir("mumps_debug");
            const fvPatch& fvp = mesh.boundary()[outpatch];
            const vectorField& Cf = mesh.Cf().boundaryField()[outpatch];
            {
                std::ofstream of(
                    "mumps_debug/outlet_Cf.bin",
                    std::ios::binary);
                of.write(
                    reinterpret_cast<const char*>(Cf.cdata()),
                    Cf.size() * sizeof(vector));
            }
            // Also dump U at outlet (for source: this is the source's
            // inletOutlet `value` field; for subset: subset's current value)
            {
                volVectorField& U =
                    const_cast<volVectorField&>
                    (mesh.lookupObject<volVectorField>("U"));
                const vectorField& Ub = U.boundaryField()[outpatch];
                std::ofstream of(
                    "mumps_debug/outlet_U.bin",
                    std::ios::binary);
                of.write(
                    reinterpret_cast<const char*>(Ub.cdata()),
                    Ub.size() * sizeof(vector));
            }
            Info<< "Diagnostic: dumped outlet Cf+U for "
                << fvp.size() << " faces" << endl;
        }
    }

    // Ghost cell overwrite: check if ghostCells zone exists.
    // Must be done BEFORE turbulence->validate() to save/restore ghost nut.
    const bool useGhostCells =
        mesh.cellZones().findZoneID("ghostCells") >= 0;

    // Stage 41: the flux state for the rim conditions (resimValue
    // relativeFluxStateAware): 1 while phi is absolute (the U evaluation after
    // the pressure solve), 0 otherwise (phi relative to the moving mesh)
    uniformDimensionedScalarField resimPhiAbsolute
    (
        IOobject("resimPhiAbsolute", runTime.constant(), mesh, IOobject::NO_READ, IOobject::NO_WRITE),
        dimensionedScalar(dimless, Zero)
    );

    // v1.2: controlDict resimLegacy true = every number-changing repair off
    // (resimFoam v1.1 exactly; see resimLegacy.H)
    const bool resimLegacyOn = resimLegacy::on(runTime);
    if (resimLegacyOn)
    {
        Info<< "controlDict resimLegacy true: the resimFoam v1.1 behaviour"
            << " (replay ddtCorr off, the v1.1 band flux, the v1.1 window"
            << " conditions)" << endl;
    }

    // Stage 37 (decision of 2026-10-21): a mode-3 window replay (rim
    // boundary conditions on oldInternalFaces, no ghost band) couples the
    // time derivative of the flux (ddtCorr) as the source does: without it the
    // first replay step meets the source's ddtCorr-consistent flux with a
    // local pressure spike (Francis-99 DT_HORN: AX20 9.4 % -> 3.0 % of p-p).
    // PIMPLE replayDdtCorr true / false sets it explicitly.
    //
    // v1.2 default (when the key is absent), chosen so that every default is
    // a configuration that was validated:
    //   - a window whose U rim is the source's internal face
    //     (resimInternalFace): ON, as in pimpleFoam (without it the replay
    //     parts from the reference at the second step;
    //     refinement report 3, 2026-11-18);
    //   - the v1.1 faces (resimValue; variant C or the v1.1 rule) on a
    //     window that MOVES (a rotating mesh, or a co-rotating frame that
    //     rotates): ON (the decision of 2026-10-21; the rotor windows of the
    //     variant C tests ran so);
    //   - the v1.1 faces on a FIXED window: OFF, as resimFoam v1.1 (the
    //     square-cylinder validation of the article and of variant C ran so;
    //     with it on, one 12 s realization showed the outlet pressure defect
    //     unrepaired and a larger mean-velocity error outside the wake);
    //   - controlDict resimLegacy true: OFF.
    const bool mode3Window =
        !useGhostCells && mesh.boundaryMesh().findPatchID("oldInternalFaces") >= 0;
    bool rimInternalFaceU = false;
    forAll(U.boundaryField(), patchi)
    {
        if (isA<resimInternalFaceFvPatchVectorField>(U.boundaryField()[patchi]))
        {
            rimInternalFaceU = true;
        }
    }
    const bool windowMoves =
        mesh.dynamic() || (corot.active() && corot.movingTwin());
    const bool replayDdtCorrDefault =
        !resimLegacyOn && (rimInternalFaceU || windowMoves);
    const bool replayDdtCorr =
        mode3Window
     && mesh.solutionDict().subOrEmptyDict("PIMPLE").getOrDefault<bool>
        (
            "replayDdtCorr", replayDdtCorrDefault
        );
    // Stage 38: the rim faces (oldInternalFaces) carry the ddtCorr coupling with
    // the standard coefficient, as the internal faces of the source do -- set
    // explicitly in pEqn.H.  Until stage 37 this happened by accident:
    // fvcDdtPhiCoeff zeroes the coupling by the patch types of U.oldTime(), and
    // resimInit writes the rim of U_0 as zeroGradient (not fixesValue), while a
    // replay that zeroes it by U's resimValue (fixesValue true) differs from it
    // from the first pressure solve.  PIMPLE replayRimDdtCorr false zeroes the
    // rim coupling (the fixed-value treatment, the stage-37 behaviour).
    // v1.2: by default only when the U rim is the source's internal
    // face (a face whose flux is free).  On the v1.1 faces and variant C
    // (resimValue: the face velocity is prescribed) the coupling is zero, the
    // fixed-value treatment of fvcDdtPhiCoeff: measured on the co-rotating
    // tutorial (same mesh, variant C, 24 steps), the rotating replay against
    // its SOURCE: 11.5 % of U with the rim coupling, 6.8 % without, and the
    // rotating replay and its co-rotating twin then agree to 1e-6.  It only
    // matters on a moving window (on a fixed one ddtCorr is off for these
    // faces).  PIMPLE replayRimDdtCorr true brings the former behaviour back.
    const bool replayRimDdtCorr =
        replayDdtCorr
     && mesh.solutionDict().subOrEmptyDict("PIMPLE").getOrDefault<bool>("replayRimDdtCorr", rimInternalFaceU);
    // v1.2: the flux correction after the mesh motion (correctPhi:
    // phi = Sf & Uf on the moved faces, then a pressure-like projection) on
    // a mode-3 window that moves RIGIDLY.  The source makes that projection
    // on its whole mesh; on the window it can only be made with the window
    // faces held (zero gradient), which is another operation: measured on
    // the co-rotating tutorial, it is what separated the rotating replay
    // from its co-rotating twin (2.2 % of U on the same mesh, 8.8 % on a
    // refined window with the internal-face rule, unbounded growth with the
    // hub wall inside; without it 0.3 %, 0.4 % and 0.3 %), with no gain
    // against the source.  For a rigid motion the relative flux of the
    // previous step is the flux through the same material faces and needs
    // no correction: this is what the co-rotating twin has.  So: skipped by
    // default on a mode-3 window without a sliding interface inside, at
    // every step at which the cell volumes did not change (a rigid motion);
    // PIMPLE replayCorrectPhi true keeps the correction (always kept under
    // resimLegacy, in mode 2, on a window that holds a sliding interface
    // and on a window that deforms).
    bool windowHasSliding = false;
    forAll(mesh.boundaryMesh(), patchi)
    {
        if (isA<cyclicAMIPolyPatch>(mesh.boundaryMesh()[patchi])) windowHasSliding = true;
    }
    const bool replayCorrectPhi =
        mesh.solutionDict().subOrEmptyDict("PIMPLE").getOrDefault<bool>
        (
            "replayCorrectPhi", resimLegacyOn || !mode3Window || windowHasSliding
        );
    if (mode3Window && mesh.dynamic())
    {
        Info<< "mode-3 window on a moving mesh: the flux correction after the"
            << " mesh motion (correctPhi) is "
            << (replayCorrectPhi ? "kept" : "skipped at the steps of rigid motion")
            << " (PIMPLE replayCorrectPhi; default "
            << ((resimLegacyOn || windowHasSliding) ? "true: " : "false: ")
            << (resimLegacyOn ? "resimLegacy" : windowHasSliding ? "a sliding interface inside the window" : "a rigidly moving window")
            << ")" << endl;
    }
    if (mode3Window)
    {
        Info<< "mode-3 window: ddtCorr " << (replayDdtCorr ? "on" : "off")
            << " (PIMPLE replayDdtCorr; default " << (replayDdtCorrDefault ? "on" : "off") << ": "
            << (
                   resimLegacyOn ? "resimLegacy"
                 : rimInternalFaceU ? "internal-face rim"
                 : windowMoves ? "v1.1 faces on a moving window"
                 : "v1.1 faces on a fixed window"
               )
            << ")";
        if (replayDdtCorr)
        {
            Info<< (replayRimDdtCorr ? ", the rim faces (oldInternalFaces) included (standard coupling coefficient)"
                                      : ", zero on the rim faces (PIMPLE replayRimDdtCorr; default: included only on an internal-face rim)");
        }
        Info<< endl;
    }

    // bitExactGhostOverwrite was declared at the top of main() (right after
    // createDyMControls.H) so it could gate the early serial-mesh geometry fix.

    // Ghost cell data path and index mapping for parallel support.
    // ghostBasePath: path to constant/boundaryData/ghostCells/ (global case root)
    // ghostDataIndex: maps local ghost zone index -> ghost data file index
    fileName ghostBasePath;
    labelList ghostDataIndex;
    if (useGhostCells)
    {
        // Global case path works both serial and parallel
        ghostBasePath =
            runTime.rootPath() / runTime.globalCaseName()
          / "constant" / "boundaryData" / "ghostCells";

        const labelList& ghostCellIds = mesh.cellZones()["ghostCells"];

        if (Pstream::parRun())
        {
            // Read ghostCellMap from case root
            fileName ghostMapFile = ghostBasePath / "ghostCellMap";
            IFstream mapIs(ghostMapFile);
            if (!mapIs.good())
            {
                FatalErrorInFunction
                    << "Cannot read ghostCellMap: " << ghostMapFile
                    << exit(FatalError);
            }
            // Skip header
            token tok(mapIs);
            if (tok.isWord() && tok.wordToken() == "FoamFile")
            {
                dictionary hdr(mapIs);
            }
            else
            {
                mapIs.putBack(tok);
            }
            // Skip comment lines
            while (mapIs.good())
            {
                token t(mapIs);
                if (!t.isString() || t.stringToken().find("//") == std::string::npos)
                {
                    mapIs.putBack(t);
                    break;
                }
            }
            labelList ghostCellMap(mapIs);
            Info<< "Read ghostCellMap: " << ghostCellMap.size()
                << " entries" << endl;

            // Read cellProcAddressing (local cell -> serial mesh cell)
            labelIOList cellProcAddr
            (
                IOobject
                (
                    "cellProcAddressing",
                    mesh.facesInstance(),
                    polyMesh::meshSubDir,
                    mesh,
                    IOobject::MUST_READ,
                    IOobject::NO_WRITE
                )
            );

            // Build reverse map: serial cell index -> ghost data index
            Map<label> serialToGhostIdx;
            forAll(ghostCellMap, gi)
            {
                serialToGhostIdx.insert(ghostCellMap[gi], gi);
            }

            // Map local ghost cells to ghost data indices
            ghostDataIndex.setSize(ghostCellIds.size());
            forAll(ghostCellIds, i)
            {
                label localCell = ghostCellIds[i];
                label serialCell = cellProcAddr[localCell];
                auto iter = serialToGhostIdx.find(serialCell);
                if (iter.good())
                {
                    ghostDataIndex[i] = iter.val();
                }
                else
                {
                    FatalErrorInFunction
                        << "Local ghost cell " << localCell
                        << " (serial " << serialCell
                        << ") not found in ghostCellMap"
                        << exit(FatalError);
                }
            }
            Info<< "Built ghost data index mapping for "
                << ghostDataIndex.size() << " local ghost cells" << endl;
        }
        else
        {
            // Serial: identity mapping
            ghostDataIndex.setSize(ghostCellIds.size());
            forAll(ghostDataIndex, i)
            {
                ghostDataIndex[i] = i;
            }
        }
    }

    // Per-iteration ghost data: subset reads per-iteration directories,
    // source writes per-iteration directories.
    // Subset: perIterationGhost = true => read from pimple_<N>/ subdirs
    // Source: ghostPerIterDir non-empty => write per-iteration data
    const bool perIterationGhost =
        useGhostCells
     && pimple.dict().getOrDefault<bool>("perIterationGhost", false);

    fileName ghostPerIterDir;
    labelList sourceGhostCells;
    // g3SourceReduced: the pinned source re-run keeps the ghost ZONE (full
    // band machinery: values+fluxes+geometry) AND loads the source-side
    // reduced-solve maps — both are required for bitwise identity with the
    // subset (same 160k factorization + same band state).
    if
    (
        !useGhostCells
     || pimple.dict().getOrDefault<bool>("g3SourceReduced", false)
     || pimple.dict().getOrDefault<bool>("g3Congruent", false)
    )
    {
        // Source side: check for per-iteration extraction path
        ghostPerIterDir =
            pimple.dict().getOrDefault<fileName>("ghostPerIterationDir", "");

        if (ghostPerIterDir.size() > 0)
        {
            // Read source ghost cell indices from extraction output
            fileName sgcFile = ghostPerIterDir / "sourceGhostCells";
            IFstream sgcIs(sgcFile);
            if (sgcIs.good())
            {
                token firstToken(sgcIs);
                if (
                    firstToken.isWord()
                 && firstToken.wordToken() == "FoamFile"
                )
                {
                    dictionary hdr(sgcIs);
                }
                else
                {
                    sgcIs.putBack(firstToken);
                }
                // Skip comment lines
                while (sgcIs.good())
                {
                    token t(sgcIs);
                    if (
                        !t.isString()
                     || t.stringToken().find("//") == std::string::npos
                    )
                    {
                        sgcIs.putBack(t);
                        break;
                    }
                }
                sourceGhostCells = labelList(sgcIs);
                Info<< "Read sourceGhostCells: "
                    << sourceGhostCells.size()
                    << " cells for per-iteration writing" << endl;
            }
            else
            {
                // sourceGhostCells not found — compute from controlDict
                // extraction function object config (box + nGhostLayers).
                // This eliminates the need for a separate Run2.
                Info<< "sourceGhostCells not found at " << sgcFile << nl
                    << "Computing from controlDict extraction config..."
                    << endl;

                const dictionary& funcDict =
                    runTime.controlDict().subDict("functions");

                // Find the resimExtract function object entry
                bool foundExtractFO = false;
                for (const entry& e : funcDict)
                {
                    if (!e.isDict()) continue;
                    const dictionary& foDict = e.dict();
                    if (
                        foDict.getOrDefault<word>("type", "")
                     != "resimExtract"
                    )
                    {
                        continue;
                    }

                    bool extractGhost =
                        foDict.getOrDefault<bool>("extractGhostCells", false);
                    label nLayers =
                        foDict.getOrDefault<label>("nGhostLayers", 1);

                    if (!extractGhost)
                    {
                        Info<< "    extractGhostCells=false in FO '"
                            << e.keyword() << "', skipping" << endl;
                        continue;
                    }

                    // Read extraction region (box or cylinder)
                    extractionRegion region;
                    if (foDict.found("box"))
                    {
                        region.type = extractionRegion::BOX;
                        Tuple2<point, point> boxDef =
                            foDict.get<Tuple2<point, point>>("box");
                        region.p1 = boxDef.first();
                        region.p2 = boxDef.second();
                    }
                    else if (foDict.found("cylinder"))
                    {
                        region.type = extractionRegion::CYLINDER;
                        ITstream& is = foDict.lookup("cylinder");
                        is.readBegin("cylinder");
                        point cp1(is);
                        point cp2(is);
                        scalar cr(readScalar(is));
                        is.readEnd("cylinder");
                        region.p1 = cp1;
                        region.p2 = cp2;
                        region.radius = cr;
                    }
                    else
                    {
                        FatalErrorInFunction
                            << "FO '" << e.keyword()
                            << "' must specify 'box' or 'cylinder'"
                            << exit(FatalError);
                    }
                    region.init();

                    Info<< "    Using FO '" << e.keyword()
                        << "': " << region.typeName() << "="
                        << region.p1 << " " << region.p2;
                    if (region.type == extractionRegion::CYLINDER)
                    {
                        Info<< " R=" << region.radius;
                    }
                    Info<< ", nGhostLayers=" << nLayers << endl;

                    // Step 1: find cells with ALL vertices inside region
                    const pointField& pts = mesh.points();
                    const cellList& cells = mesh.cells();
                    const faceList& faces = mesh.faces();
                    labelHashSet cellsInBox;

                    forAll(cells, celli)
                    {
                        const cell& c = cells[celli];
                        bool allIn = true;
                        for (const label facei : c)
                        {
                            const face& f = faces[facei];
                            for (const label pi : f)
                            {
                                if (!region.contains(pts[pi]))
                                {
                                    allIn = false;
                                    break;
                                }
                            }
                            if (!allIn) break;
                        }
                        if (allIn)
                        {
                            cellsInBox.insert(celli);
                        }
                    }

                    Info<< "    Cells inside region: "
                        << cellsInBox.size() << endl;

                    // Step 2: grow nLayers ghost layers via face connectivity
                    labelHashSet allCells(cellsInBox);
                    labelHashSet ghostSet;

                    for (label layer = 0; layer < nLayers; ++layer)
                    {
                        labelHashSet layerCells;
                        for (
                            label facei = 0;
                            facei < mesh.nInternalFaces();
                            ++facei
                        )
                        {
                            label own = mesh.faceOwner()[facei];
                            label nei = mesh.faceNeighbour()[facei];
                            bool ownIn = allCells.found(own);
                            bool neiIn = allCells.found(nei);

                            if (ownIn && !neiIn)
                                layerCells.insert(nei);
                            else if (neiIn && !ownIn)
                                layerCells.insert(own);
                        }

                        // Parallel: traverse processor boundary faces
                        if (Pstream::parRun())
                        {
                            PstreamBuffers pBufs(
                                Pstream::commsTypes::nonBlocking
                            );
                            const polyBoundaryMesh& bm =
                                mesh.boundaryMesh();

                            forAll(bm, patchi)
                            {
                                const polyPatch& pp = bm[patchi];
                                if (isA<processorPolyPatch>(pp))
                                {
                                    const processorPolyPatch& procPp =
                                        refCast
                                            <const processorPolyPatch>
                                            (pp);
                                    UOPstream toNbr(
                                        procPp.neighbProcNo(), pBufs
                                    );
                                    labelList status(pp.size());
                                    forAll(pp, i)
                                    {
                                        status[i] =
                                            allCells.found(
                                                pp.faceCells()[i]
                                            ) ? 1 : 0;
                                    }
                                    toNbr << status;
                                }
                            }

                            pBufs.finishedSends();

                            forAll(bm, patchi)
                            {
                                const polyPatch& pp = bm[patchi];
                                if (isA<processorPolyPatch>(pp))
                                {
                                    const processorPolyPatch& procPp =
                                        refCast
                                            <const processorPolyPatch>
                                            (pp);
                                    UIPstream fromNbr(
                                        procPp.neighbProcNo(), pBufs
                                    );
                                    labelList nbrStatus;
                                    fromNbr >> nbrStatus;

                                    forAll(pp, i)
                                    {
                                        if (
                                            nbrStatus[i]
                                         && !allCells.found(
                                                pp.faceCells()[i]
                                            )
                                        )
                                        {
                                            layerCells.insert(
                                                pp.faceCells()[i]
                                            );
                                        }
                                    }
                                }
                            }
                        }

                        {
                            label layerTotal = layerCells.size();
                            if (Pstream::parRun())
                                reduce(layerTotal, sumOp<label>());
                            Info<< "    Ghost layer " << layer + 1
                                << ": " << layerCells.size()
                                << " cells"
                                << (Pstream::parRun()
                                    ? " (" + Foam::name(layerTotal)
                                      + " total)"
                                    : "")
                                << endl;
                        }

                        ghostSet += layerCells;
                        allCells += layerCells;
                    }

                    // Verify ghost cells are fully internal
                    // (check locally, reduce error count)
                    {
                        const polyBoundaryMesh& bm =
                            mesh.boundaryMesh();
                        labelList localGhostToc = ghostSet.sortedToc();
                        label nBadCells = 0;
                        for (label gc : localGhostToc)
                        {
                            const cell& c = cells[gc];
                            for (label fi : c)
                            {
                                if (fi >= mesh.nInternalFaces())
                                {
                                    label patchi =
                                        bm.whichPatch(fi);
                                    if (
                                        bm[patchi].type()
                                     == "processor"
                                    )
                                        continue;
                                    if (nBadCells < 5)
                                    {
                                        WarningInFunction
                                            << "Ghost cell " << gc
                                            << " touches boundary"
                                            << " patch '"
                                            << bm[patchi].name()
                                            << "'" << endl;
                                    }
                                    ++nBadCells;
                                    break;
                                }
                            }
                        }
                        reduce(nBadCells, sumOp<label>());
                        if (nBadCells > 0)
                        {
                            // Relaxed 2026-05-04 from FatalError to Warning
                            // for compression-improvement experiment: allow
                            // box to extend to real boundary patches.
                            WarningInFunction
                                << nBadCells << " ghost cell(s)"
                                << " touch boundary patches"
                                << " (relaxed to warning)" << nl;
                        }
                    }

                    // Convert local indices to global and gather
                    labelList sourceCellMapLocal;
                    if (Pstream::parRun())
                    {
                        labelIOList cellProcAddr
                        (
                            IOobject
                            (
                                "cellProcAddressing",
                                mesh.facesInstance(),
                                polyMesh::meshSubDir,
                                mesh,
                                IOobject::MUST_READ,
                                IOobject::NO_WRITE
                            )
                        );

                        // Convert ghost to global
                        labelList localGhostGlobal(
                            ghostSet.size()
                        );
                        {
                            labelList ltoc = ghostSet.sortedToc();
                            forAll(ltoc, i)
                                localGhostGlobal[i] =
                                    cellProcAddr[ltoc[i]];
                        }

                        // Convert cellsInBox to global
                        labelList localBoxGlobal(
                            cellsInBox.size()
                        );
                        {
                            labelList ltoc = cellsInBox.sortedToc();
                            forAll(ltoc, i)
                                localBoxGlobal[i] =
                                    cellProcAddr[ltoc[i]];
                        }

                        // Gather ghost lists to master
                        List<labelList> allGhost(
                            Pstream::nProcs()
                        );
                        allGhost[Pstream::myProcNo()] =
                            localGhostGlobal;
                        Pstream::gatherList(allGhost);

                        // Gather box lists to master
                        List<labelList> allBox(
                            Pstream::nProcs()
                        );
                        allBox[Pstream::myProcNo()] =
                            localBoxGlobal;
                        Pstream::gatherList(allBox);

                        if (Pstream::master())
                        {
                            // Merge ghost cells
                            labelHashSet ghostGlobalSet;
                            forAll(allGhost, pi)
                                for (label c : allGhost[pi])
                                    ghostGlobalSet.insert(c);
                            sourceGhostCells =
                                ghostGlobalSet.sortedToc();

                            // Merge box + ghost for sourceCellMap
                            labelHashSet allSubset;
                            forAll(allBox, pi)
                                for (label c : allBox[pi])
                                    allSubset.insert(c);
                            allSubset += ghostGlobalSet;
                            sourceCellMapLocal =
                                allSubset.sortedToc();
                        }

                        // Broadcast to all ranks
                        Pstream::broadcast(sourceGhostCells);
                        Pstream::broadcast(sourceCellMapLocal);
                    }
                    else
                    {
                        sourceGhostCells = ghostSet.sortedToc();
                        labelHashSet allSubsetCells(cellsInBox);
                        allSubsetCells += ghostSet;
                        sourceCellMapLocal =
                            allSubsetCells.sortedToc();
                    }

                    Info<< "    Computed sourceGhostCells: "
                        << sourceGhostCells.size() << " cells"
                        << endl;

                    // Write files (master only in parallel)
                    if (Pstream::master())
                    {
                        mkDir(ghostPerIterDir);
                        {
                            OFstream os(sgcFile);
                            os  << "FoamFile" << nl
                                << "{" << nl
                                << "    version     2.0;" << nl
                                << "    format      ascii;" << nl
                                << "    class       labelList;"
                                << nl
                                << "    object      "
                                << "sourceGhostCells;" << nl
                                << "}" << nl << nl;
                            os  << "// Source mesh cell indices in"
                                << " ghost data order" << nl;
                            os  << sourceGhostCells;
                        }
                        Info<< "    Written sourceGhostCells to "
                            << sgcFile << endl;

                        {
                            fileName scmFile =
                                ghostPerIterDir / "sourceCellMap";
                            OFstream os(scmFile);
                            os  << "FoamFile" << nl
                                << "{" << nl
                                << "    version     2.0;" << nl
                                << "    format      ascii;" << nl
                                << "    class       labelList;"
                                << nl
                                << "    object      sourceCellMap;"
                                << nl
                                << "}" << nl << nl;
                            os  << sourceCellMapLocal;

                            Info<< "    Written sourceCellMap ("
                                << sourceCellMapLocal.size()
                                << " entries) to "
                                << scmFile << endl;
                        }
                    }

                    foundExtractFO = true;
                    break;
                }

                if (!foundExtractFO)
                {
                    WarningInFunction
                        << "No resimExtract function object"
                        << " with extractGhostCells=true found in"
                        << " controlDict." << nl
                        << "Per-iteration ghost writing disabled."
                        << endl;
                    ghostPerIterDir.clear();
                }
            }
        }
    }

    // Parallel ghost extraction: build mapping from global ghost indices
    // to local cell indices for decomposed parallel runs.
    labelList parGhostLocalCells;   // local cell indices on this rank
    labelList parGhostSourceIdx;    // index in sourceGhostCells[] for each
    List<labelList> parGhostAllIdx; // cached allIdx for gather (master)

    if (Pstream::parRun() && sourceGhostCells.size() > 0)
    {
        // Read cellProcAddressing: local cell -> serial (global) cell
        labelIOList cellProcAddr
        (
            IOobject
            (
                "cellProcAddressing",
                mesh.facesInstance(),
                polyMesh::meshSubDir,
                mesh,
                IOobject::MUST_READ,
                IOobject::NO_WRITE
            )
        );

        // Build reverse lookup: which global cells are ghost?
        Map<label> ghostGlobalToIdx;
        forAll(sourceGhostCells, i)
        {
            ghostGlobalToIdx.insert(sourceGhostCells[i], i);
        }

        // Scan local cells, find ghost cells owned by this rank
        DynamicList<label> myLocalCells;
        DynamicList<label> mySourceIdx;
        forAll(cellProcAddr, localI)
        {
            auto it = ghostGlobalToIdx.find(cellProcAddr[localI]);
            if (it.good())
            {
                myLocalCells.append(localI);
                mySourceIdx.append(it.val());
            }
        }
        parGhostLocalCells = myLocalCells;
        parGhostSourceIdx = mySourceIdx;

        // Verify all ghost cells are found across ranks
        label totalFound = returnReduce(
            parGhostLocalCells.size(), sumOp<label>()
        );
        if (Pstream::master() && totalFound != sourceGhostCells.size())
        {
            FatalErrorInFunction
                << "Found " << totalFound
                << " ghost cells across ranks, expected "
                << sourceGhostCells.size()
                << exit(FatalError);
        }

        // Cache allIdx on master for gather operations
        parGhostAllIdx.setSize(Pstream::nProcs());
        parGhostAllIdx[Pstream::myProcNo()] = parGhostSourceIdx;
        Pstream::gatherList(parGhostAllIdx);

        Info<< "Parallel ghost mapping: "
            << parGhostLocalCells.size()
            << " ghost cells on rank " << Pstream::myProcNo()
            << " (total " << totalFound << ")" << endl;
    }

    // Gather ghost scalar values from decomposed field to master
    // in sourceGhostCells order. Serial: direct extraction.
    auto gatherGhostScalar = [&](const scalarField& field) -> scalarField
    {
        if (!Pstream::parRun())
        {
            scalarField result(sourceGhostCells.size());
            const label nG = sourceGhostCells.size();
            // bit-safe: pure per-element copy, no cross-element FP
            #pragma omp parallel for schedule(static)
            for (label i = 0; i < nG; i++)
            {
                result[i] = field[sourceGhostCells[i]];
            }
            return result;
        }

        scalarList myValues(parGhostLocalCells.size());
        forAll(parGhostLocalCells, i)
        {
            myValues[i] = field[parGhostLocalCells[i]];
        }

        List<scalarList> allValues(Pstream::nProcs());
        allValues[Pstream::myProcNo()] = myValues;
        Pstream::gatherList(allValues);

        scalarField result(sourceGhostCells.size(), 0.0);
        if (Pstream::master())
        {
            forAll(allValues, procI)
            {
                forAll(allValues[procI], i)
                {
                    result[parGhostAllIdx[procI][i]] =
                        allValues[procI][i];
                }
            }
        }
        return result;
    };

    // Gather ghost vector values (same pattern as scalar)
    auto gatherGhostVector = [&](const vectorField& field) -> vectorField
    {
        if (!Pstream::parRun())
        {
            vectorField result(sourceGhostCells.size());
            const label nG = sourceGhostCells.size();
            // bit-safe: pure per-element copy, no cross-element FP
            #pragma omp parallel for schedule(static)
            for (label i = 0; i < nG; i++)
            {
                result[i] = field[sourceGhostCells[i]];
            }
            return result;
        }

        List<vector> myValues(parGhostLocalCells.size());
        forAll(parGhostLocalCells, i)
        {
            myValues[i] = field[parGhostLocalCells[i]];
        }

        List<List<vector>> allValues(Pstream::nProcs());
        allValues[Pstream::myProcNo()] = myValues;
        Pstream::gatherList(allValues);

        vectorField result(sourceGhostCells.size(), vector::zero);
        if (Pstream::master())
        {
            forAll(allValues, procI)
            {
                forAll(allValues[procI], i)
                {
                    result[parGhostAllIdx[procI][i]] =
                        allValues[procI][i];
                }
            }
        }
        return result;
    };

    if (perIterationGhost)
    {
        Info<< "Per-iteration ghost mode: reading from pimple_<N>/ "
            << "subdirectories" << endl;
    }

    // Krylov ghost modes: manual PCG with diagonal preconditioner.
    // Extract mode (source): save alpha, beta, x[ghost] per iteration.
    // Inject mode (subset): replay source alpha/beta and inject ghost x.
    const bool krylovGhostExtract =
        (ghostPerIterDir.size() > 0)
     && pimple.dict().getOrDefault<bool>("krylovGhostExtract", false);

    // Mode-1 G3-only scheme (design 2026-06-17, implemented 2026-07-06):
    // dump ONLY the converged end-of-step ghost state, at the top-level
    // <time>/ dir (no pimple_<N> subdirs). Both the source re-run
    // (sourceGhostDirichlet pass) and the subset then read the same G3 at
    // every outer iteration via the standard (perIterationGhost false)
    // path — fixed-point identity instead of trajectory identity.
    const bool g3OnlyDump =
        (ghostPerIterDir.size() > 0)
     && pimple.dict().getOrDefault<bool>("g3OnlyDump", false);
    if (g3OnlyDump)
    {
        Info<< "G3-only ghost dump: converged state once per step"
            << " (no pimple_<N> subdirs)" << nl;
    }

    // G3 phase probe: print p/U at a sentinel cell after each PIMPLE phase
    // (17 digits) to localize the first diverging operation between the
    // pinned source re-run and the subset. -1 = off.
    const label g3ProbeCell =
        pimple.dict().getOrDefault<label>("g3ProbeCell", -1);
    const label g3ProbeGhost =
        pimple.dict().getOrDefault<label>("g3ProbeGhost", -1);

    // Three-pass C strict-0: steer the source re-run's PRESSURE solve away
    // from the full-mesh MUMPS branch onto the reduced (subset-identical
    // 160k-row) system — different factorization trees differ at ~1e-14.
    const bool g3SourceReduced =
        pimple.dict().getOrDefault<bool>("g3SourceReduced", false);

    // g3-CONGRUENT (2026-07-07): run branch-1 (subset-identical assembly,
    // ghost handling, write-backs) but swap the SOLVES to the reduced
    // subset-size systems so the MUMPS factorization trees match bitwise.
    // Exterior advanced iteratively after each swap, ROI re-imposed.
    const bool g3Congruent =
        pimple.dict().getOrDefault<bool>("g3Congruent", false);

    // Variant-C closure convention (2026-07-07): reset band-INTERNAL face
    // fluxes from the pinned band velocities before every momentum
    // assembly, so both sides see identical band-internal phi without
    // storing HbyA/rAU/nut (algebraic-LES closure; see mode1.tex sec 7).
    const bool g3FluxReset =
        pimple.dict().getOrDefault<bool>("g3FluxReset", false);


    const bool krylovGhostInject =
        useGhostCells
     && pimple.dict().getOrDefault<bool>("krylovGhostInject", false);

    const bool krylovDIC =
        pimple.dict().getOrDefault<bool>("krylovDIC", false);

    const bool krylovDILU =
        pimple.dict().getOrDefault<bool>("krylovDILU", false);

    const bool krylovGAMG =
        pimple.dict().getOrDefault<bool>("krylovGAMG", false);

    if (krylovGhostExtract)
    {
        Info<< "Krylov ghost extract mode: p="
            << (krylovGAMG ? "GAMG" : (krylovDIC ? "DIC" : "Jacobi"))
            << " U="
            << (krylovDILU ? "DILU" : "Jacobi")
            << endl;
    }
    if (krylovGhostInject)
    {
        Info<< "Krylov ghost inject mode: p="
            << (krylovGAMG ? "GAMG" : (krylovDIC ? "DIC" : "Jacobi"))
            << " U="
            << (krylovDILU ? "DILU" : "Jacobi")
            << endl;
    }

    // Current ghost directory: set before each #include that reads ghost
    // data.  In per-iteration mode, points to pimple_<N>/ subdirectory.
    // In standard mode, points to the timestep directory.
    fileName currentGhostDir;

    // STRICT-0 FIX: save FULL nut field before validate() and restore it after,
    // unconditionally on both source and subset.
    //
    // validate() calls correctNut() which recomputes nut from grad(U). On a
    // case with developed-turbulence IC (nut at IC != 0), this recomputation
    // produces a sub-ULP-different nut from the IC, because grad(U) face-
    // accumulation order in OpenFOAM's lduMatrix machinery depends on mesh
    // size. Source's full mesh and subset's local mesh therefore produce
    // different nut after validate(), breaking bit-exact reconstruction.
    //
    // The previous version saved/restored only ghost-cell nut and only when
    // useGhostCells was true. This left source (no ghostCells zone) using
    // validate-corrupted nut while subset used IC-restored nut → matrix
    // mismatch → ~1e-14 leak in MUMPS solution.
    //
    // The fix: save and restore the FULL nut field unconditionally. Both
    // source and subset use IC-pristine nut for UEqn assembly → identical
    // matrix → MUMPS strict 0.
    //
    // The bug was masked on cases with U=0 at IC (e.g. ufr2-02): grad(U)=0 →
    // validate produces nut=0 = IC nut → both bit-identical by accident.
    // Guarded like k below: a laminar run (e.g. the rotating-frame
    // equilibrium null test) registers no nut field; all bit-exact replay
    // cases are turbulent and keep the exact previous behaviour.
    scalarField savedNutIC;
    const bool hasNut = mesh.foundObject<volScalarField>("nut");
    if (hasNut)
    {
        const volScalarField& nut =
            mesh.lookupObject<volScalarField>("nut");
        savedNutIC = nut.primitiveField();
    }

    // Same fix for k field (kEqn / dynamicKEqn turbulence models).
    scalarField savedKIC;
    const bool hasK = mesh.foundObject<volScalarField>("k");
    if (hasK)
    {
        const volScalarField& k =
            mesh.lookupObject<volScalarField>("k");
        savedKIC = k.primitiveField();
    }

    turbulence->validate();

    // Restore full nut field from IC (when a turbulence model provides one).
    if (hasNut)
    {
        volScalarField& nut =
            mesh.lookupObjectRef<volScalarField>("nut");
        nut.primitiveFieldRef() = savedNutIC;
        Info<< "Restored full nut field from IC after validate() ("
            << savedNutIC.size() << " cells, unconditional)" << endl;
        // Refinement brief 4 (2026-11-18, the development line), the start of a refined / coarsened mode-3 window.
        // There the nut of the initial-condition file is the source's nut interpolated (or volume-averaged) to
        // another mesh; it is not the nut of the interpolated U.  Starting from the nut that validate() computes
        // from the initial U instead, the two agree to round-off on the same mesh; with a recipe they differ, and
        // the first step then differs by 1e-6 .. 2e-5 in U (refinement report 3).  So: with a spatial recipe on an
        // internal-face rim the replay keeps validate()'s
        // nut too.  The same-mesh window keeps the restored nut (bitwise as before).
        // PIMPLE replayStartNut IC | validate | auto (default auto; resimLegacy: IC).
        // 2026-12-11: auto takes validate()'s nut on EVERY refined / coarsened window
        // (controlDict resimWindowResolution, which resimInit -refineLevel / -coarsenLevel writes), not only on an
        // internal-face rim: with the v1.1 faces / variant C (box recipe) the replay had kept the interpolated nut and
        // left stock pimpleFoam by 8e-6 .. 5e-5 in U after one step; with validate()'s nut the two agree to
        // 1e-15 (lu store, coarsened rule-C window).
        {
            const word startNut
            (
                mesh.solutionDict().subOrEmptyDict("PIMPLE").getOrDefault<word>
                (
                    "replayStartNut", resimLegacyOn ? word("IC") : word("auto")
                )
            );
            if (startNut != "IC" && startNut != "validate" && startNut != "auto")
            {
                FatalErrorInFunction
                    << "PIMPLE replayStartNut " << startNut << ": IC, validate or auto" << exit(FatalError);
            }
            bool recipeRim =
                !useGhostCells && mode3Window && runTime.controlDict().found("resimWindowResolution");
            if (!useGhostCells && startNut != "IC")
            {
                forAll(U.boundaryField(), patchi)
                {
                    if (isA<resimInternalFaceFvPatchVectorField>(U.boundaryField()[patchi]))
                    {
                        recipeRim = recipeRim
                         || refCast<const resimInternalFaceFvPatchVectorField>(U.boundaryField()[patchi]).usesRecipe();
                    }
                }
            }
            if (startNut == "validate" || (startNut == "auto" && recipeRim))
            {
                const scalarField nutIC(nut.primitiveField());
                turbulence->validate();
                const scalarField& nv = nut.primitiveField();
                scalar dmax = 0, nmax = 0;
                forAll(nv, i) { dmax = max(dmax, mag(nv[i] - nutIC[i])); nmax = max(nmax, mag(nv[i])); }
                reduce(dmax, maxOp<scalar>()); reduce(nmax, maxOp<scalar>());
                Info<< "replayStartNut: the first step starts from the nut of validate() (computed from the initial U); "
                    << "it differs from the nut of the initial-condition file by at most "
                    << dmax << " (" << dmax/max(nmax, VSMALL) << " of the largest nut)" << endl;
            }
        }
    }

    // Restore full k field from IC.
    if (hasK)
    {
        volScalarField& k =
            mesh.lookupObjectRef<volScalarField>("k");
        k.primitiveFieldRef() = savedKIC;
        Info<< "Restored full k field from IC after validate() ("
            << savedKIC.size() << " cells, unconditional)" << endl;
    }

    if (!LTS)
    {
        #include "CourantNo.H"
        #include "setInitialDeltaT.H"
    }

    if (useGhostCells)
    {
        Info<< "Ghost cell mode enabled: "
            << mesh.cellZones()["ghostCells"].size()
            << " ghost cells will be overwritten each timestep"
            << " (bitExactGhostOverwrite=" << bitExactGhostOverwrite
            << ", "
            << (bitExactGhostOverwrite
                ? "6 fields: HbyA+p+nut+U+U_predicted+rAU"
                : "3 fields: HbyA+p+nut")
            << ")" << endl;
    }

    // v1.2: say which band fields are held through the equations
    // (system/fvOptions, one ResimBandConstraint per field: the mode-2 recipe
    // of the squareCylinderFace and swirlBandAMI tutorials).  Without those
    // entries only U and p of the band cells are overwritten from the store
    // (after each pressure correction); the transported turbulence fields of
    // the band are solved freely against the zero-gradient outer faces and
    // leave the source's values, although the store has them (measured on the
    // francis99BEP cone, k-omega SST-SAS, no fvOptions: band k 2 % off the
    // store after 10 steps, 23 % after 250).  A message only: no number
    // changes.
    if (useGhostCells && !resimLegacyOn)
    {
        wordHashSet bandHeld;
        const dictionary& fvoDict = fvOptions;
        for (const entry& e : fvoDict)
        {
            if (!e.isDict())
            {
                continue;
            }
            const dictionary& d = e.dict();
            const word optType(d.getOrDefault<word>("type", word::null));
            if
            (
                optType.find("ResimBandConstraint") == std::string::npos
             || !d.getOrDefault<bool>("active", true)
            )
            {
                continue;
            }
            wordList optFields;
            d.optionalSubDict(word(optType + "Coeffs"))
                .readIfPresent("fields", optFields);
            for (const word& fn : optFields)
            {
                bandHeld.insert(fn);
            }
        }
        Info<< "Band fields held by a ResimBandConstraint (system/fvOptions): "
            << bandHeld.sortedToc() << endl;
        if (!bandHeld.found("U") || !bandHeld.found("p"))
        {
            Info<< "    U and p of the band: "
                << (bandHeld.found("U") ? "" : "U ")
                << (bandHeld.found("p") ? "" : "p ")
                << "held only by the overwrite after each pressure correction"
                << " (not the validated mode-2 recipe: see"
                << " tutorials/squareCylinderFace/resim/mode2-band)" << endl;
        }
        DynamicList<word> bandFree;
        for (const word& fn : wordList({"k", "omega", "nuTilda", "epsilon"}))
        {
            if (mesh.foundObject<volScalarField>(fn) && !bandHeld.found(fn))
            {
                bandFree.append(fn);
            }
        }
        if (bandFree.size())
        {
            WarningInFunction
                << "Mode 2: the transported turbulence field(s) " << bandFree
                << " are NOT held in the band cells (no ResimBandConstraint"
                << " for them in system/fvOptions): they are solved freely in"
                << " the band and leave the source's values." << nl
                << "    Add one scalarResimBandConstraint per field (see"
                << " tutorials/swirlBandAMI/testcases/mode1-strict0/"
                << "resimulation/fvOptions.komega)." << endl;
        }
    }

    // Precompute internal faces at the ghost-interior boundary.
    // Needed for flux correction after setValues zeros these coefficients.
    labelList ghostInteriorFaces;
    boolList isGhost(mesh.nCells(), false);  // persistent for HbyA correction
    if (useGhostCells)
    {
        const labelList& ghostCellIds = mesh.cellZones()["ghostCells"];
        forAll(ghostCellIds, i)
        {
            isGhost[ghostCellIds[i]] = true;
        }

        DynamicList<label> gFaces;
        const labelList& own = mesh.owner();
        const labelList& nei = mesh.neighbour();
        for (label facei = 0; facei < mesh.nInternalFaces(); facei++)
        {
            bool ownerGhost = isGhost[own[facei]];
            bool neighGhost = isGhost[nei[facei]];
            if (ownerGhost != neighGhost)
            {
                gFaces.append(facei);
            }
        }
        ghostInteriorFaces = gFaces;

        Info<< "Ghost-interior faces: " << ghostInteriorFaces.size() << endl;
    }

    // Band-cell face flux after the pressure correction.  setValues
    // (fvOptions ghostP) zeroes the pressure coefficients of the faces of band
    // cells, so their flux keeps phiHbyA only unless the pressure part is
    // restored from coefficients saved BEFORE fvOptions.constrain (pEqn.H).
    // PIMPLE bandFlux (development line: 89241dd, 635e31f; the Francis-99 stage 55
    // fullFlux of this tree, one implementation now):
    //   legacy: the resimFoam v1.1 serial behaviour (no pressure part
    //     on those faces); in parallel the other side of a processor face of
    //     a band cell is made equal to it (v1.1 kept the pressure part there,
    //     so the two ranks disagreed);
    //   interface: the pressure part restored on the faces between the band
    //     and the interior (what v1.1 meant: exact continuity next to the
    //     band; recommended for uncoded stores -- with a coded mode-2 store
    //     the coding error of the band pressure enters the flux, about 2 % of
    //     the peak u'v' on the square cylinder);
    //   full: restored on every internal and coupled face of a band cell
    //     (the "corrected" flux of the rotating mode-2 windows, Francis-99
    //     stage 55; on the square cylinder with a coded store -2.35 % +- 0.35 %
    //     peak u'v' and intermittent instability with the dense store).
    //     PIMPLE fullFlux true is the same (the stage-55 key).
    // controlDict resimLegacy true: resimFoam v1.1 exactly (also in parallel).
    // Default (decision of 2026-11-22, v1.2: every known defect
    // of resimFoam v1.1 is repaired by default, on every window): full, on
    // fixed and on moving windows alike.  (Until then: full only on a
    // rotating window, where the v1.1 flux fails and the rotor windows were
    // validated with the corrected flux; legacy on a fixed one.)  The v1.1
    // flux stays as bandFlux legacy and under controlDict resimLegacy.
    // NOTE, measured before this decision and not yet repeated with it: on
    // the square-cylinder window bandFlux full gave -2.35 % +- 0.35 % of the
    // peak u'v' with a coded store and was intermittently unstable with the
    // dense store; bandFlux interface is the milder repair.
    // v1.2: the band velocity pinned again to the store after the
    // pressure correction, also in clean mode 2 (pEqn.H); default false
    const bool bandRepinU =
        pimple.dict().getOrDefault<bool>("bandRepinU", false) && !resimLegacyOn;
    if (bandRepinU)
    {
        Info<< "PIMPLE bandRepinU true: the band velocity is overwritten from"
            << " the store again after every pressure correction" << endl;
    }
    // v1.2: the band pressure of mode 2 held by a penalty instead of
    // the hard pin (ResimBandConstraint; 0 = hard pin, the v1.1 behaviour)
    const bool bandSoftP =
        !resimLegacyOn
     && pimple.dict().getOrDefault<scalar>("bandSoftPressure", 0) > 0;
    if (bandSoftP)
    {
        Info<< "PIMPLE bandSoftPressure "
            << pimple.dict().get<scalar>("bandSoftPressure")
            << ": the band pressure is held by a penalty (soft pin), the rows"
            << " of the band cells stay in the pressure equation" << endl;
    }
    label bandFluxMode = 0;
    {
        word m
        (
            pimple.dict().getOrDefault<word>
            (
                "bandFlux", resimLegacyOn ? "legacy" : "full"
            )
        );
        if (pimple.dict().getOrDefault<bool>("fullFlux", false))
        {
            if (pimple.dict().found("bandFlux") && m != "full")
            {
                FatalErrorInFunction
                    << "PIMPLE fullFlux true contradicts bandFlux " << m
                    << " (fullFlux true = bandFlux full)" << exit(FatalError);
            }
            m = "full";
        }
        if (m == "legacy") bandFluxMode = 0;
        else if (m == "interface") bandFluxMode = 1;
        else if (m == "full") bandFluxMode = 2;
        else
        {
            FatalErrorInFunction
                << "PIMPLE bandFlux " << m << ": legacy, interface or full"
                << exit(FatalError);
        }
        if (resimLegacyOn) bandFluxMode = 0;
    }
    labelList ghostCellFaces;                                    // internal faces restored
    List<labelList> ghostCoupledFaces(mesh.boundary().size());   // band side, restored
    List<labelList> ghostCoupledOther(mesh.boundary().size());   // interior side of band faces (legacy)
    if (useGhostCells)
    {
        const labelList& own = mesh.owner();
        const labelList& nei = mesh.neighbour();
        DynamicList<label> gF;
        for (label facei = 0; facei < mesh.nInternalFaces(); facei++)
        {
            const bool o = isGhost[own[facei]], n = isGhost[nei[facei]];
            if ((bandFluxMode == 2 && (o || n)) || (bandFluxMode == 1 && o != n)) gF.append(facei);
        }
        ghostCellFaces = gF;
        // band flag of the cell across each coupled face
        volScalarField bandMark
        (
            IOobject("bandMark", runTime.timeName(), mesh, IOobject::NO_READ, IOobject::NO_WRITE, IOobject::NO_REGISTER),
            mesh, dimensionedScalar(dimless, Zero), word("zeroGradient")
        );
        forAll(isGhost, c) if (isGhost[c]) bandMark[c] = 1;
        bandMark.correctBoundaryConditions();
        label nCoupled = 0, nOther = 0;
        forAll(mesh.boundary(), patchi)
        {
            const fvPatch& pp = mesh.boundary()[patchi];
            if (!pp.coupled()) continue;
            const labelUList& fc = pp.faceCells();
            const scalarField nb(bandMark.boundaryField()[patchi].patchNeighbourField());
            DynamicList<label> pf, po;
            forAll(fc, i)
            {
                const bool me = isGhost[fc[i]], other = nb[i] > 0.5;
                if ((bandFluxMode == 2 && me) || (bandFluxMode == 1 && me && !other)) pf.append(i);
                if (bandFluxMode == 0 && !resimLegacyOn && !me && other) po.append(i);
            }
            ghostCoupledFaces[patchi] = pf; ghostCoupledOther[patchi] = po;
            nCoupled += pf.size(); nOther += po.size();
        }
        Info<< "Band flux "
            << (resimLegacyOn ? "resimFoam v1.1 (resimLegacy)" : bandFluxMode == 2 ? "full" : bandFluxMode == 1 ? "interface" : "legacy")
            << ": pressure part restored on " << returnReduce(ghostCellFaces.size(), sumOp<label>()) << " internal and "
            << returnReduce(nCoupled, sumOp<label>()) << " coupled faces; " << returnReduce(nOther, sumOp<label>())
            << " coupled faces on the interior side made consistent" << endl;
    }

    // Canonical face ordering for deterministic Amul.
    // For each cell, internal faces sorted by source-mesh neighbor cell index.
    // Ensures identical FP accumulation order on source and subset meshes.
    labelList sourceCellMap;   // subset cell -> source cell index
    labelList canonOffset;     // per-cell start index
    labelList canonFace;       // face index in this mesh
    labelList canonNeighbor;   // neighbor cell index in this mesh
    boolList canonIsOwner;     // true if cell is owner of face
    Map<label> srcToSubCell;   // reverse: source cell -> subset cell (subset only)

    if (krylovGhostExtract || krylovGhostInject)
    {
        // Read sourceCellMap
        fileName scmPath;
        if (krylovGhostExtract)
            scmPath = ghostPerIterDir / "sourceCellMap";
        else
            scmPath = ghostBasePath / "sourceCellMap";

        {
            IFstream scmIs(scmPath);
            if (!scmIs.good())
            {
                FatalErrorInFunction
                    << "Cannot read sourceCellMap: " << scmPath
                    << exit(FatalError);
            }
            token t(scmIs);
            if (t.isWord() && t.wordToken() == "FoamFile")
            {
                dictionary hdr(scmIs);
                if (
                    hdr.getOrDefault<word>("format", "ascii")
                 == "binary"
                )
                    scmIs.format(IOstreamOption::BINARY);
            }
            else
            {
                scmIs.putBack(t);
            }
            sourceCellMap = labelList(scmIs);
            Info<< "Read sourceCellMap: " << sourceCellMap.size()
                << " entries" << endl;
        }

        // Subset side: build reverse mapping
        if (krylovGhostInject)
        {
            forAll(sourceCellMap, subIdx)
                srcToSubCell.insert(sourceCellMap[subIdx], subIdx);
        }

        // Build canonical face ordering
        const labelList& ownC = mesh.owner();
        const labelList& neiC = mesh.neighbour();
        const label nIFC = mesh.nInternalFaces();
        const label nCC = mesh.nCells();

        labelList nFPC(nCC, 0);
        for (label f = 0; f < nIFC; f++)
        {
            nFPC[ownC[f]]++;
            nFPC[neiC[f]]++;
        }

        canonOffset.setSize(nCC + 1);
        canonOffset[0] = 0;
        forAll(nFPC, c) canonOffset[c+1] = canonOffset[c] + nFPC[c];

        label totE = canonOffset[nCC];
        canonFace.setSize(totE);
        canonNeighbor.setSize(totE);
        canonIsOwner.setSize(totE);
        labelList sortKey(totE);

        labelList pos(nCC);
        forAll(pos, c) pos[c] = canonOffset[c];

        for (label f = 0; f < nIFC; f++)
        {
            label o = ownC[f], n = neiC[f];

            canonFace[pos[o]] = f;
            canonNeighbor[pos[o]] = n;
            canonIsOwner[pos[o]] = true;
            sortKey[pos[o]] = krylovGhostInject
                ? sourceCellMap[n] : n;
            pos[o]++;

            canonFace[pos[n]] = f;
            canonNeighbor[pos[n]] = o;
            canonIsOwner[pos[n]] = false;
            sortKey[pos[n]] = krylovGhostInject
                ? sourceCellMap[o] : o;
            pos[n]++;
        }

        // Insertion sort per cell (typically 4-8 faces)
        for (label c = 0; c < nCC; c++)
        {
            label s = canonOffset[c], e = canonOffset[c+1];
            for (label i = s + 1; i < e; i++)
            {
                label key = sortKey[i];
                label fi = canonFace[i];
                label ni = canonNeighbor[i];
                bool oi = canonIsOwner[i];
                label j = i;
                while (j > s && sortKey[j-1] > key)
                {
                    sortKey[j] = sortKey[j-1];
                    canonFace[j] = canonFace[j-1];
                    canonNeighbor[j] = canonNeighbor[j-1];
                    canonIsOwner[j] = canonIsOwner[j-1];
                    j--;
                }
                sortKey[j] = key;
                canonFace[j] = fi;
                canonNeighbor[j] = ni;
                canonIsOwner[j] = oi;
            }
        }

        Info<< "Built canonical face ordering: " << totE
            << " entries for " << nCC << " cells" << endl;
    }

    // Global face ordering for DIC factorization (canonical mode).
    // Sorts internal faces by (min(srcOwn,srcNei), max(srcOwn,srcNei))
    // to reproduce source mesh face processing order.
    labelList canonGlobalFaceOrder;
    if (krylovGhostInject || krylovGhostExtract)
    {
        const label nIF = mesh.nInternalFaces();
        const labelUList& ownF = mesh.owner();
        const labelUList& neiF = mesh.neighbour();
        canonGlobalFaceOrder.setSize(nIF);
        forAll(canonGlobalFaceOrder, i) canonGlobalFaceOrder[i] = i;
        std::sort(
            canonGlobalFaceOrder.begin(),
            canonGlobalFaceOrder.end(),
            [&](label a, label b)
            {
                label aLo = min(sourceCellMap[ownF[a]],
                    sourceCellMap[neiF[a]]);
                label aHi = max(sourceCellMap[ownF[a]],
                    sourceCellMap[neiF[a]]);
                label bLo = min(sourceCellMap[ownF[b]],
                    sourceCellMap[neiF[b]]);
                label bHi = max(sourceCellMap[ownF[b]],
                    sourceCellMap[neiF[b]]);
                return (aLo < bLo) || (aLo == bLo && aHi < bHi);
            }
        );
        Info<< "Built canonical global face order: " << nIF
            << " internal faces" << endl;
    }

    // Canonical assembly mode: compute face-ordering-dependent quantities
    // canonically on the inject side, extract ghost-only matrix data.
    // Eliminates rAU_all, HbyA_all, gradP_all extraction.
    const bool canonicalAssembly =
        pimple.dict().getOrDefault<bool>("canonicalAssembly", false);

    if (canonicalAssembly)
    {
        Info<< "Canonical assembly mode: ghost-only matrix extraction, "
            << "canonical diagonal/source computation" << endl;
    }

    // Direct solver mode: use PETSc MUMPS instead of iterative solvers.
    // Only ghost field values (U, p, U_predicted, rAU, HbyA, nut,
    // nut_preUEqn) are needed — no all-cell or face data extraction.
    const bool useDirectSolver =
        pimple.dict().getOrDefault<bool>("directSolver", false);

    // Rotating-frame window replays are incompatible (for now) with the
    // bit-exact replay modes: the krylov and direct-solver U-correction
    // paths bypass the balanced face-potential reconstruction (pEqn.H),
    // so combining them would silently re-introduce the centrifugal
    // discretisation imbalance.
    if
    (
        rotFrameActive
     && (useDirectSolver || krylovGhostExtract || krylovGhostInject)
    )
    {
        FatalErrorInFunction
            << "rotatingFrameProperties 'active true;' cannot be combined "
            << "with directSolver, krylovGhostExtract or krylovGhostInject "
            << "(unsupported, would break the well-balanced centrifugal "
            << "treatment)." << exit(FatalError);
    }

    // DirectSolver objects (created once, reused across timesteps)
    // Full-mesh solvers are only initialized when no reduced system exists.
    // When reduced system is available, iterative solvers handle the full mesh
    // and only reduced MUMPS solvers are used — ensuring identical PETSc/MUMPS
    // state between first-run and re-run for bitwise-identical results.
    DirectSolver directP(false);  // LU for pressure (negative-definite Laplacian)
    DirectSolver directU(false);  // asymmetric (LU) for momentum
    directP.setTag("P");
    directU.setTag("U");
    // NOTE: directP/directU init is deferred until after reduced system setup

    // Source re-run with ghost Dirichlet: pin sourceGhostCells as Dirichlet
    // in the direct solver, reading ghost data from a previous source run.
    // This produces interior values identical to the subset's direct solver.
    const bool sourceGhostDirichlet =
        (!useGhostCells)
     && useDirectSolver
     && pimple.dict().getOrDefault<bool>("sourceGhostDirichlet", false);

    // Restore non-subset cells to pre-solve values after MUMPS overwrite.
    // When true: non-subset cells frozen (matches re-run mode, MUMPS is
    // post-processing with no feedback into time marching).
    // When false (default): non-subset cells keep iterative solution,
    // MUMPS correction at interior propagates outward via old-time fields,
    // improving ghost data quality at subsequent timesteps.
    const bool restoreNonSubset =
        useDirectSolver
     && pimple.dict().getOrDefault<bool>("restoreNonSubset", false);

    boolList isGhostSource(mesh.nCells(), false);
    if (sourceGhostDirichlet && sourceGhostCells.size() > 0)
    {
        forAll(sourceGhostCells, i)
            isGhostSource[sourceGhostCells[i]] = true;
        Info<< "Source ghost Dirichlet mode: "
            << sourceGhostCells.size() << " cells pinned" << endl;
    }

    // Warn if nOuterCorrectors > 1 with direct solver.
    // MUMPS solves exactly in one pass — PIMPLE outer iterations just
    // duplicate work and multiply extracted ghost data volume.
    if (useDirectSolver)
    {
        label nOuter = pimple.dict().getOrDefault<label>(
            "nOuterCorrectors", 1
        );
        if (nOuter > 1)
        {
            WarningInFunction
                << "directSolver is enabled but nOuterCorrectors = "
                << nOuter << "." << nl
                << "    MUMPS solves the pressure and momentum equations"
                << " exactly in a single pass." << nl
                << "    Additional PIMPLE outer iterations are redundant"
                << " and multiply the ghost data volume by " << nOuter
                << "x." << nl
                << "    Set nOuterCorrectors to 1 for optimal storage."
                << endl;
        }
    }

    // Current source ghost directory (for sourceGhostDirichlet reading)
    fileName currentSourceGhostDir;
    fileName g3SrcPrevDir;   // previous step's G3 dir (three-pass C mirror)

    // Reduced-matrix solve: build subset-sized PETSc system on source mesh.
    // Creates the EXACT same matrix as the subset's direct solver (same
    // size, same sparsity pattern), ensuring identical METIS ordering and
    // LU factorization for bitwise-identical results.
    labelList reducedSourceCellMap;   // subset cell -> source cell index
    labelList reverseSourceCellMap;   // source cell -> subset cell (-1 if not)
    labelList reducedGhostCells;     // ghost cell indices in subset numbering
    boolList  isGhostReduced;        // ghost flags in subset numbering
    labelList reducedFaceSourceFace; // reduced face -> source face index (serial)
    boolList  reducedFaceFlipped;    // whether own/nei were swapped (serial)
    autoPtr<ReducedAddressing> reducedAddrPtr;

    // Serial face geometry for parallel coefficient recomputation.
    // Saved by serial source run, loaded by parallel source run on rank 0.
    // Using serial geometry ensures bit-identical upper/phiHbyA at processor
    // boundary faces (where parallel FP operations differ by ~1 ULP).
    // magSf and nonOrthDC saved separately to match OpenFOAM's computation
    // order: upper = nonOrthDC * (gamma_f * magSf) (FP associativity matters).
    // Weight and Sf saved as RAW serial (for mesh owner), NOT canonical, to
    // avoid the FP complement issue: 1-(1-w) != w. Flip flag tracks whether
    // canonical own/nei are swapped relative to mesh own/nei.
    scalarField serialReducedW;          // raw serial weight (for mesh owner)
    scalarField serialReducedMagSf;      // |Sf| per reduced face
    scalarField serialReducedNonOrthDC;  // nonOrthDeltaCoeffs per reduced face
    vectorField serialReducedSf;         // raw serial Sf (mesh owner→neighbour)
    boolList    serialReducedFlip;       // true if canon own/nei swapped

    // Parallel reduced system: per-rank face/cell mappings for gather/scatter.
    // Set up once, reused each timestep in pEqn.H and UEqn.H.
    labelList parCellProcAddr;            // cellProcAddressing (parallel)
    labelList parRedInternalFaces;        // local internal face indices
    labelList parRedInternalFaceRedIdx;   // their canonical reduced face index
    boolList  parRedInternalFaceFlipped;  // canonical flip
    labelList parRedProcPatch;            // processor patch index (owned)
    labelList parRedProcFace;             // face index within patch (owned)
    labelList parRedProcRedIdx;           // canonical reduced face index (owned)
    boolList  parRedProcFlipped;          // canonical flip (owned)
    // Reverse proc faces: faces owned by remote rank where local cell
    // is the "neighbour" in canonical order. Needed for asymmetric
    // momentum matrix: owning rank provides upper, reverse provides lower.
    labelList parRedProcPatchRev;         // processor patch index (reverse)
    labelList parRedProcFaceRev;          // face index within patch (reverse)
    labelList parRedProcRedIdxRev;        // canonical reduced face index (reverse)
    boolList  parRedProcFlippedRev;       // canonical flip (reverse)
    labelList parRedCells;                // local cell indices in reduced system
    labelList parRedCellSubIdx;           // their subset cell indices
    DirectSolver directPReduced(false);  // LU for pressure (OpenMP-parallel MUMPS)
    DirectSolver directUReduced(false);  // LU for momentum (OpenMP-parallel MUMPS)
    directPReduced.setTag("Pred");
    directUReduced.setTag("Ured");

    // Exactness-safe MUMPS factor reuse (perf-mumps-reuse): a solve() whose
    // matrix is BIT-IDENTICAL to the currently factored one skips the
    // numeric refactorization and performs the back/forward substitution
    // only.  Reuse requires exact bitwise equality of every coefficient
    // (no tolerance), so results are unchanged by construction; both
    // members of a congruent pair make identical reuse decisions because
    // they present identical matrix streams.  Opt-out:
    //   PIMPLE { directFactorReuse false; }
    {
        const bool directFactorReuse =
            pimple.dict().getOrDefault<bool>("directFactorReuse", true);
        directP.setFactorReuse(directFactorReuse);
        directU.setFactorReuse(directFactorReuse);
        directPReduced.setFactorReuse(directFactorReuse);
        directUReduced.setFactorReuse(directFactorReuse);

        // Per-call census log lines (perf-census-gate): opt-in — a
        // production window emits ~10 of them per time step, ~1M lines
        // over a 100k-step run.  The end-of-run timing summary is
        // always printed regardless (counters stay live).
        //   PIMPLE { directSolverCensus true; }
        const bool directSolverCensus =
            pimple.dict().getOrDefault<bool>("directSolverCensus", false);
        directP.setCensus(directSolverCensus);
        directU.setCensus(directSolverCensus);
        directPReduced.setCensus(directSolverCensus);
        directUReduced.setCensus(directSolverCensus);

        if (useDirectSolver)
        {
            Info<< "Direct solver factor reuse (bit-identical matrix): "
                << (directFactorReuse ? "on" : "off")
                << "; per-call census lines: "
                << (directSolverCensus ? "on" : "off") << endl;
        }
    }

    // Reduced MUMPS setup requires sourceCellMap (written by
    // spaceTimeWindowInitCase). On single-pass source runs, sourceCellMap
    // does not exist yet — skip reduced MUMPS (only needed for re-run).
    {
        bool haveScm =
            useDirectSolver
         && (!useGhostCells || g3SourceReduced || g3Congruent)
         && sourceGhostCells.size() > 0
         && Pstream::master()
         && isFile(ghostPerIterDir / "sourceCellMap");
        if (Pstream::parRun())
            Pstream::broadcast(haveScm);

        if (haveScm)
        {
            // Read sourceCellMap (master reads, broadcasts in parallel)
            if (Pstream::master())
            {
                fileName scmPath =
                    ghostPerIterDir / "sourceCellMap";
                IFstream scmIs(scmPath);
                token t(scmIs);
                if (t.isWord() && t.wordToken() == "FoamFile")
                {
                    dictionary hdr(scmIs);
                    if (
                        hdr.getOrDefault<word>("format", "ascii")
                     == "binary"
                    )
                        scmIs.format(IOstreamOption::BINARY);
                }
                else
                    scmIs.putBack(t);
                reducedSourceCellMap = labelList(scmIs);
            }
            if (Pstream::parRun())
                Pstream::broadcast(reducedSourceCellMap);

            Info<< "ReducedSolve: read sourceCellMap: "
                << reducedSourceCellMap.size() << " entries" << endl;
            Pout<< "DBG rank " << Pstream::myProcNo()
                << ": reducedSourceCellMap size="
                << reducedSourceCellMap.size() << endl;

            const label nSubsetCells = reducedSourceCellMap.size();

            // Build reverse map: global source cell -> subset cell
            Map<label> reverseMapGlobal;
            forAll(reducedSourceCellMap, subI)
                reverseMapGlobal.insert(
                    reducedSourceCellMap[subI], subI
                );
            Pout<< "DBG rank " << Pstream::myProcNo()
                << ": reverseMapGlobal size="
                << reverseMapGlobal.size() << endl;

            // Serial: also build array-based reverse map
            if (!Pstream::parRun())
            {
                reverseSourceCellMap.setSize(mesh.nCells(), -1);
                forAll(reducedSourceCellMap, subI)
                    reverseSourceCellMap[
                        reducedSourceCellMap[subI]
                    ] = subI;
            }

            // Build ghost cells in subset numbering
            reducedGhostCells.setSize(sourceGhostCells.size());
            isGhostReduced.setSize(nSubsetCells, false);
            forAll(sourceGhostCells, i)
            {
                auto it =
                    reverseMapGlobal.find(sourceGhostCells[i]);
                if (!it.good())
                {
                    FatalErrorInFunction
                        << "Source ghost cell "
                        << sourceGhostCells[i]
                        << " not found in sourceCellMap"
                        << exit(FatalError);
                }
                reducedGhostCells[i] = it.val();
                isGhostReduced[it.val()] = true;
            }

            Pout<< "DBG rank " << Pstream::myProcNo()
                << ": reducedGhostCells built OK, size="
                << reducedGhostCells.size() << endl;

            // ---- Find reduced faces ----
            DynamicList<label> redOwn;
            DynamicList<label> redNei;

            // Serial: also track source face + flip for direct mapping
            DynamicList<label> redSrcFace;
            DynamicList<bool> redFlipped;

            // Parallel: track per-rank face info for later gather
            // Each entry: (rank, localFace/patchFace, isInternal,
            //              patchIdx, flip)
            struct ParFaceEntry
            {
                label rank;
                label localIdx;
                bool isInternal;
                label patchIdx;
                bool flipped;
            };
            DynamicList<ParFaceEntry> parFaceEntries;

            if (!Pstream::parRun())
            {
                // Serial face discovery
                const labelUList& srcOwn =
                    mesh.lduAddr().lowerAddr();
                const labelUList& srcNei =
                    mesh.lduAddr().upperAddr();
                const label nSrcIF = mesh.nInternalFaces();

                for (label f = 0; f < nSrcIF; f++)
                {
                    label subO =
                        reverseSourceCellMap[srcOwn[f]];
                    label subN =
                        reverseSourceCellMap[srcNei[f]];
                    if (subO >= 0 && subN >= 0)
                    {
                        if (subO < subN)
                        {
                            redOwn.append(subO);
                            redNei.append(subN);
                            redFlipped.append(false);
                        }
                        else
                        {
                            redOwn.append(subN);
                            redNei.append(subO);
                            redFlipped.append(true);
                        }
                        redSrcFace.append(f);
                    }
                }
            }
            else
            {
                // Parallel face discovery
                labelIOList cellProcAddrIO
                (
                    IOobject
                    (
                        "cellProcAddressing",
                        mesh.facesInstance(),
                        polyMesh::meshSubDir,
                        mesh,
                        IOobject::MUST_READ,
                        IOobject::NO_WRITE
                    )
                );
                parCellProcAddr = cellProcAddrIO;
                Pout<< "DBG rank " << Pstream::myProcNo()
                    << ": cellProcAddr size="
                    << parCellProcAddr.size()
                    << " nCells=" << mesh.nCells()
                    << " nInternalFaces=" << mesh.nInternalFaces()
                    << endl;

                // A. Local internal faces
                const labelUList& srcOwn =
                    mesh.lduAddr().lowerAddr();
                const labelUList& srcNei =
                    mesh.lduAddr().upperAddr();
                const label nIF = mesh.nInternalFaces();

                DynamicList<label> myIntFaces;
                DynamicList<label> myIntRedIdx;  // filled later
                DynamicList<bool> myIntFlipped;

                for (label f = 0; f < nIF; f++)
                {
                    label gOwn = parCellProcAddr[srcOwn[f]];
                    label gNei = parCellProcAddr[srcNei[f]];
                    auto itO = reverseMapGlobal.find(gOwn);
                    auto itN = reverseMapGlobal.find(gNei);
                    if (itO.good() && itN.good())
                    {
                        label subO = itO.val();
                        label subN = itN.val();
                        bool flip = (subO > subN);
                        myIntFaces.append(f);
                        myIntFlipped.append(flip);
                        if (!flip)
                        {
                            redOwn.append(subO);
                            redNei.append(subN);
                        }
                        else
                        {
                            redOwn.append(subN);
                            redNei.append(subO);
                        }
                        parFaceEntries.append(
                            {Pstream::myProcNo(), f,
                             true, -1, flip}
                        );
                    }
                }
                Pout<< "DBG rank " << Pstream::myProcNo()
                    << ": found " << myIntFaces.size()
                    << " internal reduced faces" << endl;

                // B. Processor boundary faces
                const polyBoundaryMesh& bm =
                    mesh.boundaryMesh();

                // Exchange global cell indices
                PstreamBuffers pBufs(
                    Pstream::commsTypes::nonBlocking
                );
                forAll(bm, patchi)
                {
                    const polyPatch& pp = bm[patchi];
                    if (isA<processorPolyPatch>(pp))
                    {
                        const processorPolyPatch& procPp =
                            refCast
                                <const processorPolyPatch>(pp);
                        UOPstream toNbr(
                            procPp.neighbProcNo(), pBufs
                        );
                        labelList myGlobal(pp.size());
                        forAll(pp, i)
                            myGlobal[i] =
                                parCellProcAddr[
                                    pp.faceCells()[i]
                                ];
                        toNbr << myGlobal;
                    }
                }
                pBufs.finishedSends();

                DynamicList<label> myProcPatch;
                DynamicList<label> myProcFace;
                DynamicList<bool> myProcFlipped;
                // Reverse: faces owned by remote rank
                DynamicList<label> myProcPatchR;
                DynamicList<label> myProcFaceR;
                DynamicList<bool> myProcFlippedR;

                forAll(bm, patchi)
                {
                    const polyPatch& pp = bm[patchi];
                    if (isA<processorPolyPatch>(pp))
                    {
                        const processorPolyPatch& procPp =
                            refCast
                                <const processorPolyPatch>(pp);
                        UIPstream fromNbr(
                            procPp.neighbProcNo(), pBufs
                        );
                        labelList nbrGlobal;
                        fromNbr >> nbrGlobal;

                        // Lower-rank owns the face
                        bool iOwn = (
                            Pstream::myProcNo()
                          < procPp.neighbProcNo()
                        );

                        forAll(pp, fi)
                        {
                            label gLocal =
                                parCellProcAddr[
                                    pp.faceCells()[fi]
                                ];
                            label gRemote = nbrGlobal[fi];
                            auto itL =
                                reverseMapGlobal.find(gLocal);
                            auto itR =
                                reverseMapGlobal.find(gRemote);

                            if (itL.good() && itR.good())
                            {
                                if (iOwn)
                                {
                                    label subL = itL.val();
                                    label subR = itR.val();
                                    bool flip = (subL > subR);
                                    myProcPatch.append(patchi);
                                    myProcFace.append(fi);
                                    myProcFlipped.append(flip);
                                    if (!flip)
                                    {
                                        redOwn.append(subL);
                                        redNei.append(subR);
                                    }
                                    else
                                    {
                                        redOwn.append(subR);
                                        redNei.append(subL);
                                    }
                                    parFaceEntries.append(
                                        {Pstream::myProcNo(), fi,
                                         false, patchi, flip}
                                    );
                                }
                                else
                                {
                                    // Reverse: remote rank owns
                                    // this face. Store for
                                    // asymmetric momentum gather.
                                    label subL = itL.val();
                                    label subR = itR.val();
                                    bool flip = (subL > subR);
                                    myProcPatchR.append(patchi);
                                    myProcFaceR.append(fi);
                                    myProcFlippedR.append(flip);
                                }
                            }
                        }
                    }
                }

                // Store local processor face info
                parRedProcPatch = myProcPatch;
                parRedProcFace = myProcFace;
                parRedProcFlipped = myProcFlipped;
                parRedProcPatchRev = myProcPatchR;
                parRedProcFaceRev = myProcFaceR;
                parRedProcFlippedRev = myProcFlippedR;
                parRedInternalFaces = myIntFaces;
                parRedInternalFaceFlipped = myIntFlipped;
                Pout<< "DBG rank " << Pstream::myProcNo()
                    << ": ownedProcFaces=" << myProcPatch.size()
                    << " reverseProcFaces=" << myProcPatchR.size()
                    << " totalOwnNei=" << redOwn.size()
                    << endl;

                // C. Gather face pairs to rank 0
                List<labelList> allOwn(Pstream::nProcs());
                List<labelList> allNei(Pstream::nProcs());
                allOwn[Pstream::myProcNo()] = redOwn;
                allNei[Pstream::myProcNo()] = redNei;
                Pstream::gatherList(allOwn);
                Pstream::gatherList(allNei);

                // Build per-rank cell mappings
                {
                    DynamicList<label> myCells;
                    DynamicList<label> myCellSub;
                    forAll(parCellProcAddr, localI)
                    {
                        auto it = reverseMapGlobal.find(
                            parCellProcAddr[localI]
                        );
                        if (it.good())
                        {
                            myCells.append(localI);
                            myCellSub.append(it.val());
                        }
                    }
                    parRedCells = myCells;
                    parRedCellSubIdx = myCellSub;
                }
                Pout<< "DBG rank " << Pstream::myProcNo()
                    << ": parRedCells=" << parRedCells.size()
                    << endl;

                // C.1 Master: merge, sort, build per-rank
                //     canonical index lists
                List<labelList> perRankRedIdx(
                    Pstream::nProcs()
                );
                if (Pstream::master())
                {
                    // Merge all face pairs
                    redOwn.clear();
                    redNei.clear();
                    DynamicList<label> faceRank;
                    DynamicList<label> faceLocalIdx;
                    forAll(allOwn, pi)
                    {
                        forAll(allOwn[pi], fi)
                        {
                            redOwn.append(allOwn[pi][fi]);
                            redNei.append(allNei[pi][fi]);
                            faceRank.append(pi);
                            faceLocalIdx.append(fi);
                        }
                    }

                    // Sort by (owner, neighbour)
                    label nRedFaces = redOwn.size();
                    labelList sortOrder(nRedFaces);
                    forAll(sortOrder, i) sortOrder[i] = i;
                    {
                        labelList tO(redOwn);
                        labelList tN(redNei);
                        std::stable_sort(
                            sortOrder.begin(),
                            sortOrder.end(),
                            [&](label a, label b)
                            {
                                if (tO[a] != tO[b])
                                    return tO[a] < tO[b];
                                return tN[a] < tN[b];
                            }
                        );
                    }

                    labelList sOwn(nRedFaces);
                    labelList sNei(nRedFaces);
                    {
                        // Count faces per rank
                        labelList perRankCount(
                            Pstream::nProcs(), 0
                        );
                        forAll(sortOrder, ci)
                        {
                            label orig = sortOrder[ci];
                            sOwn[ci] = redOwn[orig];
                            sNei[ci] = redNei[orig];
                            perRankCount[faceRank[orig]]++;
                        }
                        forAll(perRankRedIdx, pi)
                            perRankRedIdx[pi].setSize(
                                perRankCount[pi]
                            );
                        // Fill canonical indices.
                        // Index by faceLocalIdx (local position
                        // in rank's face list) so that
                        // perRankRedIdx[r][localPos] = canonical
                        // index, matching the coefficient
                        // extraction order in UEqn.H/pEqn.H.
                        forAll(sortOrder, ci)
                        {
                            label orig = sortOrder[ci];
                            label r = faceRank[orig];
                            label localFi =
                                faceLocalIdx[orig];
                            perRankRedIdx[r][localFi] = ci;
                        }
                    }

                    redOwn = sOwn;
                    redNei = sNei;
                }

                // C.2 Broadcast perRankRedIdx from master
                Pstream::broadcast(perRankRedIdx);

                // C.3 All ranks: assign canonical indices
                {
                    const labelList& myRedIdx =
                        perRankRedIdx[Pstream::myProcNo()];
                    parRedInternalFaceRedIdx.setSize(
                        parRedInternalFaces.size()
                    );
                    parRedProcRedIdx.setSize(
                        parRedProcPatch.size()
                    );
                    label nInt = parRedInternalFaces.size();
                    for (label i = 0; i < nInt; i++)
                        parRedInternalFaceRedIdx[i] =
                            myRedIdx[i];
                    for (
                        label i = 0;
                        i < parRedProcPatch.size();
                        i++
                    )
                        parRedProcRedIdx[i] =
                            myRedIdx[nInt + i];
                }

                // Exchange canonical indices for reverse proc
                // faces. Owning rank sends its (faceIdx, redIdx)
                // pairs; non-owning rank fills parRedProcRedIdxRev.
                {
                    PstreamBuffers pBufsRev(
                        Pstream::commsTypes::nonBlocking
                    );
                    const polyBoundaryMesh& bm2 =
                        mesh.boundaryMesh();
                    // Build per-patch map: faceIdx -> redIdx
                    // from owned proc faces
                    Map<label> patchFaceToRedIdx;
                    forAll(parRedProcPatch, i)
                    {
                        // Encode (patch, face) -> redIdx
                        // Multiple patches possible, so we
                        // send per-patch
                    }
                    // Send owned proc face info per patch
                    forAll(bm2, patchi)
                    {
                        const polyPatch& pp2 = bm2[patchi];
                        if (isA<processorPolyPatch>(pp2))
                        {
                            const processorPolyPatch& procPp2 =
                                refCast
                                <const processorPolyPatch>(pp2);
                            // Collect owned reduced faces on
                            // this patch
                            labelList faceIdxs;
                            labelList redIdxs;
                            {
                                DynamicList<label> fi_list;
                                DynamicList<label> ri_list;
                                forAll(parRedProcPatch, i)
                                {
                                    if (parRedProcPatch[i]
                                        == patchi)
                                    {
                                        fi_list.append(
                                            parRedProcFace[i]);
                                        ri_list.append(
                                            parRedProcRedIdx[i]);
                                    }
                                }
                                faceIdxs = fi_list;
                                redIdxs = ri_list;
                            }
                            UOPstream toNbr2(
                                procPp2.neighbProcNo(),
                                pBufsRev
                            );
                            toNbr2 << faceIdxs << redIdxs;
                        }
                    }
                    pBufsRev.finishedSends();
                    // Receive and fill reverse indices
                    parRedProcRedIdxRev.setSize(
                        parRedProcPatchRev.size(), -1
                    );
                    forAll(bm2, patchi)
                    {
                        const polyPatch& pp2 = bm2[patchi];
                        if (isA<processorPolyPatch>(pp2))
                        {
                            const processorPolyPatch& procPp2 =
                                refCast
                                <const processorPolyPatch>(pp2);
                            UIPstream fromNbr2(
                                procPp2.neighbProcNo(),
                                pBufsRev
                            );
                            labelList nbrFaceIdxs;
                            labelList nbrRedIdxs;
                            fromNbr2
                                >> nbrFaceIdxs >> nbrRedIdxs;
                            // Match against my reverse faces
                            // on this patch
                            forAll(parRedProcPatchRev, ri)
                            {
                                if (parRedProcPatchRev[ri]
                                    == patchi)
                                {
                                    label myFi =
                                        parRedProcFaceRev[ri];
                                    forAll(nbrFaceIdxs, ni)
                                    {
                                        if (nbrFaceIdxs[ni]
                                            == myFi)
                                        {
                                            parRedProcRedIdxRev
                                                [ri] =
                                                nbrRedIdxs[ni];
                                            break;
                                        }
                                    }
                                }
                            }
                        }
                    }
                    // Verify all reverse faces got indices
                    forAll(parRedProcRedIdxRev, i)
                    {
                        if (parRedProcRedIdxRev[i] < 0)
                        {
                            FatalErrorInFunction
                                << "Reverse proc face " << i
                                << " has no canonical index"
                                << exit(FatalError);
                        }
                    }
                    Pout<< "DBG-E rank " << Pstream::myProcNo()
                        << ": " << parRedProcPatchRev.size()
                        << " reverse proc reduced faces" << endl;
                }
                Pout<< "DBG-F rank " << Pstream::myProcNo()
                    << ": before broadcast own/nei" << endl;

                // Broadcast sorted own/nei from master
                {
                    labelList sOwnBcast(redOwn);
                    labelList sNeiBcast(redNei);
                    Pstream::broadcast(sOwnBcast);
                    Pstream::broadcast(sNeiBcast);
                    if (!Pstream::master())
                    {
                        redOwn = sOwnBcast;
                        redNei = sNeiBcast;
                    }
                }
            }

            // --- Common: sort (serial) or use gathered (parallel) ---
            labelList sortedOwn, sortedNei;
            if (!Pstream::parRun())
            {
                // Serial: sort by (owner, neighbour)
                labelList sortOrder(redOwn.size());
                forAll(sortOrder, i) sortOrder[i] = i;
                {
                    labelList tO(redOwn);
                    labelList tN(redNei);
                    std::stable_sort(
                        sortOrder.begin(),
                        sortOrder.end(),
                        [&](label a, label b)
                        {
                            if (tO[a] != tO[b])
                                return tO[a] < tO[b];
                            return tN[a] < tN[b];
                        }
                    );
                }
                sortedOwn.setSize(redOwn.size());
                sortedNei.setSize(redNei.size());
                reducedFaceSourceFace.setSize(redSrcFace.size());
                reducedFaceFlipped.setSize(redFlipped.size());
                forAll(sortOrder, i)
                {
                    sortedOwn[i] = redOwn[sortOrder[i]];
                    sortedNei[i] = redNei[sortOrder[i]];
                    reducedFaceSourceFace[i] =
                        redSrcFace[sortOrder[i]];
                    reducedFaceFlipped[i] =
                        redFlipped[sortOrder[i]];
                }
            }
            else
            {
                // Parallel: already sorted on master, broadcast
                sortedOwn = redOwn;
                sortedNei = redNei;
            }

            Pout<< "DBG rank " << Pstream::myProcNo()
                << ": before ReducedAddressing, sortedOwn="
                << sortedOwn.size() << " sortedNei="
                << sortedNei.size() << endl;
            Info<< "ReducedSolve: " << nSubsetCells << " cells, "
                << sortedOwn.size() << " internal faces, "
                << reducedGhostCells.size() << " ghost cells"
                << endl;

            // Create reduced addressing (all ranks)
            reducedAddrPtr.reset(
                new ReducedAddressing(
                    nSubsetCells, sortedOwn, sortedNei
                )
            );

            // Save / load serial face geometry for parallel coefficient
            // recomputation.  Serial run saves w, geomCoeff, Sf per
            // reduced face (in canonical order, accounting for flip).
            // Parallel run loads on rank 0 for recomputing upper and
            // phiHbyA with serial-identical FP operations.
            {
                const label nRF = sortedOwn.size();
                fileName geomPath =
                    ghostPerIterDir / "serialReducedFaceGeom.bin";

                if (!Pstream::parRun())
                {
                    // Serial: save face geometry
                    const surfaceScalarField& meshW =
                        mesh.weights();
                    const surfaceScalarField& meshNoDC =
                        mesh.nonOrthDeltaCoeffs();
                    const surfaceScalarField& meshMagSf =
                        mesh.magSf();
                    const surfaceVectorField& meshSf =
                        mesh.Sf();

                    serialReducedW.setSize(nRF);
                    serialReducedMagSf.setSize(nRF);
                    serialReducedNonOrthDC.setSize(nRF);
                    serialReducedSf.setSize(nRF);
                    serialReducedFlip.setSize(nRF);

                    for (label rf = 0; rf < nRF; rf++)
                    {
                        label f = reducedFaceSourceFace[rf];
                        // Save RAW serial values (no flip transform)
                        // to preserve exact FP bit patterns.
                        serialReducedW[rf] = meshW[f];
                        serialReducedMagSf[rf] = meshMagSf[f];
                        serialReducedNonOrthDC[rf] = meshNoDC[f];
                        serialReducedSf[rf] = meshSf[f];
                        serialReducedFlip[rf] =
                            reducedFaceFlipped[rf];
                    }

                    std::ofstream ofs(
                        geomPath.c_str(), std::ios::binary
                    );
                    ofs.write(
                        reinterpret_cast<const char*>(
                            serialReducedW.cdata()),
                        nRF * sizeof(scalar)
                    );
                    ofs.write(
                        reinterpret_cast<const char*>(
                            serialReducedMagSf.cdata()),
                        nRF * sizeof(scalar)
                    );
                    ofs.write(
                        reinterpret_cast<const char*>(
                            serialReducedNonOrthDC.cdata()),
                        nRF * sizeof(scalar)
                    );
                    ofs.write(
                        reinterpret_cast<const char*>(
                            serialReducedSf.cdata()),
                        nRF * sizeof(vector)
                    );
                    // Write flip flags as chars (1 byte each)
                    {
                        List<char> flipChars(nRF);
                        forAll(serialReducedFlip, i)
                            flipChars[i] =
                                serialReducedFlip[i] ? 1 : 0;
                        ofs.write(flipChars.cdata(),
                            nRF * sizeof(char));
                    }
                    Info<< "Saved serial face geometry: "
                        << nRF << " faces to "
                        << geomPath << endl;
                }
                else if (Pstream::master())
                {
                    // Parallel rank 0: load serial face geometry
                    std::ifstream ifs(
                        geomPath.c_str(), std::ios::binary
                    );
                    serialReducedW.setSize(nRF);
                    serialReducedMagSf.setSize(nRF);
                    serialReducedNonOrthDC.setSize(nRF);
                    serialReducedSf.setSize(nRF);
                    serialReducedFlip.setSize(nRF);
                    if (ifs)
                    {
                        // Load from file (standard parallel mode)
                        ifs.read(
                            reinterpret_cast<char*>(
                                serialReducedW.data()),
                            nRF * sizeof(scalar)
                        );
                        ifs.read(
                            reinterpret_cast<char*>(
                                serialReducedMagSf.data()),
                            nRF * sizeof(scalar)
                        );
                        ifs.read(
                            reinterpret_cast<char*>(
                                serialReducedNonOrthDC.data()),
                            nRF * sizeof(scalar)
                        );
                        ifs.read(
                            reinterpret_cast<char*>(
                                serialReducedSf.data()),
                            nRF * sizeof(vector)
                        );
                        {
                            List<char> flipChars(nRF);
                            ifs.read(flipChars.data(),
                                nRF * sizeof(char));
                            forAll(serialReducedFlip, i)
                                serialReducedFlip[i] =
                                    (flipChars[i] != 0);
                        }
                        Info<< "Loaded serial face geometry: "
                            << nRF << " faces from "
                            << geomPath << endl;
                    }
                    else
                    {
                        // No serial geometry file — use local
                        // mesh geometry. Valid when all reduced
                        // faces are internal on rank 0 (constrained
                        // decomposition: subset cells on one rank).
                        Info<< "No serial face geometry file."
                            << " Using local mesh geometry ("
                            << parRedInternalFaces.size()
                            << " internal reduced faces on rank 0)."
                            << endl;

                        if (parRedInternalFaces.size() != nRF)
                        {
                            FatalErrorInFunction
                                << "Expected " << nRF
                                << " reduced faces on rank 0 but"
                                << " found "
                                << parRedInternalFaces.size()
                                << ". All reduced faces must be on"
                                << " rank 0 (use constrained"
                                << " decomposition or provide"
                                << " serialReducedFaceGeom.bin)."
                                << exit(FatalError);
                        }

                        // Build canonical → local face mapping
                        labelList canonToLocal(nRF, -1);
                        boolList canonFlip(nRF, false);
                        forAll(parRedInternalFaceRedIdx, i)
                        {
                            label ri =
                                parRedInternalFaceRedIdx[i];
                            canonToLocal[ri] =
                                parRedInternalFaces[i];
                            canonFlip[ri] =
                                parRedInternalFaceFlipped[i];
                        }

                        const surfaceScalarField& mW =
                            mesh.weights();
                        const surfaceScalarField& mNoDC =
                            mesh.nonOrthDeltaCoeffs();
                        const surfaceScalarField& mMagSf =
                            mesh.magSf();
                        const surfaceVectorField& mSf =
                            mesh.Sf();

                        for (label rf = 0; rf < nRF; rf++)
                        {
                            label f = canonToLocal[rf];
                            serialReducedW[rf] = mW[f];
                            serialReducedMagSf[rf] =
                                mMagSf[f];
                            serialReducedNonOrthDC[rf] =
                                mNoDC[f];
                            serialReducedSf[rf] = mSf[f];
                            serialReducedFlip[rf] =
                                canonFlip[rf];
                        }
                    }
                }
            }

            // Initialize MUMPS solvers (rank 0 only in parallel)
            if (!Pstream::parRun() || Pstream::master())
            {
                directPReduced.initPattern(
                    *reducedAddrPtr, nSubsetCells
                );
                directUReduced.initPattern(
                    *reducedAddrPtr, nSubsetCells
                );
            }
        }
    }

    // Deferred initialization of full-mesh direct solvers.
    // Only create them when no reduced system exists (pure MUMPS
    // full-mesh mode). When reduced system is available, iterative
    // solvers handle the full mesh to avoid MUMPS state contamination.
    if
    (
        useDirectSolver
     && (!reducedAddrPtr.valid() || g3SourceReduced)
    )
    {
        // g3SourceReduced: momentum keeps the full-mesh direct branch
        // (symmetric with the subset) while pressure goes reduced —
        // both patterns needed.
        Info<< "Direct solver mode: PETSc MUMPS (full mesh)" << endl;
        directP.initPattern(mesh.lduAddr(), mesh.nCells());
        directU.initPattern(mesh.lduAddr(), mesh.nCells());
    }
    if (useDirectSolver && reducedAddrPtr.valid())
    {
        Info<< "Direct solver mode: PETSc MUMPS (reduced only, "
            << "iterative for full mesh)" << endl;
    }

    // Non-subset cells: source cells NOT in the reduced system (sourceCellMap).
    // Used to save/restore their values during first-run reduced solve,
    // ensuring the field state matches what the re-run would have.
    labelList nonSubsetCells;
    if (reducedAddrPtr.valid())
    {
        DynamicList<label> nsc;
        if (!Pstream::parRun())
        {
            for (label i = 0; i < mesh.nCells(); i++)
            {
                if (reverseSourceCellMap[i] < 0)
                    nsc.append(i);
            }
        }
        else
        {
            // Parallel: use parRedCells to identify subset cells
            boolList inSubset(mesh.nCells(), false);
            forAll(parRedCells, i)
                inSubset[parRedCells[i]] = true;
            for (label i = 0; i < mesh.nCells(); i++)
            {
                if (!inSubset[i])
                    nsc.append(i);
            }
        }
        nonSubsetCells = nsc;
        Info<< "Non-subset cells: " << nonSubsetCells.size() << endl;
    }

    // Boolean: which source cells are in the subset (for extraction filtering)
    boolList srcCellInSubset;
    if (krylovGhostExtract)
    {
        srcCellInSubset.setSize(mesh.nCells(), false);
        forAll(sourceCellMap, i)
            srcCellInSubset[sourceCellMap[i]] = true;
    }

    // Outermost ghost cells: ghost cells with >=1 non-subset neighbor.
    // These are the only ghost cells needing injection during DIC sweeps.
    labelList outermostGhostCells;
    if (krylovGhostExtract && sourceGhostCells.size() > 0)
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
        outermostGhostCells = outermost;
        Info<< "Outermost ghost cells: " << outermost.size()
            << " (of " << sourceGhostCells.size() << " total)"
            << endl;
    }

    // GAMG agglomeration data (cached, built on first use in pEqn.H).
    // Persists across timesteps since agglomeration is geometry-based.
    bool gamgInitialized = false;
    label gamgNLevels = 0;
    // Per coarse level L (0..gamgNLevels-1):
    //   restrictAddr: fine cells at level L → coarse cells at level L+1
    //   coarse mesh addressing for GS sweeps
    List<labelList> gamgRestrictAddr;
    labelList gamgNCoarseCellsPerLevel;
    labelList gamgNCoarseFacesPerLevel;
    List<labelList> gamgCoarseOwner;
    List<labelList> gamgCoarseNeighbour;
    // Per-cell adjacency at each coarse level (for GS sweeps)
    List<labelList> gamgCoarseOffset;
    List<labelList> gamgCoarseFaceIdx;
    List<labelList> gamgCoarseNb;
    // Ghost info at each coarse level
    List<labelList> gamgCoarseGhostCells;
    // Outermost ghost at finest level (for GS injection)
    labelList gamgOutermostGhost;
    // faceRestrictAddressing (for building coarse matrices from fine)
    List<labelList> gamgFaceRestrictAddr;
    List<boolList> gamgFaceFlipMap;
    // Inject-side cached mappings (computed once from agglomeration file)
    labelList gamgOutermostGhostSubIdx;  // outermost data idx -> subset cell
    labelList gamgOutermostDataMap;      // subset cell -> outermost data idx (-1)
    labelList gamgCellBySrc;             // subset cells sorted by source index

    // Ghost phi mapping (disabled — phi overwrite was found to worsen results).
    // Phi is a derived quantity, computed locally from U/p like in parallel
    // domain decomposition.  Explicit phi overwrite creates inconsistency.
    labelList ghostPhiMap;
    scalarList ghostPhiSign;

    // Correct initial phi to be divergence-free.
    // createPhi.H computes phi = linearInterpolate(U) & Sf, which does NOT
    // satisfy continuity.  The source case reads pressure-corrected phi from
    // file.  Without this correction, the wrong phi propagates through
    // fvm::div(phi,U) into UEqn, HbyA, and the pressure equation, causing
    // O(1) pressure errors that persist across PIMPLE iterations.
    if (false && useGhostCells)
    {
        Info<< "Correcting initial phi for continuity..." << endl;

        volScalarField pCorr
        (
            IOobject
            (
                "pCorr",
                runTime.timeName(),
                mesh,
                IOobject::NO_READ,
                IOobject::NO_WRITE
            ),
            mesh,
            dimensionedScalar(dimArea/dimTime, Zero),
            p.boundaryField().types()
        );

        fvScalarMatrix pCorrEqn
        (
            fvm::laplacian(pCorr) == fvc::div(phi)
        );

        pCorrEqn.setReference(pRefCell, scalar(0));
        pCorrEqn.solve();
        phi -= pCorrEqn.flux();

        Info<< "  Initial phi continuity corrected" << endl;
    }

    // * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

    Info<< "\nStarting time loop\n" << endl;

    // Phase-2 mode-2: Catmull-Rom interp helpers available throughout the
    // time loop (used by overwriteGhostCellsInterp.H, pEqn.H ghost reads,
    // any future site).  No-op unless ghostTimeInterpolation != "exact".
    #include "phase2InterpHelpers.H"

    // Solver-side sponge weights for AUX fields (HbyA, rAU, U_predicted, nut).
    // U and p ghost rows are blended by GhostCellConstraint fvOption; this
    // adds the same blend to the 4 aux fields read in pEqn.H, for full
    // 6-field symmetry.  Reads ghostSponge*/ghostSpongeMinWeight from PIMPLE.
    #include "spongeWeightsInit.H"

    while (runTime.run())
    {
        #include "readDyMControls.H"

        if (LTS)
        {
            #include "setRDeltaT.H"
        }
        else
        {
            #include "CourantNo.H"
            #include "setDeltaT.H"
        }

        ++runTime;

        Info<< "Time = " << runTime.timeName() << nl << endl;

        // co-rotating frame, stage 2 (variant A): the frame of the new time level
        // (dTheta_n, the entrainment flux E) and the old time levels of U
        // and Uf rotated into the new basis -- the source's ddt of U_abs at
        // the moved cell, expressed in the basis attached to the static mesh
        if (corot.active())
        {
            corot.update();
            corot.rotateOldTimes(U, Uf);
            // as dynamicMotionSolverFvMesh::update() does after moving the
            // mesh: the boundary values of U (the rim tables of the new time,
            // the wall velocity of the new frame) refreshed before the first
            // outer iteration -- without it the explicit terms (grad(U) of
            // the stress and of linearUpwind) of the first outer iteration
            // see the values of the previous step's evaluation (measured on
            // RU_CHANNEL4, 40 steps at 1e-13: 5e-4 ... 9e-4 of U instead of
            // the rounding-level identity with the kinematic twin).  Only when
            // the twin is a MOVING window: a frame that never rotates (the
            // omega = 0 control) steps exactly as the static replay, which
            // has no such refresh (acceptance test 2026-10-24: 1.8e-9 of U and
            // 0 of 48 files identical with it)
            if (corot.movingTwin()) U.correctBoundaryConditions();
        }

        // --- Pressure-velocity PIMPLE corrector loop
        while (pimple.loop())
        {
            if (pimple.firstIter() || moveMeshOuterCorrectors)
            {
                // Do any mesh changes
                mesh.controlledUpdate();

                if (mesh.changing())
                {
                    MRF.update();

                    bool doCorrectPhi = correctPhi;
                    if (doCorrectPhi && mode3Window && !replayCorrectPhi)
                    {
                        // skipped only when the step moved the cells rigidly
                        const scalar dV =
                            gMax(mag(mesh.V().field() - mesh.V0().field())/mesh.V().field());
                        // 1e-4: the first step of a window whose start-time points were read with a few digits
                        // shows ~1e-6; a deforming zone changes its cells by far more
                        doCorrectPhi = (dV > 1e-4);
                        if (runTime.timeIndex() - runTime.startTimeIndex() <= 2)
                        {
                            Info<< "replayCorrectPhi false: largest relative change of a cell volume in this step "
                                << dV << (doCorrectPhi ? " (not rigid: correctPhi kept)" : " (rigid: correctPhi skipped)") << endl;
                        }
                    }
                    if (doCorrectPhi)
                    {
                        // Calculate absolute flux
                        // from the mapped surface velocity
                        phi = mesh.Sf() & Uf();

                        #include "correctPhi.H"

                        // Make the flux relative to the mesh motion
                        fvc::makeRelative(phi, U);
                    }

                    if (checkMeshCourantNo)
                    {
                        #include "meshCourantNo.H"
                    }
                }
            }

            // Overwrite ghost cells before momentum assembly.
            // Skip on firstIter: ghost U/p already have correct old-time
            // values from IC (or previous timestep end-of-loop overwrite).
            if (useGhostCells && !pimple.firstIter())
            {
                // Pre-UEqn: read from previous iteration's final state
                if (perIterationGhost)
                {
                    currentGhostDir =
                        ghostBasePath / runTime.timeName()
                      / ("pimple_" + Foam::name(pimple.corr() - 1));
                }
                else
                {
                    currentGhostDir = ghostBasePath / runTime.timeName();
                }
                // Every-step dump (bit-exact path): exact-step read
                #include "overwriteGhostCells.H"

                // Sparse-N dump (non-bit-exact): if
                // ghostTimeInterpolation != "exact", this header scans
                // available time dirs, picks 4 bracketing times, and
                // Catmull-Rom interpolates U and p at current time.
                // No-op if ghostTimeInterpolation == "exact" (default).
                {
                    const labelList& ghostCells =
                        mesh.cellZones()["ghostCells"];
                    fileName ghostPerIterDir = ghostBasePath;
                    #include "overwriteGhostCellsInterp.H"
                }

                // Sparse-N dump, mass-conservation correction: adjust OIF flux
                // after ghost U overwrite to enforce ∫φ·dA = 0 across the
                // ghost-interior interface.  No-op when adjustGhostFlux=false
                // (default).  Safe at N=1: source's ghost U is divergence-
                // free already, correction computes ~0 and applies ~0.
                {
                    const labelList& ghostCells =
                        mesh.cellZones()["ghostCells"];
                    #include "adjustGhostFlux.H"
                }
            }

            // Set ghost dir for pEqn and post-pEqn reads (current iter)
            if (useGhostCells)
            {
                if (perIterationGhost)
                {
                    currentGhostDir =
                        ghostBasePath / runTime.timeName()
                      / ("pimple_" + Foam::name(pimple.corr()));
                }
                else
                {
                    currentGhostDir = ghostBasePath / runTime.timeName();
                }
            }

            // Set source ghost directory for re-run mode.
            // G3 scheme (2026-07-06): with perIterationGhost false the
            // re-run pins EVERY outer to the single converged per-step
            // dump (top-level <time>/), matching the subset exactly.
            if (sourceGhostDirichlet)
            {
                const bool perIterSrc =
                    pimple.dict().getOrDefault<bool>
                    (
                        "perIterationGhost", false
                    );
                currentSourceGhostDir =
                    perIterSrc
                  ? (
                        ghostPerIterDir / runTime.timeName()
                      / ("pimple_" + Foam::name(pimple.corr()))
                    )
                  : (ghostPerIterDir / runTime.timeName());
            }

            // Variant-C band-internal flux reset (every outer, incl. first)
            if (g3FluxReset && useGhostCells)
            {
                const labelUList& fOwn = mesh.owner();
                const labelUList& fNei = mesh.neighbour();
                const scalarField& wF =
                    mesh.weights().primitiveField();
                const vectorField& SfF =
                    mesh.Sf().primitiveField();
                label nReset = 0;
                forAll(fNei, facei)
                {
                    if (isGhost[fOwn[facei]] && isGhost[fNei[facei]])
                    {
                        const vector Uf =
                            wF[facei]*U[fOwn[facei]]
                          + (1.0 - wF[facei])*U[fNei[facei]];
                        phi.primitiveFieldRef()[facei] = Uf & SfF[facei];
                        ++nReset;
                    }
                }
                if (pimple.firstIter() && runTime.timeIndex() <= 2)
                {
                    Info<< "g3FluxReset: " << nReset
                        << " band-internal faces" << endl;
                }
            }

            // Source-mode (no ghost zone): set the per-step G3 dir so the
            // band mirror and the reduced-solve pin reads can fire.
            if (sourceGhostDirichlet && !useGhostCells
             && ghostPerIterDir.size() > 0)
            {
                const bool perIterSrc2 =
                    pimple.dict().getOrDefault<bool>
                    (
                        "perIterationGhost", false
                    );
                currentSourceGhostDir =
                    perIterSrc2
                  ? (
                        ghostPerIterDir / runTime.timeName()
                      / ("pimple_" + Foam::name(pimple.corr()))
                    )
                  : (ghostPerIterDir / runTime.timeName());
            }

            // Pre-UEqn G3 band mirror (three-pass C)
            #include "g3SourceBandOverwrite.H"

            if (g3ProbeCell >= 0)
            {
                char g3buf[160];
                snprintf(g3buf, sizeof(g3buf),
                    "G3PROBE %s outer=%d p=%.17g Ux=%.17g Uy=%.17g",
                    "P1-preUEqn", int(pimple.corr()),
                    p[g3ProbeCell], U[g3ProbeCell].x(), U[g3ProbeCell].y());
                Info<< g3buf << endl;
                if (g3ProbeGhost >= 0)
                {
                    snprintf(g3buf, sizeof(g3buf),
                        "G3GHOST %s outer=%d p=%.17g Ux=%.17g H=%.17g rA=%.17g",
                        "P1-preUEqn", int(pimple.corr()),
                        p[g3ProbeGhost], U[g3ProbeGhost].x(),
                        HbyA_stored[g3ProbeGhost].x(), rAU_stored[g3ProbeGhost]);
                    Info<< g3buf << endl;
                }
            }


            // STORAGE OPTIMIZATION: nut_preUEqn writer DISABLED.
            // After the strict-0 validate-restore fix (unconditional nut
            // save/restore around turbulence->validate()), the end-of-pimple-iter
            // ghost-nut overwrite (writing pimple_N/nut) leaves ghost cells with
            // source's correct end-of-iter nut. At the START of the next pimple
            // iter (or next step's first iter), no event modifies ghost nut, so
            // it equals source's nut_preUEqn at that point. The reader's
            // isFile() check skips overwrite when the file is absent.
            // Saves 1 scalar (8 B) per ghost cell per pimple iter (~5.5%).
            // Verified strict-0 preserved on sqc-win1-sigma 2026-05-01.
            //
            // Original gating kept for reference, replaced with false:
            if (false /* nut_preUEqn writer disabled - redundant after strict-0 fix */)
            {
                label iterNum = pimple.corr();
                fileName iterDir =
                    ghostPerIterDir / runTime.timeName()
                  / ("pimple_" + Foam::name(iterNum));

                const volScalarField& nut =
                    mesh.lookupObject<volScalarField>("nut");
                scalarField gNutPre =
                    gatherGhostScalar(nut.primitiveField());

                if (Pstream::master())
                {
                    mkDir(iterDir);
                    OFstream osNut(iterDir / "nut_preUEqn");
                    osNut.format(IOstreamOption::BINARY);
                    osNut<< "FoamFile" << nl
                         << "{" << nl
                         << "    version     2.0;" << nl
                         << "    format      binary;" << nl
                         << "    class       scalarField;" << nl
                         << "    object      nut_preUEqn;" << nl
                         << "}" << nl << nl;
                    osNut<< gNutPre;

                    // Serial ghost reference for nut_preUEqn
                    if (!Pstream::parRun())
                    {
                        fileName refDir =
                            ghostPerIterDir / "serialGhostRef"
                          / runTime.timeName();
                        mkDir(refDir);
                        fileName refFile =
                            refDir
                          / ("nut_preUEqn_"
                             + Foam::name(iterNum) + ".bin");
                        const label nG =
                            sourceGhostCells.size();
                        std::ofstream ofs(
                            refFile.c_str(),
                            std::ios::binary
                        );
                        ofs.write(
                            reinterpret_cast<const char*>(
                                gNutPre.cdata()),
                            nG * sizeof(scalar));
                        Info<< "    Saved serial nut_preUEqn ref"
                            << endl;
                    }
                    else
                    {
                        // Parallel: load serial reference
                        fileName refDir =
                            ghostPerIterDir / "serialGhostRef"
                          / runTime.timeName();
                        fileName refFile =
                            refDir
                          / ("nut_preUEqn_"
                             + Foam::name(iterNum) + ".bin");
                        std::ifstream ifs(
                            refFile.c_str(),
                            std::ios::binary
                        );
                        if (ifs)
                        {
                            const label nG =
                                sourceGhostCells.size();
                            ifs.read(
                                reinterpret_cast<char*>(
                                    gNutPre.data()),
                                nG * sizeof(scalar));
                            // Re-write with serial data
                            OFstream osNut2(iterDir / "nut_preUEqn");
                            osNut2.format(IOstreamOption::BINARY);
                            osNut2
                                << "FoamFile" << nl
                                << "{" << nl
                                << "    version     2.0;" << nl
                                << "    format      binary;" << nl
                                << "    class       scalarField;"
                                << nl
                                << "    object      nut_preUEqn;"
                                << nl << "}" << nl << nl;
                            osNut2<< gNutPre;
                            Info<< "    Loaded serial nut_preUEqn "
                                << "ref" << endl;
                        }
                    }
                }
            }

            // Subset-side: read and overwrite ghost nut before UEqn.
            // This ensures nuEff at ghost-interior faces matches the
            // source, which is critical for the laplacian diagonal.
            if (useGhostCells && perIterationGhost)
            {
                const labelList& ghostCellIds =
                    mesh.cellZones()["ghostCells"];
                volScalarField& nut =
                    mesh.lookupObjectRef<volScalarField>("nut");

                fileName nutFile = currentGhostDir / "nut_preUEqn";
                if (isFile(nutFile))
                {
                    IFstream isNut(nutFile);
                    if (isNut.good())
                    {
                        token firstToken(isNut);
                        if (
                            firstToken.isWord()
                         && firstToken.wordToken() == "FoamFile"
                        )
                        {
                            dictionary headerDict(isNut);
                            word fmt = headerDict.getOrDefault<word>(
                                "format", "ascii"
                            );
                            if (fmt == "binary")
                            {
                                isNut.format(IOstreamOption::BINARY);
                            }
                        }
                        else
                        {
                            isNut.putBack(firstToken);
                        }

                        scalarField ghostNutPre(isNut);
                        forAll(ghostCellIds, i)
                        {
                            // Sponge blend.
                            const scalar w = ghostSpongeWeight[i];
                            nut[ghostCellIds[i]] =
                                w * ghostNutPre[ghostDataIndex[i]]
                              + (1.0 - w) * nut[ghostCellIds[i]];
                        }
                        Info<< "Overwrite ghost nut from nut_preUEqn ("
                            << ghostCellIds.size() << " cells)" << endl;
                    }
                }
            }

            // Source re-run: read and overwrite ghost nut_preUEqn
            if (sourceGhostDirichlet && sourceGhostCells.size() > 0)
            {
                volScalarField& nut =
                    mesh.lookupObjectRef<volScalarField>("nut");
                IFstream isNut(currentSourceGhostDir / "nut_preUEqn");
                if (isNut.good())
                {
                    token t(isNut);
                    if (t.isWord() && t.wordToken() == "FoamFile")
                    {
                        dictionary hdr(isNut);
                        if (hdr.getOrDefault<word>("format","ascii")
                            == "binary")
                            isNut.format(IOstreamOption::BINARY);
                    }
                    else
                        isNut.putBack(t);
                    scalarField gNut(isNut);
                    forAll(sourceGhostCells, i)
                        nut[sourceGhostCells[i]] = gNut[i];
                    Info<< "Source re-run: overwrite ghost nut ("
                        << sourceGhostCells.size() << " cells)" << endl;
                }
            }

            #include "UEqn.H"

            // Post-momentum G3 band mirror (three-pass C)
            #include "g3SourceBandOverwrite.H"

            if (g3ProbeCell >= 0)
            {
                char g3buf[160];
                snprintf(g3buf, sizeof(g3buf),
                    "G3PROBE %s outer=%d p=%.17g Ux=%.17g Uy=%.17g",
                    "P2-postU", int(pimple.corr()),
                    p[g3ProbeCell], U[g3ProbeCell].x(), U[g3ProbeCell].y());
                Info<< g3buf << endl;
                if (g3ProbeGhost >= 0)
                {
                    snprintf(g3buf, sizeof(g3buf),
                        "G3GHOST %s outer=%d p=%.17g Ux=%.17g H=%.17g rA=%.17g",
                        "P2-postU", int(pimple.corr()),
                        p[g3ProbeGhost], U[g3ProbeGhost].x(),
                        HbyA_stored[g3ProbeGhost].x(), rAU_stored[g3ProbeGhost]);
                    Info<< g3buf << endl;
                }
            }


            // Source-side: write momentum-predicted U at ghost cells.
            // This is the U state AFTER UEqn.solve but BEFORE pEqn.
            // The subset's pEqn.H needs this for H(U) computation,
            // not the corrected U that's written at end of iteration.
            // Skip in re-run mode (reading, not writing).
            //
            // Sparse-N gating (matches end-of-iter ghost write below):
            const label perIterGhostInterval_Upred = pimple.dict()
                .getOrDefault<label>("perIterationGhostInterval", 1);
            const label stepSinceStart_Upred =
                runTime.timeIndex() - runTime.startTimeIndex();
            const bool writeThisStep_Upred =
                (perIterGhostInterval_Upred <= 1)
             || (stepSinceStart_Upred % perIterGhostInterval_Upred == 0);

            // Phase-2 minimal-dump: U_predicted is bit-exact-auxiliary
            // (subset's local UEqn produces this naturally), gated by
            // dumpAuxiliaryGhostFields.  Default true preserves legacy.
            const bool dumpAuxGhostFields_Upred = pimple.dict()
                .getOrDefault<bool>("dumpAuxiliaryGhostFields", true);

            if (
                ghostPerIterDir.size() > 0
             && sourceGhostCells.size() > 0
             && !sourceGhostDirichlet
             && writeThisStep_Upred
             && dumpAuxGhostFields_Upred
             && bitExactGhostOverwrite  // U_predicted is bit-exact only
             && !g3OnlyDump             // G3-only: no per-iter aux dumps
            )
            {
                label iterNum = pimple.corr();
                fileName iterDir =
                    ghostPerIterDir / runTime.timeName()
                  / ("pimple_" + Foam::name(iterNum));

                vectorField gUp =
                    gatherGhostVector(U.primitiveField());

                if (Pstream::master())
                {
                    mkDir(iterDir);
                    OFstream os(iterDir / "U_predicted");
                    os.format(IOstreamOption::BINARY);
                    os  << "FoamFile" << nl
                        << "{" << nl
                        << "    version     2.0;" << nl
                        << "    format      binary;" << nl
                        << "    class       vectorField;" << nl
                        << "    object      U_predicted;" << nl
                        << "}" << nl << nl;
                    os << gUp;

                    // Serial ghost reference for U_predicted
                    if (!Pstream::parRun())
                    {
                        fileName refDir =
                            ghostPerIterDir / "serialGhostRef"
                          / runTime.timeName();
                        mkDir(refDir);
                        fileName refFile =
                            refDir
                          / ("U_predicted_"
                             + Foam::name(iterNum) + ".bin");
                        const label nG =
                            sourceGhostCells.size();
                        std::ofstream ofs(
                            refFile.c_str(),
                            std::ios::binary
                        );
                        ofs.write(
                            reinterpret_cast<const char*>(
                                gUp.cdata()),
                            nG * sizeof(vector));
                        Info<< "    Saved serial U_predicted ref"
                            << endl;
                    }
                    else
                    {
                        // Parallel: load serial reference
                        fileName refDir =
                            ghostPerIterDir / "serialGhostRef"
                          / runTime.timeName();
                        fileName refFile =
                            refDir
                          / ("U_predicted_"
                             + Foam::name(iterNum) + ".bin");
                        std::ifstream ifs(
                            refFile.c_str(),
                            std::ios::binary
                        );
                        if (ifs)
                        {
                            const label nG =
                                sourceGhostCells.size();
                            ifs.read(
                                reinterpret_cast<char*>(
                                    gUp.data()),
                                nG * sizeof(vector));
                            // Re-write with serial data
                            OFstream os2(
                                iterDir / "U_predicted");
                            os2.format(IOstreamOption::BINARY);
                            os2 << "FoamFile" << nl
                                << "{" << nl
                                << "    version     2.0;" << nl
                                << "    format      binary;" << nl
                                << "    class       vectorField;"
                                << nl
                                << "    object      U_predicted;"
                                << nl << "}" << nl << nl;
                            os2 << gUp;
                            Info<< "    Loaded serial "
                                << "U_predicted ref" << endl;
                        }
                    }
                }
            }

            // --- Pressure corrector loop
            while (pimple.correct())
            {
                #include "pEqn.H"
            }

            // Re-overwrite ghost cells after pressure correction
            // currentGhostDir already points to current iteration
            if (useGhostCells)
            {
                #include "overwriteGhostCells.H"

                // Sparse-N dump: same time-interp logic after pressure correction
                {
                    const labelList& ghostCells =
                        mesh.cellZones()["ghostCells"];
                    fileName ghostPerIterDir = ghostBasePath;
                    #include "overwriteGhostCellsInterp.H"
                }

                // Sparse-N dump: flux balance after the second ghost overwrite too
                {
                    const labelList& ghostCells =
                        mesh.cellZones()["ghostCells"];
                    #include "adjustGhostFlux.H"
                }
            }

            // Source re-run: overwrite ghost U and p after pressure correction
            if (sourceGhostDirichlet && sourceGhostCells.size() > 0)
            {
                auto readBinaryField = [](
                    const fileName& fpath, auto& field
                ) -> bool
                {
                    IFstream is(fpath);
                    if (!is.good()) return false;
                    token t(is);
                    if (t.isWord() && t.wordToken() == "FoamFile")
                    {
                        dictionary hdr(is);
                        if (hdr.getOrDefault<word>("format","ascii")
                            == "binary")
                            is.format(IOstreamOption::BINARY);
                    }
                    else
                        is.putBack(t);
                    is >> field;
                    return true;
                };

                vectorField gU;
                if (readBinaryField(currentSourceGhostDir / "U", gU))
                {
                    forAll(sourceGhostCells, i)
                        U[sourceGhostCells[i]] = gU[i];
                }

                scalarField gP;
                if (readBinaryField(currentSourceGhostDir / "p", gP))
                {
                    forAll(sourceGhostCells, i)
                        p[sourceGhostCells[i]] = gP[i];
                }

                U.correctBoundaryConditions();
                p.correctBoundaryConditions();
                if (pimple.finalIter())
                {
                    g3SrcPrevDir = currentSourceGhostDir;
                }
            }
            if (g3ProbeCell >= 0)
            {
                char g3buf[160];
                snprintf(g3buf, sizeof(g3buf),
                    "G3PROBE %s outer=%d p=%.17g Ux=%.17g Uy=%.17g",
                    "P3-postP", int(pimple.corr()),
                    p[g3ProbeCell], U[g3ProbeCell].x(), U[g3ProbeCell].y());
                Info<< g3buf << endl;
                if (g3ProbeGhost >= 0)
                {
                    snprintf(g3buf, sizeof(g3buf),
                        "G3GHOST %s outer=%d p=%.17g Ux=%.17g H=%.17g rA=%.17g",
                        "P3-postP", int(pimple.corr()),
                        p[g3ProbeGhost], U[g3ProbeGhost].x(),
                        HbyA_stored[g3ProbeGhost].x(), rAU_stored[g3ProbeGhost]);
                    Info<< g3buf << endl;
                }
            }


            if (pimple.turbCorr())
            {
                laminarTransport.correct();
                turbulence->correct();
                if (resimOpDump::on(runTime.timeIndex() - runTime.startTimeIndex()))   // OPDUMP: after the turbulence model
                {
                    const label ods = runTime.timeIndex() - runTime.startTimeIndex();
                    for (const word& fn : wordList({"k", "omega", "nut"}))
                    {
                        if (mesh.foundObject<volScalarField>(fn)) resimOpDump::geo(ods, 99, fn, mesh.lookupObject<volScalarField>(fn));
                    }
                    { const volScalarField odNu(turbulence->nuEff()); resimOpDump::geo(ods, 99, "nuEff", odNu); }
                    if (mesh.foundObject<volScalarField>("yWall")) resimOpDump::geo(ods, 99, "y", mesh.lookupObject<volScalarField>("yWall"));
                }

                // Overwrite ghost cell nut and nuTilda after turbulence.
                if (useGhostCells)
                {
                    const labelList& ghostCellIds =
                        mesh.cellZones()["ghostCells"];

                    auto readGhostScalar = [&](const fileName& path)
                        -> scalarField
                    {
                        IFstream is(path);
                        if (!is.good()) return scalarField();
                        token firstToken(is);
                        if (
                            firstToken.isWord()
                         && firstToken.wordToken() == "FoamFile"
                        )
                        {
                            dictionary headerDict(is);
                            word fmt = headerDict.getOrDefault<word>(
                                "format", "ascii"
                            );
                            if (fmt == "binary")
                            {
                                is.format(IOstreamOption::BINARY);
                            }
                        }
                        else
                        {
                            is.putBack(firstToken);
                        }
                        return scalarField(is);
                    };

                    // Overwrite ghost nut
                    {
                        scalarField ghostNut =
                            readGhostScalar(currentGhostDir / "nut");
                        if (ghostNut.size() > 0)
                        {
                            volScalarField& nut =
                                mesh.lookupObjectRef<volScalarField>(
                                    "nut"
                                );
                            forAll(ghostCellIds, i)
                            {
                                // Sponge blend.
                                const scalar w = ghostSpongeWeight[i];
                                nut[ghostCellIds[i]] =
                                    w * ghostNut[ghostDataIndex[i]]
                                  + (1.0 - w) * nut[ghostCellIds[i]];
                            }
                        }
                    }

                    // Overwrite ghost nuTilda (SA only)
                    {
                        scalarField ghostNuTilda =
                            readGhostScalar(currentGhostDir / "nuTilda");
                        if (ghostNuTilda.size() > 0)
                        {
                            volScalarField* nuTildaPtr =
                                mesh.getObjectPtr<volScalarField>(
                                    "nuTilda"
                                );
                            if (nuTildaPtr)
                            {
                                forAll(ghostCellIds, i)
                                {
                                    (*nuTildaPtr)[ghostCellIds[i]] =
                                        ghostNuTilda[
                                            ghostDataIndex[i]
                                        ];
                                }
                            }
                        }
                    }
                }

                // Source re-run: overwrite ghost nut after turbulence
                if (sourceGhostDirichlet && sourceGhostCells.size() > 0)
                {
                    IFstream isNut(currentSourceGhostDir / "nut");
                    if (isNut.good())
                    {
                        token t(isNut);
                        if (t.isWord() && t.wordToken() == "FoamFile")
                        {
                            dictionary hdr(isNut);
                            if (hdr.getOrDefault<word>(
                                "format","ascii") == "binary")
                                isNut.format(IOstreamOption::BINARY);
                        }
                        else
                            isNut.putBack(t);
                        scalarField gNut(isNut);
                        volScalarField& nut =
                            mesh.lookupObjectRef<volScalarField>("nut");
                        forAll(sourceGhostCells, i)
                            nut[sourceGhostCells[i]] = gNut[i];
                    }
                }
            }

            // Source-side: write per-iteration ghost data.
            // Skip in re-run mode (reading, not writing).
            //
            // Sparse-N dumping for phase-2 time-interpolation (2026-05-22):
            // perIterationGhostInterval N gates the write — only step indices
            // satisfying (timeIndex - startTimeIndex) % N == 0 write.
            // Default N=1 (every step, legacy behaviour for bit-exact).
            const label perIterGhostInterval = pimple.dict()
                .getOrDefault<label>("perIterationGhostInterval", 1);
            const label stepSinceStart =
                runTime.timeIndex() - runTime.startTimeIndex();
            const bool writeThisStep =
                (perIterGhostInterval <= 1)
             || (stepSinceStart % perIterGhostInterval == 0);

            // Phase-2 minimal-dump: gate writes of bit-exact-only fields
            // (HbyA, rAU, U_predicted) and the serial-reference machinery.
            // Default true preserves bit-exact behaviour.  When false:
            // only U, p, nut are dumped (tutorial-documented ghostBC minimum;
            // 40 B/cell instead of 96 B/cell → 2.4× compression).
            const bool dumpAuxGhostFields = pimple.dict()
                .getOrDefault<bool>("dumpAuxiliaryGhostFields", true);

            if (
                ghostPerIterDir.size() > 0
             && sourceGhostCells.size() > 0
             && !sourceGhostDirichlet
             && writeThisStep
             && (!g3OnlyDump || pimple.finalIter())
            )
            {
                label iterNum = pimple.corr();
                fileName iterDir =
                    g3OnlyDump
                  ? (ghostPerIterDir / runTime.timeName())
                  : (
                        ghostPerIterDir / runTime.timeName()
                      / ("pimple_" + Foam::name(iterNum))
                    );

                // Gather all fields (all ranks participate in parallel)
                vectorField gU =
                    gatherGhostVector(U.primitiveField());
                scalarField gP =
                    gatherGhostScalar(p.primitiveField());
                vectorField gH =
                    gatherGhostVector(
                        HbyA_stored.primitiveField()
                    );
                scalarField gR =
                    gatherGhostScalar(
                        rAU_stored.primitiveField()
                    );
                const volScalarField& nut =
                    mesh.lookupObject<volScalarField>("nut");
                scalarField gN =
                    gatherGhostScalar(nut.primitiveField());

                if (Pstream::master())
                {
                    mkDir(iterDir);

                    // Serial ghost reference: in parallel mode,
                    // load serial ghost values BEFORE writing
                    // (overwriting gathered parallel values).
                    fileName refDir =
                        ghostPerIterDir / "serialGhostRef"
                      / runTime.timeName();
                    fileName refFile =
                        refDir
                      / ("pimple_"
                         + Foam::name(iterNum) + ".bin");

                    if (!Pstream::parRun())
                    {
                        // Serial: save reference after writing
                    }
                    else if (dumpAuxGhostFields && !g3OnlyDump)
                    {
                        // serialGhostRef is the old MPI-validation crutch
                        // (parallel run replays serial reference bytes).
                        // Retired for g3OnlyDump: the ported execution
                        // model dumps on ONE rank only — the single-rank
                        // dump IS the reference (see PORT-PLAN.md).
                        // Parallel + bit-exact mode: load serial reference
                        // (skipped in minimal-dump mode since ref contains
                        // aux fields we're not writing)
                        std::ifstream ifs(
                            refFile.c_str(),
                            std::ios::binary
                        );
                        if (ifs)
                        {
                            const label nG =
                                sourceGhostCells.size();
                            ifs.read(
                                reinterpret_cast<char*>(
                                    gP.data()),
                                nG * sizeof(scalar));
                            ifs.read(
                                reinterpret_cast<char*>(
                                    gU.data()),
                                nG * sizeof(vector));
                            ifs.read(
                                reinterpret_cast<char*>(
                                    gN.data()),
                                nG * sizeof(scalar));
                            ifs.read(
                                reinterpret_cast<char*>(
                                    gR.data()),
                                nG * sizeof(scalar));
                            ifs.read(
                                reinterpret_cast<char*>(
                                    gH.data()),
                                nG * sizeof(vector));
                            Info<< "    Loaded serial ghost "
                                << "reference: " << nG
                                << " cells from " << refFile
                                << endl;
                        }
                        else
                        {
                            WarningInFunction
                                << "Serial ghost reference "
                                << "not found: " << refFile
                                << nl
                                << "Using parallel iterative "
                                << "solve values (not bitwise)"
                                << endl;
                        }
                    }

                    auto writeBinaryHeader = [](
                        OFstream& os,
                        const word& className,
                        const word& objectName
                    )
                    {
                        os  << "FoamFile" << nl
                            << "{" << nl
                            << "    version     2.0;" << nl
                            << "    format      binary;" << nl
                            << "    class       " << className
                            << ";" << nl
                            << "    object      " << objectName
                            << ";" << nl
                            << "}" << nl << nl;
                    };

                    // Write U — gated on bitExactGhostOverwrite. In
                    // clean mode-2, U at ghost cells is set by HbyA via the
                    // subset's local pressure correction, so source-U is not
                    // needed (and would in fact corrupt continuity if applied
                    // post-pressure).
                    if (bitExactGhostOverwrite)
                    {
                        OFstream os(iterDir / "U");
                        os.format(IOstreamOption::BINARY);
                        writeBinaryHeader(os, "vectorField", "U");
                        os << gU;
                    }

                    // Write p — always written (anchors absolute pressure
                    // level for both bit-exact and clean modes).
                    {
                        OFstream os(iterDir / "p");
                        os.format(IOstreamOption::BINARY);
                        writeBinaryHeader(
                            os, "scalarField", "p"
                        );
                        os << gP;
                    }

                    // Write HbyA — needed for BOTH bit-exact (auxiliary in
                    // pEqn solve) AND clean mode-2 (the momentum predictor
                    // anchor that drives pressure correction). Always written
                    // in clean mode (!bitExactGhostOverwrite); else gated on
                    // dumpAuxiliaryGhostFields per legacy behaviour.
                    if (dumpAuxGhostFields || !bitExactGhostOverwrite)
                    {
                        OFstream os(iterDir / "HbyA");
                        os.format(IOstreamOption::BINARY);
                        writeBinaryHeader(
                            os, "vectorField", "HbyA"
                        );
                        os << gH;
                    }

                    // Write rAU — bit-exact auxiliary only (gated on both
                    // dumpAuxiliaryGhostFields AND bitExactGhostOverwrite).
                    // Clean mode-2 lets the subset compute its own 1/UEqn.A().
                    if (dumpAuxGhostFields && bitExactGhostOverwrite)
                    {
                        OFstream os(iterDir / "rAU");
                        os.format(IOstreamOption::BINARY);
                        writeBinaryHeader(
                            os, "scalarField", "rAU"
                        );
                        os << gR;
                    }

                    // Write nut (always — needed for non-bit-exact too,
                    // since subset's local nut diverges 10-30% from source
                    // in shear regions)
                    {
                        OFstream os(iterDir / "nut");
                        os.format(IOstreamOption::BINARY);
                        writeBinaryHeader(
                            os, "scalarField", "nut"
                        );
                        os << gN;
                    }

                    Info<< "    Written per-iteration ghost data"
                        << ": iter " << iterNum << " ("
                        << sourceGhostCells.size()
                        << " cells)" << endl;

                    // Serial: save reference binary blob (skipped in
                    // minimal-dump mode — ref's purpose is bit-exact
                    // parallel-vs-serial cross-check, not relevant when
                    // we're not bit-exact). Also skipped for g3OnlyDump:
                    // single-rank law makes the ref meaningless (retired
                    // MPI crutch; see PORT-PLAN.md).
                    if (!Pstream::parRun() && dumpAuxGhostFields && !g3OnlyDump)
                    {
                        mkDir(refDir);
                        const label nG =
                            sourceGhostCells.size();
                        std::ofstream ofs(
                            refFile.c_str(),
                            std::ios::binary
                        );
                        ofs.write(
                            reinterpret_cast<const char*>(
                                gP.cdata()),
                            nG * sizeof(scalar));
                        ofs.write(
                            reinterpret_cast<const char*>(
                                gU.cdata()),
                            nG * sizeof(vector));
                        ofs.write(
                            reinterpret_cast<const char*>(
                                gN.cdata()),
                            nG * sizeof(scalar));
                        ofs.write(
                            reinterpret_cast<const char*>(
                                gR.cdata()),
                            nG * sizeof(scalar));
                        ofs.write(
                            reinterpret_cast<const char*>(
                                gH.cdata()),
                            nG * sizeof(vector));
                        Info<< "    Saved serial ghost ref: "
                            << nG << " cells to "
                            << refFile << endl;
                    }
                }
            }
        }

        runTime.write();

        // Time snap at the writes (development line: e5bdee5, 2026-11-01).  A restart reads the written decimal
        // time name while the uninterrupted run accumulates value += deltaT and differs from it by about one ulp
        // (22.502500000000005 against 22.5025); through the table weights of the window conditions and the rotor
        // angle the restarted run then differs from the continuous one from its first step.  With controlDict
        // resimTimeSnap true the run continues, after a write, from the written decimal, as the restart does (a
        // change of at most a few ulp of the time).
        // Default (v1.2, decision of 2026-11-23; the CPU restart was shown bitwise with it on 2026-11-23):
        // ON for the replays of modes 2 and 3 (a ghost band without the bit-exact machinery, or a window with rim
        // conditions); OFF in mode 1 (direct / Krylov / canonical paths: a source and its window that write at
        // different intervals must keep the same time values) and for a run that is not a window replay; always
        // OFF under controlDict resimLegacy (resimFoam v1.1 exactly).
        {
            static const bool timeSnapDefault =
                !resimLegacyOn
             && (
                    mode3Window
                 || (
                        useGhostCells
                     && !(useDirectSolver || krylovGhostExtract || krylovGhostInject || g3OnlyDump || canonicalAssembly)
                    )
                );
            static const bool timeSnap =
                runTime.controlDict().getOrDefault<Switch>("resimTimeSnap", timeSnapDefault) && !resimLegacyOn;
            static bool timeSnapTold = false;
            if (!timeSnapTold && !resimLegacyOn)   // (no new line in the log of a v1.1 reproduction)
            {
                timeSnapTold = true;
                Info<< "controlDict resimTimeSnap: " << (timeSnap ? "on" : "off")
                    << " (default " << (timeSnapDefault ? "on" : "off") << ": "
                    << (
                           timeSnapDefault ? "replay of mode 2 or 3"
                         : "mode 1 or not a window replay"
                       )
                    << ")" << endl;
            }
            if (timeSnap && runTime.writeTime())
            {
                const scalar tw = std::strtod(runTime.timeName().c_str(), nullptr);
                if (tw != runTime.value() && mag(tw - runTime.value()) <= 1e-9*mag(tw))
                {
                    // (formatted aside: the precision of Info is not touched)
                    std::ostringstream snapMsg;
                    snapMsg.precision(17);
                    snapMsg << runTime.value() << " -> " << tw;
                    Info<< "time snapped to the written decimal " << runTime.timeName()
                        << " (" << snapMsg.str().c_str() << ")" << endl;
                    runTime.setTime(tw, runTime.timeIndex());
                }
            }
        }

        runTime.printExecutionTime(Info);
    }

    Info<< "End\n" << endl;

    // Destroy PETSc objects before PetscFinalize
    directP.destroy();
    directU.destroy();
    directPReduced.destroy();
    directUReduced.destroy();

    PetscFinalize();

    return 0;
}


// ************************************************************************* //
