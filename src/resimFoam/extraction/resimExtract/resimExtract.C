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

\*---------------------------------------------------------------------------*/

#include "resimExtract.H"
#include "addToRunTimeSelectionTable.H"
#include "fvMeshSubset.H"
#include "fvSolution.H"
#include "OFstream.H"
#include "Time.H"
#include "surfaceFields.H"
#include "fvcGrad.H"
#include "fvcSnGrad.H"
#include <unistd.h>  // gethostname
#include "Pstream.H"
#include "PstreamBuffers.H"
#include "foamVersion.H"
#include "argList.H"
#include "boundBox.H"
#include "polyPatch.H"
#include "processorPolyPatch.H"
#include "processorCyclicPolyPatch.H"
#include "wallPolyPatch.H"
#include "wallDist.H"
#include "Tuple2.H"
#include "globalIndex.H"
#include "ListOps.H"
#include "sodiumCrypto.H"
#include <type_traits>
#include <cstring>

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //


// resimFoam fix 2026-07-05: treat ONLY plain processor patches in window
// exchanges. processorCyclic (decomposed cyclic/AMI) pairs have mismatched
// local sizes; including them corrupts the PstreamBuffers message stream and
// poisons subsequent AMI lazy-map collectives (unallocated mapDistribute
// crashes in whichever FO evaluates an AMI boundary next). Window faces
// never lie on cyclic/AMI patches, so excluding them is exact.
static bool isA_procNonCyclic(const Foam::polyPatch& pp)
{
    return
        Foam::isA<Foam::processorPolyPatch>(pp)
     && !Foam::isA<Foam::processorCyclicPolyPatch>(pp);
}

// Reorder a master-side gathered field from rank-concatenation order into
// canonical store order (entry i of the result is gathered[perm[i]]).
// perm is a sort permutation over source-mesh indices, so the result is
// decomposition-invariant and equals the serial write order.
template<class Type>
static Foam::tmp<Foam::Field<Type>> reorderByPermutation
(
    const Foam::Field<Type>& gathered,
    const Foam::labelList& perm
)
{
    auto tsorted = Foam::tmp<Foam::Field<Type>>::New(gathered.size());
    Foam::Field<Type>& sorted = tsorted.ref();
    forAll(perm, i)
    {
        sorted[i] = gathered[perm[i]];
    }
    return tsorted;
}

namespace Foam
{
namespace functionObjects
{
    defineTypeNameAndDebug(resimExtract, 0);
    addToRunTimeSelectionTable
    (
        functionObject,
        resimExtract,
        dictionary
    );
}
}


// * * * * * * * * * * * * * Private Member Functions  * * * * * * * * * * * //

void Foam::functionObjects::resimExtract::writeFoamFileHeader
(
    Ostream& os,
    const word& className,
    const word& objectName,
    IOstreamOption::streamFormat fmt
) const
{
    const word formatStr =
        (fmt == IOstreamOption::BINARY) ? "binary" : "ascii";

    os  << "FoamFile" << nl
        << "{" << nl
        << "    version     2.0;" << nl
        << "    format      " << formatStr << ";" << nl
        << "    class       " << className << ";" << nl
        << "    object      " << objectName << ";" << nl
        << "}" << nl << nl;
}


// * * * * * * * * * * * * Protected Member Functions  * * * * * * * * * * * //

void Foam::functionObjects::resimExtract::initializeSubset()
{
    if (subsetInitialized_)
    {
        return; // Already initialized
    }

    Info<< type() << " " << name() << ": Initializing mesh subset" << endl;

    Info<< "    Extraction region: " << region_.typeName();
    if (region_.type == extractionRegion::BOX)
    {
        Info<< " " << region_.p1 << " to " << region_.p2;
    }
    else
    {
        Info<< " axis " << region_.p1 << " to " << region_.p2
            << " R=" << region_.radius;
    }
    Info<< endl;

    // Find cells where ALL vertices are inside the box (local to this processor)
    // This ensures fvMeshSubset produces topologically valid cells
    // (no partial cells at boundaries that cause checkMesh failures)
    const pointField& points = mesh_.points();
    const cellList& cells = mesh_.cells();
    const faceList& faces = mesh_.faces();
    const vectorField& cellCentres = mesh_.cellCentres();
    labelList cellsInBox;

    forAll(cells, celli)
    {
        const cell& c = cells[celli];
        bool allVerticesInside = true;

        // Check all vertices of all faces of this cell
        for (const label facei : c)
        {
            const face& f = faces[facei];
            for (const label pointi : f)
            {
                if (!region_.contains(points[pointi]))
                {
                    allVerticesInside = false;
                    break;
                }
            }
            if (!allVerticesInside) break;
        }

        if (allVerticesInside)
        {
            cellsInBox.append(celli);
        }
    }

    // In parallel, check total cells across all processors
    label localCells = cellsInBox.size();
    label totalCells = localCells;
    reduce(totalCells, sumOp<label>());

    Info<< "    Found " << localCells << " cells inside region on this processor"
        << " (" << totalCells << " total)" << endl;


    if (totalCells == 0)
    {
        FatalErrorInFunction
            << "No cells found inside extraction region" << nl
            << "Check that the region is inside the mesh domain" << nl
            << exit(FatalError);
    }

    // Build set of cells inside box for fast lookup
    labelHashSet cellsInBoxSet(cellsInBox);

    // Ghost cell identification: nGhostLayers_ layers outside the extraction box
    if (extractGhostCells_)
    {
        // Start with cells inside box; iteratively grow outward
        labelHashSet allCells(cellsInBoxSet);
        labelHashSet ghostSet;

        for (label layer = 0; layer < nGhostLayers_; ++layer)
        {
            labelHashSet layerCells;

            for (label facei = 0; facei < mesh_.nInternalFaces(); ++facei)
            {
                label owner = mesh_.faceOwner()[facei];
                label neighbour = mesh_.faceNeighbour()[facei];
                bool ownerIn = allCells.found(owner);
                bool neighbourIn = allCells.found(neighbour);

                if (ownerIn && !neighbourIn)
                {
                    layerCells.insert(neighbour);
                }
                else if (neighbourIn && !ownerIn)
                {
                    layerCells.insert(owner);
                }
            }

            // Also traverse processor boundary faces (parallel only).
            // A cell on this processor may be adjacent (via processor patch)
            // to a cell on another processor that is in allCells.
            if (Pstream::parRun())
            {
                PstreamBuffers pBufs(Pstream::commsTypes::nonBlocking);
                const polyBoundaryMesh& bm = mesh_.boundaryMesh();

                // Send allCells membership for local boundary cells
                forAll(bm, patchi)
                {
                    const polyPatch& pp = bm[patchi];
                    if (isA_procNonCyclic(pp))
                    {
                        const processorPolyPatch& procPatch =
                            refCast<const processorPolyPatch>(pp);
                        UOPstream toNbr(procPatch.neighbProcNo(), pBufs);
                        labelList status(pp.size());
                        forAll(pp, i)
                        {
                            status[i] =
                                allCells.found(pp.faceCells()[i]) ? 1 : 0;
                        }
                        toNbr << status;
                    }
                }

                pBufs.finishedSends();

                // Receive remote status and identify ghost cells
                forAll(bm, patchi)
                {
                    const polyPatch& pp = bm[patchi];
                    if (isA_procNonCyclic(pp))
                    {
                        const processorPolyPatch& procPatch =
                            refCast<const processorPolyPatch>(pp);
                        UIPstream fromNbr(procPatch.neighbProcNo(), pBufs);
                        labelList nbrStatus;
                        fromNbr >> nbrStatus;

                        forAll(pp, i)
                        {
                            if (
                                nbrStatus[i]
                             && !allCells.found(pp.faceCells()[i])
                            )
                            {
                                layerCells.insert(pp.faceCells()[i]);
                            }
                        }
                    }
                }
            }

            label layerSize = layerCells.size();
            reduce(layerSize, sumOp<label>());
            Info<< "    Ghost layer " << layer + 1 << ": "
                << layerCells.size() << " local, "
                << layerSize << " total" << endl;

            ghostSet += layerCells;
            allCells += layerCells;
        }

        uniqueGhostCells_ = ghostSet.sortedToc();

        label localGhosts = uniqueGhostCells_.size();
        label totalGhosts = localGhosts;
        reduce(totalGhosts, sumOp<label>());

        Info<< "    Ghost cells total: " << localGhosts << " local, "
            << totalGhosts << " total" << endl;

        // Verify ghost cells are fully internal to the fluid domain.
        // Ghost cells must not touch any boundary patch (walls, inlet,
        // outlet, etc.) — only internal faces are allowed.
        {
            const polyBoundaryMesh& bm = mesh_.boundaryMesh();
            label nBadCells = 0;
            for (label gc : uniqueGhostCells_)
            {
                const cell& c = cells[gc];
                for (label fi : c)
                {
                    if (fi >= mesh_.nInternalFaces())
                    {
                        label patchi = bm.whichPatch(fi);
                        // Skip processor patches (parallel only)
                        if (isA_procNonCyclic(bm[patchi]))
                            continue;
                        if (nBadCells < 5)
                        {
                            WarningInFunction
                                << "Ghost cell " << gc
                                << " touches boundary patch '"
                                << bm[patchi].name() << "'" << endl;
                        }
                        ++nBadCells;
                        break;
                    }
                }
            }

            label totalBad = nBadCells;
            reduce(totalBad, sumOp<label>());

            if (totalBad > 0)
            {
                // Relaxed 2026-05-04 from FatalError to Warning for
                // compression-improvement experiment (allowing box to
                // touch real boundary patches).
                WarningInFunction
                    << totalBad << " ghost cell(s) touch boundary"
                    << " patches (relaxed to warning)." << nl;
            }
        }

        // In parallel, gatherFieldToMaster() concatenates data in processor
        // order: [proc0_local_sorted, proc1_local_sorted, ...].  But
        // resimInit expects data sorted by ORIGINAL (serial)
        // cell index.  Use cellProcAddressing to convert local processor
        // cell indices back to original serial mesh indices.
        if (Pstream::parRun())
        {
            // Read cellProcAddressing: local cell -> original serial cell
            labelIOList cellProcAddr
            (
                IOobject
                (
                    "cellProcAddressing",
                    mesh_.facesInstance(),
                    polyMesh::meshSubDir,
                    mesh_,
                    IOobject::MUST_READ,
                    IOobject::NO_WRITE
                )
            );

            // Convert local ghost cell indices to original serial indices
            labelList localOrigIndices(uniqueGhostCells_.size());
            forAll(uniqueGhostCells_, i)
            {
                localOrigIndices[i] =
                    cellProcAddr[uniqueGhostCells_[i]];
            }

            // Gather original indices to master
            List<labelList> gatheredIndices(Pstream::nProcs());
            gatheredIndices[Pstream::myProcNo()] = localOrigIndices;
            Pstream::gatherList(gatheredIndices);

            if (Pstream::master())
            {
                // Flatten gathered indices
                label totalSize = 0;
                forAll(gatheredIndices, proci)
                {
                    totalSize += gatheredIndices[proci].size();
                }

                labelList allOrigIndices(totalSize);
                label off = 0;
                forAll(gatheredIndices, proci)
                {
                    forAll(gatheredIndices[proci], i)
                    {
                        allOrigIndices[off++] =
                            gatheredIndices[proci][i];
                    }
                }

                // sortedOrder: allOrigIndices[perm[i]] is i-th smallest
                ghostSortPermutation_ = sortedOrder(allOrigIndices);

                // Source-mesh ghost cell indices in canonical (frame) order:
                // the SAME gathered index list and the SAME permutation that
                // order every gathered ghost frame, so the sourceGhostCells
                // file order equals the frame order by construction.
                sortedSourceGhostCells_.setSize(totalSize);
                forAll(ghostSortPermutation_, i)
                {
                    sortedSourceGhostCells_[i] =
                        allOrigIndices[ghostSortPermutation_[i]];
                }

                Info<< "    Ghost sort permutation computed ("
                    << ghostSortPermutation_.size() << " entries)" << endl;
            }
        }

        // Identify ghost-interior faces: internal faces where one cell is
        // a ghost cell and the other is an interior (non-ghost) cell inside
        // the extraction box.  These faces carry phi values needed by the
        // subset solver for correct convection coefficients.
        {
            DynamicList<label> giFaces;
            for (label facei = 0; facei < mesh_.nInternalFaces(); ++facei)
            {
                label own = mesh_.faceOwner()[facei];
                label nei = mesh_.faceNeighbour()[facei];
                bool ownGhost = ghostSet.found(own);
                bool neiGhost = ghostSet.found(nei);
                bool ownInterior = cellsInBoxSet.found(own) && !ownGhost;
                bool neiInterior = cellsInBoxSet.found(nei) && !neiGhost;

                if ((ownGhost && neiInterior) || (neiGhost && ownInterior))
                {
                    giFaces.append(facei);
                }
            }
            ghostInteriorFaceIndices_ = giFaces;

            label localGIFaces = ghostInteriorFaceIndices_.size();
            label totalGIFaces = localGIFaces;
            reduce(totalGIFaces, sumOp<label>());

            Info<< "    Ghost-interior faces: " << localGIFaces
                << " local, " << totalGIFaces << " total" << endl;
        }

        // Canonical (decomposition-invariant) ghost-interior face data.
        // Two defects of the plain parallel gather are repaired here:
        //
        // 1. CONTENT: an interface face that lies exactly on a processor
        //    boundary (ghost cell on one rank, interior cell on the other)
        //    is a processorPolyPatch face on both ranks, so the
        //    internal-face scan above misses it on BOTH — while a serial
        //    extraction writes it.  Recover such faces by exchanging the
        //    ghost/interior status of the local faceCells across each
        //    processor patch; exactly ONE side contributes the face — the
        //    side whose faceProcAddressing entry is positive, i.e. where
        //    the face kept its source orientation, so faceCentres, Sf and
        //    phi are written with the serial values and signs.
        //
        // 2. ORDER: gatherFieldToMaster() concatenates per-processor data
        //    in rank order, which depends on the decomposition (a 2-rank
        //    and a 3-rank extraction would write the same faces in
        //    different file order).  Mirror the ghost-cell fix above:
        //    translate local face indices to ORIGINAL (serial) mesh face
        //    indices via faceProcAddressing and store the master-side sort
        //    permutation.  The sort key is the integer source face index —
        //    globally unique (each source face is contributed by exactly
        //    one rank) and free of floating-point comparisons.  Sorting by
        //    it reproduces the serial extraction order, which enumerates
        //    faces ascending.
        if (Pstream::parRun())
        {
            // Read faceProcAddressing: local face -> original serial face.
            // Entries encode the original face as +/-(orig + 1); the
            // magnitude identifies the face, the sign its orientation.
            // Faces internal to a processor mesh keep the source
            // orientation; flips occur only on processor patches, where
            // the sign is positive on exactly one of the two sides.
            labelIOList faceProcAddr
            (
                IOobject
                (
                    "faceProcAddressing",
                    mesh_.facesInstance(),
                    polyMesh::meshSubDir,
                    mesh_,
                    IOobject::MUST_READ,
                    IOobject::NO_WRITE
                )
            );

            // --- 1. recover interface faces split by the decomposition ---
            {
                PstreamBuffers pBufs(Pstream::commsTypes::nonBlocking);
                const polyBoundaryMesh& bm = mesh_.boundaryMesh();

                // Send ghost/interior status of local boundary cells:
                // 1 = ghost, 2 = interior (in box, not ghost), 0 = neither
                forAll(bm, patchi)
                {
                    const polyPatch& pp = bm[patchi];
                    if (isA_procNonCyclic(pp))
                    {
                        const processorPolyPatch& procPatch =
                            refCast<const processorPolyPatch>(pp);
                        UOPstream toNbr(procPatch.neighbProcNo(), pBufs);
                        labelList status(pp.size());
                        forAll(pp, i)
                        {
                            const label ci = pp.faceCells()[i];
                            status[i] =
                                ghostSet.found(ci) ? 1
                              : cellsInBoxSet.found(ci) ? 2
                              : 0;
                        }
                        toNbr << status;
                    }
                }

                pBufs.finishedSends();

                DynamicList<label> procGIFaces;
                forAll(bm, patchi)
                {
                    const polyPatch& pp = bm[patchi];
                    if (isA_procNonCyclic(pp))
                    {
                        const processorPolyPatch& procPatch =
                            refCast<const processorPolyPatch>(pp);
                        UIPstream fromNbr(procPatch.neighbProcNo(), pBufs);
                        labelList nbrStatus;
                        fromNbr >> nbrStatus;

                        forAll(pp, i)
                        {
                            const label ci = pp.faceCells()[i];
                            const label myStatus =
                                ghostSet.found(ci) ? 1
                              : cellsInBoxSet.found(ci) ? 2
                              : 0;
                            const label facei = pp.start() + i;

                            if
                            (
                                (
                                    (myStatus == 1 && nbrStatus[i] == 2)
                                 || (myStatus == 2 && nbrStatus[i] == 1)
                                )
                             && faceProcAddr[facei] > 0
                            )
                            {
                                procGIFaces.append(facei);
                            }
                        }
                    }
                }

                label nRecovered = procGIFaces.size();
                reduce(nRecovered, sumOp<label>());

                if (nRecovered > 0)
                {
                    labelList merged
                    (
                        ghostInteriorFaceIndices_.size() + procGIFaces.size()
                    );
                    label mi = 0;
                    forAll(ghostInteriorFaceIndices_, i)
                    {
                        merged[mi++] = ghostInteriorFaceIndices_[i];
                    }
                    forAll(procGIFaces, i)
                    {
                        merged[mi++] = procGIFaces[i];
                    }
                    ghostInteriorFaceIndices_.transfer(merged);

                    Info<< "    Ghost-interior faces on processor"
                        << " boundaries recovered: " << nRecovered
                        << " total" << endl;
                }
            }

            // --- 2. canonical sort permutation for the gathered data ---
            labelList localOrigFaces(ghostInteriorFaceIndices_.size());
            forAll(ghostInteriorFaceIndices_, i)
            {
                localOrigFaces[i] =
                    mag(faceProcAddr[ghostInteriorFaceIndices_[i]]) - 1;
            }

            // Gather original face indices to master
            List<labelList> gatheredFaces(Pstream::nProcs());
            gatheredFaces[Pstream::myProcNo()] = localOrigFaces;
            Pstream::gatherList(gatheredFaces);

            if (Pstream::master())
            {
                // Flatten in the same rank order gatherFieldToMaster() uses
                label totalSize = 0;
                forAll(gatheredFaces, proci)
                {
                    totalSize += gatheredFaces[proci].size();
                }

                labelList allOrigFaces(totalSize);
                label off = 0;
                forAll(gatheredFaces, proci)
                {
                    forAll(gatheredFaces[proci], i)
                    {
                        allOrigFaces[off++] = gatheredFaces[proci][i];
                    }
                }

                // sortedOrder: allOrigFaces[perm[i]] is i-th smallest
                ghostFaceSortPermutation_ = sortedOrder(allOrigFaces);

                Info<< "    Ghost-interior face sort permutation computed ("
                    << ghostFaceSortPermutation_.size() << " entries)"
                    << endl;
            }
        }
    }

    // Check if extraction region touches wall patches (informational).
    // Walls inside the extraction box (e.g. obstacles) are valid — they are
    // preserved as wall patches in the subset with proper BCs.
    {
        // Build complete cell set (interior + ghost)
        labelHashSet extractionCells(cellsInBoxSet);
        if (extractGhostCells_)
        {
            for (label celli : uniqueGhostCells_)
            {
                extractionCells.insert(celli);
            }
        }

        const polyBoundaryMesh& bm = mesh_.boundaryMesh();
        label localWallFaces = 0;
        wordList wallPatchNames;

        forAll(bm, patchi)
        {
            const polyPatch& pp = bm[patchi];
            if (pp.type() == "wall" || isA<wallPolyPatch>(pp))
            {
                bool patchTouched = false;
                forAll(pp, i)
                {
                    if (extractionCells.found(pp.faceCells()[i]))
                    {
                        ++localWallFaces;
                        patchTouched = true;
                    }
                }
                if (patchTouched)
                {
                    wallPatchNames.append(pp.name());
                }
            }
        }

        label totalWallFaces = localWallFaces;
        reduce(totalWallFaces, sumOp<label>());

        if (totalWallFaces > 0)
        {
            Info<< "    Extraction region includes "
                << totalWallFaces << " wall boundary faces" << nl
                << "    Wall patches: " << wallPatchNames << nl
                << "    These will be preserved in the subset mesh."
                << endl;
        }
    }

    // Identify boundary faces of the extraction region:
    // 1. Internal faces where one cell is inside, one is outside
    // 2. Processor boundary faces where local cell is inside, remote is outside
    //    (or local is outside, remote is inside - need both for proper coverage)

    DynamicList<label> boundaryFaceIndices;
    DynamicList<label> boundaryCellInside;
    DynamicList<label> boundaryCellOutside;
    DynamicList<vector> boundaryFaceCentres;
    DynamicList<scalar> boundaryWeights;

    // Also track faces where outside cell is on another processor
    DynamicList<label> procBoundaryLocalFaceIdx;  // index in our boundary list
    DynamicList<label> procBoundaryRemoteCell;    // remote cell index
    DynamicList<label> procBoundaryRemoteProc;    // which processor

    const vectorField& faceCentresAll = mesh_.faceCentres();

    // 1. Check internal faces
    for (label facei = 0; facei < mesh_.nInternalFaces(); ++facei)
    {
        label owner = mesh_.faceOwner()[facei];
        label neighbour = mesh_.faceNeighbour()[facei];

        bool ownerInside = cellsInBoxSet.found(owner);
        bool neighbourInside = cellsInBoxSet.found(neighbour);

        if (ownerInside != neighbourInside)
        {
            // This is a boundary face of the extraction region
            label cellInside = ownerInside ? owner : neighbour;
            label cellOutside = ownerInside ? neighbour : owner;

            boundaryFaceIndices.append(facei);
            boundaryCellInside.append(cellInside);
            boundaryCellOutside.append(cellOutside);
            boundaryFaceCentres.append(faceCentresAll[facei]);

            // Compute weight
            const point& Cf = faceCentresAll[facei];
            const point& Ci = cellCentres[cellInside];
            const point& Co = cellCentres[cellOutside];

            scalar d_inside = mag(Cf - Ci);
            scalar d_outside = mag(Cf - Co);
            scalar d_total = d_inside + d_outside;

            boundaryWeights.append(d_outside / (d_total + SMALL));
        }
    }

    // 2. Check processor boundary faces
    const polyBoundaryMesh& pbm = mesh_.boundaryMesh();

    forAll(pbm, patchi)
    {
        const polyPatch& pp = pbm[patchi];

        if (isA_procNonCyclic(pp))
        {
            const processorPolyPatch& procPatch =
                refCast<const processorPolyPatch>(pp);

            label nbrProc = procPatch.neighbProcNo();

            forAll(pp, i)
            {
                label facei = pp.start() + i;
                label owner = mesh_.faceOwner()[facei];

                bool ownerInside = cellsInBoxSet.found(owner);

                // For processor patches, we need to know if the remote cell
                // is inside or outside. We'll exchange this info.
                // For now, mark faces where local cell is inside
                // (the remote cell data will be fetched during interpolation)

                if (ownerInside)
                {
                    // Local cell is inside, remote might be outside
                    // We'll store this and verify during comm exchange
                    boundaryFaceIndices.append(facei);
                    boundaryCellInside.append(owner);
                    boundaryCellOutside.append(-1);  // Mark as remote
                    boundaryFaceCentres.append(faceCentresAll[facei]);

                    // Weight will be computed after getting remote cell centre
                    boundaryWeights.append(-1.0);  // Placeholder

                    // Track for parallel communication
                    procBoundaryLocalFaceIdx.append(boundaryFaceIndices.size() - 1);
                    procBoundaryRemoteCell.append(i);  // Index in processor patch
                    procBoundaryRemoteProc.append(nbrProc);
                }
            }
        }
    }

    // Exchange information about which cells are inside the box
    // across processor boundaries to identify true boundary faces
    if (Pstream::parRun())
    {
        initializeParallelComm();
        identifyProcessorBoundaryFaces(cellsInBox);
    }

    // Transfer to member variables
    oldInternalFaceIndices_.transfer(boundaryFaceIndices);
    faceCellsInside_.transfer(boundaryCellInside);
    faceCellsOutside_.transfer(boundaryCellOutside);
    faceCentres_.transfer(boundaryFaceCentres);
    faceWeights_.transfer(boundaryWeights);

    remoteFaceIndices_.transfer(procBoundaryLocalFaceIdx);
    remoteCellIndices_.transfer(procBoundaryRemoteCell);
    remoteCellProcs_.transfer(procBoundaryRemoteProc);

    hasProcessorBoundaryFaces_ = !remoteFaceIndices_.empty();
    reduce(hasProcessorBoundaryFaces_, orOp<bool>());

    // Create global index for face numbering
    globalFaceIndexPtr_.reset(new globalIndex(oldInternalFaceIndices_.size()));
    nGlobalFaces_ = globalFaceIndexPtr_->totalSize();

    // Now we need to actually determine which processor boundary faces
    // are true extraction boundaries (remote cell is outside box)
    if (Pstream::parRun() && hasProcessorBoundaryFaces_)
    {
        // Exchange cell-in-box status across processor boundaries
        PstreamBuffers pBufs(Pstream::commsTypes::nonBlocking);

        // For each processor patch, send status of our boundary cells
        forAll(pbm, patchi)
        {
            const polyPatch& pp = pbm[patchi];

            if (isA_procNonCyclic(pp))
            {
                const processorPolyPatch& procPatch =
                    refCast<const processorPolyPatch>(pp);

                // Send: for each face, is our cell inside the box?
                boolList localInside(pp.size());
                forAll(pp, i)
                {
                    label owner = mesh_.faceOwner()[pp.start() + i];
                    localInside[i] = cellsInBoxSet.found(owner);
                }

                UOPstream toNbr(procPatch.neighbProcNo(), pBufs);
                toNbr << localInside;
            }
        }

        pBufs.finishedSends();

        // Receive and process - store results for later filtering
        Map<bool> procFaceIsBoundary;  // Store boundary status for filtering
        forAll(pbm, patchi)
        {
            const polyPatch& pp = pbm[patchi];

            if (isA_procNonCyclic(pp))
            {
                const processorPolyPatch& procPatch =
                    refCast<const processorPolyPatch>(pp);

                boolList remoteInside(pp.size());
                UIPstream fromNbr(procPatch.neighbProcNo(), pBufs);
                fromNbr >> remoteInside;

                // Store boundary status for each processor face
                forAll(pp, i)
                {
                    label facei = pp.start() + i;
                    label owner = mesh_.faceOwner()[facei];
                    bool localIn = cellsInBoxSet.found(owner);
                    bool remoteIn = remoteInside[i];

                    // True boundary if exactly one is inside
                    procFaceIsBoundary.insert(facei, localIn != remoteIn);
                }
            }
        }

        // Exchange cell centres for weight computation
        PstreamBuffers pBufs2(Pstream::commsTypes::nonBlocking);

        forAll(pbm, patchi)
        {
            const polyPatch& pp = pbm[patchi];

            if (isA_procNonCyclic(pp))
            {
                const processorPolyPatch& procPatch =
                    refCast<const processorPolyPatch>(pp);

                // Send cell centres for our boundary cells
                vectorField localCentres(pp.size());
                forAll(pp, i)
                {
                    label owner = mesh_.faceOwner()[pp.start() + i];
                    localCentres[i] = cellCentres[owner];
                }

                UOPstream toNbr(procPatch.neighbProcNo(), pBufs2);
                toNbr << localCentres;
            }
        }

        pBufs2.finishedSends();

        // Receive remote cell centres and compute weights
        forAll(pbm, patchi)
        {
            const polyPatch& pp = pbm[patchi];

            if (isA_procNonCyclic(pp))
            {
                const processorPolyPatch& procPatch =
                    refCast<const processorPolyPatch>(pp);

                vectorField remoteCentres(pp.size());
                UIPstream fromNbr(procPatch.neighbProcNo(), pBufs2);
                fromNbr >> remoteCentres;

                // Store remote centres for faces we own
                forAll(remoteFaceIndices_, idx)
                {
                    if (remoteCellProcs_[idx] == procPatch.neighbProcNo())
                    {
                        label localFaceIdx = remoteFaceIndices_[idx];
                        label patchFaceIdx = remoteCellIndices_[idx];

                        // Compute weight using remote cell centre
                        const point& Cf = faceCentres_[localFaceIdx];
                        const point& Ci = cellCentres[faceCellsInside_[localFaceIdx]];
                        const point& Co = remoteCentres[patchFaceIdx];

                        scalar d_inside = mag(Cf - Ci);
                        scalar d_outside = mag(Cf - Co);
                        scalar d_total = d_inside + d_outside;

                        faceWeights_[localFaceIdx] = d_outside / (d_total + SMALL);

                        // Store remote cell index (local index on remote proc)
                        // This will be used for field value exchange
                        faceCellsOutside_[localFaceIdx] = patchFaceIdx;
                    }
                }
            }
        }


        // Filter out faces that are not true boundaries
        // (where both cells ended up being inside the box)
        // Use procFaceIsBoundary Map computed during pBufs exchange
        DynamicList<label> validFaceIndices;
        DynamicList<label> validCellInside;
        DynamicList<label> validCellOutside;
        DynamicList<vector> validFaceCentres;
        DynamicList<scalar> validWeights;
        DynamicList<label> validRemoteFaceIdx;
        DynamicList<label> validRemoteCellIdx;
        DynamicList<label> validRemoteProc;


        // Filter face lists
        forAll(oldInternalFaceIndices_, i)
        {
            label facei = oldInternalFaceIndices_[i];

            bool keep = true;
            if (facei >= mesh_.nInternalFaces())
            {
                // Processor boundary face - check if true boundary
                auto iter = procFaceIsBoundary.find(facei);
                if (iter.good())
                {
                    keep = iter.val();
                    // Only keep if local cell is inside (we own this face)
                    if (keep)
                    {
                        label owner = mesh_.faceOwner()[facei];
                        keep = cellsInBoxSet.found(owner);
                    }
                }
            }

            if (keep)
            {
                validFaceIndices.append(oldInternalFaceIndices_[i]);
                validCellInside.append(faceCellsInside_[i]);
                validCellOutside.append(faceCellsOutside_[i]);
                validFaceCentres.append(faceCentres_[i]);
                validWeights.append(faceWeights_[i]);
            }
        }

        // Update remote face tracking
        forAll(remoteFaceIndices_, i)
        {
            label oldIdx = remoteFaceIndices_[i];
            label facei = oldInternalFaceIndices_[oldIdx];

            auto iter = procFaceIsBoundary.find(facei);
            if (iter.good() && iter.val())
            {
                label owner = mesh_.faceOwner()[facei];
                if (cellsInBoxSet.found(owner))
                {
                    // Find new index
                    label newIdx = -1;
                    forAll(validFaceIndices, j)
                    {
                        if (validFaceIndices[j] == facei)
                        {
                            newIdx = j;
                            break;
                        }
                    }

                    if (newIdx >= 0)
                    {
                        validRemoteFaceIdx.append(newIdx);
                        validRemoteCellIdx.append(remoteCellIndices_[i]);
                        validRemoteProc.append(remoteCellProcs_[i]);
                    }
                }
            }
        }

        oldInternalFaceIndices_.transfer(validFaceIndices);
        faceCellsInside_.transfer(validCellInside);
        faceCellsOutside_.transfer(validCellOutside);
        faceCentres_.transfer(validFaceCentres);
        faceWeights_.transfer(validWeights);
        remoteFaceIndices_.transfer(validRemoteFaceIdx);
        remoteCellIndices_.transfer(validRemoteCellIdx);
        remoteCellProcs_.transfer(validRemoteProc);

        // Recreate global index with filtered count
        globalFaceIndexPtr_.reset(new globalIndex(oldInternalFaceIndices_.size()));
        nGlobalFaces_ = globalFaceIndexPtr_->totalSize();
    }

    // Canonical ordering for the gathered oldInternalFaces data (points
    // file and every per-frame field).  gatherFieldToMaster() and
    // gatherFaceDataToMaster() concatenate per-processor data in rank
    // order, which depends on the decomposition.  Mirror the
    // ghost-interior face fix: translate the (final, filtered) local face
    // indices to ORIGINAL (serial) mesh face indices via
    // faceProcAddressing and store the master-side sort permutation.  The
    // sort key is the integer source face index — globally unique (each
    // surface face is contributed by exactly one rank: internal faces by
    // their owner rank, processor-straddling faces only by the rank whose
    // cell is inside the box, see the filter above) and free of
    // floating-point comparisons.  Sorting by it reproduces the serial
    // extraction order, which enumerates internal faces ascending.
    if (Pstream::parRun())
    {
        labelIOList faceProcAddr
        (
            IOobject
            (
                "faceProcAddressing",
                mesh_.facesInstance(),
                polyMesh::meshSubDir,
                mesh_,
                IOobject::MUST_READ,
                IOobject::NO_WRITE
            )
        );

        labelList localOrigFaces(oldInternalFaceIndices_.size());
        forAll(oldInternalFaceIndices_, i)
        {
            localOrigFaces[i] =
                mag(faceProcAddr[oldInternalFaceIndices_[i]]) - 1;
        }

        List<labelList> gatheredFaces(Pstream::nProcs());
        gatheredFaces[Pstream::myProcNo()] = localOrigFaces;
        Pstream::gatherList(gatheredFaces);

        if (Pstream::master())
        {
            // Flatten in the same rank order the data gathers use
            label totalSize = 0;
            forAll(gatheredFaces, proci)
            {
                totalSize += gatheredFaces[proci].size();
            }

            labelList allOrigFaces(totalSize);
            label off = 0;
            forAll(gatheredFaces, proci)
            {
                forAll(gatheredFaces[proci], i)
                {
                    allOrigFaces[off++] = gatheredFaces[proci][i];
                }
            }

            // sortedOrder: allOrigFaces[perm[i]] is i-th smallest
            oldFaceSortPermutation_ = sortedOrder(allOrigFaces);

            Info<< "    oldInternalFaces sort permutation computed ("
                << oldFaceSortPermutation_.size() << " entries)" << endl;
        }
    }

    // Create mesh subset for initial field output (only needs local cells).
    // NOTE: setCellSubset is collective in parallel - all procs must call it.
    // resimFoam fix 2026-07-05: skip construction entirely when it has no
    // consumer (parallel run with empty initialFields). On AMI-bearing
    // meshes the subset construction itself disturbs the parent mesh
    // cyclicAMI lazy state (communicator/map caching); every later AMI
    // boundary evaluate from FO context (ours or e.g. the stock forces FO)
    // then dereferences an unallocated mapDistribute. All consumers of
    // meshSubsetPtr_ are null-guarded.
    if (!Pstream::parRun() || !initialFieldNames_.empty())
    {
        meshSubsetPtr_.reset(new fvMeshSubset(mesh_));
        if (!cellsInBox.empty())
        {
            meshSubsetPtr_->setCellSubset(cellsInBox);
        }
        else if (Pstream::parRun())
        {
            // For processors with no cells in box, create empty subset
            labelList emptyList;
            meshSubsetPtr_->setCellSubset(emptyList);
        }
    }

    label localFaces = oldInternalFaceIndices_.size();
    reduce(localFaces, sumOp<label>());

    Info<< "    Extraction region boundary has " << localFaces
        << " faces globally" << endl;

    if (Pstream::parRun())
    {
        Info<< "    This processor has "
            << oldInternalFaceIndices_.size() << " boundary faces" << endl;

        if (hasProcessorBoundaryFaces_)
        {
            label nProcFaces = remoteFaceIndices_.size();
            reduce(nProcFaces, sumOp<label>());
            Info<< "    " << nProcFaces
                << " faces cross processor boundaries" << endl;
        }
    }

    subsetInitialized_ = true;
}


void Foam::functionObjects::resimExtract::initializeParallelComm()
{
    // Initialize parallel communication structures
    // This is called once during setup
}


void Foam::functionObjects::resimExtract::identifyProcessorBoundaryFaces
(
    const labelList& cellsInBox
)
{
    // Additional processor boundary handling done in initializeSubset
    // This function reserved for more complex processing if needed
}


void Foam::functionObjects::resimExtract::gatherFaceDataToMaster
(
    vectorField& allFaceCentres,
    scalarField& allFaceWeights,
    labelList& allFaceCellsInside,
    labelList& allFaceCellsOutside
) const
{
    if (!Pstream::parRun())
    {
        // Serial - just copy
        allFaceCentres = faceCentres_;
        allFaceWeights = faceWeights_;
        allFaceCellsInside = faceCellsInside_;
        allFaceCellsOutside = faceCellsOutside_;
        return;
    }

    // Gather all face centres to master
    List<vectorField> gatheredCentres(Pstream::nProcs());
    gatheredCentres[Pstream::myProcNo()] = faceCentres_;
    Pstream::gatherList(gatheredCentres);

    List<scalarField> gatheredWeights(Pstream::nProcs());
    gatheredWeights[Pstream::myProcNo()] = faceWeights_;
    Pstream::gatherList(gatheredWeights);

    List<labelList> gatheredCellsInside(Pstream::nProcs());
    gatheredCellsInside[Pstream::myProcNo()] = faceCellsInside_;
    Pstream::gatherList(gatheredCellsInside);

    List<labelList> gatheredCellsOutside(Pstream::nProcs());
    gatheredCellsOutside[Pstream::myProcNo()] = faceCellsOutside_;
    Pstream::gatherList(gatheredCellsOutside);

    if (Pstream::master())
    {
        // Combine all data
        label totalSize = 0;
        forAll(gatheredCentres, proci)
        {
            totalSize += gatheredCentres[proci].size();
        }

        allFaceCentres.setSize(totalSize);
        allFaceWeights.setSize(totalSize);
        allFaceCellsInside.setSize(totalSize);
        allFaceCellsOutside.setSize(totalSize);

        label offset = 0;
        forAll(gatheredCentres, proci)
        {
            forAll(gatheredCentres[proci], i)
            {
                allFaceCentres[offset + i] = gatheredCentres[proci][i];
                allFaceWeights[offset + i] = gatheredWeights[proci][i];
                allFaceCellsInside[offset + i] = gatheredCellsInside[proci][i];
                allFaceCellsOutside[offset + i] = gatheredCellsOutside[proci][i];
            }
            offset += gatheredCentres[proci].size();
        }
    }
}


void Foam::functionObjects::resimExtract::gatherAndWriteSubsetMesh()
{
    // In parallel mode, we don't write the mesh directly because combining
    // distributed meshes with processor boundaries is complex (requires
    // proper point merging at processor interfaces).
    //
    // Instead, we write the extraction box parameters and let
    // resimInit create the subset mesh from the source case.
    //
    // The initial fields are still gathered and written by the extractor.

    if (!Pstream::parRun())
    {
        // Serial - mesh is written directly in writeSubsetMesh()
        return;
    }

    // Only master writes the extraction parameters
    if (Pstream::master())
    {
        fileName meshDir = outputDir_ / "constant" / "polyMesh";
        mkDir(meshDir);

        // Write extraction box parameters for resimInit
        {
            OFstream os(meshDir / "extractionBox");
            writeFoamFileHeader(os, "dictionary", "extractionBox");

            os << "// Extraction region for mesh creation" << nl;
            os << "// resimInit will create subset mesh from source case" << nl << nl;

            os.writeEntry("regionType", region_.typeName());
            if (region_.type == extractionRegion::BOX)
            {
                os.writeEntry("boxMin", region_.p1);
                os.writeEntry("boxMax", region_.p2);
            }
            else
            {
                os.writeEntry("cylinderPoint1", region_.p1);
                os.writeEntry("cylinderPoint2", region_.p2);
                os.writeEntry("cylinderRadius", region_.radius);
            }
            os.writeEntry("nGlobalFaces", nGlobalFaces_);
        }

        Info<< "    Written extraction parameters for parallel case" << nl
            << "    resimInit will create mesh from source case" << endl;
    }
}


void Foam::functionObjects::resimExtract::gatherAndWriteInitialFields()
{
    // Gather subset field values from all processors and write combined fields
    // Uses exact cell values from fvMeshSubset (no interpolation)

    if (!Pstream::parRun())
    {
        return;  // Serial case handled elsewhere
    }

    const word timeName = mesh_.time().timeName();

    // Gather cell counts for field assembly
    label localNCells = 0;
    label localNBoundaryFaces = 0;

    if (meshSubsetPtr_)
    {
        const fvMesh& subMesh = meshSubsetPtr_->subMesh();
        localNCells = subMesh.nCells();

        const polyBoundaryMesh& bm = subMesh.boundaryMesh();
        forAll(bm, patchi)
        {
            if (bm[patchi].name() == "oldInternalFaces")
            {
                localNBoundaryFaces = bm[patchi].size();
                break;
            }
        }
    }

    labelList gatheredNCells(Pstream::nProcs());
    gatheredNCells[Pstream::myProcNo()] = localNCells;
    Pstream::gatherList(gatheredNCells);

    labelList gatheredNBoundaryFaces(Pstream::nProcs());
    gatheredNBoundaryFaces[Pstream::myProcNo()] = localNBoundaryFaces;
    Pstream::gatherList(gatheredNBoundaryFaces);

    // Calculate totals on master
    label totalCells = 0;
    label totalBoundaryFaces = 0;
    if (Pstream::master())
    {
        forAll(gatheredNCells, proci)
        {
            totalCells += gatheredNCells[proci];
            totalBoundaryFaces += gatheredNBoundaryFaces[proci];
        }
    }

    // Create output directory on master
    fileName timeDir = outputDir_ / timeName;
    if (Pstream::master())
    {
        mkDir(timeDir);
    }
    UPstream::barrier(UPstream::worldComm);

    Info<< type() << " " << name() << ": Writing initial fields to "
        << timeDir << " (gathered from " << Pstream::nProcs() << " processors)" << nl
        << "    Initial fields: " << initialFieldNames_ << endl;

    for (const word& fieldName : initialFieldNames_)
    {
        // Try scalar field
        const auto* sfPtr = mesh_.findObject<volScalarField>(fieldName);
        if (sfPtr)
        {
            // Get local subset field values (exact, no interpolation)
            scalarField localInternal;
            scalarField localBoundary;

            if (meshSubsetPtr_)
            {
                tmp<volScalarField> tsubField = meshSubsetPtr_->interpolate(*sfPtr);
                const volScalarField& subField = tsubField();
                localInternal = subField.primitiveField();

                // Get boundary values for oldInternalFaces
                const fvMesh& subMesh = meshSubsetPtr_->subMesh();
                forAll(subMesh.boundary(), patchi)
                {
                    if (subMesh.boundary()[patchi].name() == "oldInternalFaces")
                    {
                        localBoundary = subField.boundaryField()[patchi];
                        break;
                    }
                }
            }

            // Gather to master
            List<scalarField> gatheredInternal(Pstream::nProcs());
            gatheredInternal[Pstream::myProcNo()] = localInternal;
            Pstream::gatherList(gatheredInternal);

            List<scalarField> gatheredBoundary(Pstream::nProcs());
            gatheredBoundary[Pstream::myProcNo()] = localBoundary;
            Pstream::gatherList(gatheredBoundary);

            if (Pstream::master())
            {
                // Combine fields
                scalarField allInternal(totalCells);
                scalarField allBoundary(totalBoundaryFaces);

                label cellOffset = 0;
                label bfaceOffset = 0;
                forAll(gatheredInternal, proci)
                {
                    forAll(gatheredInternal[proci], i)
                    {
                        allInternal[cellOffset + i] = gatheredInternal[proci][i];
                    }
                    cellOffset += gatheredInternal[proci].size();

                    forAll(gatheredBoundary[proci], i)
                    {
                        allBoundary[bfaceOffset + i] = gatheredBoundary[proci][i];
                    }
                    bfaceOffset += gatheredBoundary[proci].size();
                }

                // Write field (respects writeFormat_ for binary support)
                OFstream os
                (
                    timeDir / fieldName,
                    IOstreamOption(writeFormat_, IOstreamOption::currentVersion)
                );
                writeFoamFileHeader(os, "volScalarField", fieldName, writeFormat_);

                os << "dimensions      " << sfPtr->dimensions() << ";" << nl << nl;

                allInternal.writeEntry("internalField", os);
                os << nl;

                os << "boundaryField" << nl << '{' << nl;
                os << "    oldInternalFaces" << nl
                   << "    {" << nl
                   << "        type            calculated;" << nl;
                os << "        ";
                allBoundary.writeEntry("value", os);
                os << "    }" << nl;
                os << '}' << nl;
            }
            continue;
        }

        // Try vector field
        const auto* vfPtr = mesh_.findObject<volVectorField>(fieldName);
        if (vfPtr)
        {
            vectorField localInternal;
            vectorField localBoundary;

            if (meshSubsetPtr_)
            {
                tmp<volVectorField> tsubField = meshSubsetPtr_->interpolate(*vfPtr);
                const volVectorField& subField = tsubField();
                localInternal = subField.primitiveField();

                const fvMesh& subMesh = meshSubsetPtr_->subMesh();
                forAll(subMesh.boundary(), patchi)
                {
                    if (subMesh.boundary()[patchi].name() == "oldInternalFaces")
                    {
                        localBoundary = subField.boundaryField()[patchi];
                        break;
                    }
                }
            }

            List<vectorField> gatheredInternal(Pstream::nProcs());
            gatheredInternal[Pstream::myProcNo()] = localInternal;
            Pstream::gatherList(gatheredInternal);

            List<vectorField> gatheredBoundary(Pstream::nProcs());
            gatheredBoundary[Pstream::myProcNo()] = localBoundary;
            Pstream::gatherList(gatheredBoundary);

            if (Pstream::master())
            {
                vectorField allInternal(totalCells);
                vectorField allBoundary(totalBoundaryFaces);

                label cellOffset = 0;
                label bfaceOffset = 0;
                forAll(gatheredInternal, proci)
                {
                    forAll(gatheredInternal[proci], i)
                    {
                        allInternal[cellOffset + i] = gatheredInternal[proci][i];
                    }
                    cellOffset += gatheredInternal[proci].size();

                    forAll(gatheredBoundary[proci], i)
                    {
                        allBoundary[bfaceOffset + i] = gatheredBoundary[proci][i];
                    }
                    bfaceOffset += gatheredBoundary[proci].size();
                }

                OFstream os
                (
                    timeDir / fieldName,
                    IOstreamOption(writeFormat_, IOstreamOption::currentVersion)
                );
                writeFoamFileHeader(os, "volVectorField", fieldName, writeFormat_);

                os << "dimensions      " << vfPtr->dimensions() << ";" << nl << nl;

                allInternal.writeEntry("internalField", os);
                os << nl;

                os << "boundaryField" << nl << '{' << nl;
                os << "    oldInternalFaces" << nl
                   << "    {" << nl
                   << "        type            calculated;" << nl;
                os << "        ";
                allBoundary.writeEntry("value", os);
                os << "    }" << nl;
                os << '}' << nl;
            }
        }
    }
}


void Foam::functionObjects::resimExtract::writeSubsetMesh()
{
    if (meshWritten_)
    {
        return;
    }

    // Gather face centres to master for boundaryData output
    vectorField allFaceCentres;
    scalarField allFaceWeights;
    labelList allFaceCellsInside;
    labelList allFaceCellsOutside;

    gatherFaceDataToMaster
    (
        allFaceCentres,
        allFaceWeights,
        allFaceCellsInside,
        allFaceCellsOutside
    );

    // In parallel, gather and write combined subset mesh
    if (Pstream::parRun())
    {
        gatherAndWriteSubsetMesh();
    }

    // Compute total ghost cells across all processors (collective operation,
    // must be called by ALL processes before the master-only block)
    label totalGhostCells = uniqueGhostCells_.size();
    if (extractGhostCells_)
    {
        reduce(totalGhostCells, sumOp<label>());
    }

    // Only master writes (or serial)
    if (Pstream::master())
    {
        // Create output directory structure
        fileName meshDir = outputDir_ / "constant" / "polyMesh";
        mkDir(meshDir);

        Info<< type() << " " << name() << ": Writing subset mesh data to "
            << outputDir_ << endl;

        if (!Pstream::parRun() && meshSubsetPtr_)
        {
            // Serial case: write full subset mesh
            const fvMesh& subMesh = meshSubsetPtr_->subMesh();
            const polyMesh& pm = subMesh;

            // Points
            {
                OFstream os(meshDir / "points", IOstreamOption(writeFormat_));
                writeFoamFileHeader(os, "vectorField", "points", writeFormat_);
                os << pm.points();
            }

            // Faces
            {
                OFstream os(meshDir / "faces", IOstreamOption(writeFormat_));
                writeFoamFileHeader(os, "faceList", "faces", writeFormat_);
                os << pm.faces();
            }

            // Owner
            {
                OFstream os(meshDir / "owner", IOstreamOption(writeFormat_));
                writeFoamFileHeader(os, "labelList", "owner", writeFormat_);
                os << pm.faceOwner();
            }

            // Neighbour
            {
                OFstream os(meshDir / "neighbour", IOstreamOption(writeFormat_));
                writeFoamFileHeader(os, "labelList", "neighbour", writeFormat_);
                os << pm.faceNeighbour();
            }

            // Boundary - preserve all non-empty source patches.
            // Use polyPatch::write(Ostream&) for polymorphic emit so cyclic
            // patches keep neighbourPatch/transform/separationVector etc.
            // oldInternalFaces is overridden to type "patch" regardless of
            // what fvMeshSubset assigned.
            {
                OFstream os(meshDir / "boundary");
                writeFoamFileHeader(os, "polyBoundaryMesh", "boundary");

                const polyBoundaryMesh& bm = pm.boundaryMesh();

                label nPatches = 0;
                forAll(bm, patchi)
                {
                    if (bm[patchi].size() > 0) ++nPatches;
                }

                os << nPatches << nl << "(" << nl;
                forAll(bm, patchi)
                {
                    const polyPatch& subPp = bm[patchi];
                    if (subPp.size() == 0) continue;

                    os << "    " << subPp.name() << nl
                       << "    {" << nl;

                    if (subPp.name() == "oldInternalFaces")
                    {
                        os.writeEntry("type", word("patch"));
                        os.writeEntry("nFaces", subPp.size());
                        os.writeEntry("startFace", subPp.start());
                    }
                    else
                    {
                        // Polymorphic dispatch: cyclicPolyPatch::write
                        // emits neighbourPatch, transform, etc.
                        subPp.write(os);
                    }

                    os << "    }" << nl;
                }
                os << ")" << nl;
            }

            Info<< "    Written subset mesh with "
                << subMesh.nCells() << " cells" << endl;

            // Write sourceCellMap for the serial store mesh (subset cell ->
            // source cell, fvMeshSubset order). resimInit rewrites this map
            // when it recreates the mesh (ghost mode); for cases that REUSE
            // the stored mesh as written (mode 3: resimInit -mode3BC on a
            // serial store) this is the only map, and resimCompare needs it
            // to compare window fields against the source.
            {
                fileName ghostDir =
                    outputDir_ / "constant" / "boundaryData" / "ghostCells";
                mkDir(ghostDir);

                OFstream os
                (
                    ghostDir / "sourceCellMap",
                    IOstreamOption(writeFormat_)
                );
                writeFoamFileHeader
                (
                    os, "labelList", "sourceCellMap", writeFormat_
                );
                os << meshSubsetPtr_->cellMap();

                Info<< "    Written sourceCellMap ("
                    << meshSubsetPtr_->cellMap().size()
                    << " entries) to " << ghostDir << endl;
            }
        }
        // Note: In parallel mode, extractionBox is written by gatherAndWriteSubsetMesh()

        // Write face centres for reference (used by resim BC)
        fileName boundaryDir = outputDir_ / "constant" / "boundaryData" / "oldInternalFaces";
        mkDir(boundaryDir);

        {
            OFstream os(boundaryDir / "points", IOstreamOption(writeFormat_));
            writeFoamFileHeader(os, "vectorField", "points", writeFormat_);
            if (Pstream::parRun())
            {
                // Canonical (serial) order.  The SAME permutation orders
                // every per-frame field write below, preserving the
                // points<->values pairing the resim BCs rely on.
                os << reorderByPermutation
                (
                    allFaceCentres, oldFaceSortPermutation_
                )();
            }
            else
            {
                os << allFaceCentres;
            }
        }

        // Write extraction metadata for validation during reconstruction.
        // Preserve any pre-existing metadata so that resume runs (detected in
        // read()) keep the original extractionStartTime, openfoamVersion, etc.
        // — the read()-time resume check has already gated us in, but we
        // must not overwrite the file the resume detection just keyed on.
        // NOTE: this isFile() is divergence-safe as-is — it executes inside
        // the enclosing if (Pstream::master()) block only (single filesystem
        // observer) and no collectives occur before that block ends.
        if (!isFile(boundaryDir / "extractionMetadata"))
        {
            OFstream os(boundaryDir / "extractionMetadata");
            writeFoamFileHeader(os, "dictionary", "extractionMetadata");

            const Time& runTime = mesh_.time();

            os << "// Extraction metadata for resim reconstruction" << nl
               << "// Reconstruction MUST use identical settings" << nl << nl;

            // OpenFOAM version information
            os.writeEntry("openfoamVersion", word(foamVersion::version));
            os.writeEntry("openfoamApi", foamVersion::api);

            // Solver/application name
            const word solverName = runTime.controlDict().getOrDefault<word>
            (
                "application",
                word("unknown")
            );
            os.writeEntry("solver", solverName);

            os << nl << "// Time settings" << nl;

            os.writeEntry("deltaT", runTime.deltaTValue());
            os.writeEntry("adjustTimeStep", runTime.controlDict().getOrDefault<Switch>("adjustTimeStep", false));

            // Write time precision
            const unsigned int timePrecision = IOstream::defaultPrecision();
            os.writeEntry("timePrecision", timePrecision);

            // Write startTime for reference
            os.writeEntry("extractionStartTime", runTime.value());

            // Check if using fixed time step
            if (runTime.controlDict().found("deltaT"))
            {
                os.writeEntry("fixedDeltaT", runTime.controlDict().get<scalar>("deltaT"));
            }

            // Write extraction region for reference
            os << nl << "// Extraction region" << nl;
            os.writeEntry("regionType", region_.typeName());
            if (region_.type == extractionRegion::BOX)
            {
                os.writeEntry("boxMin", region_.p1);
                os.writeEntry("boxMax", region_.p2);
            }
            else
            {
                os.writeEntry("cylinderPoint1", region_.p1);
                os.writeEntry("cylinderPoint2", region_.p2);
                os.writeEntry("cylinderRadius", region_.radius);
            }

            // Write pRefPoint at center of extraction region
            // This ensures consistent pressure reference between source and reconstruction
            point pRefPoint = region_.centre();
            os << nl << "// Pressure reference point (center of extraction region)" << nl;
            os.writeEntry("pRefPoint", pRefPoint);

            // Parallel info
            if (Pstream::parRun())
            {
                os << nl << "// Parallel extraction info" << nl;
                os.writeEntry("nProcs", Pstream::nProcs());
                os.writeEntry("nGlobalFaces", nGlobalFaces_);
            }

            // Write format info
            os << nl << "// Boundary data format" << nl;
            os.writeEntry("encrypted", useEncryption_);

            // Output format (mesh and initial fields)
            os << nl << "// Output format" << nl;
            os.writeEntry("writeFormat", (writeFormat_ == IOstreamOption::BINARY) ? "binary" : "ascii");

            // Ghost cell info
            os << nl << "// Ghost cell data" << nl;
            os.writeEntry("extractGhostCells", extractGhostCells_);
            if (extractGhostCells_)
            {
                os.writeEntry("nGhostLayers", nGhostLayers_);
                os.writeEntry("nGhostCells", totalGhostCells);
            }

            // Frozen wall-distance store: yWall is the START-of-extraction
            // wall distance of the SOURCE mesh at all window cells
            // (ROI + band) - exact for static-mesh sources; on a moving
            // mesh it is a snapshot only.  Consumed by the replay member
            // via the pimpleFoamPrecise PIMPLE flag sourceWallDist.
            os.writeEntry("extractWallDist", extractWallDist_);

            Info<< "    Written extraction metadata:" << nl
                << "        openfoamVersion = " << foamVersion::version << nl
                << "        openfoamApi = " << foamVersion::api << nl
                << "        solver = " << solverName << nl
                << "        deltaT = " << runTime.deltaTValue() << nl
                << "        adjustTimeStep = "
                << runTime.controlDict().getOrDefault<Switch>("adjustTimeStep", false) << nl
                << "        timePrecision = " << timePrecision << endl;
        }
        else
        {
            Info<< "    Preserving existing extractionMetadata at "
                << (boundaryDir / "extractionMetadata")
                << " (resume run)" << endl;
        }

        Info<< "    Written boundary with oldInternalFaces ("
            << allFaceCentres.size() << " faces)" << endl;
    }

    // Barrier to ensure master has finished writing before others continue
    if (Pstream::parRun())
    {
        UPstream::barrier(UPstream::worldComm);
    }

    meshWritten_ = true;
}


void Foam::functionObjects::resimExtract::writeInitialFields()
{
    // In parallel mode, we skip writing initial fields here because:
    // 1. The mesh is not written by the extractor (only extractionBox parameters)
    // 2. The cell ordering in the gathered fields won't match the mesh that
    //    resimInit creates from the source case
    //
    // Instead, resimInit extracts initial fields when it creates
    // the mesh, ensuring consistent cell ordering.
    if (Pstream::parRun())
    {
        Info<< type() << " " << name()
            << ": Skipping initial fields in parallel mode" << nl
            << "    resimInit will extract them from source case" << endl;
        return;
    }

    // Serial mode: write initial fields at t_2 (cubic-safe start time)
    // This function is called from execute() ONLY when timestepCount_ == 2.
    // The reconstruction starts at t_2 because cubic interpolation needs
    // t_0 and t_1 as lookback buffer.

    // Serial mode: write initial fields from subset mesh
    if (!meshSubsetPtr_)
    {
        WarningInFunction
            << "No mesh subset available for writing initial fields" << endl;
        return;
    }

    const fvMesh& subMesh = meshSubsetPtr_->subMesh();

    // Create time directory at the cubic-safe start time (t_2)
    const word timeName = mesh_.time().timeName();
    fileName timeDir = outputDir_ / timeName;
    mkDir(timeDir);

    Info<< type() << " " << name() << ": Writing initial fields at t_2 ("
        << timeName << ") for cubic-safe reconstruction start" << nl
        << "    Initial fields: " << initialFieldNames_ << endl;

    for (const word& fieldName : initialFieldNames_)
    {
        // Try scalar field
        const auto* sfPtr = mesh_.findObject<volScalarField>(fieldName);
        if (sfPtr)
        {
            // Interpolate to subset mesh using fvMeshSubset
            tmp<volScalarField> tsubField = meshSubsetPtr_->interpolate(*sfPtr);
            const volScalarField& subField = tsubField();

            // Write subset field (respects writeFormat_ for binary support)
            OFstream os
            (
                timeDir / fieldName,
                IOstreamOption(writeFormat_, IOstreamOption::currentVersion)
            );
            writeFoamFileHeader(os, "volScalarField", fieldName, writeFormat_);

            os  << "dimensions      " << sfPtr->dimensions() << ";" << nl << nl;

            // writeEntry handles binary/ascii automatically
            subField.primitiveField().writeEntry("internalField", os);
            os << nl;

            // Write boundary field
            os << "boundaryField" << nl << '{' << nl;
            forAll(subMesh.boundary(), patchi)
            {
                const fvPatch& patch = subMesh.boundary()[patchi];
                os << "    " << patch.name() << nl
                   << "    {" << nl
                   << "        type            calculated;" << nl;
                os << "        ";
                subField.boundaryField()[patchi].writeEntry("value", os);
                os << "    }" << nl;
            }
            os << '}' << nl;

            continue;
        }

        // Try vector field
        const auto* vfPtr = mesh_.findObject<volVectorField>(fieldName);
        if (vfPtr)
        {
            tmp<volVectorField> tsubField = meshSubsetPtr_->interpolate(*vfPtr);
            const volVectorField& subField = tsubField();

            OFstream os
            (
                timeDir / fieldName,
                IOstreamOption(writeFormat_, IOstreamOption::currentVersion)
            );
            writeFoamFileHeader(os, "volVectorField", fieldName, writeFormat_);

            os  << "dimensions      " << vfPtr->dimensions() << ";" << nl << nl;

            subField.primitiveField().writeEntry("internalField", os);
            os << nl;

            os << "boundaryField" << nl << '{' << nl;
            forAll(subMesh.boundary(), patchi)
            {
                const fvPatch& patch = subMesh.boundary()[patchi];
                os << "    " << patch.name() << nl
                   << "    {" << nl
                   << "        type            calculated;" << nl;
                os << "        ";
                subField.boundaryField()[patchi].writeEntry("value", os);
                os << "    }" << nl;
            }
            os << '}' << nl;
        }
    }
}


Foam::tmp<Foam::scalarField>
Foam::functionObjects::resimExtract::computeNormalGradient
(
    const volScalarField& field
) const
{
    // Compute the gradient of the field using fvc::grad
    volVectorField gradField = fvc::grad(field);

    auto tnormalGrad = tmp<scalarField>::New(faceCellsInside_.size());
    scalarField& normalGrad = tnormalGrad.ref();

    const vectorField& faceAreasAll = mesh_.faceAreas();

    // For parallel runs with processor boundary faces, we need to exchange
    // gradient values for remote cells
    if (Pstream::parRun() && hasProcessorBoundaryFaces_)
    {
        const polyBoundaryMesh& pbm = mesh_.boundaryMesh();
        PstreamBuffers pBufs(Pstream::commsTypes::nonBlocking);

        // Send our cell gradient values to neighbours
        forAll(pbm, patchi)
        {
            const polyPatch& pp = pbm[patchi];

            if (isA_procNonCyclic(pp))
            {
                const processorPolyPatch& procPatch =
                    refCast<const processorPolyPatch>(pp);

                // Send gradient values for cells adjacent to this patch
                vectorField localGrads(pp.size());
                forAll(pp, i)
                {
                    label owner = mesh_.faceOwner()[pp.start() + i];
                    localGrads[i] = gradField[owner];
                }

                UOPstream toNbr(procPatch.neighbProcNo(), pBufs);
                toNbr << localGrads;
            }
        }

        pBufs.finishedSends();

        // Build map of patch face index to received gradient
        Map<vector> patchFaceToGrad;

        forAll(pbm, patchi)
        {
            const polyPatch& pp = pbm[patchi];

            if (isA_procNonCyclic(pp))
            {
                const processorPolyPatch& procPatch =
                    refCast<const processorPolyPatch>(pp);

                vectorField receivedGrads(pp.size());
                UIPstream fromNbr(procPatch.neighbProcNo(), pBufs);
                fromNbr >> receivedGrads;

                forAll(receivedGrads, i)
                {
                    label facei = pp.start() + i;
                    patchFaceToGrad.insert(facei, receivedGrads[i]);
                }
            }
        }

        // Now compute normal gradients at extraction boundary faces
        forAll(normalGrad, i)
        {
            label facei = oldInternalFaceIndices_[i];

            // Face normal pointing outward from subset (from inside to outside)
            vector Sf = faceAreasAll[facei];
            scalar magSf = mag(Sf);
            vector n = Sf / (magSf + SMALL);

            // Get gradients from inside and outside cells
            vector gradInside = gradField[faceCellsInside_[i]];
            vector gradOutside;

            auto iter = patchFaceToGrad.find(facei);
            if (iter.good())
            {
                gradOutside = iter.val();
            }
            else
            {
                gradOutside = gradField[faceCellsOutside_[i]];
            }

            // Interpolate gradient to face and project onto normal
            scalar w = faceWeights_[i];
            vector gradFace = w * gradInside + (1.0 - w) * gradOutside;

            // Normal gradient = grad(field) . n
            normalGrad[i] = gradFace & n;
        }
    }
    else
    {
        // Serial or no processor boundary faces
        forAll(normalGrad, i)
        {
            label facei = oldInternalFaceIndices_[i];

            // Face normal pointing outward from subset
            vector Sf = faceAreasAll[facei];
            scalar magSf = mag(Sf);
            vector n = Sf / (magSf + SMALL);

            // Interpolate gradient to face
            vector gradInside = gradField[faceCellsInside_[i]];
            vector gradOutside = gradField[faceCellsOutside_[i]];
            scalar w = faceWeights_[i];
            vector gradFace = w * gradInside + (1.0 - w) * gradOutside;

            // Normal gradient = grad(field) . n
            normalGrad[i] = gradFace & n;
        }
    }

    return tnormalGrad;
}


Foam::tmp<Foam::vectorField>
Foam::functionObjects::resimExtract::computeNormalGradientVector
(
    const volVectorField& field
) const
{
    // Option A (mode-3.5): per-component normal gradient at oldInternalFaces.
    // For vector field U = (Ux, Uy, Uz), compute at each extraction face
    // the vector whose i-th component is grad(U_i) . n.
    //
    // Implementation: delegate to three calls of the proven scalar
    // computeNormalGradient(), one per Cartesian component. This reuses
    // the existing parallel-safe PstreamBuffers code path. Three MPI rounds
    // instead of one but each is cheap (scalarField, not tensorField), and
    // the cost is dwarfed by the solver work each timestep.

    // Internal-face FD using OpenFOAM-cached delta coefficients.
    // With the expanded-buffer manual decomposition (cellDecomposition file
    // includes a 15mm buffer outside the original extraction box), all of
    // the extraction-cut surface's oldInternalFaces become INTERNAL faces
    // on the c1 ranks and the exchange below is a no-op.
    auto tnormalGrad = tmp<vectorField>::New(faceCellsInside_.size(), Zero);
    vectorField& normalGrad = tnormalGrad.ref();

    const vectorField& Uinternal = field.primitiveField();
    const labelList& owner = mesh_.faceOwner();
    const labelList& neighbour = mesh_.faceNeighbour();
    const scalarField& deltaCoeffs =
        mesh_.deltaCoeffs().primitiveField();
    const label nInternalFaces = mesh_.nInternalFaces();

    // Remote cell values for extraction faces lying ON a processor
    // boundary (local owner inside the box, outside cell remote; the
    // filter in initializeSubset keeps such faces on the inside rank
    // only).  Without this the loop below silently wrote Zero at such
    // faces — a real data hole whenever the decomposition cuts the
    // extraction surface (measured 0.046 max on the 3-rank tutorial
    // cut; arbitrary decompositions are not buffer-expanded).  Same
    // exchange pattern as interpolateToFaces().
    Map<vector> patchFaceToValue;
    if (Pstream::parRun() && hasProcessorBoundaryFaces_)
    {
        const polyBoundaryMesh& pbm = mesh_.boundaryMesh();
        PstreamBuffers pBufs(Pstream::commsTypes::nonBlocking);

        forAll(pbm, patchi)
        {
            const polyPatch& pp = pbm[patchi];
            if (isA_procNonCyclic(pp))
            {
                const processorPolyPatch& procPatch =
                    refCast<const processorPolyPatch>(pp);
                vectorField localValues(pp.size());
                forAll(pp, i)
                {
                    localValues[i] = Uinternal[owner[pp.start() + i]];
                }
                UOPstream toNbr(procPatch.neighbProcNo(), pBufs);
                toNbr << localValues;
            }
        }

        pBufs.finishedSends();

        forAll(pbm, patchi)
        {
            const polyPatch& pp = pbm[patchi];
            if (isA_procNonCyclic(pp))
            {
                const processorPolyPatch& procPatch =
                    refCast<const processorPolyPatch>(pp);
                vectorField receivedValues(pp.size());
                UIPstream fromNbr(procPatch.neighbProcNo(), pBufs);
                fromNbr >> receivedValues;
                forAll(receivedValues, i)
                {
                    patchFaceToValue.insert
                    (
                        pp.start() + i, receivedValues[i]
                    );
                }
            }
        }
    }

    forAll(normalGrad, i)
    {
        label facei = oldInternalFaceIndices_[i];
        if (facei < nInternalFaces)
        {
            label own = owner[facei];
            label nei = neighbour[facei];
            // Bake OUTWARD-from-subset sign at extraction time (2026-06-19):
            // (U[nei]-U[own])*deltaCoeffs is the owner->neighbour gradient.
            // The BC needs d/dn with n = subset OUTWARD normal (interior->
            // exterior). owner->neighbour is outward iff the inside cell IS
            // the owner; flip when the inside cell is the neighbour. This
            // makes the written gradU BC-ready (no apply_orientation needed).
            const scalar sgn =
                (faceCellsInside_[i] == own) ? scalar(1) : scalar(-1);
            normalGrad[i] =
                sgn * (Uinternal[nei] - Uinternal[own]) * deltaCoeffs[facei];
        }
        else
        {
            // Processor-boundary extraction face: 2-point FD across the
            // processor patch.  The local owner is the inside cell, so
            // remote - local is the inside->outside difference — already
            // the subset OUTWARD direction of the baked sign convention
            // (the serial value is (U_outside - U_inside)*deltaCoeffs in
            // both face orientations).
            auto iter = patchFaceToValue.find(facei);
            if (iter.good())
            {
                const label patchi = mesh_.boundaryMesh().whichPatch(facei);
                const label pfi =
                    facei - mesh_.boundaryMesh()[patchi].start();
                normalGrad[i] =
                    (iter.val() - Uinternal[owner[facei]])
                  * mesh_.deltaCoeffs().boundaryField()[patchi][pfi];
            }
            // else: not a processor face — cannot occur for extraction
            // faces; leave Zero
        }
    }
    return tnormalGrad;
}


Foam::tmp<Foam::tensorField>
Foam::functionObjects::resimExtract::computeFullGradientTensor
(
    const volVectorField& field
) const
{
    // Option A (mode-3.5, far-wake): the FULL velocity-gradient tensor at the
    // extraction faces. Unlike computeNormalGradientVector (a 2-point FD of
    // the NORMAL derivative only), this captures all 9 components incl. the
    // tangential and cross terms the viscous/turbulent stress ν_eff(∇U+∇Uᵀ)
    // needs — the residual the c1 result showed as a mild far-wake u'v'
    // overshoot (project_mode3_information_completeness_theory_2026-06-19).
    //
    // Construction: cell-centred Gauss gradient fvc::grad(U) (a volTensorField)
    // interpolated to the oldInternalFaces with the SAME inside/outside face
    // weights as the U/p face extraction (interpolateToFaces), so the tensor
    // is sampled consistently with the value it accompanies. No outward-sign
    // baking: ∇U is a true tensor; the BC forms d/dn = (fullGradU & n) with its
    // OWN outward normal, so orientation lives at the consumer, not here.
    const volTensorField gradField(fvc::grad(field));
    return interpolateToFaces(gradField);
}


void Foam::functionObjects::resimExtract::writeBoundaryData()
{
    const word timeName = mesh_.time().timeName();

    // Track this timestep (exact string name) - only on master to avoid duplicates
    if (Pstream::master())
    {
        extractedTimesteps_.append(timeName);
    }

    // Create output directory only on master
    fileName boundaryTimeDir =
        outputDir_ / "constant" / "boundaryData" / "oldInternalFaces" / timeName;

    if (Pstream::master())
    {
        mkDir(boundaryTimeDir);
    }

    // Barrier to ensure directory exists before writing
    if (Pstream::parRun())
    {
        UPstream::barrier(UPstream::worldComm);
    }

    DebugInfo
        << type() << " " << name() << ": Writing boundary data to "
        << boundaryTimeDir << endl;

    for (const word& fieldName : fieldNames_)
    {
        // Try scalar field
        const auto* sfPtr = mesh_.findObject<volScalarField>(fieldName);
        if (sfPtr)
        {
            tmp<scalarField> tfaceValues = interpolateToFaces(*sfPtr);

            // Gather to master and write (canonical store order)
            if (Pstream::parRun())
            {
                tmp<scalarField> tgathered = gatherFieldToMaster(tfaceValues());
                if (Pstream::master())
                {
                    writeField
                    (
                        boundaryTimeDir, fieldName,
                        reorderByPermutation
                        (
                            tgathered(), oldFaceSortPermutation_
                        )()
                    );
                }
            }
            else
            {
                writeField(boundaryTimeDir, fieldName, tfaceValues());
            }
            continue;
        }

        // Try vector field
        const auto* vfPtr = mesh_.findObject<volVectorField>(fieldName);
        if (vfPtr)
        {
            tmp<vectorField> tfaceValues = interpolateToFaces(*vfPtr);

            // Gather to master and write (canonical store order)
            if (Pstream::parRun())
            {
                tmp<vectorField> tgathered = gatherFieldToMaster(tfaceValues());
                if (Pstream::master())
                {
                    writeField
                    (
                        boundaryTimeDir, fieldName,
                        reorderByPermutation
                        (
                            tgathered(), oldFaceSortPermutation_
                        )()
                    );
                }
            }
            else
            {
                writeField(boundaryTimeDir, fieldName, tfaceValues());
            }
        }
    }

    // Extract gradients if enabled (for pressure-coupled BC)
    if (extractGradients_)
    {
        for (const word& fieldName : gradientFieldNames_)
        {
            // Only scalar fields supported for gradient extraction
            const auto* sfPtr = mesh_.findObject<volScalarField>(fieldName);
            if (sfPtr)
            {
                tmp<scalarField> tnormalGrad = computeNormalGradient(*sfPtr);

                // Write as "grad<fieldName>" (e.g., "gradp" for pressure)
                word gradFieldName = "grad" + fieldName;

                // Gather to master and write (canonical store order)
                if (Pstream::parRun())
                {
                    tmp<scalarField> tgathered = gatherFieldToMaster(tnormalGrad());
                    if (Pstream::master())
                    {
                        writeField
                        (
                            boundaryTimeDir, gradFieldName,
                            reorderByPermutation
                            (
                                tgathered(), oldFaceSortPermutation_
                            )()
                        );
                    }
                }
                else
                {
                    writeField(boundaryTimeDir, gradFieldName, tnormalGrad());
                }
            }
            else
            {
                WarningInFunction
                    << "Field '" << fieldName << "' not found for gradient extraction"
                    << endl;
            }
        }
    }

    // Option A (mode-3.5): vector-field per-component normal gradients.
    //
    // Match gradp 1:1 exactly. Instead of gathering the full vectorField
    // result, do 3 separate scalarField gathers — one per Cartesian
    // component. Each is structurally identical to gradp's gather. On
    // master, assemble into a single vectorField for the final write.
    if (extractVectorGradients_)
    {
        for (const word& fieldName : vectorGradientFieldNames_)
        {
            const auto* vfPtr = mesh_.findObject<volVectorField>(fieldName);
            if (vfPtr)
            {
                tmp<vectorField> tnormalGrad =
                    computeNormalGradientVector(*vfPtr);

                word gradFieldName = "grad" + fieldName;

                // SINGLE-FILE GATHER (2026-06-19): produce ONE global file
                // per timestep in canonical (points-file) order, BC-ready,
                // no per-rank files / no concat post-processing. The earlier
                // per-rank path existed to dodge a vector gatherFieldToMaster
                // hang; we sidestep that by doing THREE proven SCALAR gathers
                // (one per Cartesian component, each identical to gradp's
                // gather) and assembling the vectorField on master.
                if (Pstream::parRun())
                {
                    const vectorField& ng = tnormalGrad();
                    scalarField cx(ng.size()), cy(ng.size()), cz(ng.size());
                    forAll(ng, i)
                    {
                        cx[i] = ng[i].x();
                        cy[i] = ng[i].y();
                        cz[i] = ng[i].z();
                    }
                    tmp<scalarField> tgx = gatherFieldToMaster(cx);
                    tmp<scalarField> tgy = gatherFieldToMaster(cy);
                    tmp<scalarField> tgz = gatherFieldToMaster(cz);
                    if (Pstream::master())
                    {
                        const scalarField& gx = tgx();
                        const scalarField& gy = tgy();
                        const scalarField& gz = tgz();
                        vectorField gathered(gx.size());
                        forAll(gathered, i)
                        {
                            gathered[i] = vector(gx[i], gy[i], gz[i]);
                        }
                        writeField
                        (
                            boundaryTimeDir, gradFieldName,
                            reorderByPermutation
                            (
                                gathered, oldFaceSortPermutation_
                            )()
                        );
                    }
                }
                else
                {
                    writeField(boundaryTimeDir, gradFieldName, tnormalGrad());
                }
            }
            else
            {
                WarningInFunction
                    << "Vector field '" << fieldName
                    << "' not found for vector gradient extraction"
                    << endl;
            }
        }
    }

    // Option A (mode-3.5, far-wake): FULL velocity-gradient tensor.
    //
    // Writes "fullGrad<fieldName>" (tensor, 9 comp) per timestep, in canonical
    // (points-file) order, BC-ready — no per-rank files, no concat. Like the
    // vector path we sidestep any vector/tensor gatherFieldToMaster hang by
    // gathering the 9 tensor COMPONENTS as separate proven SCALAR gathers (each
    // identical to gradp's) and assembling the tensorField on master. Every
    // rank participates in every gather (collective safety) regardless of local
    // face count. Independent of the vector block: both may be enabled.
    if (extractFullGradientTensor_)
    {
        for (const word& fieldName : fullGradientTensorFieldNames_)
        {
            const auto* vfPtr = mesh_.findObject<volVectorField>(fieldName);
            if (vfPtr)
            {
                tmp<tensorField> tgradT = computeFullGradientTensor(*vfPtr);

                word gradFieldName = "fullGrad" + fieldName;

                if (Pstream::parRun())
                {
                    const tensorField& tg = tgradT();

                    // 9 scalar gathers, one per tensor component. Store the
                    // master-side results; non-master returns empty (fine).
                    List<scalarField> gComps(tensor::nComponents);
                    for
                    (
                        direction cmpt = 0;
                        cmpt < tensor::nComponents;
                        ++cmpt
                    )
                    {
                        scalarField c(tg.size());
                        forAll(tg, i)
                        {
                            c[i] = tg[i].component(cmpt);
                        }
                        tmp<scalarField> tgc = gatherFieldToMaster(c);
                        if (Pstream::master())
                        {
                            gComps[cmpt] = tgc();
                        }
                    }

                    if (Pstream::master())
                    {
                        const label n = gComps[0].size();
                        tensorField gathered(n);
                        forAll(gathered, i)
                        {
                            for
                            (
                                direction cmpt = 0;
                                cmpt < tensor::nComponents;
                                ++cmpt
                            )
                            {
                                gathered[i].component(cmpt) = gComps[cmpt][i];
                            }
                        }
                        writeField
                        (
                            boundaryTimeDir, gradFieldName,
                            reorderByPermutation
                            (
                                gathered, oldFaceSortPermutation_
                            )()
                        );
                    }
                }
                else
                {
                    writeField(boundaryTimeDir, gradFieldName, tgradT());
                }
            }
            else
            {
                WarningInFunction
                    << "Vector field '" << fieldName
                    << "' not found for full gradient tensor extraction"
                    << endl;
            }
        }
    }
}


void Foam::functionObjects::resimExtract::writeGhostCellData()
{
    if (!extractGhostCells_)
    {
        return;
    }


    // Note: do NOT return early when uniqueGhostCells_.empty() in parallel,
    // because gatherFieldToMaster() uses collective MPI operations that all
    // processes must participate in, even those with 0 local ghost cells.

    const word timeName = mesh_.time().timeName();

    // Create ghost cell output directory
    fileName ghostTimeDir =
        outputDir_ / "constant" / "boundaryData" / "ghostCells" / timeName;

    if (Pstream::master())
    {
        mkDir(ghostTimeDir);
    }

    if (Pstream::parRun())
    {
        UPstream::barrier(UPstream::worldComm);
    }

    // Write ghost cell centres once
    if (!ghostCellsWritten_)
    {
        vectorField centres(uniqueGhostCells_.size());
        {
            const vectorField& cc = mesh_.cellCentres();
            const label nGC = uniqueGhostCells_.size();
            // bit-safe threading: pure per-element copy
            #pragma omp parallel for schedule(static)
            for (label i = 0; i < nGC; i++)
            {
                centres[i] = cc[uniqueGhostCells_[i]];
            }
        }

        // Gather to master and write (reorder to globally-sorted order)
        if (Pstream::parRun())
        {
            tmp<vectorField> tgathered = gatherFieldToMaster(centres);
            if (Pstream::master())
            {
                fileName ghostDir =
                    outputDir_ / "constant" / "boundaryData" / "ghostCells";
                vectorField sorted(tgathered().size());
                forAll(ghostSortPermutation_, i)
                {
                    sorted[i] = tgathered()[ghostSortPermutation_[i]];
                }
                writeField(ghostDir, "cellCentres", sorted);

                // Write source mesh ghost cell indices for per-iteration
                // extraction by the solver.  sortedSourceGhostCells_ holds
                // the gathered source-mesh indices in the same canonical
                // order as the gathered frames, so this file is identical
                // to the one a serial extraction writes.
                {
                    OFstream os(ghostDir / "sourceGhostCells");
                    writeFoamFileHeader(os, "labelList", "sourceGhostCells");
                    os  << "// Source mesh cell indices in ghost data order"
                        << nl;
                    os  << sortedSourceGhostCells_;
                }
            }
        }
        else
        {
            fileName ghostDir =
                outputDir_ / "constant" / "boundaryData" / "ghostCells";
            writeField(ghostDir, "cellCentres", centres);

            // Write source mesh ghost cell indices for per-iteration
            // extraction by the solver.  In serial, uniqueGhostCells_ is
            // already sorted and matches the ghost data ordering.
            {
                OFstream os(ghostDir / "sourceGhostCells");
                writeFoamFileHeader(os, "labelList", "sourceGhostCells");
                os  << "// Source mesh cell indices in ghost data order"
                    << nl;
                os  << uniqueGhostCells_;
            }
        }

        ghostCellsWritten_ = true;

        // Report the true global band size: uniqueGhostCells_ is the local
        // count only (on the master it can even be 0 in parallel).  All
        // ranks execute this block, so the reduction is collective-safe.
        label nGhostGlobal = uniqueGhostCells_.size();
        reduce(nGhostGlobal, sumOp<label>());

        Info<< type() << " " << name()
            << ": Written ghost cell centres ("
            << nGhostGlobal << " cells)" << endl;
    }

    // Write cell-center values for each field at ghost cells.
    // These are the production data: extracted once by the source simulation,
    // transmitted to the datacenter, and used by the subset MUMPS solver.
    for (const word& fieldName : fieldNames_)
    {
        // Try scalar field
        const auto* sfPtr = mesh_.findObject<volScalarField>(fieldName);
        if (sfPtr)
        {
            scalarField values(uniqueGhostCells_.size());
            const label nGC = uniqueGhostCells_.size();
            // bit-safe threading: pure per-element copy
            #pragma omp parallel for schedule(static)
            for (label i = 0; i < nGC; i++)
            {
                values[i] = (*sfPtr)[uniqueGhostCells_[i]];
            }

            if (Pstream::parRun())
            {
                tmp<scalarField> tgathered = gatherFieldToMaster(values);
                if (Pstream::master())
                {
                    scalarField sorted(tgathered().size());
                    forAll(ghostSortPermutation_, i)
                    {
                        sorted[i] = tgathered()[ghostSortPermutation_[i]];
                    }
                    writeField(ghostTimeDir, fieldName, sorted);
                }
            }
            else
            {
                writeField(ghostTimeDir, fieldName, values);
            }
            continue;
        }

        // Try vector field
        const auto* vfPtr = mesh_.findObject<volVectorField>(fieldName);
        if (vfPtr)
        {
            vectorField values(uniqueGhostCells_.size());
            const label nGC = uniqueGhostCells_.size();
            // bit-safe threading: pure per-element copy
            #pragma omp parallel for schedule(static)
            for (label i = 0; i < nGC; i++)
            {
                values[i] = (*vfPtr)[uniqueGhostCells_[i]];
            }

            if (Pstream::parRun())
            {
                tmp<vectorField> tgathered = gatherFieldToMaster(values);
                if (Pstream::master())
                {
                    vectorField sorted(tgathered().size());
                    forAll(ghostSortPermutation_, i)
                    {
                        sorted[i] = tgathered()[ghostSortPermutation_[i]];
                    }
                    writeField(ghostTimeDir, fieldName, sorted);
                }
            }
            else
            {
                writeField(ghostTimeDir, fieldName, values);
            }
        }
    }

    // Write phi at ghost-interior faces
    if (ghostInteriorFaceIndices_.size() > 0 || Pstream::parRun())
    {
        fileName ghostDir =
            outputDir_ / "constant" / "boundaryData" / "ghostCells";

        // Write ghost-interior face centres once (first time this code
        // runs).  The once-only decision must be COLLECTIVE: only the
        // master consults the filesystem and the verdict is broadcast, so
        // every rank takes the same branch.  A per-rank isFile() here can
        // diverge under NFS attribute caching and split the ranks around
        // the collective gathers below — a latent deadlock.
        bool writeFaceGeometry = false;
        if (Pstream::master())
        {
            writeFaceGeometry =
                !isFile(ghostDir / "ghostInteriorFaceCentres");
        }
        Pstream::broadcast(writeFaceGeometry);

        if (writeFaceGeometry)
        {
            vectorField faceCentres(ghostInteriorFaceIndices_.size());
            vectorField faceSf(ghostInteriorFaceIndices_.size());
            forAll(ghostInteriorFaceIndices_, i)
            {
                faceCentres[i] =
                    mesh_.faceCentres()[ghostInteriorFaceIndices_[i]];
                faceSf[i] =
                    mesh_.faceAreas()[ghostInteriorFaceIndices_[i]];
            }

            if (Pstream::parRun())
            {
                tmp<vectorField> tgatheredCentres =
                    gatherFieldToMaster(faceCentres);
                tmp<vectorField> tgatheredSf =
                    gatherFieldToMaster(faceSf);
                if (Pstream::master())
                {
                    // Reorder from rank-concatenation order to canonical
                    // source-face order (decomposition-invariant, equal to
                    // the serial write order).  The SAME permutation orders
                    // every phi frame below, so centres/Sf/phi pairing is
                    // preserved by construction.
                    vectorField sortedCentres(tgatheredCentres().size());
                    vectorField sortedSf(tgatheredSf().size());
                    forAll(ghostFaceSortPermutation_, i)
                    {
                        sortedCentres[i] =
                            tgatheredCentres()[ghostFaceSortPermutation_[i]];
                        sortedSf[i] =
                            tgatheredSf()[ghostFaceSortPermutation_[i]];
                    }
                    writeField(
                        ghostDir, "ghostInteriorFaceCentres",
                        sortedCentres
                    );
                    writeField(
                        ghostDir, "ghostInteriorFaceSf",
                        sortedSf
                    );
                }
            }
            else
            {
                writeField(ghostDir, "ghostInteriorFaceCentres", faceCentres);
                writeField(ghostDir, "ghostInteriorFaceSf", faceSf);
            }

            // Report the true global face count: the local size is
            // meaningless on the master in parallel (it can even be 0).
            // Every rank reaches this point (collective decision above),
            // so the reduction is collective-safe.
            label nGIFacesGlobal = ghostInteriorFaceIndices_.size();
            reduce(nGIFacesGlobal, sumOp<label>());

            Info<< type() << " " << name()
                << ": Written ghost-interior face centres and Sf ("
                << nGIFacesGlobal << " faces)" << endl;
        }

        // Extract phi at ghost-interior faces
        const auto* phiPtr = mesh_.findObject<surfaceScalarField>("phi");
        if (phiPtr)
        {
            scalarField phiValues(ghostInteriorFaceIndices_.size());
            const label nIntFaces = mesh_.nInternalFaces();
            forAll(ghostInteriorFaceIndices_, i)
            {
                const label facei = ghostInteriorFaceIndices_[i];
                if (facei < nIntFaces)
                {
                    phiValues[i] = (*phiPtr)[facei];
                }
                else
                {
                    // Recovered processor-boundary interface face
                    // (parallel only; contributed by the
                    // orientation-preserving side, so the flux sign
                    // matches the serial value)
                    const label patchi =
                        mesh_.boundaryMesh().whichPatch(facei);
                    const label pfi =
                        facei - mesh_.boundaryMesh()[patchi].start();
                    phiValues[i] = phiPtr->boundaryField()[patchi][pfi];
                }
            }

            if (Pstream::parRun())
            {
                tmp<scalarField> tgathered =
                    gatherFieldToMaster(phiValues);
                if (Pstream::master())
                {
                    // Same canonical reordering as the face geometry above
                    scalarField sorted(tgathered().size());
                    forAll(ghostFaceSortPermutation_, i)
                    {
                        sorted[i] = tgathered()[ghostFaceSortPermutation_[i]];
                    }
                    writeField(ghostTimeDir, "phi", sorted);
                }
            }
            else
            {
                writeField(ghostTimeDir, "phi", phiValues);
            }
        }
    }
}


void Foam::functionObjects::resimExtract::writeWallDistData()
{
    // FROZEN WALL-DISTANCE store (strict-0 remedy for wall-distance
    // shadowing): dump the SOURCE mesh wallDist y at every window cell
    // (ROI + ghost band) ONCE per store.  A window replay's own meshWave
    // cannot see walls OUTSIDE the window; band cells shadowed by such
    // walls get a different y, and SST-family F1/F2(y) leaks the
    // difference into the shared interior-band face diffusivities.  The
    // replay member loads these files (PIMPLE flag sourceWallDist) and
    // overwrites its wallDist y before the turbulence model's first use.
    //
    // y is taken from wallDist::New(mesh_) - the SAME MeshObject the
    // source solver's turbulence model uses (already computed; on a
    // solver without wall distance this constructs it once).  On a static
    // mesh y is never recomputed, so the once-only dump is exact for the
    // whole store; on a moving mesh it is a start-of-extraction snapshot.

    if (wallDistWritten_)
    {
        return;
    }

    fileName ghostDir =
        outputDir_ / "constant" / "boundaryData" / "ghostCells";

    // Once-only decision must be COLLECTIVE (same NFS-divergence trap as
    // the ghostInteriorFaceCentres gate): only the master consults the
    // filesystem, the verdict is broadcast.
    bool needWrite = false;
    if (Pstream::master())
    {
        needWrite = !isFile(ghostDir / "yWall");
    }
    Pstream::broadcast(needWrite);

    if (!needWrite)
    {
        wallDistWritten_ = true;
        return;
    }

    // Wall-distance availability guard: algebraic-LES sources (e.g. the
    // sqc sigma case) carry NO fvSchemes wallDist { method ...; } entry
    // and never construct wallDist - calling wallDist::New there is a
    // FATAL IO error ('method' not found). Such sources do not need the
    // frozen-y store either (no y in the closure), so skip with a note.
    {
        const bool haveWallDist =
            mesh_.thisDb().foundObject<wallDist>(wallDist::typeName)
         || static_cast<const fvSchemes&>(mesh_).subOrEmptyDict("wallDist")
                .found("method");

        if (!haveWallDist)
        {
            Info<< type() << " " << name()
                << ": extractWallDist skipped - no fvSchemes wallDist "
                << "method and no wallDist in the registry "
                << "(algebraic-LES source: frozen y not needed)" << endl;
            wallDistWritten_ = true;
            return;
        }
    }

    // The ROI cell list lives in the fvMeshSubset, which the AMI guard in
    // initializeSubset() skips on parallel runs with empty initialFields.
    // Strict-0 dumps run serial (where the subset always exists); in the
    // guarded parallel configuration skip the store with a warning rather
    // than disturb the AMI lazy state.
    if (!meshSubsetPtr_)
    {
        WarningInFunction
            << "extractWallDist: no fvMeshSubset available (parallel run "
            << "with empty initialFields - AMI guard); skipping the "
            << "frozen wall-distance store.  Strict-0 dumps run serial."
            << endl;
        wallDistWritten_ = true;
        return;
    }

    const volScalarField& y = wallDist::New(mesh_).y();

    // Local window cells: ROI (subset cellMap) + ghost band.  Disjoint by
    // construction (ghost cells lie outside the extraction region).
    const labelList& roiCells = meshSubsetPtr_->cellMap();

    labelList windowCells(roiCells.size() + uniqueGhostCells_.size());
    {
        label n = 0;
        forAll(roiCells, i)
        {
            windowCells[n++] = roiCells[i];
        }
        forAll(uniqueGhostCells_, i)
        {
            windowCells[n++] = uniqueGhostCells_[i];
        }
    }

    scalarField yValues(windowCells.size());
    forAll(windowCells, i)
    {
        yValues[i] = y[windowCells[i]];
    }

    // Translate to source-mesh (undecomposed) labels in parallel
    if (Pstream::parRun())
    {
        labelIOList cellProcAddr
        (
            IOobject
            (
                "cellProcAddressing",
                mesh_.facesInstance(),
                polyMesh::meshSubDir,
                mesh_,
                IOobject::MUST_READ,
                IOobject::NO_WRITE
            )
        );

        forAll(windowCells, i)
        {
            windowCells[i] = cellProcAddr[windowCells[i]];
        }
    }

    // Gather to master (rank-concatenation order), then sort by source
    // cell label: canonical, decomposition-invariant store order.
    // NOTE (parallel): the y VALUES themselves are the decomposed-mesh
    // meshWave result; serial-vs-decomposed meshWave identity is not
    // guaranteed at the ULP level.  Strict-0 dumps run serial.
    const labelField windowCellsField(windowCells);
    tmp<Field<label>> tallCells = gatherFieldToMaster(windowCellsField);
    tmp<scalarField> tallValues = gatherFieldToMaster(yValues);

    if (Pstream::master())
    {
        const Field<label>& allCells = tallCells();
        const scalarField& allValues = tallValues();

        const labelList order(sortedOrder(allCells));

        labelList sortedCells(order.size());
        scalarField sortedValues(order.size());
        forAll(order, i)
        {
            sortedCells[i] = allCells[order[i]];
            sortedValues[i] = allValues[order[i]];
        }

        mkDir(ghostDir);

        // Source cell labels (sorted ascending; NO comment line - the
        // binary reader must see the size token right after the header)
        {
            OFstream os
            (
                ghostDir / "yWallCells",
                IOstreamOption(writeFormat_)
            );
            writeFoamFileHeader(os, "labelList", "yWallCells", writeFormat_);
            os << sortedCells;
        }

        // Wall-distance values in the same order
        writeField(ghostDir, "yWall", sortedValues);

        Info<< type() << " " << name()
            << ": Written frozen wall-distance store ("
            << sortedCells.size() << " window cells: yWall "
            << fileSize(ghostDir / "yWall") << " B + yWallCells "
            << fileSize(ghostDir / "yWallCells") << " B)" << endl;
    }

    wallDistWritten_ = true;
}


void Foam::functionObjects::resimExtract::updateMetadataTimesteps()
{
    // Append timestep list to the metadata file
    fileName metadataPath = outputDir_ / "constant" / "boundaryData"
        / "oldInternalFaces" / "extractionMetadata";

    // Append to existing file
    OFstream os(metadataPath, IOstreamOption(), IOstreamOption::APPEND);

    os << nl << "// Extracted timesteps (precise directory names)" << nl;
    os << "timesteps" << nl << "(" << nl;
    for (const word& ts : extractedTimesteps_)
    {
        os << "    " << ts << nl;
    }
    os << ");" << nl;

    Info<< type() << " " << name() << ": Written " << extractedTimesteps_.size()
        << " timesteps to metadata" << endl;
}


template<class Type>
Foam::tmp<Foam::Field<Type>>
Foam::functionObjects::resimExtract::interpolateToFaces
(
    const GeometricField<Type, fvPatchField, volMesh>& vf
) const
{
    auto tfaceValues = tmp<Field<Type>>::New(faceCellsInside_.size());
    Field<Type>& faceValues = tfaceValues.ref();

    // For parallel runs with processor boundary faces, we need to exchange
    // field values for remote cells
    Field<Type> remoteValues;

    if (Pstream::parRun() && hasProcessorBoundaryFaces_)
    {
        // Exchange field values across processor boundaries
        const polyBoundaryMesh& pbm = mesh_.boundaryMesh();

        PstreamBuffers pBufs(Pstream::commsTypes::nonBlocking);

        // Send our cell values to neighbours
        forAll(pbm, patchi)
        {
            const polyPatch& pp = pbm[patchi];

            if (isA_procNonCyclic(pp))
            {
                const processorPolyPatch& procPatch =
                    refCast<const processorPolyPatch>(pp);

                // Send field values for cells adjacent to this patch
                Field<Type> localValues(pp.size());
                forAll(pp, i)
                {
                    label owner = mesh_.faceOwner()[pp.start() + i];
                    localValues[i] = vf[owner];
                }

                UOPstream toNbr(procPatch.neighbProcNo(), pBufs);
                toNbr << localValues;
            }
        }

        pBufs.finishedSends();

        // Build map of patch face index to received value
        Map<Type> patchFaceToValue;

        forAll(pbm, patchi)
        {
            const polyPatch& pp = pbm[patchi];

            if (isA_procNonCyclic(pp))
            {
                const processorPolyPatch& procPatch =
                    refCast<const processorPolyPatch>(pp);

                Field<Type> receivedValues(pp.size());
                UIPstream fromNbr(procPatch.neighbProcNo(), pBufs);
                fromNbr >> receivedValues;

                // Store received values indexed by processor + patch face
                forAll(receivedValues, i)
                {
                    label facei = pp.start() + i;
                    patchFaceToValue.insert(facei, receivedValues[i]);
                }
            }
        }

        // Now interpolate, using remote values where needed
        forAll(faceValues, facei)
        {
            const Type& valueInside = vf[faceCellsInside_[facei]];
            const scalar w = faceWeights_[facei];

            // Check if outside cell is remote
            label origFaceIdx = oldInternalFaceIndices_[facei];
            auto iter = patchFaceToValue.find(origFaceIdx);

            if (iter.good())
            {
                // Remote cell - use exchanged value
                const Type& valueOutside = iter.val();
                faceValues[facei] = w * valueInside + (1.0 - w) * valueOutside;
            }
            else
            {
                // Local cell
                const Type& valueOutside = vf[faceCellsOutside_[facei]];
                faceValues[facei] = w * valueInside + (1.0 - w) * valueOutside;
            }
        }
    }
    else
    {
        // Serial or no processor boundary faces - simple case
        forAll(faceValues, facei)
        {
            const Type& valueInside = vf[faceCellsInside_[facei]];
            const Type& valueOutside = vf[faceCellsOutside_[facei]];
            const scalar w = faceWeights_[facei];

            faceValues[facei] = w * valueInside + (1.0 - w) * valueOutside;
        }
    }

    return tfaceValues;
}


template<class Type>
Foam::tmp<Foam::Field<Type>>
Foam::functionObjects::resimExtract::gatherFieldToMaster
(
    const Field<Type>& localField
) const
{
    if (!Pstream::parRun())
    {
        return tmp<Field<Type>>::New(localField);
    }

    // Canonical scale-safe gather (rank-ordered concatenation on master),
    // replacing the hand-rolled gatherList of nested List<Field> which
    // failed at MPICH-96 scale (resimFoam fix 2026-07-05).
    const globalIndex gi(localField.size());

    List<Type> allData;
    gi.gather(localField, allData);

    if (Pstream::master())
    {
        return tmp<Field<Type>>::New(std::move(allData));
    }

    // Non-master processors return empty field
    return tmp<Field<Type>>::New();
}


template<class Type>
void Foam::functionObjects::resimExtract::writeField
(
    const fileName& dir,
    const word& fieldName,
    const Field<Type>& field
) const
{
#ifdef FOAM_USE_SODIUM
    // Encryption: encrypt raw binary data
    if (useEncryption_)
    {
        if constexpr (std::is_same_v<Type, scalar> || std::is_same_v<Type, vector>)
        {
            // Serialize field to binary buffer
            std::vector<uint8_t> buffer;

            // Write a simple binary format: size + raw data
            label fieldSize = field.size();
            buffer.resize(sizeof(label) + fieldSize * sizeof(Type));

            std::memcpy(buffer.data(), &fieldSize, sizeof(label));
            std::memcpy(buffer.data() + sizeof(label), field.cdata(), fieldSize * sizeof(Type));

            std::vector<uint8_t> publicKey = sodiumCrypto::fromBase64(publicKeyBase64_);

            // Write encrypted file with .enc extension
            fileName outPath = dir / (fieldName + "." + sodiumCrypto::fileExtension);
            sodiumCrypto::encryptToFile(outPath, buffer, publicKey);
            return;
        }
    }
#endif

    // Standard OpenFOAM format
    OFstream os
    (
        dir / fieldName,
        IOstreamOption(writeFormat_, writeCompression_, IOstreamOption::currentVersion)
    );

    const word formatStr =
        (writeFormat_ == IOstreamOption::BINARY) ? "binary" : "ascii";

    os  << "FoamFile" << nl
        << "{" << nl
        << "    version     2.0;" << nl
        << "    format      " << formatStr << ";" << nl
        << "    class       " << Field<Type>::typeName << ";" << nl
        << "    object      " << fieldName << ";" << nl
        << "}" << nl << nl;

    // Write field data (format is determined by stream setting)
    os << field;
}


// * * * * * * * * * * * * * * * * Destructor  * * * * * * * * * * * * * * * //

Foam::functionObjects::resimExtract::~resimExtract()
{
    // Write final metadata with timestep list when the function object is destroyed
    if (meshWritten_ && !extractedTimesteps_.empty())
    {
        updateMetadataTimesteps();
    }
}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::functionObjects::resimExtract::resimExtract
(
    const word& name,
    const Time& runTime,
    const dictionary& dict
)
:
    fvMeshFunctionObject(name, runTime, dict),
    region_(),
    outputDir_(),
    fieldNames_(),
    initialFieldNames_(),
    extractGradients_(false),
    gradientFieldNames_(),
    extractVectorGradients_(false),
    vectorGradientFieldNames_(),
    extractFullGradientTensor_(false),
    fullGradientTensorFieldNames_(),
    writeFormat_(IOstreamOption::ASCII),
    writeCompression_(IOstreamOption::UNCOMPRESSED),
    useEncryption_(false),
    publicKeyBase64_(),
    meshSubsetPtr_(),
    subsetInitialized_(false),
    meshWritten_(false),
    oldInternalFaceIndices_(),
    faceCellsInside_(),
    faceCellsOutside_(),
    faceWeights_(),
    faceCentres_(),
    extractedTimesteps_(),
    globalFaceIndexPtr_(),
    nGlobalFaces_(0),
    outsideCellMapPtr_(),
    remoteFaceIndices_(),
    remoteCellIndices_(),
    remoteCellProcs_(),
    hasProcessorBoundaryFaces_(false),
    timestepCount_(0),
    extractGhostCells_(false),
    nGhostLayers_(1),
    extractWallDist_(false),
    uniqueGhostCells_(),
    ghostCellsWritten_(false),
    wallDistWritten_(false)
{
    read(dict);
}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

bool Foam::functionObjects::resimExtract::read(const dictionary& dict)
{
    fvMeshFunctionObject::read(dict);

    // Read extraction region (box or cylinder)
    if (dict.found("box"))
    {
        region_.type = extractionRegion::BOX;
        Tuple2<point, point> boxDef = dict.get<Tuple2<point, point>>("box");
        region_.p1 = boxDef.first();
        region_.p2 = boxDef.second();
    }
    else if (dict.found("cylinder"))
    {
        region_.type = extractionRegion::CYLINDER;
        ITstream& is = dict.lookup("cylinder");
        is.readBegin("cylinder");
        point p1(is);
        point p2(is);
        scalar r(readScalar(is));
        is.readEnd("cylinder");
        region_.p1 = p1;
        region_.p2 = p2;
        region_.radius = r;
    }
    else
    {
        FatalIOErrorInFunction(dict)
            << "Must specify 'box' or 'cylinder' extraction region"
            << exit(FatalIOError);
    }
    region_.init();

    // Enforce pRefPoint at center of extraction region in source simulation
    // This must be done early (in read()) before the pressure solver uses fvSolution
    {
        point pRefPoint = region_.centre();

        // Get non-const reference to the solution dictionary
        // The fvMesh stores fvSolution internally, we access it through solutionDict()
        // and cast away const (safe because we're modifying in-memory only)
        dictionary& solnDict = const_cast<dictionary&>(mesh_.solutionDict());

        // Try PIMPLE first, then SIMPLE
        wordList solverTypes{"PIMPLE", "SIMPLE"};
        bool found = false;

        for (const word& solverType : solverTypes)
        {
            if (solnDict.found(solverType))
            {
                dictionary& solverSubDict = solnDict.subDict(solverType);

                // Check if pRefPoint already exists
                point existingPRefPoint(Zero);
                if (solverSubDict.readIfPresent("pRefPoint", existingPRefPoint))
                {
                    // Warn if existing pRefPoint differs
                    if (mag(existingPRefPoint - pRefPoint) > SMALL)
                    {
                        WarningInFunction
                            << "Overriding existing pRefPoint " << existingPRefPoint
                            << " with extraction box center " << pRefPoint << endl;
                    }
                }

                // Set/override pRefPoint and pRefValue
                solverSubDict.set("pRefPoint", pRefPoint);
                solverSubDict.set("pRefValue", scalar(0));

                Info<< type() << " " << name()
                    << ": ENFORCED pRefPoint = " << pRefPoint
                    << " (center of extraction box) in " << solverType << endl;

                found = true;
                break;
            }
        }

        if (!found)
        {
            WarningInFunction
                << "Could not find PIMPLE or SIMPLE in fvSolution to set pRefPoint" << nl
                << "Pressure reference may be inconsistent between source and reconstruction"
                << endl;
        }
    }

    dict.readEntry("outputDir", outputDir_);
    dict.readEntry("fields", fieldNames_);

    // Read optional initialFields. resimFoam default: EMPTY — re-simulation
    // initial conditions come from source checkpoints. Extracting initial
    // fields requires a live fvMeshSubset, which must never be constructed
    // as a side effect on AMI-bearing meshes (see the guard at setup).
    dict.readIfPresent("initialFields", initialFieldNames_);

    // Read ghost cell extraction option
    extractGhostCells_ = dict.getOrDefault<bool>("extractGhostCells", false);
    nGhostLayers_ = dict.getOrDefault<label>("nGhostLayers", 1);
    if (extractGhostCells_)
    {
        Info<< type() << " " << name()
            << ": Ghost cell extraction enabled, "
            << nGhostLayers_ << " layer(s)" << endl;
    }

    // FROZEN WALL-DISTANCE store (strict-0 remedy for wall-distance
    // shadowing on transported-turbulence sources).  Default: follows
    // extractGhostCells (the store is a band+ROI construct).
    extractWallDist_ =
        dict.getOrDefault<bool>("extractWallDist", extractGhostCells_);
    if (extractWallDist_ && !extractGhostCells_)
    {
        WarningInFunction
            << "extractWallDist requested without extractGhostCells: "
            << "the wall-distance store needs the ghost band machinery; "
            << "disabling" << endl;
        extractWallDist_ = false;
    }
    if (extractWallDist_)
    {
        Info<< type() << " " << name()
            << ": Frozen wall-distance extraction enabled "
            << "(one-time yWall/yWallCells store)" << endl;
    }

    // Read gradient extraction options (for pressure-coupled BC)
    extractGradients_ = dict.getOrDefault<bool>("extractGradients", false);
    if (extractGradients_)
    {
        dict.readEntry("gradientFields", gradientFieldNames_);
        Info<< type() << " " << name()
            << ": Gradient extraction enabled for fields: "
            << gradientFieldNames_ << endl;
    }

    // Option A (mode-3.5): per-component normal gradients of vector fields
    extractVectorGradients_ =
        dict.getOrDefault<bool>("extractVectorGradients", false);
    if (extractVectorGradients_)
    {
        dict.readEntry("vectorGradientFields", vectorGradientFieldNames_);
        Info<< type() << " " << name()
            << ": Vector gradient extraction enabled for fields: "
            << vectorGradientFieldNames_ << endl;
    }

    // Option A (mode-3.5, far-wake): full velocity-gradient tensor extraction.
    // gradientType-style choice: extractVectorGradients (normal-grad vector)
    // vs extractFullGradientTensor (full 9-comp tensor). May co-exist.
    extractFullGradientTensor_ =
        dict.getOrDefault<bool>("extractFullGradientTensor", false);
    if (extractFullGradientTensor_)
    {
        dict.readEntry
        (
            "fullGradientTensorFields",
            fullGradientTensorFieldNames_
        );
        Info<< type() << " " << name()
            << ": FULL gradient TENSOR extraction enabled for fields: "
            << fullGradientTensorFieldNames_
            << " (writes fullGrad<field>, 9-comp tensor)" << endl;
    }

    // Read write format (ascii or binary), default to binary
    const word writeFormatStr = dict.getOrDefault<word>("writeFormat", "binary");
    if (writeFormatStr == "binary")
    {
        writeFormat_ = IOstreamOption::BINARY;
    }
    else if (writeFormatStr == "ascii")
    {
        writeFormat_ = IOstreamOption::ASCII;
    }
    else
    {
        FatalIOErrorInFunction(dict)
            << "Invalid writeFormat '" << writeFormatStr << "'" << nl
            << "Valid options are: ascii, binary" << nl
            << exit(FatalIOError);
    }

    // Read write compression (on/off/true/false/compressed/uncompressed), default to off
    const word writeCompressionStr = dict.getOrDefault<word>("writeCompression", "off");
    if (writeCompressionStr == "on" || writeCompressionStr == "true"
        || writeCompressionStr == "compressed" || writeCompressionStr == "zstd"
        || writeCompressionStr == "gzip")
    {
        writeCompression_ = IOstreamOption::COMPRESSED;
    }
    else if (writeCompressionStr == "off" || writeCompressionStr == "false"
             || writeCompressionStr == "uncompressed")
    {
        writeCompression_ = IOstreamOption::UNCOMPRESSED;
    }
    else
    {
        FatalIOErrorInFunction(dict)
            << "Invalid writeCompression '" << writeCompressionStr << "'" << nl
            << "Valid options are: on, off, compressed, uncompressed" << nl
            << exit(FatalIOError);
    }

    // Make outputDir absolute if relative
    if (!outputDir_.isAbsolute())
    {
        outputDir_ = mesh_.time().globalPath() / outputDir_;
    }

    Info<< type() << " " << name() << ":" << nl
        << "    region:    " << region_.typeName() << " " << region_.p1 << " " << region_.p2;
    if (region_.type == extractionRegion::CYLINDER)
    {
        Info<< " R=" << region_.radius;
    }
    Info<< nl
        << "    outputDir: " << outputDir_ << nl
        << "    fields (boundaryData): " << fieldNames_ << nl
        << "    initialFields:         " << initialFieldNames_ << nl
        << "    writeFormat: " << writeFormatStr;

    Info<< nl;

    Info<< "    writeCompression: " << writeCompressionStr << endl;

    // Read optional encryption settings
    useEncryption_ = dict.getOrDefault<bool>("encrypt", false);
    if (useEncryption_)
    {
#ifdef FOAM_USE_SODIUM
        if (!sodiumCrypto::available())
        {
            FatalIOErrorInFunction(dict)
                << "Encryption requested but libsodium failed to initialize" << nl
                << exit(FatalIOError);
        }

        if (!dict.readIfPresent("publicKey", publicKeyBase64_))
        {
            FatalIOErrorInFunction(dict)
                << "Encryption enabled but 'publicKey' not specified" << nl
                << "Generate a keypair with resimKeygen utility" << nl
                << exit(FatalIOError);
        }

        // Validate the public key
        std::vector<uint8_t> pubKey = sodiumCrypto::fromBase64(publicKeyBase64_);
        if (pubKey.size() != sodiumCrypto::PUBLIC_KEY_SIZE)
        {
            FatalIOErrorInFunction(dict)
                << "Invalid public key size. Expected "
                << sodiumCrypto::PUBLIC_KEY_SIZE << " bytes, got "
                << pubKey.size() << " bytes" << nl
                << "Ensure you're using a valid base64-encoded 32-byte public key" << nl
                << exit(FatalIOError);
        }

        Info<< "    encryption: enabled (sealed box)" << endl;
#else
        FatalIOErrorInFunction(dict)
            << "Encryption requested but library was built without libsodium" << nl
            << "Rebuild with FOAM_USE_SODIUM=1 to enable encryption" << nl
            << exit(FatalIOError);
#endif
    }

    // Resume self-detection: if an extractionMetadata file already exists in
    // the output directory, this is a continuation of a previous extraction.
    // In that case write a mode-3 sample at the current time (= startTime, the
    // IC time) so the new run's first sample lines up with the prior run's
    // cadence and there is no time gap to interpolate across at the resume
    // boundary.
    //
    // For fresh extractions (no existing metadata), this block is skipped and
    // behavior is unchanged: the first mode-3 sample is written by execute()
    // at iter 2 (= startTime + deltaT) per the original design.
    //
    // The `meshWritten_` guard ensures we fire at most once even if read()
    // is invoked again (e.g., via controlDict file-modification re-read).
    const fileName boundaryDir =
        outputDir_ / "constant" / "boundaryData" / "oldInternalFaces";

    // Collective resume decision: only the master consults the filesystem
    // and the verdict is broadcast, so every rank takes the same branch.
    // The branch below runs initializeSubset()/writeSubsetMesh()/
    // writeBoundaryData(), all heavy with collectives — a per-rank
    // isFile() here can diverge under NFS attribute caching and split the
    // ranks around them (latent deadlock, same class as the ghost
    // face-geometry gate fixed in writeGhostCellData()).
    bool resumeDetected = false;
    if (Pstream::master())
    {
        resumeDetected = isFile(boundaryDir / "extractionMetadata");
    }
    Pstream::broadcast(resumeDetected);

    if (resumeDetected && !meshWritten_)
    {
        Info<< type() << " " << name()
            << ": Resume detected — writing initial mode-3 sample at "
            << mesh_.time().timeName()
            << " to close the resume-boundary gap." << endl;
        initializeSubset();
        writeSubsetMesh();    // existing extractionMetadata preserved (see writeSubsetMesh)
        writeBoundaryData();
    }

    return true;
}


bool Foam::functionObjects::resimExtract::execute()
{
    // Ensure subset is initialized
    initializeSubset();

    // Write the subset mesh on the first execute() call (fresh run only —
    // for resume runs, writeSubsetMesh() has already been invoked from read()
    // with `meshWritten_` set to true there).
    if (!meshWritten_)
    {
        writeSubsetMesh();
    }

    // Write initial fields at t_2 (cubic-safe start time)
    // The reconstruction starts at t_2 because cubic interpolation needs
    // t_0 and t_1 as lookback buffer. We call writeInitialFields() only at t_2.
    if (timestepCount_ == 2)
    {
        writeInitialFields();
    }

    // Write boundary data at EVERY timestep (not just write intervals)
    // This is critical - the resim BC needs data at every timestep
    writeBoundaryData();

    // Write ghost cell data alongside boundary data
    if (extractGhostCells_)
    {
        writeGhostCellData();

        // Frozen wall-distance store (once-only; see writeWallDistData)
        if (extractWallDist_)
        {
            writeWallDistData();
        }
    }

    // Increment timestep counter
    ++timestepCount_;

    return true;
}


bool Foam::functionObjects::resimExtract::write()
{
    // All work is done in execute() to ensure every timestep is captured
    // write() is only called at writeInterval, which would skip timesteps
    return true;
}


// Explicit instantiation of template functions
template Foam::tmp<Foam::Field<Foam::scalar>>
Foam::functionObjects::resimExtract::interpolateToFaces<Foam::scalar>
(
    const GeometricField<scalar, fvPatchField, volMesh>&
) const;

template Foam::tmp<Foam::Field<Foam::vector>>
Foam::functionObjects::resimExtract::interpolateToFaces<Foam::vector>
(
    const GeometricField<vector, fvPatchField, volMesh>&
) const;

template Foam::tmp<Foam::Field<Foam::tensor>>
Foam::functionObjects::resimExtract::interpolateToFaces<Foam::tensor>
(
    const GeometricField<tensor, fvPatchField, volMesh>&
) const;

template Foam::tmp<Foam::Field<Foam::scalar>>
Foam::functionObjects::resimExtract::gatherFieldToMaster<Foam::scalar>
(
    const Field<scalar>&
) const;

template Foam::tmp<Foam::Field<Foam::vector>>
Foam::functionObjects::resimExtract::gatherFieldToMaster<Foam::vector>
(
    const Field<vector>&
) const;

template void Foam::functionObjects::resimExtract::writeField<Foam::scalar>
(
    const fileName&,
    const word&,
    const Field<scalar>&
) const;

template void Foam::functionObjects::resimExtract::writeField<Foam::vector>
(
    const fileName&,
    const word&,
    const Field<vector>&
) const;

template void Foam::functionObjects::resimExtract::writeField<Foam::tensor>
(
    const fileName&,
    const word&,
    const Field<tensor>&
) const;


// ************************************************************************* //
