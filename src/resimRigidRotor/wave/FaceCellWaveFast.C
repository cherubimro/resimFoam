/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | resimFoam: 4D simulation-window reconstruction
   \\    /   O peration     | built on OpenFOAM
    \\  /    A nd           | https://dev.cs.upt.ro/alin.anton/resimFoam
     \\/     M anipulation  |
-------------------------------------------------------------------------------
    Copyright (C) 2026 Alin-Adrian Anton <alin.anton@upt.ro>
    Derived from OpenFOAM FaceCellWave,
    Copyright (C) 2011-2017 OpenFOAM Foundation, (C) 2018-2025 OpenCFD Ltd.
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
    along with this program.  If not, see <http://www.gnu.org/licenses/>.

\*---------------------------------------------------------------------------*/

#include "FaceCellWaveFast.H"
#include "polyMesh.H"
#include "cyclicAMIPolyPatch.H"
#include "PstreamReduceOps.H"
#include "profiling.H"

// * * * * * * * * * * * * * Private Member Functions  * * * * * * * * * * * //

template<class Type, class TrackingData>
void Foam::FaceCellWaveFast<Type, TrackingData>::findAMIPatches()
{
    const polyBoundaryMesh& pbm = this->mesh_.boundaryMesh();

    DynamicList<label> patches(pbm.size());
    forAll(pbm, patchi)
    {
        if (isA<cyclicAMIPolyPatch>(pbm[patchi]))
        {
            patches.push_back(patchi);
        }
    }
    amiPatches_.transfer(patches);

    amiNbrIndex_.resize(amiPatches_.size(), -1);
    forAll(amiPatches_, i)
    {
        const auto& cpp = refCast<const cyclicAMIPolyPatch>
        (
            pbm[amiPatches_[i]]
        );
        const label nbrPatchi = cpp.neighbPatchID();
        amiNbrIndex_[i] = amiPatches_.find(nbrPatchi);

        if (amiNbrIndex_[i] < 0)
        {
            FatalErrorInFunction
                << "cyclicAMI patch " << cpp.name()
                << " has a neighbour patch " << nbrPatchi
                << " that is not a cyclicAMI patch"
                << abort(FatalError);
        }
    }

    // The bit mask reserves one bit per AMI patch plus one for the
    // global "any changed face" flag
    if (amiPatches_.size() + 2 >= label(8*sizeof(label)))
    {
        FatalErrorInFunction
            << "Too many cyclicAMI patches (" << amiPatches_.size()
            << ") for the single-label bit mask"
            << abort(FatalError);
    }

    amiMergedPending_.resize(amiPatches_.size(), false);

    stats_.nAMIPatches = amiPatches_.size();
}


template<class Type, class TrackingData>
bool Foam::FaceCellWaveFast<Type, TrackingData>::anyChangedFace
(
    const label patchi
) const
{
    const polyPatch& pp = this->mesh_.boundaryMesh()[patchi];
    const label start = pp.start();
    const label end = start + pp.size();

    for (label facei = start; facei < end; ++facei)
    {
        if (this->changedFace_.test(facei))
        {
            return true;
        }
    }
    return false;
}


template<class Type, class TrackingData>
Foam::label Foam::FaceCellWaveFast<Type, TrackingData>::exchangeAMI
(
    const cyclicAMIPolyPatch& cycPatch,
    const bool dryRun
)
{
    // Identical to the per-patch body of
    // FaceCellWave::handleAMICyclicPatches (OpenFOAM v2512)

    const auto& nbrPatch = cycPatch.neighbPatch();

    List<Type> receiveInfo(cycPatch.size());

    {
        // Get nbrPatch data (so not just changed faces). Do not use
        // a slice here since the leaveDomain might change the values
        List<Type> sendInfo(nbrPatch.patchSlice(this->allFaceInfo_));

        if (!nbrPatch.parallel() || nbrPatch.separated())
        {
            // Adapt sendInfo for leaving domain
            const vectorField::subField fc = nbrPatch.faceCentres();
            forAll(sendInfo, i)
            {
                sendInfo[i].leaveDomain
                (
                    this->mesh_, nbrPatch, i, fc[i], this->td_
                );
            }
        }

        // Transfer sendInfo to cycPatch
        combine<Type, TrackingData> cmb(*this, cycPatch);

        // Linear interpolation
        interpolate<Type, TrackingData> interp(*this, cycPatch);

        const auto& AMI =
        (
            cycPatch.owner()
          ? cycPatch.AMI()
          : cycPatch.neighbPatch().AMI()
        );

        if (cycPatch.applyLowWeightCorrection())
        {
            const List<Type> defVals
            (
                cycPatch.patchInternalList(this->allCellInfo_)
            );

            AMI.interpolate
            (
                cycPatch.owner(),
                sendInfo,
                cmb,
                interp,
                receiveInfo,
                defVals
            );
        }
        else
        {
            AMI.interpolate
            (
                cycPatch.owner(),
                sendInfo,
                cmb,
                interp,
                receiveInfo,
                UList<Type>::null() // no default values needed
            );
        }
    }

    // Apply transform to received data for non-parallel planes
    if (!cycPatch.parallel())
    {
        this->transform
        (
            cycPatch.forwardT(),
            receiveInfo.size(),
            receiveInfo
        );
    }

    if (!cycPatch.parallel() || cycPatch.separated())
    {
        // Adapt receiveInfo for entering domain
        const vectorField::subField fc = cycPatch.faceCentres();
        forAll(receiveInfo, i)
        {
            receiveInfo[i].enterDomain
            (
                this->mesh_, cycPatch, i, fc[i], this->td_
            );
        }
    }

    // Merge into global storage

    const auto areaFraction(cycPatch.areaFraction());

    label nAccepted = 0;

    forAll(receiveInfo, i)
    {
        if (areaFraction && areaFraction()[i] <= 0.5)
        {
            // not coupled
            continue;
        }

        const label meshFacei = cycPatch.start()+i;

        const Type& newInfo = receiveInfo[i];

        Type& currInfo = this->allFaceInfo_[meshFacei];

        if (newInfo.valid(this->td_) && !currInfo.equal(newInfo, this->td_))
        {
            if (dryRun)
            {
                // Debug: would the merge accept? (no state change)
                Type probe(currInfo);
                if
                (
                    probe.updateFace
                    (
                        this->mesh_,
                        meshFacei,
                        newInfo,
                        this->propagationTol_,
                        this->td_
                    )
                )
                {
                    ++nAccepted;
                }
            }
            else if
            (
                this->updateFace
                (
                    meshFacei,
                    newInfo,
                    this->propagationTol_,
                    currInfo
                )
            )
            {
                ++nAccepted;
            }
        }
    }

    return nAccepted;
}


template<class Type, class TrackingData>
bool Foam::FaceCellWaveFast<Type, TrackingData>::exchangeBoundaries
(
    const bool anyChangedCell
)
{
    // Order of the stock wave: explicit connections, cyclics, AMI, proc.
    // Kept (amiFirst): the two exchanges append to the changed-face list
    // in this order and the next faceToCell processes that list in order.

    this->handleExplicitConnections();

    if (this->hasCyclicPatches_)
    {
        this->handleCyclicPatches();
    }

    const bool amiFirst = FaceCellWaveFastControl::amiFirst;
    const bool skipAMI = FaceCellWaveFastControl::skipAMI;

    if (!amiFirst && UPstream::parRun())
    {
        addProfiling(wave, "wave.procPatches");
        this->handleProcPatches();
    }

    const label nAMI = amiPatches_.size();

    // Bit i (i < nAMI): some face of amiPatches_[i] carries the changed
    // flag.  Bit nAMI: this rank has changed faces.  Bit nAMI+1: this
    // rank had changed cells in this pass (the stock wave stops, without
    // any boundary exchange, when no rank had).
    label mask = 0;

    if (this->hasCyclicAMIPatches_)
    {
        forAll(amiPatches_, i)
        {
            if (amiMergedPending_[i] || anyChangedFace(amiPatches_[i]))
            {
                mask |= (label(1) << i);
            }
        }
    }
    if (this->nChangedFaces())
    {
        mask |= (label(1) << nAMI);
    }
    if (anyChangedCell)
    {
        mask |= (label(1) << (nAMI+1));
    }

    {
        addProfiling(wave, "wave.reduce");
        Foam::reduce(mask, bitOrOp<label>());
    }

    if (!(mask & (label(1) << (nAMI+1))))
    {
        // No cell changed anywhere: the stock wave terminates here
        // without the boundary exchange of this pass
        return false;
    }

    bool anyExchange = false;

    if (this->hasCyclicAMIPatches_)
    {
        addProfiling(wave, "wave.amiExchange");

        const polyBoundaryMesh& pbm = this->mesh_.boundaryMesh();

        // Whether an exchange INTO amiPatches_[i] was performed in this
        // pass (then its data may have changed: conservative, global)
        boolList received(nAMI, false);

        forAll(amiPatches_, i)
        {
            ++stats_.nAMIExchangesPossible;

            const label nbri = amiNbrIndex_[i];

            const bool nbrChanged =
                !skipAMI
             || (mask & (label(1) << nbri))
             || received[nbri];

            if (!nbrChanged)
            {
                if (FaceCellWaveFastControl::detectSkips)
                {
                    // Debug: a skipped exchange must not accept anything
                    const label nWould = exchangeAMI
                    (
                        refCast<const cyclicAMIPolyPatch>
                        (
                            pbm[amiPatches_[i]]
                        ),
                        true
                    );
                    if (returnReduce(nWould, sumOp<label>()))
                    {
                        Info<< "FaceCellWaveFast: SKIP VIOLATION pass "
                            << stats_.nIterations << " patch "
                            << pbm[amiPatches_[i]].name()
                            << " would accept "
                            << returnReduce(nWould, sumOp<label>())
                            << " updates; mask " << mask
                            << " pendingNbr " << amiMergedPending_[nbri]
                            << endl;
                    }
                }
                continue;
            }

            const label nAccepted = exchangeAMI
            (
                refCast<const cyclicAMIPolyPatch>(pbm[amiPatches_[i]])
            );
            received[i] = true;
            anyExchange = true;
            ++stats_.nAMIExchangesDone;

            // The neighbour half has now seen the current data of this
            // half; this half's data changed if the merge accepted
            // anything (local: enters the next reduced mask).  Counted
            // from the accepted updates, not from the changed-face list:
            // a face already flagged by cellToFace is not listed twice.
            amiMergedPending_[nbri] = false;
            amiMergedPending_[i] = (nAccepted > 0);
        }
    }

    if (amiFirst && UPstream::parRun())
    {
        addProfiling(wave, "wave.procPatches");
        this->handleProcPatches();
    }

    return anyExchange || (mask & (label(1) << nAMI));
}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

template<class Type, class TrackingData>
Foam::FaceCellWaveFast<Type, TrackingData>::FaceCellWaveFast
(
    const polyMesh& mesh,
    const labelUList& changedFaces,
    const UList<Type>& changedFacesInfo,
    UList<Type>& allFaceInfo,
    UList<Type>& allCellInfo,
    const label maxIter,
    TrackingData& td
)
:
    baseType(mesh, allFaceInfo, allCellInfo, td),
    amiPatches_(),
    amiNbrIndex_(),
    stats_()
{
    if (this->hasCyclicAMIPatches_)
    {
        findAMIPatches();
    }

    // Copy initial changed faces data
    this->setFaceInfo(changedFaces, changedFacesInfo);

    // Iterate until nothing changes
    const label iter = iterate(maxIter);

    if ((maxIter > 0) && (iter >= maxIter))
    {
        FatalErrorInFunction
            << "Maximum number of iterations reached. Increase maxIter." << nl
            << "    maxIter:" << maxIter << nl
            << "    nChangedCells:" << this->nChangedCells() << nl
            << "    nChangedFaces:" << this->nChangedFaces() << endl
            << exit(FatalError);
    }
}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

template<class Type, class TrackingData>
Foam::label Foam::FaceCellWaveFast<Type, TrackingData>::faceToCell()
{
    // Propagate face to cell (as FaceCellWave::faceToCell, without the
    // global reduction)

    const labelList& owner = this->mesh_.faceOwner();
    const labelList& neighbour = this->mesh_.faceNeighbour();
    const label nInternalFaces = this->mesh_.nInternalFaces();

    for (const label facei : this->changedFaces_)
    {
        if (!this->changedFace_.test(facei))
        {
            FatalErrorInFunction
                << "Face " << facei
                << " not marked as having been changed"
                << abort(FatalError);
        }

        const Type& newInfo = this->allFaceInfo_[facei];

        // Evaluate all connected cells

        // Owner
        {
            const label celli = owner[facei];
            Type& currInfo = this->allCellInfo_[celli];

            if (!currInfo.equal(newInfo, this->td_))
            {
                this->updateCell
                (
                    celli,
                    facei,
                    newInfo,
                    this->propagationTol_,
                    currInfo
                );
            }
        }

        // Neighbour.
        if (facei < nInternalFaces)
        {
            const label celli = neighbour[facei];
            Type& currInfo = this->allCellInfo_[celli];

            if (!currInfo.equal(newInfo, this->td_))
            {
                this->updateCell
                (
                    celli,
                    facei,
                    newInfo,
                    this->propagationTol_,
                    currInfo
                );
            }
        }

        // Reset status of face
        this->changedFace_.unset(facei);
    }

    // Handled all changed faces by now
    this->changedFaces_.clear();

    return this->nChangedCells();
}


template<class Type, class TrackingData>
Foam::label Foam::FaceCellWaveFast<Type, TrackingData>::cellToFace()
{
    // Propagate cell to face (as FaceCellWave::cellToFace, without the
    // boundary handling and the global reduction)

    const cellList& cells = this->mesh_.cells();

    for (const label celli : this->changedCells_)
    {
        if (!this->changedCell_.test(celli))
        {
            FatalErrorInFunction
                << "Cell " << celli << " not marked as having been changed"
                << abort(FatalError);
        }

        const Type& newInfo = this->allCellInfo_[celli];

        // Evaluate all connected faces

        const labelList& faceLabels = cells[celli];
        for (const label facei : faceLabels)
        {
            Type& currInfo = this->allFaceInfo_[facei];

            if (!currInfo.equal(newInfo, this->td_))
            {
                this->updateFace
                (
                    facei,
                    celli,
                    newInfo,
                    this->propagationTol_,
                    currInfo
                );
            }
        }

        // Reset status of cell
        this->changedCell_.unset(celli);
    }

    // Handled all changed cells by now
    this->changedCells_.clear();

    return this->nChangedFaces();
}


template<class Type, class TrackingData>
Foam::label Foam::FaceCellWaveFast<Type, TrackingData>::iterate
(
    const label maxIter
)
{
    if (maxIter < 0)
    {
        return 0;
    }

    addProfiling(wave, "wave.iterate");

    // Initial boundary pass (the stock wave: cyclic, AMI, proc)
    {
        // handleExplicitConnections() is a no-op without explicit
        // connections (this class is constructed without them)
        exchangeBoundaries(true);
    }

    label iter = 0;

    for (/*nil*/; iter < maxIter; ++iter)
    {
        this->nEvals_ = 0;

        label nCells = 0;
        {
            addProfiling(wave, "wave.faceToCell");
            nCells = faceToCell();
        }
        stats_.nCellEvals += this->nEvals_;
        this->nEvals_ = 0;

        {
            addProfiling(wave, "wave.cellToFace");
            cellToFace();
        }
        stats_.nFaceEvals += this->nEvals_;

        ++stats_.nIterations;

        const bool more = exchangeBoundaries(nCells > 0);

        if (!more)
        {
            break;
        }
    }

    return iter;
}


// ************************************************************************* //
