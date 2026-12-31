/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | resimFoam: 4D simulation-window reconstruction
   \\    /   O peration     | built on OpenFOAM
    \\  /    A nd           | https://dev.cs.upt.ro/alin.anton/resimFoam
     \\/     M anipulation  |
-------------------------------------------------------------------------------
    Copyright (C) 2026 Alin-Adrian Anton <alin.anton@upt.ro>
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

#include "rigidRotorFvGeometryScheme.H"
#include "fvMesh.H"
#include "surfaceFields.H"
#include "primitiveMeshTools.H"
#include "transformField.H"
#include "PstreamReduceOps.H"
#include "profiling.H"

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

namespace Foam
{
    defineTypeNameAndDebug(rigidRotorFvGeometryScheme, 0);
}


// * * * * * * * * * * * * * Private Member Functions  * * * * * * * * * * * //

void Foam::rigidRotorFvGeometryScheme::initialise(const pointField& points0)
{
    const faceList& faces = mesh_.faces();
    const cellList& cells = mesh_.cells();

    if (points0.size() != mesh_.nPoints())
    {
        FatalErrorInFunction
            << "points0 has " << points0.size() << " points, mesh has "
            << mesh_.nPoints() << abort(FatalError);
    }

    // Faces with all points rigid
    rigidFace_.resize(mesh_.nFaces());
    {
        DynamicList<label> rigid(mesh_.nFaces());
        forAll(faces, facei)
        {
            bool allRigid = true;
            for (const label pointi : faces[facei])
            {
                if (!rigidPoint_.test(pointi))
                {
                    allRigid = false;
                    break;
                }
            }
            if (allRigid)
            {
                rigidFace_.set(facei);
                rigid.push_back(facei);
            }
        }
        rigidFaces_.transfer(rigid);
    }

    // Cells with all faces rigid
    {
        DynamicList<label> rigid(mesh_.nCells());
        forAll(cells, celli)
        {
            bool allRigid = true;
            for (const label facei : cells[celli])
            {
                if (!rigidFace_.test(facei))
                {
                    allRigid = false;
                    break;
                }
            }
            if (allRigid)
            {
                rigid.push_back(celli);
            }
        }
        rigidCells_.transfer(rigid);
    }

    // Reference geometry at the points0 position: the stock algorithms,
    // then the rigid subsets
    {
        vectorField fCtrs;
        vectorField fAreas;
        primitiveMeshTools::makeFaceCentresAndAreas
        (
            mesh_, points0, fCtrs, fAreas
        );

        vectorField cellCtrs(mesh_.nCells());
        scalarField cellVols(mesh_.nCells());
        primitiveMeshTools::makeCellCentresAndVols
        (
            mesh_, fCtrs, fAreas, cellCtrs, cellVols
        );

        Cf0_ = vectorField(fCtrs, rigidFaces_);
        Sf0_ = vectorField(fAreas, rigidFaces_);
        C0_ = vectorField(cellCtrs, rigidCells_);
        V0_ = scalarField(cellVols, rigidCells_);
    }

    // Sample faces for the per-step guard
    {
        const label nSample = min(label(8), rigidFaces_.size());
        sampleFaces_.resize(nSample);
        for (label i = 0; i < nSample; ++i)
        {
            sampleFaces_[i] =
                rigidFaces_[(i*rigidFaces_.size())/max(nSample, label(1))];
        }
    }

    // Points of the rigid set that belong to a non-rigid face: these
    // faces are recomputed every step (expected: none)
    label nMixedFaces = 0;
    forAll(faces, facei)
    {
        if (!rigidFace_.test(facei))
        {
            for (const label pointi : faces[facei])
            {
                if (rigidPoint_.test(pointi))
                {
                    ++nMixedFaces;
                    break;
                }
            }
        }
    }

    Info<< "rigidRotorFvGeometryScheme: rigid points "
        << returnReduce(rigidPoint_.count(), sumOp<label>())
        << ", rigid faces "
        << returnReduce(rigidFaces_.size(), sumOp<label>())
        << " of " << returnReduce(mesh_.nFaces(), sumOp<label>())
        << ", rigid cells "
        << returnReduce(rigidCells_.size(), sumOp<label>())
        << " of " << returnReduce(mesh_.nCells(), sumOp<label>())
        << ", faces mixing rigid and other points "
        << returnReduce(nMixedFaces, sumOp<label>())
        << ", sample check tolerance " << sampleTol_
        << ", full check interval " << checkInterval_
        << endl;
}


void Foam::rigidRotorFvGeometryScheme::fullCheck
(
    const vectorField& fCtrs,
    const vectorField& fAreas,
    const vectorField& cellCtrs,
    const scalarField& cellVols
) const
{
    vectorField refCtrs;
    vectorField refAreas;
    primitiveMeshTools::makeFaceCentresAndAreas
    (
        mesh_, mesh_.points(), refCtrs, refAreas
    );
    vectorField refCellCtrs(mesh_.nCells());
    scalarField refCellVols(mesh_.nCells());
    primitiveMeshTools::makeCellCentresAndVols
    (
        mesh_, refCtrs, refAreas, refCellCtrs, refCellVols
    );

    scalar dCf = 0, dSf = 0, dC = 0, dV = 0;
    scalar magSfRef = 0, VRef = 0;
    forAll(fCtrs, facei)
    {
        dCf = max(dCf, mag(fCtrs[facei] - refCtrs[facei]));
        dSf = max(dSf, mag(fAreas[facei] - refAreas[facei]));
        magSfRef = max(magSfRef, mag(refAreas[facei]));
    }
    forAll(cellCtrs, celli)
    {
        dC = max(dC, mag(cellCtrs[celli] - refCellCtrs[celli]));
        dV = max(dV, mag(cellVols[celli] - refCellVols[celli]));
        VRef = max(VRef, mag(refCellVols[celli]));
    }
    reduce(dCf, maxOp<scalar>());
    reduce(dSf, maxOp<scalar>());
    reduce(dC, maxOp<scalar>());
    reduce(dV, maxOp<scalar>());
    reduce(magSfRef, maxOp<scalar>());
    reduce(VRef, maxOp<scalar>());

    Info<< "rigidRotorFvGeometryScheme check vs full recomputation:"
        << " max|dCf| = " << dCf
        << " max|dSf| = " << dSf << " (max|Sf| " << magSfRef << ")"
        << " max|dC| = " << dC
        << " max|dV| = " << dV << " (max V " << VRef << ")"
        << endl;
}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::rigidRotorFvGeometryScheme::rigidRotorFvGeometryScheme
(
    const fvMesh& mesh,
    const dictionary& dict,
    const labelUList& rigidPointIDs,
    const pointField& points0,
    autoPtr<solidBodyMotionFunction>&& sbmf
)
:
    basicFvGeometryScheme(mesh, dict),
    sbmfPtr_(std::move(sbmf)),
    rigidPoint_(mesh.nPoints(), rigidPointIDs),
    rigidFace_(),
    rigidFaces_(),
    rigidCells_(),
    Cf0_(),
    Sf0_(),
    C0_(),
    V0_(),
    sampleFaces_(),
    sampleTol_(dict.getOrDefault<scalar>("sampleTol", 1e-9)),
    checkInterval_(dict.getOrDefault<label>("checkInterval", 0)),
    nUpdates_(0),
    cacheMovedFaces_(dict.getOrDefault<bool>("cacheMovedFaces", false)),
    verifyInterval_(dict.getOrDefault<label>("verifyInterval", 100)),
    movedFaceCache_(),
    recomputeCache_()
{
    initialise(points0);
}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

void Foam::rigidRotorFvGeometryScheme::movePoints()
{
    // 2026-10-31 (f2bcbda): a mesh read with moved points (a time directory holding polyMesh/points -- the
    // restart of a rigid-rotor window written by a run with mesh motion) reports moving() before any geometry
    // exists; the first geometry request then came here, where mesh_.faceCentres() asks the mesh for its
    // geometry, which calls movePoints() again: faceCentres -> updateGeom -> movePoints -> ... until the stack
    // overflowed (SIGSEGV after "Reading/calculating face flux field phi").  The first geometry of such a mesh
    // is plain (the rigid reference is taken at the first real motion, from mesh.update(), as for a start
    // without moved points).
    if (!mesh_.moving() || !mesh_.hasFaceCentres() || !mesh_.hasFaceAreas() || !mesh_.hasCellCentres() || !mesh_.hasCellVolumes())
    {
        basicFvGeometryScheme::movePoints();
        return;
    }

    addProfiling(geom, "rigidRotorGeometry.movePoints");

    ++nUpdates_;

    const pointField& p = mesh_.points();
    const pointField& p0 = mesh_.oldPoints();

    if (p0.size() != p.size())
    {
        FatalErrorInFunction
            << "Old and current points sizes must be the same. "
            << "Old points:" << p0.size()
            << " Current points:" << p.size()
            << abort(FatalError);
    }

    const faceList& faces = mesh_.faces();
    const label nFaces = mesh_.nFaces();

    // Faces with a moved point (exact comparison of the points); those not
    // fully rigid are recomputed.
    // v1.2 (from 281461e):
    // with rigidGeometryCoeffs { cacheMovedFaces true; } the classification
    // of the first motion is kept -- a solid-body rotation moves the same
    // points at every step -- and verified again every verifyInterval
    // updates (default 100; 0: never); a change of the set is fatal.
    // Default false: every step classifies, as before.
    const bool classify =
        !cacheMovedFaces_ || movedFaceCache_.empty()
     || (verifyInterval_ > 0 && (nUpdates_ % verifyInterval_) == 0);
    bitSet movedFaceNow;
    DynamicList<label> recomputeFaces;
    if (classify)
    {
        bitSet movedPoint(p.size());
        forAll(p, pointi)
        {
            if (p[pointi] != p0[pointi])
            {
                movedPoint.set(pointi);
            }
        }
        movedFaceNow.resize(nFaces);
        forAll(faces, facei)
        {
            bool moved = false;
            for (const label pointi : faces[facei])
            {
                if (movedPoint.test(pointi))
                {
                    moved = true;
                    break;
                }
            }
            if (moved)
            {
                movedFaceNow.set(facei);
                if (!rigidFace_.test(facei))
                {
                    recomputeFaces.push_back(facei);
                }
            }
        }
        if (cacheMovedFaces_)
        {
            if (!movedFaceCache_.empty() && movedFaceCache_ != movedFaceNow)
            {
                FatalErrorInFunction
                    << "the set of moved faces changed between updates:"
                    << " cacheMovedFaces needs a motion that moves the same"
                    << " points at every step (a solid-body rotation that"
                    << " never stops)" << abort(FatalError);
            }
            movedFaceCache_ = movedFaceNow;
            recomputeCache_ = recomputeFaces;
        }
    }
    else
    {
        recomputeFaces = recomputeCache_;
    }
    const bitSet& movedFace = cacheMovedFaces_ ? movedFaceCache_ : movedFaceNow;

    // Mesh fluxes: swept volumes of the moved faces, zero elsewhere
    {
        auto tmeshPhi(const_cast<fvMesh&>(mesh_).setPhi());

        if (tmeshPhi)
        {
            const scalar rdt = 1.0/mesh_.time().deltaTValue();

            auto& meshPhi = tmeshPhi.ref();
            auto& meshPhii = meshPhi.primitiveFieldRef();
            forAll(meshPhii, facei)
            {
                meshPhii[facei] =
                (
                    movedFace.test(facei)
                  ? faces[facei].sweptVol(p0, p)*rdt
                  : scalar(0)
                );
            }

            auto& meshPhiBf = meshPhi.boundaryFieldRef();
            for (auto& meshPhip : meshPhiBf)
            {
                if (!meshPhip.size())
                {
                    // Empty patches
                    continue;
                }

                const auto& pp = meshPhip.patch().patch();
                forAll(pp, i)
                {
                    const label facei = pp.start() + i;
                    meshPhip[i] =
                    (
                        movedFace.test(facei)
                      ? faces[facei].sweptVol(p0, p)*rdt
                      : scalar(0)
                    );
                }
            }
        }
    }

    // Geometry arrays, updated in place (no clearGeom)
    vectorField& fCtrs = const_cast<vectorField&>(mesh_.faceCentres());
    vectorField& fAreas = const_cast<vectorField&>(mesh_.faceAreas());
    vectorField& cellCtrs = const_cast<vectorField&>(mesh_.cellCentres());
    scalarField& cellVols = const_cast<scalarField&>(mesh_.cellVolumes());

    // Rigid faces/cells: transform the reference geometry exactly as the
    // solidBody motion solver transforms its points0
    {
        const septernion TR(sbmfPtr_->transformation());

        vectorField Cf(Cf0_.size());
        transformPoints(Cf, TR, Cf0_);
        forAll(rigidFaces_, i)
        {
            fCtrs[rigidFaces_[i]] = Cf[i];
        }

        vectorField Sf(Sf0_.size());
        transform(Sf, TR.r(), Sf0_);
        forAll(rigidFaces_, i)
        {
            fAreas[rigidFaces_[i]] = Sf[i];
        }

        vectorField C(C0_.size());
        transformPoints(C, TR, C0_);
        forAll(rigidCells_, i)
        {
            cellCtrs[rigidCells_[i]] = C[i];
            cellVols[rigidCells_[i]] = V0_[i];
        }
    }

    // Other faces touching moved points and the cells using them
    if (returnReduceOr(recomputeFaces.size()))
    {
        primitiveMeshTools::updateFaceCentresAndAreas
        (
            mesh_, recomputeFaces, p, fCtrs, fAreas
        );

        const labelList& own = mesh_.faceOwner();
        const labelList& nei = mesh_.faceNeighbour();
        const label nInternalFaces = mesh_.nInternalFaces();

        bitSet touched(mesh_.nCells());
        for (const label facei : recomputeFaces)
        {
            touched.set(own[facei]);
            if (facei < nInternalFaces)
            {
                touched.set(nei[facei]);
            }
        }
        // (a rigid cell has only rigid faces, so it is never touched)
        const labelList touchedCells(touched.sortedToc());

        primitiveMeshTools::updateCellCentresAndVols
        (
            mesh_,
            fCtrs,
            fAreas,
            touchedCells,
            mesh_.cells(),
            cellCtrs,
            cellVols
        );

        if (nUpdates_ == 1)
        {
            Info<< "rigidRotorFvGeometryScheme: recomputing "
                << returnReduce(recomputeFaces.size(), sumOp<label>())
                << " non-rigid moved faces and "
                << returnReduce(touchedCells.size(), sumOp<label>())
                << " cells per step" << endl;
        }
    }

    // Guard: a few rigid faces against direct recomputation
    for (const label facei : sampleFaces_)
    {
        const face& f = faces[facei];
        const point c(f.centre(p));
        const vector a(f.areaNormal(p));

        if
        (
            mag(fCtrs[facei] - c) > sampleTol_*(mag(c) + SMALL)
         || mag(fAreas[facei] - a) > sampleTol_*(mag(a) + VSMALL)
        )
        {
            FatalErrorInFunction
                << "Rigid face " << facei << " does not follow the"
                << " solid-body motion:" << nl
                << "    transformed centre " << fCtrs[facei]
                << " recomputed " << c << nl
                << "    transformed area " << fAreas[facei]
                << " recomputed " << a << nl
                << "The rigid point set must move as the solid body"
                << " described by the motion function."
                << abort(FatalError);
        }
    }

    if (checkInterval_ > 0 && (nUpdates_ % checkInterval_) == 0)
    {
        fullCheck(fCtrs, fAreas, cellCtrs, cellVols);
    }
}


// ************************************************************************* //
