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

Class
    Foam::rigidRotorFvGeometryScheme

Description
    fvGeometryScheme for meshes in which one point set moves as a solid
    body (septernion from a solidBodyMotionFunction, evaluated at the
    current time exactly as the solidBody motion solver does) and the
    rest of the points are at rest or move otherwise.

    On movePoints():
    - faces whose points are all in the rigid set get their centre and
      area vector by transforming a reference geometry (computed once from
      points0, the same reference the solidBody motion solver transforms);
      rigid cells likewise get their centre transformed and keep their
      volume;
    - faces/cells touching no point that moved in this step keep their
      geometry (no recomputation);
    - the remaining faces/cells (touching moved points, not fully rigid)
      are recomputed with the stock primitiveMeshTools algorithms;
    - the mesh flux (meshPhi) is the swept volume only for faces with a
      moved point and exactly zero elsewhere (which is what the swept
      volume of an unmoved face evaluates to).

    Compared with the stock basic scheme (recompute everything from the
    points) the geometry differs only by round-off (the rotation of the
    reference geometry versus the recomputation from rotated points).

    The scheme is installed by multiMotionRigidRotorFvMesh; it is not
    selectable from fvSchemes.

    A cheap guard compares, every step, a few rigid faces against a direct
    recomputation and aborts if they disagree beyond a tolerance (the
    rigid point set would then not move as a solid body).  With
    checkInterval > 0 the full geometry is recomputed every N steps and
    the maximum deviations are reported.

SourceFiles
    rigidRotorFvGeometryScheme.C

\*---------------------------------------------------------------------------*/

#ifndef Foam_rigidRotorFvGeometryScheme_H
#define Foam_rigidRotorFvGeometryScheme_H

#include "basicFvGeometryScheme.H"
#include "solidBodyMotionFunction.H"
#include "bitSet.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

/*---------------------------------------------------------------------------*\
                 Class rigidRotorFvGeometryScheme Declaration
\*---------------------------------------------------------------------------*/

class rigidRotorFvGeometryScheme
:
    public basicFvGeometryScheme
{
    // Private Data

        //- Solid-body motion of the rigid point set (owned)
        autoPtr<solidBodyMotionFunction> sbmfPtr_;

        //- Rigid points
        bitSet rigidPoint_;

        //- Faces with all points rigid
        bitSet rigidFace_;

        //- Rigid faces (sorted)
        labelList rigidFaces_;

        //- Rigid cells (all faces rigid, sorted)
        labelList rigidCells_;

        //- Reference geometry of the rigid faces/cells (points0 position)
        vectorField Cf0_;
        vectorField Sf0_;
        vectorField C0_;
        scalarField V0_;

        //- Sample rigid faces checked every step
        labelList sampleFaces_;

        //- Relative tolerance of the per-step sample check
        const scalar sampleTol_;

        //- Full recomputation check interval (0 = never)
        const label checkInterval_;

        //- Number of calls
        label nUpdates_;

        //- Keep the moved-face classification of the first motion (a
        //  solid-body rotation moves the same points at every step),
        //  verified again every verifyInterval updates.  Default false.
        bool cacheMovedFaces_;
        label verifyInterval_;
        bitSet movedFaceCache_;
        labelList recomputeCache_;


    // Private Member Functions

        //- Compute the reference geometry from points0 and classify
        void initialise(const pointField& points0);

        //- Full stock recomputation and comparison (report only)
        void fullCheck
        (
            const vectorField& fCtrs,
            const vectorField& fAreas,
            const vectorField& cellCtrs,
            const scalarField& cellVols
        ) const;

        //- No copy construct
        rigidRotorFvGeometryScheme(const rigidRotorFvGeometryScheme&) = delete;

        //- No copy assignment
        void operator=(const rigidRotorFvGeometryScheme&) = delete;


public:

    //- Runtime type information
    TypeName("rigidRotor");


    // Constructors

        //- Construct from mesh, the rigid point labels, their reference
        //- (points0) positions and the solid-body motion function
        rigidRotorFvGeometryScheme
        (
            const fvMesh& mesh,
            const dictionary& dict,
            const labelUList& rigidPointIDs,
            const pointField& points0,
            autoPtr<solidBodyMotionFunction>&& sbmf
        );


    //- Destructor
    virtual ~rigidRotorFvGeometryScheme() = default;


    // Member Functions

        //- Number of rigid faces (local)
        label nRigidFaces() const noexcept { return rigidFaces_.size(); }

        //- Number of rigid cells (local)
        label nRigidCells() const noexcept { return rigidCells_.size(); }

        //- Do what is necessary if the mesh has moved
        virtual void movePoints();
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
