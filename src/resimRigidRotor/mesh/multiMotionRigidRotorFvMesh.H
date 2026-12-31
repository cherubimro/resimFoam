/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | resimFoam: 4D simulation-window reconstruction
   \\    /   O peration     | built on OpenFOAM
    \\  /    A nd           | https://dev.cs.upt.ro/alin.anton/resimFoam
     \\/     M anipulation  |
-------------------------------------------------------------------------------
    Copyright (C) 2026 Alin-Adrian Anton <alin.anton@upt.ro>
    Derived from OpenFOAM dynamicMultiMotionSolverFvMesh,
    Copyright (C) 2016-2022 OpenCFD Ltd.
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
    Foam::multiMotionRigidRotorFvMesh

Description
    dynamicMultiMotionSolverFvMesh (several motion solvers, one per
    cellZone) with two opt-in per-entry switches that remove work which,
    for a rotor/stator machine at a fixed operating point, produces the
    same mesh every step:

    - \c frozen (default false): the motion solver of this entry is never
      asked for new points; the points of its zone stay where they are.
      Use for a displacement (e.g. displacementLaplacian) region whose
      boundary displacement is zero at the operating point: the solve,
      the diffusivity update and the cell-to-point interpolation are
      skipped.  \c checkInterval N (default 0) runs the real solver every
      N steps and reports the maximum displacement it would have produced
      (reporting only; nothing is applied).

    - \c rigidGeometry (default false, solidBody solver only): the face
      and cell geometry of the zone is obtained by transforming a
      reference geometry with the solid-body transformation (the same
      septernion the solver applies to its points0) instead of being
      recomputed from the points, and the geometry of faces/cells that did
      not move is left untouched (see rigidRotorFvGeometryScheme).
      Optional \c rigidGeometryCoeffs { sampleTol 1e-9; checkInterval 0; }.

    Everything else is as in dynamicMultiMotionSolverFvMesh.  At
    construction the mesh also reports which wallDist MeshObject already
    exists (and from which patches it is seeded), since a motion
    diffusivity such as inverseDistance creates it before the turbulence
    model and the two then share it.

Usage
    \verbatim
    dynamicFvMesh   multiMotionRigidRotorFvMesh;

    multiMotionRigidRotorFvMeshCoeffs
    {
        gvMovement
        {
            solver          displacementLaplacian;
            cellZone        GUIDE_VANE;
            frozen          true;
            checkInterval   0;
            displacementLaplacianCoeffs { diffusivity inverseDistance (gvBlades); }
        }
        runnerRotation
        {
            solver          solidBody;
            cellZone        RUNNER;
            rigidGeometry   true;
            solidBodyCoeffs
            {
                solidBodyMotionFunction rotatingMotion;
                rotatingMotionCoeffs { origin (0 0 0); axis (0 0 1); omega -34.8; }
            }
        }
    }
    \endverbatim

SourceFiles
    multiMotionRigidRotorFvMesh.C

\*---------------------------------------------------------------------------*/

#ifndef Foam_multiMotionRigidRotorFvMesh_H
#define Foam_multiMotionRigidRotorFvMesh_H

#include "dynamicFvMesh.H"
#include "motionSolver.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

/*---------------------------------------------------------------------------*\
                Class multiMotionRigidRotorFvMesh Declaration
\*---------------------------------------------------------------------------*/

class multiMotionRigidRotorFvMesh
:
    public dynamicFvMesh
{
    // Private Data

        //- The motion control function
        PtrList<motionSolver> motionPtr_;

        //- Points to move, per motion solver
        labelListList pointIDs_;

        //- Entry names
        wordList names_;

        //- Frozen entries
        boolList frozen_;

        //- Check interval of frozen entries (0 = never)
        labelList checkInterval_;

        //- Entry with rigid geometry (-1 = none)
        label rigidZonei_;


    // Private Member Functions

        //- Install the rigid geometry scheme for entry zonei
        void installRigidGeometry(const label zonei, const dictionary& dict);

        //- Report the wallDist MeshObject if present
        void reportWallDist() const;

        //- No copy construct
        multiMotionRigidRotorFvMesh(const multiMotionRigidRotorFvMesh&) = delete;

        //- No copy assignment
        void operator=(const multiMotionRigidRotorFvMesh&) = delete;


public:

    //- Runtime type information
    TypeName("multiMotionRigidRotorFvMesh");


    // Constructors

        //- Construct from IOobject
        explicit multiMotionRigidRotorFvMesh
        (
            const IOobject& io,
            const bool doInit=true
        );


    //- Destructor
    virtual ~multiMotionRigidRotorFvMesh() = default;


    // Member Functions

        //- Initialise all non-demand-driven data
        virtual bool init(const bool doInit);

        //- Update the mesh for both mesh motion and topology change
        virtual bool update();
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
