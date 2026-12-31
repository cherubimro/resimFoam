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
    Foam::patchDistMethods::meshWaveFast

Description
    Drop-in replacement for the meshWave patch-distance method with the
    same results (bit-identical distance field) and a leaner parallel
    wave (see FaceCellWaveFast): the cyclicAMI halves are exchanged only
    when their data can have changed, and one reduction per iteration.

    Only the distance-only path (correct(y)) is accelerated; the
    distance-and-normal path (nRequired) falls back to the stock
    patchDataWave of the meshWave base class.

Usage
    In fvSchemes, for the wallDist object of the turbulence model:
    \verbatim
    wallDist
    {
        method          meshWaveFast;
        verify          false;   // also run the stock wave and compare
        report          true;    // print wave statistics
    }
    \endverbatim
    and/or, for a wallDist object first created with patchTypeName
    "patch" (e.g. by the inverseDistance motion diffusivity, which then
    shares the object with the turbulence model):
    \verbatim
    patchDist
    {
        method          meshWaveFast;
    }
    \endverbatim

SourceFiles
    meshWaveFastPatchDistMethod.C

\*---------------------------------------------------------------------------*/

#ifndef Foam_patchDistMethods_meshWaveFast_H
#define Foam_patchDistMethods_meshWaveFast_H

#include "meshWavePatchDistMethod.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
namespace patchDistMethods
{

/*---------------------------------------------------------------------------*\
                        Class meshWaveFast Declaration
\*---------------------------------------------------------------------------*/

class meshWaveFast
:
    public meshWave
{
    // Private Data

        //- Also run the stock patchWave and compare (debugging/evidence)
        const bool verify_;

        //- Print wave statistics after each update
        const bool report_;

        //- Debug: run the stock wave twice and compare (determinism)
        const bool verifyStock_;


    // Private Member Functions

        //- No copy construct
        meshWaveFast(const meshWaveFast&) = delete;

        //- No copy assignment
        void operator=(const meshWaveFast&) = delete;


public:

    //- Runtime type information
    TypeName("meshWaveFast");


    // Constructors

        //- Construct from coefficients dictionary, mesh
        //- and fixed-value patch set
        meshWaveFast
        (
            const dictionary& dict,
            const fvMesh& mesh,
            const labelHashSet& patchIDs
        );


    // Member Functions

        //- Correct the given distance-to-patch field
        virtual bool correct(volScalarField& y);

        //- Correct the given distance-to-patch and normal-to-patch fields
        //  (not accelerated: stock patchDataWave)
        virtual bool correct(volScalarField& y, volVectorField& n);
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace patchDistMethods
} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
