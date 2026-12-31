/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | www.openfoam.com
     \\/     M anipulation  |
-------------------------------------------------------------------------------
    Copyright (C) 2011-2016 OpenFOAM Foundation
    Copyright (C) 2026 Alin-Adrian Anton <alin.anton@upt.ro>
-------------------------------------------------------------------------------
License
    This file is part of OpenFOAM.

    OpenFOAM is free software: you can redistribute it and/or modify it
    under the terms of the GNU General Public License as published by
    the Free Software Foundation, either version 3 of the License, or
    (at your option) any later version.

    OpenFOAM is distributed in the hope that it will be useful, but WITHOUT
    ANY WARRANTY; without even the implied warranty of MERCHANTABILITY or
    FITNESS FOR A PARTICULAR PURPOSE.  See the GNU General Public License
    for more details.

    You should have received a copy of the GNU General Public License
    along with OpenFOAM.  If not, see <http://www.gnu.org/licenses/>.

Class
    Foam::movingWallVelocityFastFvPatchVectorField

Group
    grpWallBoundaryConditions

Description
    Drop-in for movingWallVelocity (same input, same values to the bit for
    the Euler and backward ddt schemes) that evaluates the mesh flux on the
    patch faces only.

    The stock movingWallVelocity::Uwall() calls fvc::meshPhi(U), which for
    the backward scheme constructs a complete surfaceScalarField
    (coefftn_0*mesh.phi() - coefft0_00*mesh.phi().oldTime(), all faces of the
    mesh) and then takes the patch slice.  With N moving-wall patches that
    is N full-mesh surface fields per updateCoeffs(), and updateCoeffs() runs
    at every U.correctBoundaryConditions() and at the construction of the
    first fvMatrix of U after it (fvMatrix constructor).  On the Francis-99
    source (16 M cells, 32 movingWallVelocity patches, 9 evaluations per
    step) this is ~16 s of a 134 s step on 16 ranks.

    Here the same expression is evaluated for the patch faces from the patch
    slices of mesh.phi() and mesh.phi().oldTime() with the backward
    coefficients of the stock scheme (deltaT0 = GREAT while timeIndex < 2,
    as backwardDdtScheme::deltaT0_), or from mesh.phi() alone for Euler.
    For any other ddt scheme (CrankNicolson, localEuler, ...) the stock
    full-field evaluation is used, so the result is always that of
    movingWallVelocity.

Usage
    \verbatim
    <patchName>
    {
        type            movingWallVelocityFast;
        value           uniform (0 0 0);    // Initial value
    }
    \endverbatim

SourceFiles
    movingWallVelocityFastFvPatchVectorField.C

\*---------------------------------------------------------------------------*/

#ifndef Foam_movingWallVelocityFastFvPatchVectorField_H
#define Foam_movingWallVelocityFastFvPatchVectorField_H

#include "movingWallVelocityFvPatchVectorField.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

/*---------------------------------------------------------------------------*\
            Class movingWallVelocityFastFvPatchVectorField Declaration
\*---------------------------------------------------------------------------*/

class movingWallVelocityFastFvPatchVectorField
:
    public movingWallVelocityFvPatchVectorField
{
    // Private Member Functions

        //- Patch-local mesh flux of the ddt scheme of U (Euler, backward);
        //- false if the scheme is not handled (caller falls back)
        bool patchMeshPhi(scalarField& phip) const;


public:

    //- Runtime type information
    TypeName("movingWallVelocityFast");


    // Constructors

        //- Construct from patch and internal field
        movingWallVelocityFastFvPatchVectorField
        (
            const fvPatch&,
            const DimensionedField<vector, volMesh>&
        );

        //- Construct from patch, internal field and dictionary
        movingWallVelocityFastFvPatchVectorField
        (
            const fvPatch&,
            const DimensionedField<vector, volMesh>&,
            const dictionary&
        );

        //- Construct by mapping given field onto a new patch
        movingWallVelocityFastFvPatchVectorField
        (
            const movingWallVelocityFastFvPatchVectorField&,
            const fvPatch&,
            const DimensionedField<vector, volMesh>&,
            const fvPatchFieldMapper&
        );

        //- Construct as copy
        movingWallVelocityFastFvPatchVectorField
        (
            const movingWallVelocityFastFvPatchVectorField&
        );

        //- Construct as copy setting internal field reference
        movingWallVelocityFastFvPatchVectorField
        (
            const movingWallVelocityFastFvPatchVectorField&,
            const DimensionedField<vector, volMesh>&
        );

        //- Return a clone
        virtual tmp<fvPatchField<vector>> clone() const
        {
            return fvPatchField<vector>::Clone(*this);
        }

        //- Clone with an internal field reference
        virtual tmp<fvPatchField<vector>> clone
        (
            const DimensionedField<vector, volMesh>& iF
        ) const
        {
            return fvPatchField<vector>::Clone(*this, iF);
        }


    // Member Functions

        //- Wall velocity (patch-local mesh flux)
        tmp<vectorField> UwallFast() const;

        //- Update the coefficients associated with the patch field
        virtual void updateCoeffs();
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
