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
    along with resimFoam.  If not, see <http://www.gnu.org/licenses/>.

Class
    Foam::corotWallVelocityFvPatchVectorField

Description
    The wall velocity of a co-rotating window replay (variant A, corotFrame):
    the stock movingWallVelocity formula on the STATIC mesh of the rotating
    basis.  The wall moves in the absolute frame; in the rotating basis its
    face centres are fixed and the velocity is

        Up = (Cf - R(-dTheta_n) Cf)/deltaT        (about the frame origin)
        U_wall = Up + n (E_bw/|Sf| - n . Up)

    with E_bw the ddt scheme's combination of the entrainment flux
    (backward: coefftn_0 E - coefft0_00 E0; Euler: E), exactly as
    movingWallVelocity takes fvc::meshPhi(U) on the moving mesh -- so the
    relative wall flux U_wall.Sf - E_bw is exactly zero.  Reads the objects
    registered by corotFrame (corotMeshPhi, corotMeshPhi_0, corotDTheta,
    corotAxis, corotOrigin); without them (frame inactive) the value stays
    as read, like movingWallVelocity on a static mesh.

        <patch>
        {
            type            corotWallVelocity;
            value           nonuniform List<vector> ...;
        }

SourceFiles
    corotWallVelocityFvPatchVectorField.C

\*---------------------------------------------------------------------------*/

#ifndef corotWallVelocityFvPatchVectorField_H
#define corotWallVelocityFvPatchVectorField_H

#include "fvPatchFields.H"
#include "fixedValueFvPatchFields.H"

namespace Foam
{

class corotWallVelocityFvPatchVectorField
:
    public fixedValueFvPatchVectorField
{
public:

    //- Runtime type information
    TypeName("corotWallVelocity");


    // Constructors

        //- Construct from patch and internal field
        corotWallVelocityFvPatchVectorField
        (
            const fvPatch&,
            const DimensionedField<vector, volMesh>&
        );

        //- Construct from patch, internal field and dictionary
        corotWallVelocityFvPatchVectorField
        (
            const fvPatch&,
            const DimensionedField<vector, volMesh>&,
            const dictionary&
        );

        //- Construct by mapping given field onto a new patch
        corotWallVelocityFvPatchVectorField
        (
            const corotWallVelocityFvPatchVectorField&,
            const fvPatch&,
            const DimensionedField<vector, volMesh>&,
            const fvPatchFieldMapper&
        );

        //- Construct as copy
        corotWallVelocityFvPatchVectorField
        (
            const corotWallVelocityFvPatchVectorField&
        );

        //- Construct as copy setting internal field reference
        corotWallVelocityFvPatchVectorField
        (
            const corotWallVelocityFvPatchVectorField&,
            const DimensionedField<vector, volMesh>&
        );

        //- Construct and return a clone
        virtual tmp<fvPatchVectorField> clone() const
        {
            return tmp<fvPatchVectorField>
            (
                new corotWallVelocityFvPatchVectorField(*this)
            );
        }

        //- Construct and return a clone setting internal field reference
        virtual tmp<fvPatchVectorField> clone
        (
            const DimensionedField<vector, volMesh>& iF
        ) const
        {
            return tmp<fvPatchVectorField>
            (
                new corotWallVelocityFvPatchVectorField(*this, iF)
            );
        }


    // Member functions

        //- Update the coefficients associated with the patch field
        virtual void updateCoeffs();

        //- Write
        virtual void write(Ostream&) const;
};

} // End namespace Foam

#endif

// ************************************************************************* //
