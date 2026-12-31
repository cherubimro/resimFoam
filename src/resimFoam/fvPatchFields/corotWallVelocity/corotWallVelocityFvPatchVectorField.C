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

\*---------------------------------------------------------------------------*/

#include "corotWallVelocityFvPatchVectorField.H"
#include "addToRunTimeSelectionTable.H"
#include "fvPatchFieldMapper.H"
#include "volFields.H"
#include "surfaceFields.H"
#include "uniformDimensionedFields.H"
#include "quaternion.H"
#include "fvMesh.H"
#include "Time.H"

// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::corotWallVelocityFvPatchVectorField::corotWallVelocityFvPatchVectorField
(
    const fvPatch& p,
    const DimensionedField<vector, volMesh>& iF
)
:
    fixedValueFvPatchVectorField(p, iF)
{}


Foam::corotWallVelocityFvPatchVectorField::corotWallVelocityFvPatchVectorField
(
    const fvPatch& p,
    const DimensionedField<vector, volMesh>& iF,
    const dictionary& dict
)
:
    fixedValueFvPatchVectorField(p, iF, dict)
{}


Foam::corotWallVelocityFvPatchVectorField::corotWallVelocityFvPatchVectorField
(
    const corotWallVelocityFvPatchVectorField& ptf,
    const fvPatch& p,
    const DimensionedField<vector, volMesh>& iF,
    const fvPatchFieldMapper& mapper
)
:
    fixedValueFvPatchVectorField(ptf, p, iF, mapper)
{}


Foam::corotWallVelocityFvPatchVectorField::corotWallVelocityFvPatchVectorField
(
    const corotWallVelocityFvPatchVectorField& ptf
)
:
    fixedValueFvPatchVectorField(ptf)
{}


Foam::corotWallVelocityFvPatchVectorField::corotWallVelocityFvPatchVectorField
(
    const corotWallVelocityFvPatchVectorField& ptf,
    const DimensionedField<vector, volMesh>& iF
)
:
    fixedValueFvPatchVectorField(ptf, iF)
{}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

void Foam::corotWallVelocityFvPatchVectorField::updateCoeffs()
{
    if (updated())
    {
        return;
    }

    const fvMesh& mesh = internalField().mesh();

    if
    (
        db().foundObject<surfaceScalarField>("corotMeshPhi")
     && db().foundObject<surfaceScalarField>("corotMeshPhi_0")
     && db().foundObject<uniformDimensionedScalarField>("corotDTheta")
     && db().foundObject<uniformDimensionedVectorField>("corotAxis")
     && db().foundObject<uniformDimensionedVectorField>("corotOrigin")
    )
    {
        const surfaceScalarField& E =
            db().lookupObject<surfaceScalarField>("corotMeshPhi");
        const surfaceScalarField& E0 =
            db().lookupObject<surfaceScalarField>("corotMeshPhi_0");
        const scalar dTheta =
            db().lookupObject<uniformDimensionedScalarField>("corotDTheta").value();
        const vector axis =
            db().lookupObject<uniformDimensionedVectorField>("corotAxis").value();
        const vector origin =
            db().lookupObject<uniformDimensionedVectorField>("corotOrigin").value();
        const volVectorField& U =
            db().lookupObject<volVectorField>(internalField().name());

        const fvPatch& p = patch();
        const vectorField& Cf = p.Cf();
        const quaternion q(axis, -dTheta);
        const tensor Rb(q.R());
        const scalar deltaT = mesh.time().deltaTValue();

        // the face centres one step back in the rotating basis
        vectorField Up(Cf.size());
        forAll(Up, i)
        {
            const vector r = Cf[i] - origin;
            Up[i] = (r - (Rb & r))/deltaT;
        }

        // the ddt scheme's combination of the entrainment flux
        // (backwardDdtScheme::meshPhi / EulerDdtScheme::meshPhi)
        scalarField phip(p.patchField<surfaceScalarField, scalar>(E));
        word ddtName;
        {
            ITstream& is = mesh.ddtScheme("ddt(" + U.name() + ')');
            is >> ddtName;
        }
        if (ddtName == "backward")
        {
            const scalar deltaT0 =
                (U.nOldTimes() < 2) ? GREAT : mesh.time().deltaT0Value();
            const scalar c000 = deltaT/(deltaT + deltaT0);
            const scalar cn0 = 1 + c000;
            const scalarField phip0(p.patchField<surfaceScalarField, scalar>(E0));
            phip = cn0*phip - c000*phip0;
        }
        else if (ddtName != "Euler")
        {
            FatalErrorInFunction
                << "corotWallVelocity: ddt(" << U.name() << ") scheme " << ddtName
                << " not supported (backward or Euler)" << exit(FatalError);
        }

        const vectorField n(p.nf());
        const scalarField& magSf = p.magSf();
        const scalarField Un(phip/(magSf + VSMALL));

        vectorField::operator=(Up + n*(Un - (n & Up)));
    }

    fixedValueFvPatchVectorField::updateCoeffs();
}


void Foam::corotWallVelocityFvPatchVectorField::write(Ostream& os) const
{
    fvPatchVectorField::write(os);
    this->writeEntry("value", os);
}


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
    makePatchTypeField
    (
        fvPatchVectorField,
        corotWallVelocityFvPatchVectorField
    );
}

// ************************************************************************* //
