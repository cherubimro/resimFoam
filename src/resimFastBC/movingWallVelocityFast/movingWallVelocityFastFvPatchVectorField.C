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

\*---------------------------------------------------------------------------*/

#include "movingWallVelocityFastFvPatchVectorField.H"
#include "addToRunTimeSelectionTable.H"
#include "volFields.H"
#include "surfaceFields.H"
#include "fvMesh.H"
#include "ITstream.H"

// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::movingWallVelocityFastFvPatchVectorField::
movingWallVelocityFastFvPatchVectorField
(
    const fvPatch& p,
    const DimensionedField<vector, volMesh>& iF
)
:
    movingWallVelocityFvPatchVectorField(p, iF)
{}


Foam::movingWallVelocityFastFvPatchVectorField::
movingWallVelocityFastFvPatchVectorField
(
    const fvPatch& p,
    const DimensionedField<vector, volMesh>& iF,
    const dictionary& dict
)
:
    movingWallVelocityFvPatchVectorField(p, iF, dict)
{}


Foam::movingWallVelocityFastFvPatchVectorField::
movingWallVelocityFastFvPatchVectorField
(
    const movingWallVelocityFastFvPatchVectorField& ptf,
    const fvPatch& p,
    const DimensionedField<vector, volMesh>& iF,
    const fvPatchFieldMapper& mapper
)
:
    movingWallVelocityFvPatchVectorField(ptf, p, iF, mapper)
{}


Foam::movingWallVelocityFastFvPatchVectorField::
movingWallVelocityFastFvPatchVectorField
(
    const movingWallVelocityFastFvPatchVectorField& ptf
)
:
    // OpenFOAM v2606 has no plain copy constructor of the base class
    movingWallVelocityFvPatchVectorField(ptf, ptf.internalField())
{}


Foam::movingWallVelocityFastFvPatchVectorField::
movingWallVelocityFastFvPatchVectorField
(
    const movingWallVelocityFastFvPatchVectorField& ptf,
    const DimensionedField<vector, volMesh>& iF
)
:
    movingWallVelocityFvPatchVectorField(ptf, iF)
{}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

bool Foam::movingWallVelocityFastFvPatchVectorField::patchMeshPhi
(
    scalarField& phip
) const
{
    const fvMesh& mesh = internalField().mesh();
    const label patchi = patch().index();

    // The ddt scheme of U (first word of the fvSchemes entry)
    ITstream& is = mesh.ddtScheme("ddt(" + internalField().name() + ')');
    const word schemeName(is);

    const surfaceScalarField& meshPhi = mesh.phi();

    if (schemeName == "Euler")
    {
        // EulerDdtScheme::meshPhi(vf) = mesh.phi()
        phip = meshPhi.boundaryField()[patchi];
        return true;
    }
    else if (schemeName == "backward")
    {
        // backwardDdtScheme::meshPhi(vf):
        //   coefftn_0*mesh.phi() - coefft0_00*mesh.phi().oldTime()
        // with deltaT0 = GREAT while timeIndex < 2 (deltaT0_(vf))
        const scalar deltaT = mesh.time().deltaTValue();
        const scalar deltaT0 =
        (
            mesh.time().timeIndex() < 2
          ? GREAT
          : mesh.time().deltaT0Value()
        );
        const scalar coefft0_00 = deltaT/(deltaT + deltaT0);
        const scalar coefftn_0 = 1 + coefft0_00;

        // the same per-face expression (and operation order) as the
        // full-field evaluation of the stock scheme
        phip =
            coefftn_0*meshPhi.boundaryField()[patchi]
          - coefft0_00*meshPhi.oldTime().boundaryField()[patchi];
        return true;
    }

    return false;
}


Foam::tmp<Foam::vectorField>
Foam::movingWallVelocityFastFvPatchVectorField::UwallFast() const
{
    const fvMesh& mesh = internalField().mesh();
    const fvPatch& p = patch();
    const polyPatch& pp = p.patch();
    const pointField& oldPoints = mesh.oldPoints();

    vectorField oldFc(pp.size());

    forAll(oldFc, i)
    {
        oldFc[i] = pp[i].centre(oldPoints);
    }

    const scalar deltaT = mesh.time().deltaTValue();

    const vectorField Up((pp.faceCentres() - oldFc)/deltaT);

    scalarField phip(pp.size());
    if (!patchMeshPhi(phip))
    {
        // unknown ddt scheme: stock evaluation (full-field meshPhi)
        return Uwall();
    }

    const vectorField n(p.nf());
    const scalarField& magSf = p.magSf();
    tmp<scalarField> Un = phip/(magSf + VSMALL);

    return (Up + n*(Un - (n & Up)));
}


void Foam::movingWallVelocityFastFvPatchVectorField::updateCoeffs()
{
    if (updated())
    {
        return;
    }

    const fvMesh& mesh = internalField().mesh();

    if (mesh.moving())
    {
        const vectorField uwall(UwallFast());
        vectorField::operator=(uwall);
    }

    fixedValueFvPatchVectorField::updateCoeffs();
}


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
    makePatchTypeField
    (
        fvPatchVectorField,
        movingWallVelocityFastFvPatchVectorField
    );
}

// ************************************************************************* //
