/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | www.openfoam.com
     \\/     M anipulation  |
-------------------------------------------------------------------------------
    Copyright (C) 2011-2017 OpenFOAM Foundation
    Copyright (C) 2019 OpenCFD Ltd.
    Copyright (C) 2024-2026 Alin-Adrian Anton <alin.anton@upt.ro>
-------------------------------------------------------------------------------
License
    This file is a derivative of OpenFOAM's pimpleFoam, modified as part of
    resimFoam.  It remains part of OpenFOAM.

    OpenFOAM is free software: you can redistribute it and/or modify it
    under the terms of the GNU General Public License as published by
    the Free Software Foundation, either version 3 of the License, or
    (at your option) any later version.

    OpenFOAM is distributed in the hope that it will be useful, but
    WITHOUT ANY WARRANTY; without even the implied warranty of
    MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the GNU
    General Public License for more details.

    You should have received a copy of the GNU General Public License
    along with OpenFOAM.  If not, see <http://www.gnu.org/licenses/>.

\*---------------------------------------------------------------------------*/

#include "createRDeltaT.H"

Info<< "Reading field p\n" << endl;
volScalarField p
(
    IOobject
    (
        "p",
        runTime.timeName(),
        mesh,
        IOobject::MUST_READ,
        IOobject::AUTO_WRITE
    ),
    mesh
);

Info<< "Reading field U\n" << endl;
volVectorField U
(
    IOobject
    (
        "U",
        runTime.timeName(),
        mesh,
        IOobject::MUST_READ,
        IOobject::AUTO_WRITE
    ),
    mesh
);

#include "createPhi.H"


label pRefCell = 0;
scalar pRefValue = 0.0;
setRefCell(p, pimple.dict(), pRefCell, pRefValue);
mesh.setFluxRequired(p.name());


singlePhaseTransportModel laminarTransport(U, phi);

// FROZEN SOURCE WALL-DISTANCE (strict-0 wall-distance-shadowing remedy).
// Must run BEFORE turbulenceModel::New: the SST-family constructor already
// evaluates F2(y) through correctNut().
#include "sourceWallDist.H"

autoPtr<incompressible::turbulenceModel> turbulence
(
    incompressible::turbulenceModel::New(U, phi, laminarTransport)
);

// Persistent HbyA field for function object access (e.g. resimExtract).
// The intermediate velocity u* is updated each PIMPLE iteration in pEqn.H.
volVectorField HbyA_stored
(
    IOobject
    (
        "HbyA",
        runTime.timeName(),
        mesh,
        IOobject::NO_READ,
        IOobject::AUTO_WRITE,
        IOobject::REGISTER
    ),
    mesh,
    dimensionedVector(dimVelocity, Zero)
);

// Persistent rAU field for function object access (ghost cell extraction).
// rAU = 1/UEqn.A() is updated each PIMPLE iteration in pEqn.H.
volScalarField rAU_stored
(
    IOobject
    (
        "rAU",
        runTime.timeName(),
        mesh,
        IOobject::NO_READ,
        IOobject::AUTO_WRITE,
        IOobject::REGISTER
    ),
    mesh,
    dimensionedScalar(dimTime, Zero)
);

#include "createMRF.H"
#include "createFvOptions.H"
#include "createRotatingFrame.H"

// stage 54: the source flux on the outer faces of a mode-2 band (active when constant/boundaryData/ghostOuterMap exists)
resimOuterFlux outerFlux(mesh);
