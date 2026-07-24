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

// Persistent HbyA field for function object access (e.g. spaceTimeWindowExtract).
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
