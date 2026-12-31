/*---------------------------------------------------------------------------*\
    resimFoam | createRotatingFrame.H

    Optional steady rotating-frame support for co-rotating (Lagrangian)
    window replays: the subset mesh is static in the frame of the rotor,
    and the frame's body forces enter the equations as

        f = -2*Omega ^ u_rel  -  Omega ^ (Omega ^ (x - origin))

    The CORIOLIS part is applied through the rotatingFrameForce fvOption
    (a development line, with `centrifugal false;`).  The CENTRIFUGAL part is
    potential, f_c = grad(Pc) with Pc = 0.5*|Omega ^ (x-origin)|^2, and a
    cell-centred force cannot be discretely balanced by the pressure
    gradient (measured: linear-in-time spurious velocity, ~2% of the force
    in the mean, 10-15% in boundary corners; fixedFluxPressure inoperative
    because a cell source never reaches wall-face fluxes).  It is therefore treated at
    FACES, analogous to gravity's ghf/p_rgh treatment: the analytic
    potential's snGrad enters phiHbyA (and the U reconstruction) so that
    the discrete equilibrium  p = Pc + const,  u_rel = 0  is exact by
    construction.

    Controlled by the optional dictionary constant/rotatingFrameProperties:

        active  true;
        origin  (0 0 0);
        axis    (0 0 1);       // normalised internally
        omega   -34.826;       // rad/s, sign = sense of rotation

    Absent dictionary (or active false) => rotFrameActive = false and the
    solver behaves bit-identically to the unmodified code path.

    IMPORTANT: omega/axis/origin must match, bit-exactly, the values used
    by the store frame-transform (makeRotorFrameStore.py) — single source
    of truth is the source case's constant/dynamicMeshDict, propagated
    through the store header.
\*---------------------------------------------------------------------------*/

bool rotFrameActive = false;
vector rotFrameOrigin(Zero);
vector rotFrameAxis(0, 0, 1);
scalar rotFrameOmegaMag = 0;
vector rotFrameAxisRaw(0, 0, 1);   // as written in the dictionary (for the
                                   // bit-exact store hard check below)

{
    IOobject rotFrameHdr
    (
        "rotatingFrameProperties",
        runTime.constant(),
        mesh,
        IOobject::MUST_READ,
        IOobject::NO_WRITE
    );

    if (rotFrameHdr.typeHeaderOk<IOdictionary>(true))
    {
        IOdictionary rotFrameDict(rotFrameHdr);

        rotFrameActive =
            rotFrameDict.getOrDefault<Switch>("active", Switch::ON);

        if (rotFrameActive)
        {
            rotFrameOrigin = rotFrameDict.get<vector>("origin");
            rotFrameAxisRaw = rotFrameDict.get<vector>("axis");
            rotFrameAxis   = normalised(rotFrameAxisRaw);
            rotFrameOmegaMag = rotFrameDict.get<scalar>("omega");
        }
    }
}

const vector rotFrameOmega(rotFrameOmegaMag*rotFrameAxis);

// --- HARD startup check against a frame-transformed store (spec point 5) --
// makeRotorFrameStore.py writes constant/boundaryData/frameTransform AND
// constant/rotatingFrameProperties from the same strings, so a match here is
// bit-exact by construction; any mismatch means somebody retyped values by
// hand — refuse to run (a wrong omega mis-rotates the window against its
// own data, with the error growing linearly in time).
{
    const fileName rotFrameFtPath
    (
        runTime.rootPath()/runTime.globalCaseName()
       /"constant"/"boundaryData"/"frameTransform"
    );

    if (isFile(rotFrameFtPath))
    {
        IFstream ftIs(rotFrameFtPath);
        dictionary ftDict;
        ftDict.read(ftIs);

        if (ftDict.getOrDefault<Switch>("frameTransformed", Switch::OFF))
        {
            if (!rotFrameActive)
            {
                FatalErrorInFunction
                    << "The store in constant/boundaryData is"
                    << " FRAME-TRANSFORMED (" << rotFrameFtPath << ")"
                    << " but constant/rotatingFrameProperties is absent"
                    << " or inactive." << nl
                    << "A co-rotating store must be replayed in the"
                    << " rotating frame." << nl
                    << exit(FatalError);
            }

            const scalar ftOmega = ftDict.get<scalar>("omega");
            const vector ftAxis = ftDict.get<vector>("axis");
            const vector ftOrigin = ftDict.get<vector>("origin");

            if
            (
                ftOmega != rotFrameOmegaMag
             || ftAxis != rotFrameAxisRaw
             || ftOrigin != rotFrameOrigin
            )
            {
                FatalErrorInFunction
                    << "rotatingFrameProperties disagrees with the store's"
                    << " frameTransform header (bit-exact comparison):" << nl
                    << "    rotatingFrameProperties: omega "
                    << rotFrameOmegaMag << ", axis " << rotFrameAxisRaw
                    << ", origin " << rotFrameOrigin << nl
                    << "    frameTransform:          omega " << ftOmega
                    << ", axis " << ftAxis << ", origin " << ftOrigin << nl
                    << "The store was transformed with the header's values;"
                    << " never retype them — regenerate"
                    << " the store and rotatingFrameProperties with resimRotorFrame"
                    << nl << exit(FatalError);
            }

            Info<< "Rotating frame: store frameTransform header matches"
                << " rotatingFrameProperties (bit-exact)" << endl;
        }
    }
}

// Analytic centrifugal potential Pc = 0.5*|Omega ^ (x - origin)|^2,
// evaluated at cell centres AND at boundary-face centres, so that
// fvc::snGrad(Pc) carries the true wall-normal force flux on every
// boundary face (this is what a cell-centred fvOption force can never
// deliver).  Constraint patches (processor, empty, ...) keep their
// constraint types and are left to evaluate() — the analytic fill below
// skips coupled patches.
volScalarField rotFramePc
(
    IOobject
    (
        "rotFramePc",
        runTime.timeName(),
        mesh,
        IOobject::NO_READ,
        IOobject::NO_WRITE
    ),
    mesh,
    dimensionedScalar(sqr(dimVelocity), Zero),
    "calculated"
);

if (rotFrameActive)
{
    const vectorField& C = mesh.C().primitiveField();
    scalarField& PcI = rotFramePc.primitiveFieldRef();
    forAll(PcI, celli)
    {
        PcI[celli] =
            0.5*magSqr(rotFrameOmega ^ (C[celli] - rotFrameOrigin));
    }

    volScalarField::Boundary& Pcbf = rotFramePc.boundaryFieldRef();
    forAll(Pcbf, patchi)
    {
        if (Pcbf[patchi].coupled())
        {
            continue;
        }

        const vectorField& Cf = mesh.Cf().boundaryField()[patchi];
        forAll(Pcbf[patchi], facei)
        {
            Pcbf[patchi][facei] =
                0.5*magSqr(rotFrameOmega ^ (Cf[facei] - rotFrameOrigin));
        }
    }

    rotFramePc.correctBoundaryConditions();

    Info<< "Rotating frame ACTIVE: Omega = " << rotFrameOmega
        << " rad/s about origin " << rotFrameOrigin << nl
        << "    centrifugal potential treated at faces (well-balanced); "
        << "supply Coriolis via rotatingFrameForce fvOption with "
        << "'centrifugal false;'" << endl;
}

// Face flux of the centrifugal potential, snGrad(Pc)*|Sf|.  Constant on a
// static mesh: computed once here.  Uses the same snGrad scheme as the
// pressure, so the equilibrium p = Pc + const solves the pressure
// equation exactly, face by face.
surfaceScalarField rotFrameSgPcMagSf
(
    IOobject
    (
        "rotFrameSgPcMagSf",
        runTime.timeName(),
        mesh,
        IOobject::NO_READ,
        IOobject::NO_WRITE
    ),
    fvc::snGrad(rotFramePc)*mesh.magSf()
);

// ************************************************************************* //
