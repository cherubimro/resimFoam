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

\*---------------------------------------------------------------------------*/

#include "multiMotionRigidRotorFvMesh.H"
#include "rigidRotorFvGeometryScheme.H"
#include "solidBodyMotionSolver.H"
#include "solidBodyMotionFunction.H"
#include "wallDist.H"
#include "addToRunTimeSelectionTable.H"
#include "volFields.H"
#include "bitSet.H"
#include "syncTools.H"
#include "profiling.H"

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

namespace Foam
{
    defineTypeNameAndDebug(multiMotionRigidRotorFvMesh, 0);
    addToRunTimeSelectionTable
    (
        dynamicFvMesh,
        multiMotionRigidRotorFvMesh,
        IOobject
    );
    addToRunTimeSelectionTable
    (
        dynamicFvMesh,
        multiMotionRigidRotorFvMesh,
        doInit
    );
}


// * * * * * * * * * * * * * Private Member Functions  * * * * * * * * * * * //

void Foam::multiMotionRigidRotorFvMesh::installRigidGeometry
(
    const label zonei,
    const dictionary& dict
)
{
    const motionSolver& ms = motionPtr_[zonei];

    const auto* sbPtr = isA<solidBodyMotionSolver>(ms);
    if (!sbPtr)
    {
        FatalIOErrorInFunction(dict)
            << "rigidGeometry requires the solidBody motion solver, entry "
            << names_[zonei] << " uses " << ms.type()
            << exit(FatalIOError);
    }
    const solidBodyMotionSolver& sb = *sbPtr;

    // The points the solver transforms must be exactly the points this
    // mesh takes from it
    if (!sb.moveAllCells() && sb.pointIDs() != pointIDs_[zonei])
    {
        FatalIOErrorInFunction(dict)
            << "The point set of the solidBody solver of entry "
            << names_[zonei] << " (" << sb.pointIDs().size()
            << " points) differs from the point set of the cellZone ("
            << pointIDs_[zonei].size() << " points)"
            << exit(FatalIOError);
    }

    // Same motion function (same dictionary) as the solver
    autoPtr<solidBodyMotionFunction> sbmf
    (
        solidBodyMotionFunction::New(ms.coeffDict(), time())
    );

    tmp<fvGeometryScheme> scheme
    (
        new rigidRotorFvGeometryScheme
        (
            *this,
            dict.subOrEmptyDict("rigidGeometryCoeffs"),
            pointIDs_[zonei],   // the points this mesh takes from the solver
            sb.points0(),
            std::move(sbmf)
        )
    );

    surfaceInterpolation::geometry(scheme);

    Info<< "multiMotionRigidRotorFvMesh: rigid geometry installed for entry "
        << names_[zonei] << endl;
}


void Foam::multiMotionRigidRotorFvMesh::reportWallDist() const
{
    const auto* wdPtr = thisDb().cfindObject<wallDist>("wallDist");

    if (!wdPtr)
    {
        Info<< "multiMotionRigidRotorFvMesh: no wallDist MeshObject yet"
            << " (the turbulence model will create its own)" << endl;
        return;
    }

    const labelHashSet& ids = wdPtr->patchIDs();

    Info<< "multiMotionRigidRotorFvMesh: a wallDist MeshObject already"
        << " exists (created by a motion diffusivity); the turbulence"
        << " model will share it. It is seeded from " << ids.size()
        << " patches:";
    for (const label patchi : ids.sortedToc())
    {
        Info<< ' ' << boundaryMesh()[patchi].name();
    }
    Info<< endl;
}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::multiMotionRigidRotorFvMesh::multiMotionRigidRotorFvMesh
(
    const IOobject& io,
    const bool doInit
)
:
    dynamicFvMesh(io, doInit),
    motionPtr_(),
    pointIDs_(),
    names_(),
    frozen_(),
    checkInterval_(),
    rigidZonei_(-1)
{
    if (doInit)
    {
        init(false);    // do not initialise lower levels
    }
}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

bool Foam::multiMotionRigidRotorFvMesh::init(const bool doInit)
{
    if (doInit)
    {
        dynamicFvMesh::init(doInit);
    }

    IOdictionary dynDict
    (
        IOobject
        (
            "dynamicMeshDict",
            time().constant(),
            *this,
            IOobject::MUST_READ_IF_MODIFIED,
            IOobject::NO_WRITE,
            IOobject::NO_REGISTER
        )
    );
    const dictionary& dynamicMeshCoeffs = dynDict.subDict(typeName + "Coeffs");

    motionPtr_.resize(dynamicMeshCoeffs.size());
    pointIDs_.resize(dynamicMeshCoeffs.size());
    names_.resize(dynamicMeshCoeffs.size());
    frozen_.resize(dynamicMeshCoeffs.size(), false);
    checkInterval_.resize(dynamicMeshCoeffs.size(), 0);

    label zonei = 0;

    bitSet movePts;

    for (const entry& dEntry : dynamicMeshCoeffs)
    {
        if (dEntry.isDict())
        {
            const dictionary& subDict = dEntry.dict();

            wordRe cellZoneName;
            subDict.readEntry("cellZone", cellZoneName);

            labelList zoneIDs = cellZones().indices(cellZoneName);

            if (zoneIDs.empty())
            {
                FatalIOErrorInFunction(dynamicMeshCoeffs)
                    << "No matching cellZones: " << cellZoneName << nl
                    << "    Valid zones : "
                    << flatOutput(cellZones().names()) << nl
                    << "    Valid groups: "
                    << flatOutput(cellZones().groupNames())
                    << nl
                    << exit(FatalIOError);
            }

            IOobject io(dynDict, IOobject::NO_READ, IOobject::NO_WRITE);

            motionPtr_.set
            (
                zonei,
                motionSolver::New
                (
                    *this,
                    IOdictionary(io, subDict)
                )
            );

            movePts.reset();
            movePts.resize(nPoints());

            for (const label zoneID : zoneIDs)
            {
                for (const label celli : cellZones()[zoneID])
                {
                    for (const label facei : cells()[celli])
                    {
                        movePts.set(faces()[facei]);
                    }
                }
            }

            syncTools::syncPointList
            (
                *this, movePts, orEqOp<unsigned int>(), 0u
            );

            pointIDs_[zonei] = movePts.sortedToc();
            names_[zonei] = dEntry.keyword();
            frozen_[zonei] = subDict.getOrDefault("frozen", false);
            checkInterval_[zonei] =
                subDict.getOrDefault<label>("checkInterval", 0);

            Info<< "Applying motionSolver " << motionPtr_[zonei].type()
                << " to "
                << returnReduce(pointIDs_[zonei].size(), sumOp<label>())
                << " points of cellZone " << cellZoneName;
            if (frozen_[zonei])
            {
                Info<< " [frozen: points kept, solver not called";
                if (checkInterval_[zonei] > 0)
                {
                    Info<< ", checked every " << checkInterval_[zonei]
                        << " steps";
                }
                Info<< "]";
            }
            Info<< endl;

            if (subDict.getOrDefault("rigidGeometry", false))
            {
                if (rigidZonei_ != -1)
                {
                    FatalIOErrorInFunction(subDict)
                        << "Only one entry may use rigidGeometry"
                        << exit(FatalIOError);
                }
                if (frozen_[zonei])
                {
                    FatalIOErrorInFunction(subDict)
                        << "An entry cannot be both frozen and rigidGeometry"
                        << exit(FatalIOError);
                }
                rigidZonei_ = zonei;
                installRigidGeometry(zonei, subDict);
            }

            ++zonei;
        }
    }
    motionPtr_.resize(zonei);
    pointIDs_.resize(zonei);
    names_.resize(zonei);
    frozen_.resize(zonei);
    checkInterval_.resize(zonei);

    reportWallDist();

    return true;
}


bool Foam::multiMotionRigidRotorFvMesh::update()
{
    addProfiling(mm, "multiMotionRigidRotor.update");

    pointField transformedPts(points());

    forAll(motionPtr_, zonei)
    {
        const labelList& zonePoints = pointIDs_[zonei];

        if (frozen_[zonei])
        {
            if
            (
                checkInterval_[zonei] > 0
             && (time().timeIndex() % checkInterval_[zonei]) == 0
            )
            {
                addProfiling(mmc, "motionSolver.frozenCheck.", names_[zonei]);

                const pointField newPoints(motionPtr_[zonei].newPoints());

                scalar maxDisp = 0;
                for (const label pointi : zonePoints)
                {
                    maxDisp = max
                    (
                        maxDisp,
                        mag(newPoints[pointi] - transformedPts[pointi])
                    );
                }
                reduce(maxDisp, maxOp<scalar>());

                Info<< "multiMotionRigidRotorFvMesh: frozen entry "
                    << names_[zonei] << ": the solver would move its points"
                    << " by at most " << maxDisp << endl;

                if (maxDisp > SMALL)
                {
                    WarningInFunction
                        << "Frozen entry " << names_[zonei]
                        << " is not static: max displacement " << maxDisp
                        << endl;
                }
            }
            continue;
        }

        addProfiling(mms, "motionSolver.", names_[zonei]);

        const pointField newPoints(motionPtr_[zonei].newPoints());

        for (const label pointi : zonePoints)
        {
            transformedPts[pointi] = newPoints[pointi];
        }
    }

    {
        addProfiling(mmm, "fvMesh.movePoints");
        fvMesh::movePoints(transformedPts);
    }

    static bool hasWarned = false;

    volVectorField* Uptr = getObjectPtr<volVectorField>("U");

    if (Uptr)
    {
        Uptr->correctBoundaryConditions();
    }
    else if (!hasWarned)
    {
        hasWarned = true;

        WarningInFunction
            << "Did not find volVectorField U."
            << " Not updating U boundary conditions." << endl;
    }

    return true;
}


// ************************************************************************* //
