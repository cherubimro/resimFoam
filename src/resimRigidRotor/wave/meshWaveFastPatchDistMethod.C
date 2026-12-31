/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | resimFoam: 4D simulation-window reconstruction
   \\    /   O peration     | built on OpenFOAM
    \\  /    A nd           | https://dev.cs.upt.ro/alin.anton/resimFoam
     \\/     M anipulation  |
-------------------------------------------------------------------------------
    Copyright (C) 2026 Alin-Adrian Anton <alin.anton@upt.ro>
    correct(y) derived from OpenFOAM meshWavePatchDistMethod,
    Copyright (C) 2015-2016 OpenFOAM Foundation, (C) 2020-2024 OpenCFD Ltd.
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

#include "meshWaveFastPatchDistMethod.H"
#include "patchWaveFast.H"
#include "FaceCellWaveFast.H"
#include "patchWave.H"
#include "fvMesh.H"
#include "volFields.H"
#include "emptyFvPatchFields.H"
#include "PstreamReduceOps.H"
#include "profiling.H"
#include "addToRunTimeSelectionTable.H"

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

namespace Foam
{
namespace patchDistMethods
{
    defineTypeNameAndDebug(meshWaveFast, 0);
    addToRunTimeSelectionTable(patchDistMethod, meshWaveFast, dictionary);
}
}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::patchDistMethods::meshWaveFast::meshWaveFast
(
    const dictionary& dict,
    const fvMesh& mesh,
    const labelHashSet& patchIDs
)
:
    meshWave(dict, mesh, patchIDs),
    verify_(dict.getOrDefault("verify", false)),
    report_(dict.getOrDefault("report", true)),
    verifyStock_(dict.getOrDefault("verifyStock", false))
{
    FaceCellWaveFastControl::skipAMI =
        dict.getOrDefault("debugSkipAMI", true);
    FaceCellWaveFastControl::amiFirst =
        dict.getOrDefault("debugAMIFirst", true);
    FaceCellWaveFastControl::detectSkips =
        dict.getOrDefault("debugDetectSkips", false);
    Info<< "    meshWaveFast: skipAMI " << FaceCellWaveFastControl::skipAMI
        << " amiFirst " << FaceCellWaveFastControl::amiFirst << nl;
    Info<< "    meshWaveFast: " << patchIDs_.size() << " seed patches";
    if (verify_)
    {
        Info<< ", verify against meshWave on every update";
    }
    Info<< nl;
    for (const label patchi : patchIDs_.sortedToc())
    {
        Info<< "        " << mesh.boundaryMesh()[patchi].name() << nl;
    }
    Info<< endl;
}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

bool Foam::patchDistMethods::meshWaveFast::correct(volScalarField& y)
{
    addProfiling(pdm, "meshWaveFast::correct");

    y = dimensionedScalar("yWall", dimLength, GREAT);

    // Calculate distance starting from patch faces
    patchWaveFast wave(mesh_, patchIDs_, correctWalls_);

    if (verifyStock_)
    {
        // Determinism of the stock algorithm: two stock waves
        patchWave ref1(mesh_, patchIDs_, correctWalls_);
        patchWave ref2(mesh_, patchIDs_, correctWalls_);
        label n = 0;
        scalar maxDiff = 0;
        forAll(ref1.distance(), celli)
        {
            const scalar d =
                mag(ref1.distance()[celli] - ref2.distance()[celli]);
            if (d > 0)
            {
                ++n;
                maxDiff = max(maxDiff, d);
            }
        }
        reduce(n, sumOp<label>());
        reduce(maxDiff, maxOp<scalar>());
        Info<< "meshWaveFast verifyStock: cells differing between two"
            << " stock meshWave runs = " << n << ", max |dy| = " << maxDiff
            << endl;
    }

    if (verify_)
    {
        // Stock algorithm for comparison
        patchWave ref(mesh_, patchIDs_, correctWalls_);

        scalar maxDiffCells = 0;
        scalar maxDiffPatches = 0;
        label nDiffCells = 0;

        const scalarField& a = wave.distance();
        const scalarField& b = ref.distance();
        forAll(a, celli)
        {
            const scalar d = mag(a[celli] - b[celli]);
            if (d > 0)
            {
                ++nDiffCells;
                maxDiffCells = max(maxDiffCells, d);
            }
        }
        forAll(wave.patchDistance(), patchi)
        {
            const scalarField& pa = wave.patchDistance()[patchi];
            const scalarField& pb = ref.patchDistance()[patchi];
            forAll(pa, i)
            {
                maxDiffPatches = max(maxDiffPatches, mag(pa[i] - pb[i]));
            }
        }
        reduce(maxDiffCells, maxOp<scalar>());
        reduce(maxDiffPatches, maxOp<scalar>());
        reduce(nDiffCells, sumOp<label>());

        Info<< "meshWaveFast verify: cells differing from meshWave = "
            << nDiffCells
            << ", max |dy| cells = " << maxDiffCells
            << ", max |dy| patches = " << maxDiffPatches
            << ", unset fast/ref = "
            << returnReduce(wave.nUnset(), sumOp<label>()) << "/"
            << returnReduce(ref.nUnset(), sumOp<label>())
            << endl;
    }

    if (report_)
    {
        const auto& s = wave.stats();
        Info<< "meshWaveFast: iterations " << s.nIterations
            << ", AMI exchanges " << s.nAMIExchangesDone
            << "/" << s.nAMIExchangesPossible
            << ", cell evaluations "
            << returnReduce(s.nCellEvals, sumOp<label>())
            << ", face evaluations "
            << returnReduce(s.nFaceEvals, sumOp<label>())
            << endl;
    }

    // Transfer cell values from wave into y
    y.transfer(wave.distance());

    // Transfer values on patches into boundaryField of y
    volScalarField::Boundary& ybf = y.boundaryFieldRef();

    forAll(ybf, patchi)
    {
        if (!isA<emptyFvPatchScalarField>(ybf[patchi]))
        {
            scalarField& waveFld = wave.patchDistance()[patchi];

            ybf[patchi].transfer(waveFld);
        }
    }

    // Make sure boundary values are up-to-date
    y.correctBoundaryConditions();

    // Transfer number of unset values
    nUnset_ = wave.nUnset();

    return nUnset_ > 0;
}


bool Foam::patchDistMethods::meshWaveFast::correct
(
    volScalarField& y,
    volVectorField& n
)
{
    Info<< "meshWaveFast: distance+normal requested (nRequired):"
        << " using the stock meshWave patchDataWave" << endl;

    return meshWave::correct(y, n);
}


// ************************************************************************* //
