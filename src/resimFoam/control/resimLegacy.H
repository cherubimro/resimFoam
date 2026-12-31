/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | resimFoam: 4D simulation-window reconstruction
   \\    /   O peration     | built on OpenFOAM
    \\  /    A nd           | https://github.com/cherubimro/resimFoam
     \\/     M anipulation  |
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

Namespace
    Foam::resimLegacy

Description
    The compatibility switch of resimFoam v1.2.

    system/controlDict, top level:

        resimLegacy     true;

    makes every part of the code that changed numbers after v1.1 behave as
    the published v1.1 (the extraction, the window boundary conditions,
    pimpleFoamPrecise).  resimInit -legacy writes the v1.1 window entries
    and puts the switch into the window's controlDict.  Default: false.

    What the switch covers (each item also has its own key, given in
    brackets; an explicit key wins over the switch):

      - mode 3, the outflow rule of the velocity: with the memory of the
        face's own old values, as v1.1 (v1.2: variant C, no memory)
        [boundary entry: outflowMemory true];
      - the time tolerance of the table search of resimValue, resimTable
        and resimInletOutlet inside the table: none, as v1.1 (v1.2: half a
        replay step) [controlDict: resimEndTol 0]; past the ends of the
        table half a replay step holds in every mode (2026-12-08);
      - the restart guard of resimValue: the v1.1 test of addresses, which
        never fires (v1.2: the time indices of the two old levels);
      - the replay's ddtCorr: off (v1.2: on for internal-face windows and for
        rotating and co-rotating windows) [fvSolution PIMPLE: replayDdtCorr];
      - mode 2, the flux of the band cells' faces: the v1.1 flux, with the
        v1.1 disagreement of the two sides of a processor face (v1.2: bandFlux
        full, the pressure part restored on every face of a band cell;
        bandFlux legacy is the v1.1 flux made consistent across processor
        faces) [PIMPLE: bandFlux];
      - resimInit: no advance of the window start to the first store frame
        with a source snapshot (resimInit -legacy);
      - the search radius of the coarsening recipe of spatialInterpolation2D:
        passed unsquared to the octree, as v1.1 (v1.2: squared);
      - the extraction: scalar normal gradients along the source face normal
        (v1.2: the window's outward normal) [function object:
        normalGradientOrientation source], no neighbour tables
        [extractNeighbours false];
      - the time snap at the writes of a mode-2 or mode-3 replay: off, as
        v1.1 (v1.2: on; after a write the run continues from the written
        decimal time, as a restart does) [controlDict: resimTimeSnap].

    Other keys of v1.2 that are off by default and therefore need no
    compatibility switch: PIMPLE replayDdtCorrSteps N (a band replay with ddtCorr on
    its first N steps); boundary entry relativeFlux true (resimValue: the
    inflow / outflow decision by the flux relative to the moving faces, or
    to the co-rotating frame).

\*---------------------------------------------------------------------------*/

#ifndef resimLegacy_H
#define resimLegacy_H

#include "Time.H"
#include "Switch.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
namespace resimLegacy
{

//- controlDict resimLegacy (default false)
inline bool on(const Time& runTime)
{
    return runTime.controlDict().getOrDefault<Switch>("resimLegacy", false);
}

//- The end-of-window tolerance of the table search, as a fraction of the
//  replay time step: controlDict resimEndTol, default 0.5 (0 with resimLegacy)
inline scalar endTolFraction(const Time& runTime)
{
    return runTime.controlDict().getOrDefault<scalar>
    (
        "resimEndTol",
        on(runTime) ? scalar(0) : scalar(0.5)
    );
}

} // End namespace resimLegacy
} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
