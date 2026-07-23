/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | resimFoam: 4D simulation-window reconstruction
   \\    /   O peration     | built on OpenFOAM
    \\  /    A nd           | https://dev.cs.upt.ro/alin.anton/resimFoam
     \\/     M anipulation  |
-------------------------------------------------------------------------------
    Copyright (C) 2024-2026 Alin-Adrian Anton <alin.anton@upt.ro>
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

Description
    Lightweight extraction region descriptor for cell selection (box or cylinder).

\*---------------------------------------------------------------------------*/

#ifndef extractionRegion_H
#define extractionRegion_H

#include "boundBox.H"
#include "word.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

/*---------------------------------------------------------------------------*\
                     Struct extractionRegion Declaration
\*---------------------------------------------------------------------------*/

struct extractionRegion
{
    enum Type { BOX, CYLINDER };

    Type type;
    point p1, p2;      // box: min/max corners. cylinder: axis endpoints
    scalar radius;     // cylinder only

    // Computed for cylinder
    vector axis;       // p2 - p1 (unnormalized)
    scalar lengthSq;   // magSqr(axis)

    extractionRegion()
    :
        type(BOX),
        p1(Zero),
        p2(Zero),
        radius(0),
        axis(Zero),
        lengthSq(0)
    {}

    void init()
    {
        if (type == CYLINDER)
        {
            axis = p2 - p1;
            lengthSq = magSqr(axis);
        }
    }

    bool contains(const point& pt) const
    {
        if (type == BOX)
        {
            return boundBox(p1, p2).contains(pt);
        }
        // Cylinder: project onto axis, check axial + radial bounds
        vector d = pt - p1;
        scalar t = (d & axis) / lengthSq;
        if (t < -SMALL || t > 1 + SMALL) return false;
        vector proj = d - t * axis;
        return magSqr(proj) <= radius * radius;
    }

    point centre() const
    {
        return 0.5 * (p1 + p2);
    }

    word typeName() const
    {
        return (type == BOX) ? "box" : "cylinder";
    }
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
