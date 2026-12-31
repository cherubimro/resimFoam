/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | resimFoam: 4D simulation-window reconstruction
   \\    /   O peration     | built on OpenFOAM
    \\  /    A nd           | https://github.com/cherubimro/resimFoam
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
    Lightweight extraction region descriptor for cell selection (box, cylinder,
    planes or cellZone).

\*---------------------------------------------------------------------------*/

#ifndef extractionRegion_H
#define extractionRegion_H

#include "boundBox.H"
#include "word.H"
#include "List.H"
#include "point.H"
#include "error.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

/*---------------------------------------------------------------------------*\
                     Struct extractionRegion Declaration
\*---------------------------------------------------------------------------*/

struct extractionRegion
{
    enum Type { BOX, CYLINDER, CELLZONE, PLANES };

    Type type;
    point p1, p2;      // box: min/max corners. cylinder: axis endpoints
    scalar radius;     // cylinder only
    word zoneName;     // cellZone only: selection by a mesh cellZone (topoSet)

    // planes only (v1.2): the window is the intersection of half-spaces.
    // Every plane is given by a point on it and its normal pointing OUT of
    // the window; a point is inside when (pt - point) & normal <= 0 for all.
    // One plane: everything on one side of it; two: a slab or a wedge; ...
    // six: a box (any orientation).  The source's own boundary closes the
    // window where no plane does.
    List<point> planePoints;
    List<vector> planeNormals;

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
        if (type == CELLZONE)
        {
            FatalErrorInFunction
                << "contains() is undefined for a cellZone region "
                << "(selection is by zone membership, not geometry)"
                << abort(FatalError);
        }
        if (type == BOX)
        {
            return boundBox(p1, p2).contains(pt);
        }
        if (type == PLANES)
        {
            forAll(planePoints, k)
            {
                if (((pt - planePoints[k]) & planeNormals[k]) > 1e-12) return false;
            }
            return true;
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
        if (type == PLANES)
        {
            FatalErrorInFunction
                << "centre() is undefined for a region given by planes "
                << "(it may be unbounded); use the centroid of its cells"
                << abort(FatalError);
        }
        if (type == CELLZONE)
        {
            FatalErrorInFunction
                << "centre() is undefined for a cellZone region; "
                << "compute the zone centroid from the mesh instead"
                << abort(FatalError);
        }
        return 0.5 * (p1 + p2);
    }

    word typeName() const
    {
        return (type == BOX) ? "box"
             : (type == CYLINDER) ? "cylinder"
             : (type == PLANES) ? "planes" : "cellZone";
    }
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
