/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | www.openfoam.com
     \\/     M anipulation  |
-------------------------------------------------------------------------------
    Copyright (C) 2024 OpenFOAM Foundation
-------------------------------------------------------------------------------
License
    This file is part of OpenFOAM.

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
