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
    Lightweight extraction region descriptor for cell selection.
    NOTE (main branch): the descriptor supports box and cylinder geometry, but
    extraction/init on this branch parse ONLY box windows; cylindrical windows
    live on the extend branch.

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
    enum Type { BOX };

    Type type;
    point p1, p2;      // box: min/max corners

    extractionRegion()
    :
        type(BOX),
        p1(Zero),
        p2(Zero)
    {}

    void init()
    {}

    bool contains(const point& pt) const
    {
        return boundBox(p1, p2).contains(pt);
    }

    point centre() const
    {
        return 0.5 * (p1 + p2);
    }

    word typeName() const
    {
        return "box";
    }
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
