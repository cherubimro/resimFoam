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

InlineFunction
    Foam::resimMetadataString

Description
    Read an extractionMetadata entry as text, whatever token type it holds.

    These entries do not round-trip through a single type.  resimExtract
    writes openfoamVersion as word(foamVersion::version); on the ESI line that
    string is now purely numeric ("2512"), so it is emitted unquoted and reads
    back as a label token.  A plain get<word>() then aborts with

        Wrong token type - expected word, found on line 12: int32 2512

    on every store this OpenFOAM produces, while accepting the "v1912"-style
    values older releases wrote.  Reading tolerantly rather than rewriting the
    entry keeps already-extracted stores usable, which matters because they are
    expensive to regenerate.

    These values are diagnostic -- printed, never branched on -- so rendering
    whatever is there is strictly better than making the reader's expectation
    the arbiter of whether a store can be opened.

\*---------------------------------------------------------------------------*/

#ifndef resimMetadataString_H
#define resimMetadataString_H

#include "dictionary.H"
#include "ITstream.H"
#include "token.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

inline string resimMetadataString
(
    const dictionary& dict,
    const word& key,
    const string& defaultValue = "unknown"
)
{
    const entry* eptr = dict.findEntry(key, keyType::LITERAL);

    if (!eptr)
    {
        return defaultValue;
    }

    const ITstream& is = eptr->stream();

    if (is.empty())
    {
        return defaultValue;
    }

    const token& tok = is[0];

    if (tok.isWord())
    {
        return tok.wordToken();
    }
    if (tok.isString())
    {
        return tok.stringToken();
    }
    if (tok.isLabel())
    {
        return name(tok.labelToken());
    }
    if (tok.isScalar())
    {
        return name(tok.scalarToken());
    }

    return defaultValue;
}

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
