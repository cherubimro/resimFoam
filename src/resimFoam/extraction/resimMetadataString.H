/*---------------------------------------------------------------------------*\
    Copyright (C) 2026 resimFoam authors
    This file is part of resimFoam, distributed under the terms of the
    GNU General Public License version 3 (see COPYING).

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
