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

Application
    resimQuantize

Group
    grpResimFoamUtilities

Description
    Block-floating-point quantization of a stored resimFoam extraction
    table, in place: every time frame of
    boundaryData/<patch>/<time>/<field> is re-written with quantized
    values.  Replaces the retired Python reference tools
    tools/quantize_field.py (rim face tables, -patch oldInternalFaces)
    and tools/quantize_ghost_field.py (mode-2 band, -patch ghostCells),
    bit-for-bit.

    The flat stream of stored doubles (vector components interleaved, not
    separated) is cut into blocks of -block consecutive values (default
    64).  Each block is scaled by its own s_b = max|x| and rounded to a
    (mant-1)-bit signed mantissa:

        q    = round(x/s_b * (2^(mant-1) - 1))     (round-half-to-even)
        xhat = q/(2^(mant-1) - 1) * s_b

    -mant 1 degenerates to sign-only coding: every value becomes
    sign(x) * mean|x| of its block.

    Frames are parsed as byte streams: the payload is the run of
    count*ncomp*8 bytes following the first '\n<count>\n(' marker and is
    reinterpreted as little-endian doubles; all surrounding bytes
    (FoamFile header, delimiters) are preserved verbatim.  This is
    correct for binary-format stores (the validated configuration) and
    for raw headerless bodies.  A frame whose FoamFile header declares
    format ascii is refused (v1.2; the Python reference transformed it blindly).

    Safety guards, checked per file before any write: the file must
    realpath-resolve inside the case, must not be a symlink, and must
    have hard-link count 1.  Run the tool only on an isolated copy of a
    store; any guard failure aborts loudly.

    The solver-validated recipes (mode-3 rim: U 6-bit + p 3-bit + static
    gradients; mode-2 band: vector-potential A 12-bit + p 8-bit) are
    documented in tools/README.md.  Do not quantize the band velocity U
    directly — use the divergence-safe vector-potential route
    (tools/potential/).

Usage
    \b resimQuantize -case <dir> -patch <name> -field <name>
                     -ncomp <n> -mant <bits> [-block <n>]

    Options:
      - \par -case \<dir\>
        Store case directory (contains constant/boundaryData)

      - \par -patch \<name\>
        Table directory below constant/boundaryData: oldInternalFaces
        (rim face tables) or ghostCells (mode-2 band)

      - \par -field \<name\>
        Table (field file) name: U, p, gradp, gradU, ...

      - \par -ncomp \<n\>
        Number of components per face value (1 scalar, 3 vector, 9 tensor)

      - \par -mant \<bits\>
        Mantissa bits; 1 = sign-only + per-block mean magnitude

      - \par -block \<n\>
        Block length in stored doubles (default 64)

See also
    resimStatic(1), resimInit(1), tools/README.md

\*---------------------------------------------------------------------------*/

#include "argList.H"
#include "resimStoreTables.H"

using namespace Foam;
using namespace Foam::resimStoreTables;

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

int main(int argc, char *argv[])
{
    argList::addNote
    (
        "Block-floating-point quantization of a resimFoam extraction store\n"
        "table, in place (bit-exact replacement for the retired\n"
        "tools/quantize_field.py and tools/quantize_ghost_field.py).\n"
        "\n"
        "Every frame boundaryData/<patch>/<time>/<field> is quantized over\n"
        "blocks of -block consecutive stored doubles with per-block max-abs\n"
        "scaling:  xhat = round(x/s*(2^(mant-1)-1))/(2^(mant-1)-1)*s,\n"
        "round-half-to-even; -mant 1 = sign-only + per-block mean magnitude.\n"
        "\n"
        "Guards on every file (abort before any write): must realpath-resolve\n"
        "inside the case, must not be a symlink, must have st_nlink == 1.\n"
        "Run only on an isolated copy of a store.\n"
        "\n"
        "Validated recipes (see tools/README.md): mode-3 rim 6/3/static/static;\n"
        "mode-2 band A12 + p8 (never quantize band U directly)."
    );

    argList::noParallel();
    argList::noFunctionObjects();

    argList::addOption
    (
        "patch",
        "name",
        "Table directory below constant/boundaryData "
        "(oldInternalFaces = rim face tables, ghostCells = mode-2 band)"
    );
    argList::addOption
    (
        "field",
        "name",
        "Table (field file) name to quantize: U, p, gradp, gradU, ..."
    );
    argList::addOption
    (
        "ncomp",
        "int",
        "Components per face value (1 scalar, 3 vector, 9 tensor)"
    );
    argList::addOption
    (
        "mant",
        "bits",
        "Mantissa bits; 1 = sign-only + per-block mean magnitude"
    );
    argList::addOption
    (
        "block",
        "int",
        "Block length in stored doubles (default: 64)"
    );

    // numpy-parity requires quiet IEEE inf/nan semantics on extreme data
    // (the Python reference tools never trap); disable SIGFPE trapping
    // before argList installs the signal handlers.
    setEnv("FOAM_SIGFPE", "false", true);

    #include "setRootCase.H"

    assertHostBinaryFormat();

    // ---- arguments -------------------------------------------------------
    word patch;
    word field;
    if (!args.readIfPresent("patch", patch))
    {
        FatalErrorInFunction
            << "Missing required option: -patch <name> "
            << "(oldInternalFaces or ghostCells)" << nl
            << "See 'resimQuantize -help'" << exit(FatalError);
    }
    if (!args.readIfPresent("field", field))
    {
        FatalErrorInFunction
            << "Missing required option: -field <name>" << nl
            << "See 'resimQuantize -help'" << exit(FatalError);
    }
    if (!args.found("ncomp") || !args.found("mant"))
    {
        FatalErrorInFunction
            << "Missing required option(s): -ncomp <n> and -mant <bits> "
            << "are both mandatory" << nl
            << "See 'resimQuantize -help'" << exit(FatalError);
    }

    const label ncomp = args.get<label>("ncomp");
    const label mant = args.get<label>("mant");
    const label block = args.getOrDefault<label>("block", 64);

    if (ncomp < 1)
    {
        FatalErrorInFunction
            << "-ncomp must be >= 1 (got " << ncomp << ")"
            << exit(FatalError);
    }
    if (mant < 1)
    {
        FatalErrorInFunction
            << "-mant must be >= 1 (got " << mant << "); "
            << "1 = sign-only, k >= 2 = (k-1)-bit signed mantissa"
            << exit(FatalError);
    }
    if (mant > 53)
    {
        WarningInFunction
            << "-mant " << mant << " exceeds double precision "
            << "(53 mantissa bits); the quantization is a near no-op" << nl;
    }
    if (block < 1)
    {
        FatalErrorInFunction
            << "-block must be >= 1 (got " << block << ")"
            << exit(FatalError);
    }

    // ---- store layout ----------------------------------------------------
    const fileName caseReal
    (
        resolvedPath(args.globalPath(), "case directory")
    );
    const fileName tableDir
    (
        caseReal/"constant"/"boundaryData"/patch
    );

    const fileNameList frames(frameTimes(tableDir));

    Info<< "Quantizing " << patch << "/" << field << " in " << caseReal << nl
        << "    frames: " << frames.size()
        << "  ncomp: " << ncomp
        << "  mant: " << mant
        << "  block: " << block << nl << endl;

    if (frames.empty())
    {
        WarningInFunction
            << "No time frames found under " << tableDir
            << " -- nothing to do" << nl;
    }

    // ---- quantize every frame in place -----------------------------------
    double errSum = 0.0;

    for (const fileName& t : frames)
    {
        const fileName dst(tableDir/t/field);

        guardStoreFile(caseReal, dst);

        frameFile f(readFrame(dst, ncomp));

        List<double> x;
        payloadDoubles(f, x);

        const List<double> x0(x);
        blockQuantize(x, mant, block);

        errSum += relativeError(x0, x);

        writeFrame(f, x);
    }

    const double meanErr =
        (frames.size() ? errSum/frames.size() : std::nan(""));

    Info<< patch << "/" << field << " block-" << mant << "bit: "
        << frames.size() << " frames, mean rel-err "
        << formatted("%.3e", meanErr).c_str()
        << " (guards passed)" << nl << endl;

    Info<< "End\n" << endl;

    return 0;
}


// ************************************************************************* //
