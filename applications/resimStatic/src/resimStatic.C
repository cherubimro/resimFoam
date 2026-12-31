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
    resimStatic

Group
    grpResimFoamUtilities

Description
    Replace every time frame of a stored resimFoam extraction table,
    boundaryData/<patch>/<time>/<field>, with the TIME-MEAN field, in
    place.  Replaces the retired Python reference tools
    tools/static_field.py and tools/static_gradU.py, bit-for-bit
    (static_gradU.py == resimStatic -field gradU -ncomp 3).

    Used for the static-gradient arms of the mode-3 campaign: static
    gradp and static gradU are part of the validated 6/3/static/static
    winner — a single mean field replaces the whole gradient time
    series (see tools/README.md).

    The mean is accumulated element-wise over the frames in time order
    and divided by the frame count; every frame's payload window is then
    overwritten with the identical mean field.  A sampled fluctuation
    fraction sum((x - mean)^2)/sum(x^2) over every 10th frame is
    reported for context before writing.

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

Usage
    \b resimStatic -case <dir> -field <name> -ncomp <n> [-patch <name>]

    Options:
      - \par -case \<dir\>
        Store case directory (contains constant/boundaryData)

      - \par -field \<name\>
        Table (field file) name: gradp, gradU, U, p, ...

      - \par -ncomp \<n\>
        Number of components per face value (1 scalar, 3 vector, 9 tensor)

      - \par -patch \<name\>
        Table directory below constant/boundaryData
        (default: oldInternalFaces)

See also
    resimQuantize(1), resimInit(1), tools/README.md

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
        "Replace every stored frame of a resimFoam extraction table with the\n"
        "TIME-MEAN field, in place (bit-exact replacement for the retired\n"
        "tools/static_field.py and tools/static_gradU.py).\n"
        "\n"
        "The mean over all frames of boundaryData/<patch>/<time>/<field> is\n"
        "accumulated in time order and written back into every frame; the\n"
        "sampled fluctuation fraction is reported for context.  Static gradp\n"
        "and static gradU are part of the validated mode-3 6/3/static/static\n"
        "recipe (see tools/README.md).\n"
        "\n"
        "Guards on every file (abort before any write): must realpath-resolve\n"
        "inside the case, must not be a symlink, must have st_nlink == 1.\n"
        "Run only on an isolated copy of a store."
    );

    argList::noParallel();
    argList::noFunctionObjects();

    argList::addOption
    (
        "field",
        "name",
        "Table (field file) name to replace by its time mean: "
        "gradp, gradU, U, p, ..."
    );
    argList::addOption
    (
        "ncomp",
        "int",
        "Components per face value (1 scalar, 3 vector, 9 tensor)"
    );
    argList::addOption
    (
        "patch",
        "name",
        "Table directory below constant/boundaryData "
        "(default: oldInternalFaces)"
    );

    // numpy-parity requires quiet IEEE inf/nan semantics on extreme data
    // (the Python reference tools never trap); disable SIGFPE trapping
    // before argList installs the signal handlers.
    setEnv("FOAM_SIGFPE", "false", true);

    #include "setRootCase.H"

    assertHostBinaryFormat();

    // ---- arguments -------------------------------------------------------
    word field;
    if (!args.readIfPresent("field", field))
    {
        FatalErrorInFunction
            << "Missing required option: -field <name>" << nl
            << "See 'resimStatic -help'" << exit(FatalError);
    }
    if (!args.found("ncomp"))
    {
        FatalErrorInFunction
            << "Missing required option: -ncomp <n>" << nl
            << "See 'resimStatic -help'" << exit(FatalError);
    }

    const label ncomp = args.get<label>("ncomp");
    const word patch =
        args.getOrDefault<word>("patch", "oldInternalFaces");

    if (ncomp < 1)
    {
        FatalErrorInFunction
            << "-ncomp must be >= 1 (got " << ncomp << ")"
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

    Info<< "Time-mean replacement of " << patch << "/" << field
        << " in " << caseReal << nl
        << "    frames: " << frames.size()
        << "  ncomp: " << ncomp << nl << endl;

    if (frames.empty())
    {
        FatalErrorInFunction
            << "No time frames found under " << tableDir
            << exit(FatalError);
    }

    // Loads one frame, enforcing the exact declared payload size
    // (the reference reshape(n, NC) would have raised on a shortfall)
    auto loadFrame =
        [&](const fileName& t, List<double>& x) -> frameFile
        {
            const fileName dst(tableDir/t/field);
            frameFile f(readFrame(dst, ncomp));

            if (uint64_t(f.nDoubles) != f.declaredCount*uint64_t(ncomp))
            {
                FatalErrorInFunction
                    << "ABORT: '" << dst << "' declares "
                    << label(f.declaredCount) << " x " << ncomp
                    << " values but only " << label(f.nDoubles)
                    << " doubles are present in the payload window"
                    << exit(FatalError);
            }

            payloadDoubles(f, x);
            return f;
        };

    // ---- pass 1: element-wise time mean, accumulated in time order -------
    List<double> acc;
    List<double> x;

    for (const fileName& t : frames)
    {
        loadFrame(t, x);

        if (acc.empty())
        {
            acc = x;
        }
        else
        {
            if (acc.size() != x.size())
            {
                FatalErrorInFunction
                    << "ABORT: frame " << t << " of " << patch << "/" << field
                    << " holds " << x.size()
                    << " doubles; previous frames hold " << acc.size()
                    << " -- the table is inconsistent"
                    << exit(FatalError);
            }
            forAll(acc, i)
            {
                acc[i] += x[i];
            }
        }
    }

    List<double> mean(std::move(acc));
    {
        const double nFrames = double(frames.size());
        forAll(mean, i)
        {
            mean[i] /= nFrames;
        }
    }

    // ---- fluctuation fraction over every 10th frame (diagnostic) ---------
    {
        double num = 0.0;
        double den = 0.0;
        for (label i = 0; i < frames.size(); i += 10)
        {
            loadFrame(frames[i], x);
            forAll(x, j)
            {
                const double d = x[j] - mean[j];
                num += d*d;
                den += x[j]*x[j];
            }
        }
        const double frac = num/den;

        Info<< patch << "/" << field << " fluctuation fraction (sampled): "
            << formatted("%.3f", frac).c_str()
            << " (time-mean holds "
            << formatted("%.3f", 1.0 - frac).c_str()
            << ")" << nl << endl;
    }

    // ---- pass 2: overwrite every frame with the mean ---------------------
    for (const fileName& t : frames)
    {
        const fileName dst(tableDir/t/field);

        guardStoreFile(caseReal, dst);

        frameFile f(loadFrame(t, x));

        writeFrame(f, mean);
    }

    Info<< "static-" << field << " done: " << frames.size()
        << " frames of " << patch << "/" << field
        << " replaced with the time-mean field" << nl << endl;

    Info<< "End\n" << endl;

    return 0;
}


// ************************************************************************* //
