/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | resimFoam: 4D simulation-window reconstruction
   \\    /   O peration     | built on OpenFOAM
    \\  /    A nd           |
     \\/     M anipulation  |
-------------------------------------------------------------------------------
License
    This file is part of resimFoam, which builds on OpenFOAM (GPL v3+).

Application
    resimCorotCase

Description
    resimFoam v1.2: the CO-ROTATING replay case of a rotating window
    (variant A of corotFrame.H: the absolute velocity with its components in
    the basis that turns with the window, on a STATIC mesh; no body force).

    The C++ form of the case preparation that existed only as a script of the
    development line (corotcase.py); with it a co-rotating window is prepared
    with resimFoam alone:

        resimInit ...                       (in the store: the ROTATING
                                             window case, any mode-3 rule,
                                             with or without -refineLevel /
                                             -coarsenLevel)
        resimCorotCase -from <rotating window case> -to <new case>
        pimpleFoamPrecise -case <new case>

    What it does (the rotating case is not changed):

      * the case: a copy of the rotating window case (system, constant, the
        start-time directory; no processor*, postProcessing, log.* or later
        time directories) made STATIC -- constant/polyMesh/points becomes the
        window at its START time (<start>/polyMesh/points of the rotating
        case, written there by resimInit) and constant/dynamicMeshDict is
        left out;
      * constant/boundaryData: hard links of the rotating case's store
        (-copyTables: copies), except the tables that hold vectors or
        tensors in the frame directories <patch or band>/<time>/ (U, nbrU,
        gradU, nbrGrad*, fullGrad* ...): these are written anew, turned into
        the basis of the window's start time,
            v' = R(theta_ref - theta_k) v,      G' = R G R^T,
        theta_k = the integral of the motion's omega from 0 to the frame
        time (the Function1 of the source's rotatingMotion: exact for a
        table), theta_ref the same at the start time.  Scalars (p, k, omega,
        nut, phi, the normal gradients of scalars) are not touched: the
        pressure keeps its level, there is no centrifugal potential in this
        formulation.  The store's one-time geometry (points, nbrPoints, ...)
        is not touched either: a refined or coarsened window turns it itself
        (resimWindowRecipe::rotationFromCorot);
      * the walls of U (and U_0) at the start time: movingWallVelocity /
        movingWallVelocityFast -> corotWallVelocity;
      * system/fvSchemes: grad(U) cellLimited ... -> corotCellLimited ...
        (the source's component-wise limiter evaluated in the fixed basis;
        -keepLimiter leaves the entry as it is);
      * constant/corotFrameProperties: active, origin, axis, the omega entry
        of the motion verbatim, thetaRef, and the frameAngles list when the
        store has one (checked against the omega integral, 1e-8 rad).

    The motion is taken from the rotating case's constant/dynamicMeshDict
    (the solidBody rotatingMotion entry; several such entries: -motionZone
    <cellZone> selects one), else from the store's
    constant/boundaryData/frameRotating (resimExtract frameAngles true).

    -zero: the control with omega = 0 -- the frame active with a zero
    angular velocity and nothing rotated; the result must be the static
    replay bit for bit (PIMPLE ddtCorrForm Uf in both).

    -toAbsolute (run in a co-rotating case, after the replay): for every
    selected time the velocity back in the fixed basis,
        Uabs = R(theta(t) - theta_ref) U,
    written beside U as the field Uabs (calculated patches), and the angle
    of each time in <case>/corotAngles.  The mesh of the co-rotating case
    stays at the start position: Uabs at time t belongs to the window turned
    by theta(t) - theta_ref about the axis.

Usage
    resimCorotCase -from <dir> -to <dir> [-zero] [-keepLimiter]
                   [-copyTables] [-motionZone <name>] [-overwrite]
    resimCorotCase -toAbsolute [-case <co-rotating case>] [-time ...]

\*---------------------------------------------------------------------------*/

#include "argList.H"
#include "Time.H"
#include "timeSelector.H"
#include "fvMesh.H"
#include "columnFvMesh.H"   // simplifiedMeshes, needed by createMesh.H
#include "volFields.H"
#include "Function1.H"
#include "quaternion.H"
#include "IFstream.H"
#include "OFstream.H"
#include "OSspecific.H"
#include "dictionary.H"
#include "vectorField.H"
#include "tensorField.H"
#include "Switch.H"

#include <fstream>
#include <sstream>
#include <string>
#include <vector>
#include <functional>
#include <cstdlib>
#include <cctype>
#include <climits>
#include <unistd.h>

using namespace Foam;

// * * * * * * * * * * * * * * * * helpers  * * * * * * * * * * * * * * * * //

//- a whole file as bytes
static bool slurp(const fileName& f, std::string& out)
{
    std::ifstream is(f.c_str(), std::ios::binary);
    if (!is.good()) return false;
    std::ostringstream ss;
    ss << is.rdbuf();
    out = ss.str();
    return true;
}


static void spit(const fileName& f, const std::string& s)
{
    std::ofstream os(f.c_str(), std::ios::binary | std::ios::trunc);
    if (!os.good())
    {
        FatalErrorInFunction << "cannot write " << f << exit(FatalError);
    }
    os.write(s.data(), std::streamsize(s.size()));
}


//- A hard link of src in dstDir (the same data, no second copy); a copy when
//  the link cannot be made (another file system) or copies are asked for
static void linkOrCopy(const fileName& src, const fileName& dstDir, const bool copy, label& nLinked, label& nCopied)
{
    const fileName dst(dstDir/src.name());
    if (!copy)
    {
        char real[PATH_MAX];
        if (::realpath(src.c_str(), real) && ::link(real, dst.c_str()) == 0)
        {
            ++nLinked;
            return;
        }
    }
    if (!Foam::cp(src, dst))
    {
        FatalErrorInFunction << "cannot copy " << src << " to " << dst << exit(FatalError);
    }
    ++nCopied;
}


//- A directory tree linked / copied file by file
static void linkTree(const fileName& src, const fileName& dstParent, const bool copy, label& nLinked, label& nCopied)
{
    const fileName dst(dstParent/src.name());
    mkDir(dst);
    for (const fileName& f : readDir(src, fileName::FILE, false, true))
    {
        linkOrCopy(src/f, dst, copy, nLinked, nCopied);
    }
    for (const fileName& d : readDir(src, fileName::DIRECTORY, false, true))
    {
        linkTree(src/d, dst, copy, nLinked, nCopied);
    }
}


//- What a store table holds: the end of the FoamFile header (0: none), the
//  format, the header's class, the number of components of an entry
//  (0: an empty or unreadable list)
struct tableInfo
{
    size_t headerEnd = 0;
    bool binary = false;
    std::string className{"Field"};
    label n = 0;
    int nc = 0;
};


static tableInfo inspectTable(const fileName& f)
{
    tableInfo ti;
    std::string d;
    if (!slurp(f, d)) return ti;
    size_t i = 0;
    const size_t hb = d.find("FoamFile");
    if (hb != std::string::npos && hb < 4096)
    {
        const size_t he = d.find('}', hb);
        if (he == std::string::npos) return ti;
        ti.headerEnd = he + 1;
        const std::string hdr(d.substr(hb, he - hb));
        // (the format and the class as words of the header)
        {
            std::istringstream hs(hdr);
            std::string w, prev;
            while (hs >> w)
            {
                if (prev == "format") ti.binary = (w.substr(0, 6) == "binary");
                if (prev == "class")
                {
                    ti.className = w;
                    while (!ti.className.empty() && ti.className.back() == ';') ti.className.pop_back();
                }
                prev = w;
            }
        }
        i = ti.headerEnd;
    }
    while (i < d.size() && std::isspace(static_cast<unsigned char>(d[i]))) ++i;
    size_t j = i;
    while (j < d.size() && std::isdigit(static_cast<unsigned char>(d[j]))) ++j;
    if (j == i) return ti;
    ti.n = label(std::atol(d.substr(i, j - i).c_str()));
    if (ti.n <= 0) return ti;
    while (j < d.size() && std::isspace(static_cast<unsigned char>(d[j]))) ++j;
    if (j >= d.size() || (d[j] != '(' && d[j] != '{')) return ti;
    const size_t k = j + 1;
    if (ti.binary && d[j] == '(')
    {
        // N entries of nc doubles between '(' and the closing ')'
        const size_t close = d.rfind(')');
        if (close == std::string::npos || close < k) return ti;
        const size_t bytes = close - k;
        if (bytes % (sizeof(double)*size_t(ti.n)) != 0) return ti;
        ti.nc = int(bytes/(sizeof(double)*size_t(ti.n)));
        return ti;
    }
    // ascii, or a uniform list N{value}: one entry is a number or ( numbers )
    size_t q = k;
    while (q < d.size() && std::isspace(static_cast<unsigned char>(d[q]))) ++q;
    if (q >= d.size()) return ti;
    if (d[q] != '(') { ti.nc = 1; return ti; }
    const size_t e = d.find(')', q);
    if (e == std::string::npos) return ti;
    std::istringstream es(d.substr(q + 1, e - q - 1));
    double x; int c = 0;
    while (es >> x) ++c;
    ti.nc = c;
    return ti;
}


//- The stream of a store table positioned after its header
static void openTable(IFstream& is, const fileName& f)
{
    if (!is.good())
    {
        FatalErrorInFunction << "cannot read " << f << exit(FatalError);
    }
    token t(is);
    if (t.isWord() && t.wordToken() == "FoamFile")
    {
        const dictionary hdr(is);
        if (hdr.getOrDefault<word>("format", "ascii") == "binary")
        {
            is.format(IOstreamOption::BINARY);
        }
    }
    else
    {
        is.putBack(t);
    }
}


template<class Type>
static void writeTable(const fileName& f, const tableInfo& ti, const Field<Type>& fld)
{
    // a new file (never through an existing hard link: the rotating case's table must stay as it is)
    if (Foam::exists(f, false, false)) Foam::rm(f);
    OFstream os
    (
        f,
        IOstreamOption(ti.binary ? IOstreamOption::BINARY : IOstreamOption::ASCII)
    );
    os.precision(17);
    os  << "FoamFile" << nl
        << "{" << nl
        << "    version     2.0;" << nl
        << "    format      " << (ti.binary ? "binary" : "ascii") << ";" << nl
        << "    class       " << ti.className.c_str() << ";" << nl
        << "    object      " << f.name().c_str() << ";" << nl
        << "}" << nl << nl;
    os << fld;
    if (!os.good())
    {
        FatalErrorInFunction << "cannot write " << f << exit(FatalError);
    }
}


//- The rotatingMotion entries of a dynamicMeshDict: the coefficients (origin,
//  axis, omega) and the cellZone each one moves ("" : the whole mesh)
struct motionEntry
{
    dictionary coeffs;
    word zone;
};


static void scanMotions(const dictionary& d, const word& zoneIn, const bool multiSB, std::vector<motionEntry>& out)
{
    word zone(zoneIn);
    if (d.found("cellZone"))
    {
        ITstream& zs = d.lookup("cellZone");
        if (zs.size() == 1 && zs[0].isWord()) zone = zs[0].wordToken();
    }
    if (d.found("solidBodyMotionFunction") && d.get<word>("solidBodyMotionFunction") == "rotatingMotion")
    {
        motionEntry e;
        e.coeffs = d.optionalSubDict("rotatingMotionCoeffs");
        e.zone = (zone == "none") ? word::null : zone;
        out.push_back(e);
        return;
    }
    for (const entry& e : d)
    {
        if (!e.isDict()) continue;
        const bool multi = e.keyword().starts_with("multiSolidBody");
        // under multiSolidBody*Coeffs the zone is the name of the entry
        scanMotions(e.dict(), multiSB ? word(e.keyword()) : zone, multi, out);
    }
}


//- text: type <a>; -> type <b>; for the wall types; returns the number changed
static label retypeWalls(std::string& s)
{
    label n = 0;
    const std::string olds[2] = {"movingWallVelocityFast", "movingWallVelocity"};
    const std::string neu("corotWallVelocity");
    size_t pos = 0;
    while ((pos = s.find("type", pos)) != std::string::npos)
    {
        size_t q = pos + 4;
        if (q >= s.size() || !std::isspace(static_cast<unsigned char>(s[q]))) { pos = q; continue; }
        if (pos > 0 && (std::isalnum(static_cast<unsigned char>(s[pos - 1])) || s[pos - 1] == '_')) { pos = q; continue; }
        while (q < s.size() && (s[q] == ' ' || s[q] == '\t')) ++q;
        bool done = false;
        for (const std::string& o : olds)
        {
            if (s.compare(q, o.size(), o) == 0)
            {
                size_t r = q + o.size();
                while (r < s.size() && (s[r] == ' ' || s[r] == '\t')) ++r;
                if (r < s.size() && s[r] == ';')
                {
                    s.replace(q, o.size(), neu);
                    ++n;
                    pos = q + neu.size();
                    done = true;
                }
                break;
            }
        }
        if (!done) pos = q;
    }
    return n;
}


//- system/fvSchemes: the limiter of grad(U) into the fixed basis.  Returns 1: the grad(U) entry changed; 2: a grad(U)
//  entry added from a cellLimited default; 0: no cellLimited gradient of U (nothing to do)
static int fixedBasisLimiter(std::string& s)
{
    std::vector<std::string> lines;
    {
        std::istringstream is(s);
        std::string l;
        while (std::getline(is, l)) lines.push_back(l);
    }
    auto words = [](const std::string& l)
    {
        std::vector<std::string> w;
        std::istringstream is(l);
        std::string x;
        while (is >> x) w.push_back(x);
        return w;
    };
    bool inGrad = false;
    int depth = 0, result = 0;
    label defaultLine = -1, gradULine = -1;
    for (size_t i = 0; i < lines.size(); ++i)
    {
        const std::vector<std::string> w(words(lines[i]));
        if (w.empty() || w[0].compare(0, 2, "//") == 0) continue;
        if (!inGrad)
        {
            if (w[0] == "gradSchemes") { inGrad = true; depth = 0; for (char c : lines[i]) { if (c == '{') ++depth; if (c == '}') --depth; } }
            continue;
        }
        for (char c : lines[i]) { if (c == '{') ++depth; if (c == '}') --depth; }
        if (depth <= 0 && lines[i].find('}') != std::string::npos) { break; }
        if (w[0] == "grad(U)") gradULine = label(i);
        if (w[0] == "default") defaultLine = label(i);
    }
    auto swap = [&](std::string& l) -> bool
    {
        const std::vector<std::string> w(words(l));
        if (w.size() < 2 || w[1] != "cellLimited") return false;
        const size_t p = l.find("cellLimited", l.find(w[0]) + w[0].size());
        l.replace(p, std::string("cellLimited").size(), "corotCellLimited");
        return true;
    };
    if (gradULine >= 0)
    {
        if (swap(lines[gradULine])) result = 1;
    }
    else if (defaultLine >= 0)
    {
        const std::vector<std::string> w(words(lines[defaultLine]));
        if (w.size() >= 2 && w[1] == "cellLimited")
        {
            std::string l(lines[defaultLine]);
            const size_t p = l.find("default");
            l.replace(p, 7, "grad(U)");
            swap(l);
            lines.insert(lines.begin() + defaultLine + 1, l);
            result = 2;
        }
    }
    if (result)
    {
        std::string o;
        for (const std::string& l : lines) { o += l; o += '\n'; }
        s.swap(o);
    }
    return result;
}


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

int main(int argc, char *argv[])
{
    argList::addNote
    (
        "The co-rotating replay case of a rotating window (corotFrame, variant A):\n"
        "  resimCorotCase -from <rotating window case> -to <new case>\n"
        "the static mesh at the start position, the store's vector tables turned\n"
        "into the start-time basis, corotWallVelocity walls, corotFrameProperties.\n"
        "  resimCorotCase -toAbsolute   (in a co-rotating case, after the replay)\n"
        "the velocity of every time back in the fixed basis, as the field Uabs."
    );
    argList::addOption("from", "dir", "The rotating window case (built by resimInit); it is not changed");
    argList::addOption("to", "dir", "The co-rotating case to create");
    argList::addBoolOption("zero", "The omega = 0 control: the frame active, nothing rotated");
    argList::addBoolOption("keepLimiter", "Leave grad(U) cellLimited as it is (default: corotCellLimited)");
    argList::addBoolOption("copyTables", "Copy the store's tables instead of hard links");
    argList::addOption("motionZone", "name", "The cellZone of the rotatingMotion entry to use (several entries)");
    argList::addBoolOption("overwrite", "Remove an existing -to directory first");
    argList::addBoolOption("toAbsolute", "Write Uabs = R(theta - thetaRef) U for the selected times of this co-rotating case");
    timeSelector::addOptions();
    argList::noParallel();
    argList::noFunctionObjects();

    #include "setRootCase.H"

    // ------------------------------------------------------------------ -toAbsolute
    if (args.found("toAbsolute"))
    {
        #include "createTime.H"
        instantList timeDirs = timeSelector::select0(runTime, args);
        #include "createMesh.H"

        IOdictionary cfp
        (
            IOobject("corotFrameProperties", runTime.constant(), mesh, IOobject::MUST_READ, IOobject::NO_WRITE)
        );
        const vector origin(cfp.get<vector>("origin"));
        const vector axis(normalised(cfp.get<vector>("axis")));
        autoPtr<Function1<scalar>> om(Function1<scalar>::New("omega", cfp, &runTime));
        if (!cfp.found("thetaRef"))
        {
            FatalErrorInFunction << "constant/corotFrameProperties has no thetaRef (a case made by resimCorotCase has it)"
                << exit(FatalError);
        }
        const scalar thetaRef = cfp.get<scalar>("thetaRef");

        OFstream ang(runTime.path()/"corotAngles");
        ang.precision(17);
        ang << "# t  theta(t) - thetaRef [rad]  (axis " << axis << ", origin " << origin << ")" << nl;

        label nDone = 0;
        forAll(timeDirs, ti)
        {
            runTime.setTime(timeDirs[ti], ti);
            IOobject Uh("U", runTime.timeName(), mesh, IOobject::MUST_READ, IOobject::NO_WRITE);
            if (!Uh.typeHeaderOk<volVectorField>(true))
            {
                continue;
            }
            const volVectorField U(Uh, mesh);
            const scalar th = om->integrate(0, runTime.value()) - thetaRef;
            const tensor R((th == 0) ? tensor(tensor::I) : quaternion(axis, th).R());

            volVectorField Uabs
            (
                IOobject("Uabs", runTime.timeName(), mesh, IOobject::NO_READ, IOobject::NO_WRITE),
                mesh,
                dimensionedVector(U.dimensions(), Zero)
            );
            {
                const vectorField& Ui = U.primitiveField();
                vectorField& Ai = Uabs.primitiveFieldRef();
                forAll(Ai, i) Ai[i] = R & Ui[i];
            }
            forAll(Uabs.boundaryFieldRef(), patchi)
            {
                const fvPatchVectorField& pU = U.boundaryField()[patchi];
                fvPatchVectorField& pA = Uabs.boundaryFieldRef()[patchi];
                if (pA.size() && pA.size() == pU.size())
                {
                    vectorField v(pU);
                    forAll(v, i) v[i] = R & v[i];
                    pA == v;
                }
            }
            Uabs.write();
            ang << runTime.timeName() << ' ' << th << nl;
            Info<< "Time " << runTime.timeName() << ": Uabs = R(" << th << " rad) U" << endl;
            ++nDone;
        }
        Info<< nl << "resimCorotCase -toAbsolute: " << nDone << " times; angles in "
            << runTime.path()/"corotAngles" << nl << "End" << nl << endl;
        return 0;
    }

    // ------------------------------------------------------------------ the co-rotating case
    if (!args.found("from") || !args.found("to"))
    {
        FatalErrorInFunction << "resimCorotCase needs -from <rotating window case> and -to <new case>"
            << " (or -toAbsolute in a co-rotating case)" << exit(FatalError);
    }
    const bool zero = args.found("zero");
    const bool keepLimiter = args.found("keepLimiter");
    const bool copyTables = args.found("copyTables");

    fileName W(args.get<fileName>("from"));
    W.toAbsolute();
    W.clean();
    fileName RC(args.get<fileName>("to"));
    RC.toAbsolute();
    RC.clean();
    if (!isDir(W/"system") || !isDir(W/"constant"/"boundaryData"))
    {
        FatalErrorInFunction << W << " is not a window case (system, constant/boundaryData)" << exit(FatalError);
    }
    if (W == RC)
    {
        FatalErrorInFunction << "-from and -to are the same directory" << exit(FatalError);
    }
    if (Foam::exists(RC))
    {
        if (!args.found("overwrite"))
        {
            FatalErrorInFunction << RC << " exists (-overwrite removes it first)" << exit(FatalError);
        }
        Foam::rmDir(RC);
    }

    // the rotating case's time: the start
    Time wTime(Time::controlDictName, W.path(), W.name(), false, false);
    const scalar t0 = wTime.value();
    const word ts(wTime.findClosestTime(t0).name());
    {
        scalar tsv = 0;
        if (!isDir(W/ts) || !readScalar(ts, tsv) || mag(tsv - t0) > 0.25*wTime.deltaTValue())
        {
            FatalErrorInFunction << "the rotating case " << W << " has no time directory at its start time " << t0
                << " (nearest: " << ts << ")" << exit(FatalError);
        }
    }
    Info<< "resimCorotCase: " << W << " (start time " << ts << ") -> " << RC << (zero ? "  [omega = 0 control]" : "") << endl;

    // ---------------- the motion
    vector origin(Zero), axis(0, 0, 1);
    dictionary motion;
    std::string motionFrom("none");
    if (!zero)
    {
        std::vector<motionEntry> found;
        const fileName dmdPath(W/"constant"/"dynamicMeshDict");
        if (isFile(dmdPath))
        {
            IFstream dis(dmdPath);
            const dictionary dmd(dis);
            scanMotions(dmd, word::null, false, found);
        }
        if (found.size() > 1 && args.found("motionZone"))
        {
            const word mz(args.get<word>("motionZone"));
            std::vector<motionEntry> keep;
            for (const motionEntry& e : found) if (e.zone == mz) keep.push_back(e);
            found.swap(keep);
        }
        if (found.size() == 1)
        {
            motion = found[0].coeffs;
            motionFrom = "constant/dynamicMeshDict of the rotating case";
            if (!found[0].zone.empty())
            {
                motionFrom += ", cellZone ";
                motionFrom += found[0].zone;
            }
        }
        else if (found.size() > 1)
        {
            FatalErrorInFunction << "constant/dynamicMeshDict of " << W << " has " << label(found.size())
                << " rotatingMotion entries; choose one with -motionZone <cellZone>:";
            for (const motionEntry& e : found) FatalError << ' ' << (e.zone.empty() ? word("(whole mesh)") : e.zone);
            FatalError << exit(FatalError);
        }
        else
        {
            const fileName fr(W/"constant"/"boundaryData"/"frameRotating");
            if (isFile(fr))
            {
                IFstream fis(fr);
                const dictionary frd(fis);
                if (frd.isDict("motion"))
                {
                    motion = frd.subDict("motion");
                    motionFrom = "constant/boundaryData/frameRotating of the store";
                }
            }
        }
        if (motion.empty() || !motion.found("omega") || !motion.found("origin") || !motion.found("axis"))
        {
            FatalErrorInFunction << "no rotating motion found for " << W << ": neither a solidBody rotatingMotion entry in"
                " its constant/dynamicMeshDict nor constant/boundaryData/frameRotating. A fixed window needs no"
                " co-rotating case; -zero makes the omega = 0 control." << exit(FatalError);
        }
        origin = motion.get<vector>("origin");
        axis = normalised(motion.get<vector>("axis"));
    }
    autoPtr<Function1<scalar>> om;
    if (!zero)
    {
        om = Function1<scalar>::New("omega", motion, &wTime);
    }
    auto theta = [&](const scalar t) -> scalar { return zero ? scalar(0) : om->integrate(0, t); };
    const scalar thetaRef = theta(t0);
    {
        const unsigned int op = Info.stream().precision(17);
        Info<< "    motion: " << motionFrom.c_str() << "; axis " << axis << ", origin " << origin
            << ", omega(start) " << (zero ? scalar(0) : om->value(t0)) << " rad/s, thetaRef = theta(" << ts << ") = "
            << thetaRef << " rad" << endl;
        Info.stream().precision(op);
    }

    // the store's frameAngles list against the omega integral
    bool haveFrameAngles = false;
    {
        const fileName fa(W/"constant"/"boundaryData"/"frameAngles");
        if (!zero && isFile(fa))
        {
            std::ifstream is(fa.c_str());
            std::string line;
            scalar dev = 0; label nfa = 0;
            while (std::getline(is, line))
            {
                if (line.empty() || line[0] == '#') continue;
                std::istringstream ls(line);
                double t = 0, th = 0;
                if (!(ls >> t >> th)) continue;
                dev = max(dev, mag(scalar(th) - theta(scalar(t))));
                ++nfa;
            }
            Info<< "    frameAngles: " << nfa << " frames, against the omega integral: max deviation " << dev << " rad" << endl;
            if (dev > 1e-8)
            {
                FatalErrorInFunction << "the store's frameAngles disagree with the motion's omega (max " << dev
                    << " rad): another motion or another store" << exit(FatalError);
            }
            haveFrameAngles = (nfa > 0);
        }
    }

    // ---------------- the case: a copy of the rotating window case, made static
    mkDir(RC);
    for (const fileName& f : readDir(W, fileName::FILE, false, true))
    {
        if (f.starts_with("log.") || f == "corot.info" || f == "corotAngles") continue;
        Foam::cp(W/f, RC/f);
    }
    for (const fileName& d : readDir(W, fileName::DIRECTORY, false, true))
    {
        if (d == "constant" || d == "postProcessing" || d.starts_with("processor") || d.starts_with("dynamicCode")) continue;
        scalar v = 0;
        if (readScalar(d, v) && d != ts) continue;      // the other time directories
        Foam::cp(W/d, RC);                              // (into the existing directory: RC/<d>)
    }
    mkDir(RC/"constant");
    for (const fileName& f : readDir(W/"constant", fileName::FILE, false, true))
    {
        if (f == "dynamicMeshDict" || f == "corotFrameProperties") continue;
        Foam::cp(W/"constant"/f, RC/"constant"/f);
    }
    for (const fileName& d : readDir(W/"constant", fileName::DIRECTORY, false, true))
    {
        if (d == "boundaryData") continue;
        Foam::cp(W/"constant"/d, RC/"constant");
    }
    {
        // the window at its start time
        const fileName sDir(RC/ts/polyMesh::meshSubDir), cDir(RC/"constant"/polyMesh::meshSubDir);
        word pn;
        if (isFile(sDir/"points", false)) pn = "points";
        else if (isFile(sDir/"points.gz", false)) pn = "points.gz";
        if (!pn.empty())
        {
            Foam::rm(cDir/"points");
            Foam::rm(cDir/"points.gz");
            Foam::cp(sDir/pn, cDir/pn);
            Foam::rmDir(sDir);
            Info<< "    constant/polyMesh/points = the window at the start time (" << ts << "/polyMesh/" << pn
                << " of the rotating case); no dynamicMeshDict" << endl;
        }
        else
        {
            Info<< "    no " << ts << "/polyMesh/points in the rotating case: the mesh stays as it is"
                << (zero ? "" : " -- NOTE: right only when constant/polyMesh/points is the window at its start time") << endl;
        }
    }

    // ---------------- the store: links, and the vector / tensor tables of the frames turned into the start-time basis
    label nLinked = 0, nCopied = 0, nVec = 0, nTen = 0, nFrames = 0;
    scalar thMax = 0;
    {
        const fileName bs(W/"constant"/"boundaryData"), bd(RC/"constant"/"boundaryData");
        mkDir(bd);
        for (const fileName& f : readDir(bs, fileName::FILE, false, true))
        {
            linkOrCopy(bs/f, bd, copyTables, nLinked, nCopied);
        }
        // a directory of the store: files linked; a sub-directory named by a time is a frame (its vector and
        // tensor tables turned), any other sub-directory is walked the same way (oldInternalFaces, ghostCells,
        // a cut patch, cutBand/<patch>)
        std::function<void(const fileName&, const fileName&, const int)> walk =
        [&](const fileName& sdir, const fileName& ddir, const int depth)
        {
            mkDir(ddir);
            for (const fileName& f : readDir(sdir, fileName::FILE, false, true))
            {
                linkOrCopy(sdir/f, ddir, copyTables, nLinked, nCopied);
            }
            for (const fileName& tn : readDir(sdir, fileName::DIRECTORY, false, true))
            {
                scalar tk = 0;
                if (zero || !readScalar(tn, tk))
                {
                    if (zero || depth >= 3) linkTree(sdir/tn, ddir, copyTables, nLinked, nCopied);
                    else walk(sdir/tn, ddir/tn, depth + 1);
                    continue;
                }
                // a frame directory
                const scalar th = thetaRef - theta(tk);
                thMax = max(thMax, mag(th));
                ++nFrames;
                const tensor R((th == 0) ? tensor(tensor::I) : quaternion(axis, th).R());
                const tensor RT(R.T());
                mkDir(ddir/tn);
                for (const fileName& sub : readDir(sdir/tn, fileName::DIRECTORY, false, true))
                {
                    linkTree(sdir/tn/sub, ddir/tn, copyTables, nLinked, nCopied);
                }
                for (const fileName& f : readDir(sdir/tn, fileName::FILE, false, true))
                {
                    const fileName src(sdir/tn/f);
                    if (f.has_ext("gz") || f.has_ext("enc"))
                    {
                        FatalErrorInFunction << src << ": a compressed or encrypted store cannot be turned into the"
                            " co-rotating basis; write the store uncompressed (or decompress it) first" << exit(FatalError);
                    }
                    const tableInfo ti(inspectTable(src));
                    if (ti.nc == 3)
                    {
                        IFstream is(src);
                        openTable(is, src);
                        vectorField v(is);
                        forAll(v, i) v[i] = R & v[i];
                        writeTable(ddir/tn/f, ti, v);
                        ++nVec;
                    }
                    else if (ti.nc == 9)
                    {
                        IFstream is(src);
                        openTable(is, src);
                        tensorField g(is);
                        forAll(g, i) g[i] = (R & g[i]) & RT;
                        writeTable(ddir/tn/f, ti, g);
                        ++nTen;
                    }
                    else if (ti.nc == 6)
                    {
                        FatalErrorInFunction << src << ": a table of 6 components per entry (a symmetric tensor?) is not"
                            " known to resimCorotCase" << exit(FatalError);
                    }
                    else
                    {
                        linkOrCopy(src, ddir/tn, copyTables, nLinked, nCopied);
                    }
                }
            }
        };
        for (const fileName& leg : readDir(bs, fileName::DIRECTORY, false, true))
        {
            walk(bs/leg, bd/leg, 1);
        }
    }
    Info<< "    store: " << nFrames << " frame directories; " << nVec << " vector and " << nTen
        << " tensor tables turned into the start-time basis (|theta_k - theta_ref| up to " << thMax << " rad); "
        << nLinked << " files linked, " << nCopied << " copied" << endl;
    if (!zero && nVec == 0)
    {
        WarningInFunction << "no vector table was found in the frame directories of " << W/"constant"/"boundaryData"
            << endl;
    }

    // ---------------- the walls: movingWallVelocity -> corotWallVelocity
    label nWalls = 0;
    for (const word& fn : {word("U"), word("U_0")})
    {
        const fileName p(RC/ts/fn);
        if (!isFile(p, false)) continue;
        std::string s;
        slurp(p, s);
        const label k = retypeWalls(s);
        if (k > 0)
        {
            spit(p, s);
            nWalls += k;
        }
    }
    Info<< "    walls: " << nWalls << " entries retyped to corotWallVelocity in " << ts << "/{U,U_0}" << endl;

    // ---------------- the limiter in the fixed basis
    int lim = 0;
    if (!keepLimiter)
    {
        const fileName pf(RC/"system"/"fvSchemes");
        std::string s;
        if (slurp(pf, s))
        {
            lim = fixedBasisLimiter(s);
            if (lim) spit(pf, s);
        }
        Info<< "    fvSchemes: "
            << (lim == 1 ? "grad(U) cellLimited -> corotCellLimited (the source's limiter in the fixed basis)"
              : lim == 2 ? "grad(U) corotCellLimited added from the cellLimited default"
              : "no cellLimited gradient of U: nothing changed") << endl;
    }

    // ---------------- corotFrameProperties
    {
        OFstream os(RC/"constant"/"corotFrameProperties");
        os.precision(17);
        os  << "FoamFile" << nl << "{" << nl << "    version     2.0;" << nl << "    format      ascii;" << nl
            << "    class       dictionary;" << nl << "    object      corotFrameProperties;" << nl << "}" << nl << nl;
        os  << "// written by resimCorotCase: the absolute velocity in the co-rotating basis on a static mesh"
            << " (corotFrame.H)" << nl;
        os.writeEntry("active", Switch(true));
        if (zero)
        {
            os.writeEntry("origin", vector(Zero));
            os.writeEntry("axis", vector(0, 0, 1));
            os  << "omega           constant 0;" << nl;
        }
        else
        {
            os  << "// the motion of the source (" << motionFrom.c_str() << "), verbatim" << nl;
            motion.lookupEntry("origin", keyType::LITERAL).write(os);
            motion.lookupEntry("axis", keyType::LITERAL).write(os);
            motion.lookupEntry("omega", keyType::LITERAL).write(os);
            // (a Function1 written as omega <type>; omegaCoeffs { ... } or with its own sub-dictionary)
            for (const entry& e : motion)
            {
                if (e.isDict()) e.write(os);
            }
            if (haveFrameAngles)
            {
                os.writeEntry("frameAngles", fileName("constant/boundaryData/frameAngles"));
            }
        }
        os.writeEntry("thetaRef", thetaRef);
    }
    {
        OFstream os(RC/"corot.info");
        os.precision(17);
        os  << "from " << W << nl << "startTime " << ts << nl << "thetaRef " << thetaRef << nl << "zero " << label(zero)
            << nl << "vectorTables " << nVec << nl << "tensorTables " << nTen << nl << "frames " << nFrames << nl
            << "walls " << nWalls << nl << "limiter " << label(lim) << nl;
    }
    Info<< nl << "The co-rotating case " << RC << " is ready:" << nl
        << "    pimpleFoamPrecise -case " << RC << nl
        << "    (PIMPLE ddtCorrForm is Uf with an active frame; the velocity of the result is in the co-rotating basis:" << nl
        << "     resimCorotCase -toAbsolute -case " << RC << " writes it back in the fixed basis as Uabs)" << nl
        << "COROTCASE_OK" << nl << endl;

    return 0;
}


// ************************************************************************* //
