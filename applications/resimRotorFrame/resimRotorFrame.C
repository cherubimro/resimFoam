/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | www.openfoam.com
     \\/     M anipulation  |
-------------------------------------------------------------------------------
    Copyright (C) 2026 Alin-Adrian Anton <alin.anton@upt.ro>
-------------------------------------------------------------------------------
License
    Part of resimFoam.  Distributed under the GNU General Public License v3+,
    like OpenFOAM itself; see <http://www.gnu.org/licenses/>.

Application
    resimRotorFrame

Description
    Turns a resimExtract store recorded in the ABSOLUTE frame (a material
    window inside a zone in rigid rotation) into the CO-ROTATING frame, for
    a replay on a static subset with rotatingFrameProperties + the fvOption
    rotatingFrameForce (Coriolis only).

    A 1:1 C++ port of the validated reference script makeRotorFrameStore.py
    of the development line (kept there as a historical reference; not part
    of this repository).  The design decisions are those of the development
    notes on the dictionaries of a rotating window (points 2, 3, 5b):

    * ONE SOURCE OF TRUTH: the frame{} block of
      constant/boundaryData/oldInternalFaces/extractionMetadata (written by
      resimExtract on rotating sources).  Fallback -sourceCase: omega, axis
      and origin from constant/dynamicMeshDict.  With both present, a
      BIT-EXACT comparison of the parsed doubles, and a refusal on any
      difference.  The parser is the native OpenFOAM one
      (dictionary/IFstream) -- the same IEEE-754 strtod as the solver's;
      nothing is retyped.
    * FRAME TIMES: t_k = t0 + k*deltaT (the v1.x format has no binary time
      per frame), checked against the directory names with a tolerance of
      deltaT/2; adjustTimeStep is refused on the -sourceCase path.
    * theta0 = the absolute orientation of the mesh at the start of the
      extraction; the store's geometry (points/cellCentres/Sf, polyMesh) is
      written once, at that moment => ALREADY in the reference orientation:
      it is copied verbatim.
    * Transformations per frame k, with R_b = R(-(theta_k - theta0)):
        - U (rim and ghost):  u' = R_b·u_abs - Omega x x0
        - scalars:            untouched (they stay the verbatim copies)
        - grad<scalar> (normal gradients): INVARIANT -- copied
        - gradU (the normal gradient per component, normal pointing out of
          the subset): g' = R_b·g - Omega x n0
        - fullGrad* (tensor): G' = R_b·G·R_b^T - E0,
          E0[i][j] = (Omega x e_i)_j
        - phi (ghost-interior): ALREADY relative to the mesh (makeRelative
          in pEqn) = the co-rotating flux: COPIED; the entrainment table
          (Omega x x_f0)·Sf0 is written separately as "entrainmentPhi".
    * The time directories at the root of the store (initial fields) stay
      in the ABSOLUTE frame (copied verbatim; the header marks them).
    * New headers: constant/boundaryData/frameTransform and
      constant/rotatingFrameProperties -- written from the SAME values, in
      the shortest round-trip representation (as Python's repr()), for the
      STRICT check in the solvers.

    NOTE on arithmetic (measured while porting): numpy uses BLAS for
    data@R^T, with another order of summation than the plain loop --
    differences of 1-2 ULP against this port (which sums left to right, as
    the OpenFOAM operator (T & v) does).  The fields that are not rotated
    (scalars, phi, scalar normal gradients) are bit-identical, by copying.
    The physical equivalence was shown by replays in the development line
    (a null-rotation test and the swirl-generator co-rotating window; not
    part of this repository).

Usage
    resimRotorFrame -store <storeDir> -out <newStoreDir>
                    [-sourceCase <dir>]

    -store       the recorded store (absolute frame); NOT modified
    -out         the new, co-rotating store (must not exist)
    -sourceCase  fallback / cross-check for stores without the frame block
                 in extractionMetadata

\*---------------------------------------------------------------------------*/

#include "argList.H"
#include "IFstream.H"
#include "ITstream.H"
#include "dictionary.H"
#include "Field.H"
#include "scalarField.H"
#include "vectorField.H"
#include "tensorField.H"
#include "pointField.H"
#include "faceList.H"
#include "labelList.H"
#include "boolList.H"
#include "Tuple2.H"
#include "DynamicList.H"
#include "fileOperation.H"
#include "OSspecific.H"

#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <algorithm>

using namespace Foam;

// * * * * * * * * * * * * * * * * helpers  * * * * * * * * * * * * * * * * //

//- Python's repr(): the shortest decimal representation that reads back
//  exactly as the same double; "whole" floats get ".0"
//  (repr(10.0) == "10.0").  (g++ 7.5 has no to_chars for double, hence the
//  shortest search with snprintf/strtod.)
static std::string pyRepr(const double v)
{
    // 1) the smallest number of significant digits that reads back exactly
    char buf[64];
    int p = 17;
    for (int prec = 1; prec <= 17; ++prec)
    {
        std::snprintf(buf, sizeof(buf), "%.*e", prec - 1, v);
        if (std::strtod(buf, nullptr) == v) { p = prec; break; }
    }
    std::snprintf(buf, sizeof(buf), "%.*e", p - 1, v);

    // 2) reformat with the rules of repr(): fixed notation for
    //    -4 <= exp10 < 16, otherwise d[.ddd]e[+-]EE (exponent >= 2 digits)
    std::string m(buf);
    const size_t epos = m.find('e');
    int e10 = std::atoi(m.c_str() + epos + 1);
    std::string digits;
    bool neg = false;
    for (size_t i = 0; i < epos; ++i)
    {
        if (m[i] == '-') neg = true;
        else if (m[i] >= '0' && m[i] <= '9') digits += m[i];
    }
    std::string s;
    if (e10 >= -4 && e10 < 16)
    {
        if (e10 >= int(digits.size()) - 1)
        {
            s = digits + std::string(e10 - (digits.size() - 1), '0') + ".0";
        }
        else if (e10 >= 0)
        {
            s = digits.substr(0, e10 + 1) + "." + digits.substr(e10 + 1);
        }
        else
        {
            s = "0." + std::string(-e10 - 1, '0') + digits;
        }
    }
    else
    {
        s = digits.substr(0, 1);
        if (digits.size() > 1) s += "." + digits.substr(1);
        char ebuf[16];
        std::snprintf(ebuf, sizeof(ebuf), "e%+03d", e10);
        s += ebuf;
    }
    return neg ? "-" + s : s;
}


//- A field read from a Field<T> file of the store.
struct storeField
{
    label n = 0;
    label ncomp = 0;          // 1 / 3 / 9
    bool binary = false;
    scalarField s;            // ncomp == 1
    vectorField v;            // ncomp == 3
    tensorField t;            // ncomp == 9
};


//- Consumes the FoamFile header (if there is one) and sets the stream format.
//  Returns the format ("binary"/"ascii").
static word readFoamFileHeader(IFstream& is)
{
    token firstToken(is);
    if (firstToken.isWord() && firstToken.wordToken() == "FoamFile")
    {
        dictionary hdr(is);
        const word fmt = hdr.getOrDefault<word>("format", "ascii");
        if (fmt == "binary")
        {
            is.format(IOstreamOption::BINARY);
        }
        return fmt;
    }
    is.putBack(firstToken);
    return "ascii";
}


//- The number of components expected from the file name; -1 = unknown.
//  Covers the v1.x store format (resimExtract.C): U/points/cellCentres/
//  ghostInteriorFace* are vectors; gradU is the NORMAL gradient per
//  component (a vector); fullGrad* are tensors; the other frame fields
//  (p, k, epsilon, omega, nut, phi, grad<scalar>) are scalars.
static label ncompByName(const word& f)
{
    if (f == "U" || f == "gradU") return 3;
    // v1.2: the tables of the neighbour cell (nbr<field>, written by the
    // extractor by default) and the one-time files of their geometry
    if (f == "nbrU" || f == "nbrPoints") return 3;
    if (f == "nbrDistance" || f == "gradpSign") return 1;
    if (f.starts_with("nbr")) return 1;
    if (f.starts_with("fullGrad")) return 9;
    if
    (
        f == "points" || f == "cellCentres"
     || f == "ghostInteriorFaceCentres" || f == "ghostInteriorFaceSf"
    ) return 3;
    if (f == "p" || f == "k" || f == "epsilon" || f == "omega"
     || f == "nut" || f == "nuTilda" || f == "phi") return 1;
    if (f.starts_with("grad")) return 1;   // gradU handled above
    return -1;
}


//- Tries the native read as Field<T>; true if the stream ends cleanly
//  (the equivalent of the reference script's strict EOF check -- here by
//  construction: the native parser knows exactly how many bytes it reads).
template<class T>
static bool tryReadField(const fileName& fn, Field<T>& f)
{
    IFstream is(fn);
    if (!is.good()) return false;
    readFoamFileHeader(is);
    const std::streamoff nRemaining =
        fileSize(fn);  // only a coarse guard; the real check is below

    (void) nRemaining;
    try
    {
        f = Field<T>(is);
    }
    catch (const Foam::IOerror&)
    {
        return false;
    }
    catch (const Foam::error&)
    {
        return false;
    }
    // after Field(Istream) the ')' is consumed; only EOF may follow
    token tok(is);
    return !tok.good();
}


//- Reads a field file of the store (the equivalent of read_field_file):
//  the type from the name, with the fallback tries 9 -> 3 -> 1 (the same
//  order as the reference script, for the same meaning on ambiguous files).
static storeField readFieldFile(const fileName& fn)
{
    storeField out;

    {
        IFstream is(fn);
        if (!is.good())
        {
            FatalErrorInFunction
                << "Cannot open " << fn << exit(FatalError);
        }
        out.binary = (readFoamFileHeader(is) == "binary");
    }

    const word base = fn.name();
    label nc = ncompByName(base);

    auto finish = [&](label ncomp) -> bool
    {
        if (ncomp == 9)
        {
            tensorField f;
            if (!tryReadField<tensor>(fn, f)) return false;
            out.t.transfer(f); out.ncomp = 9; out.n = out.t.size();
            return true;
        }
        if (ncomp == 3)
        {
            vectorField f;
            if (!tryReadField<vector>(fn, f)) return false;
            out.v.transfer(f); out.ncomp = 3; out.n = out.v.size();
            return true;
        }
        scalarField f;
        if (!tryReadField<scalar>(fn, f)) return false;
        out.s.transfer(f); out.ncomp = 1; out.n = out.s.size();
        return true;
    };

    if (nc > 0)
    {
        if (!finish(nc))
        {
            FatalErrorInFunction
                << "The file " << fn << " does not read as a Field with "
                << nc << " components (deduced from its name)" << exit(FatalError);
        }
        return out;
    }

    for (label ncomp : {label(9), label(3), label(1)})
    {
        if (finish(ncomp)) return out;
    }
    FatalErrorInFunction
        << "Cannot deduce the field type of " << fn << exit(FatalError);
    return out;
}


//- Writes a field file BYTE-IDENTICAL to write_field_file of the reference
//  script (FoamFile header with class Field; binary: "N\n(" + raw LE +
//  ")\n"; ascii: "N\n(\n" + %.15g per line + "\n)\n").
static void writeFieldFileRaw
(
    const fileName& fn,
    const double* data,
    const label n,
    const label ncomp,
    const bool binary
)
{
    std::ofstream f(fn.c_str(), std::ios::binary);
    if (!f)
    {
        FatalErrorInFunction << "Cannot write " << fn << exit(FatalError);
    }
    const std::string name = fn.name();
    f << "FoamFile\n{\n"
      << "    version     2.0;\n"
      << "    format      " << (binary ? "binary" : "ascii") << ";\n"
      << "    class       Field;\n"
      << "    object      " << name << ";\n"
      << "}\n\n";
    char buf[64];
    if (binary)
    {
        f << n << "\n(";
        f.write
        (
            reinterpret_cast<const char*>(data),
            std::streamsize(n)*ncomp*8
        );
        f << ")\n";
    }
    else
    {
        f << n << "\n(\n";
        for (label i = 0; i < n; ++i)
        {
            if (i) f << "\n";
            if (ncomp == 1)
            {
                std::snprintf(buf, sizeof(buf), "%.15g", data[i]);
                f << buf;
            }
            else
            {
                f << "(";
                for (label c = 0; c < ncomp; ++c)
                {
                    if (c) f << " ";
                    std::snprintf
                    (
                        buf, sizeof(buf), "%.15g", data[i*ncomp + c]
                    );
                    f << buf;
                }
                f << ")";
            }
        }
        f << "\n)\n";
    }
}


//- A verbatim recursive copy (the equivalent of shutil.copytree).
static void copyTree(const fileName& src, const fileName& dst)
{
    mkDir(dst);
    for (const fileName& d : readDir(src, fileName::DIRECTORY))
    {
        copyTree(src/d, dst/d);
    }
    for (const fileName& fnm : readDir(src, fileName::FILE))
    {
        Foam::cp(src/fnm, dst/fnm);
    }
}


//- Rodrigues R(-dth) about the unit axis -- element by element, in the
//  SAME order of operations as the reference script
//  (eye*c - s*K + (1-c)*outer).
static tensor Rback(const scalar dth, const vector& ax)
{
    const scalar c = std::cos(dth);
    const scalar s = std::sin(dth);
    const scalar K[3][3] =
    {
        {0.0, -ax.z(), ax.y()},
        {ax.z(), 0.0, -ax.x()},
        {-ax.y(), ax.x(), 0.0}
    };
    const scalar axc[3] = {ax.x(), ax.y(), ax.z()};
    tensor R;
    for (int i = 0; i < 3; ++i)
    {
        for (int j = 0; j < 3; ++j)
        {
            const scalar eye = (i == j) ? 1.0 : 0.0;
            R[i*3 + j] = (c*eye - s*K[i][j]) + (1.0 - c)*(axc[i]*axc[j]);
        }
    }
    return R;
}


//- u' = R·u, summed left to right for every component
//  (identical to the plain loop; see the NOTE on arithmetic in the header).
static inline vector rotL2R(const tensor& R, const vector& u)
{
    return vector
    (
        (R.xx()*u.x() + R.xy()*u.y()) + R.xz()*u.z(),
        (R.yx()*u.x() + R.yy()*u.y()) + R.yz()*u.z(),
        (R.zx()*u.x() + R.zy()*u.y()) + R.zz()*u.z()
    );
}


// * * * * * * * * * * * * * * * * * main * * * * * * * * * * * * * * * * * //

int main(int argc, char *argv[])
{
    argList::addNote
    (
        "Turns a resimExtract store (absolute frame, rotating material"
        " window)\ninto the co-rotating frame, for a replay on a static"
        " subset (rotatingFrameProperties\n+ rotatingFrameForce,"
        " Coriolis only).  C++ port of makeRotorFrameStore.py."
    );
    argList::addOption
    (
        "store", "dir",
        "The recorded store (absolute frame); not modified"
    );
    argList::addOption
    (
        "out", "dir",
        "The new, co-rotating store (must not exist)"
    );
    argList::addOption
    (
        "sourceCase", "dir",
        "Fallback / cross-check for stores without the frame block in"
        " extractionMetadata (dynamicMeshDict + controlDict)"
    );
    argList::noParallel();
    argList::noFunctionObjects();
    argList::noCheckProcessorDirectories();
    argList::noBanner();

    argList args(argc, argv, false, false);

    fileName store, out;
    if (!args.readIfPresent("store", store))
    {
        FatalErrorInFunction << "-store is required" << exit(FatalError);
    }
    if (!args.readIfPresent("out", out))
    {
        FatalErrorInFunction << "-out is required" << exit(FatalError);
    }
    fileName src;
    const bool haveSrc = args.readIfPresent("sourceCase", src);

    store.clean(); out.clean();
    if (fileName(store).toAbsolute() == fileName(out).toAbsolute())
    {
        FatalErrorInFunction
            << "-out must differ from -store (the original is not"
            << " modified)" << exit(FatalError);
    }

    // ------------------------------------------------ the source of truth
    scalar omega = 0, theta0 = 0, t0 = 0, deltaT = 0;
    vector axisRaw(Zero), origin(Zero);
    bool haveMeta = false;

    const fileName mdFile =
        store/"constant"/"boundaryData"/"oldInternalFaces"
             /"extractionMetadata";
    if (isFile(mdFile))
    {
        IFstream is(mdFile);
        dictionary md(is);
        const dictionary* framePtr = md.findDict("frame");
        if (framePtr)
        {
            omega = framePtr->get<scalar>("omega");
            axisRaw = framePtr->get<vector>("axis");    // RAW, not normalised
            origin = framePtr->get<vector>("origin");
            theta0 = framePtr->get<scalar>("theta0");
            t0 = framePtr->get<scalar>("selectionTime");
            deltaT = md.get<scalar>("deltaT");
            haveMeta = true;
        }
    }

    if (!haveMeta && !haveSrc)
    {
        FatalErrorInFunction
            << "A store without the frame block in extractionMetadata and no"
            << " -sourceCase -- no source of truth for"
            << " omega/axis/origin" << exit(FatalError);
    }

    if (haveSrc)
    {
        // dynamicMeshDict: solidBody rotatingMotion (omega scalar constant)
        const fileName dmd = src/"constant"/"dynamicMeshDict";
        if (!isFile(dmd))
        {
            FatalErrorInFunction
                << "Missing " << dmd << exit(FatalError);
        }
        IFstream is(dmd);
        dictionary d(is);
        const dictionary& sb = d.optionalSubDict("solidBodyCoeffs");
        const dictionary& rmc = sb.optionalSubDict("rotatingMotionCoeffs");

        scalar sOmega = 0;
        {
            // omega may be "omega <val>;" or "omega constant <val>;"
            ITstream& its = rmc.lookup("omega");
            token tk(its);
            if (tk.isWord() && tk.wordToken() == "constant")
            {
                its >> sOmega;
            }
            else if (tk.isNumber())
            {
                sOmega = tk.number();
            }
            else
            {
                FatalErrorInFunction
                    << "non-constant omega in rotatingMotionCoeffs"
                    << " (Function1 not supported)" << exit(FatalError);
            }
        }
        const vector sAxis = rmc.get<vector>("axis");
        const vector sOrigin = rmc.get<vector>("origin");

        if (haveMeta)
        {
            // BIT-EXACT cross-check (point 5b); theta0 / selectionTime are
            // NOT compared with omega*timeStart: on a restart the selection
            // falls after timeStart, and the header is the right one.
            if (sOmega != omega || sAxis != axisRaw || sOrigin != origin)
            {
                FatalErrorInFunction
                    << "The frame block of the header differs from dynamicMeshDict"
                    << " (-sourceCase):" << nl
                    << "  header:      omega=" << pyRepr(omega).c_str()
                    << " axis=" << axisRaw << " origin=" << origin << nl
                    << "  -sourceCase: omega=" << pyRepr(sOmega).c_str()
                    << " axis=" << sAxis << " origin=" << sOrigin
                    << exit(FatalError);
            }
            Info<< "frame: the header and -sourceCase agree (bit-exact)"
                << endl;
        }
        else
        {
            omega = sOmega; axisRaw = sAxis; origin = sOrigin;

            // the time base from the source's dictionaries (only without a header)
            const fileName cd = src/"system"/"controlDict";
            IFstream cis(cd);
            dictionary cdd(cis);
            deltaT = cdd.get<scalar>("deltaT");
            word adj;
            if
            (
                cdd.readIfPresent("adjustTimeStep", adj)
             && (adj == "yes" || adj == "on" || adj == "true")
            )
            {
                FatalErrorInFunction
                    << "adjustTimeStep is on -- the frame times"
                    << " t_k = t0 + k*deltaT are not valid; not supported."
                    << exit(FatalError);
            }
            // timeStart: the first entry of functions{} that defines it
            bool foundTs = false;
            const dictionary* fns = cdd.findDict("functions");
            if (fns)
            {
                for (const entry& e : *fns)
                {
                    if (e.isDict() && e.dict().found("timeStart"))
                    {
                        t0 = e.dict().get<scalar>("timeStart");
                        foundTs = true;
                        break;
                    }
                }
            }
            if (!foundTs)
            {
                FatalErrorInFunction
                    << "timeStart (the resimExtract block) not found in "
                    << cd << exit(FatalError);
            }
            theta0 = omega*t0;
        }
    }

    if (haveMeta)
    {
        Info<< "frame: source of truth = the extractionMetadata header"
            << " (theta0=" << pyRepr(theta0).c_str()
            << " at t=" << pyRepr(t0).c_str() << ")" << endl;
    }

    const scalar axMag =
        std::sqrt
        (
            (axisRaw.x()*axisRaw.x() + axisRaw.y()*axisRaw.y())
          + axisRaw.z()*axisRaw.z()
        );
    const vector ax = axisRaw/axMag;
    const vector Omega = omega*ax;

    // ------------------------------------------------ the frames
    const fileName bnd = store/"constant"/"boundaryData";
    const fileName rim = bnd/"oldInternalFaces";
    const fileName gho = bnd/"ghostCells";

    fileNameList rimDirs(readDir(rim, fileName::DIRECTORY));
    DynamicList<Tuple2<scalar, fileName>> tdirs;
    for (const fileName& d : rimDirs)
    {
        char* endp = nullptr;
        const double tv = std::strtod(d.c_str(), &endp);
        if (endp && *endp == '\0')
        {
            tdirs.append(Tuple2<scalar, fileName>(tv, d));
        }
    }
    if (tdirs.empty())
    {
        FatalErrorInFunction
            << "No frame in " << rim << exit(FatalError);
    }
    std::sort
    (
        tdirs.begin(), tdirs.end(),
        [](const Tuple2<scalar, fileName>& a,
           const Tuple2<scalar, fileName>& b)
        { return a.first() < b.first(); }
    );

    List<Tuple2<fileName, scalar>> frames(tdirs.size());
    forAll(tdirs, k)
    {
        const scalar tk = t0 + k*deltaT;
        if (mag(tk - tdirs[k].first()) > 0.5*deltaT)
        {
            FatalErrorInFunction
                << "The frame \"" << tdirs[k].second()
                << "\" does not match t_k=" << pyRepr(tk).c_str()
                << " (k=" << k << "); non-uniform frame sequence?"
                << exit(FatalError);
        }
        frames[k] = Tuple2<fileName, scalar>(tdirs[k].second(), tk);
    }

    // the reference geometry (theta0) -- read, not transformed
    storeField rimPts = readFieldFile(rim/"points");
    storeField gcc = readFieldFile(gho/"cellCentres");
    const bool outFmtBinary = rimPts.binary;

    const bool haveGradU = isFile(rim/frames[0].first()/"gradU");

    // ------------------------------------------------ the rim normals
    // (only for gradU) -- the ALGORITHM of the reference script, not
    // mesh.Sf(): a fan triangulation about the mean of the face points,
    // summed left to right over the edges, max(|.|, 1e-300).
    vectorField rimN0;
    if (haveGradU)
    {
        const fileName pm = store/"constant"/"polyMesh";

        pointField pts;
        {
            IFstream is(pm/"points");
            readFoamFileHeader(is);
            pts = pointField(is);
        }
        faceList faces;
        {
            IFstream is(pm/"faces");
            readFoamFileHeader(is);
            faces = faceList(is);
        }
        label nF = -1, startF = -1;
        {
            IFstream is(pm/"boundary");
            readFoamFileHeader(is);
            // the patch list: N ( name {dict} ... )
            label nPatches(readLabel(is));
            is.readBegin("polyBoundaryMesh");
            for (label p = 0; p < nPatches; ++p)
            {
                word pname(is);
                dictionary pd(is);
                if (pname == "oldInternalFaces")
                {
                    nF = pd.get<label>("nFaces");
                    startF = pd.get<label>("startFace");
                }
            }
        }
        if (nF < 0)
        {
            FatalErrorInFunction
                << "Patch oldInternalFaces missing in the subset polyMesh"
                << exit(FatalError);
        }

        vectorField normals(nF, Zero);
        vectorField centres(nF, Zero);
        for (label i = 0; i < nF; ++i)
        {
            const face& fc = faces[startF + i];
            const label np = fc.size();
            vector c0(Zero);
            for (label k = 0; k < np; ++k) c0 += pts[fc[k]];
            c0 /= scalar(np);

            vector sf(Zero), ctr(Zero);
            scalar area = 0.0;
            for (label k = 0; k < np; ++k)
            {
                const point& a = pts[fc[k]];
                const point& b = pts[fc[(k + 1) % np]];
                const vector triSf = 0.5*((b - a) ^ (c0 - a));
                const scalar triA =
                    std::sqrt
                    (
                        (triSf.x()*triSf.x() + triSf.y()*triSf.y())
                      + triSf.z()*triSf.z()
                    );
                sf += triSf;
                ctr += triA*(a + b + c0)/3.0;
                area += triA;
            }
            const scalar sfm =
                std::sqrt
                (
                    (sf.x()*sf.x() + sf.y()*sf.y()) + sf.z()*sf.z()
                );
            normals[i] = sf/std::max(sfm, 1e-300);
            centres[i] = ctr/std::max(area, 1e-300);
        }

        // the face order: checked against boundaryData/points
        scalar dmax = 0;
        forAll(centres, i)
        {
            dmax = std::max(dmax, mag(centres[i] - rimPts.v[i]));
        }
        if (dmax > 1e-8)
        {
            // fallback: a 1:1 nearest match (sorted parallel cases)
            Info<< "rim: the patch order differs from the store (max "
                << dmax << "); trying a 1:1 match" << endl;
            labelList idx(nF, -1);
            boolList used(nF, false);
            scalar ddmax = 0;
            forAll(rimPts.v, i)
            {
                scalar best = GREAT; label bj = -1;
                forAll(centres, j)
                {
                    const scalar dd = magSqr(centres[j] - rimPts.v[i]);
                    if (dd < best) { best = dd; bj = j; }
                }
                idx[i] = bj;
                ddmax = std::max(ddmax, std::sqrt(best));
                if (bj >= 0) used[bj] = true;
            }
            label nUsed = 0;
            forAll(used, j) if (used[j]) ++nUsed;
            if (ddmax > 1e-8 || nUsed != nF)
            {
                FatalErrorInFunction
                    << "The rim face centres of polyMesh do not"
                    << " match boundaryData/points (max "
                    << dmax << ")" << exit(FatalError);
            }
            vectorField nrm2(nF);
            forAll(idx, i) nrm2[i] = normals[idx[i]];
            normals = nrm2;
        }
        rimN0 = normals;
    }

    // ------------------------------------------------ the output skeleton
    if (exists(out))
    {
        FatalErrorInFunction << out << " exists already" << exit(FatalError);
    }
    Info<< "Copying the store skeleton (verbatim) ..." << endl;
    copyTree(store, out);

    const fileName rimO = out/"constant"/"boundaryData"/"oldInternalFaces";
    const fileName ghoO = out/"constant"/"boundaryData"/"ghostCells";

    // the constant entrainments (Omega x x0), plain componentwise cross product
    auto crossF = [](const vector& a, const vector& b) -> vector
    {
        return vector
        (
            a.y()*b.z() - a.z()*b.y(),
            a.z()*b.x() - a.x()*b.z(),
            a.x()*b.y() - a.y()*b.x()
        );
    };

    vectorField entRim(rimPts.v.size());
    forAll(entRim, i) entRim[i] = crossF(Omega, rimPts.v[i] - origin);
    vectorField entGho(gcc.v.size());
    forAll(entGho, i) entGho[i] = crossF(Omega, gcc.v[i] - origin);

    tensor E0;   // E0[i][j] = (Omega x e_i)_j
    for (int i = 0; i < 3; ++i)
    {
        vector e(Zero); e[i] = 1.0;
        const vector r = crossF(Omega, e);
        for (int j = 0; j < 3; ++j) E0[i*3 + j] = r[j];
    }

    // v1.2: the neighbour-cell velocity table: the entrainment velocity at
    // the neighbour cell centres (nbrPoints of the store)
    vectorField entNbr;
    if (isFile(rim/"nbrPoints"))
    {
        const storeField nbrPts = readFieldFile(rim/"nbrPoints");
        entNbr.setSize(nbrPts.v.size());
        forAll(entNbr, i) entNbr[i] = crossF(Omega, nbrPts.v[i] - origin);
    }

    vectorField entN;
    if (haveGradU)
    {
        entN.setSize(rimN0.size());
        forAll(entN, i) entN[i] = crossF(Omega, rimN0[i]);
    }

    // entrainmentPhi = (Omega x (x_f0 - origin)) . Sf0 -- constant per face
    if (isFile(gho/"ghostInteriorFaceCentres"))
    {
        storeField gifC = readFieldFile(gho/"ghostInteriorFaceCentres");
        storeField gifSf = readFieldFile(gho/"ghostInteriorFaceSf");
        scalarField entPhi(gifC.v.size());
        forAll(entPhi, i)
        {
            const vector c = crossF(Omega, gifC.v[i] - origin);
            const vector& sf = gifSf.v[i];
            entPhi[i] = (c.x()*sf.x() + c.y()*sf.y()) + c.z()*sf.z();
        }
        writeFieldFileRaw
        (
            ghoO/"entrainmentPhi",
            entPhi.cdata(), entPhi.size(), 1, outFmtBinary
        );
    }

    // ------------------------------------------------ the transformation
    label nDone = 0;
    forAll(frames, k)
    {
        const fileName& tname = frames[k].first();
        const scalar tk = frames[k].second();
        const tensor Rb = Rback(omega*tk - theta0, ax);

        for (int leg = 0; leg < 2; ++leg)
        {
            const fileName dpath = (leg == 0 ? rim : gho)/tname;
            const fileName dout = (leg == 0 ? rimO : ghoO)/tname;
            const vectorField& ent = (leg == 0 ? entRim : entGho);
            if (!isDir(dpath)) continue;

            fileNameList files(readDir(dpath, fileName::FILE));
            std::sort(files.begin(), files.end());
            for (const fileName& f : files)
            {
                const word base(f);
                // scalars, scalar normal gradients, phi: they stay the copies
                if (ncompByName(base) == 1) continue;

                storeField fld = readFieldFile(dpath/f);

                if (base == "U" && fld.ncomp == 3)
                {
                    forAll(fld.v, i)
                    {
                        fld.v[i] = rotL2R(Rb, fld.v[i]) - ent[i];
                    }
                }
                else if (base == "nbrU" && fld.ncomp == 3)
                {
                    if (leg != 0 || entNbr.size() != fld.v.size())
                    {
                        FatalErrorInFunction
                            << "nbrU in " << dpath << ": the store has no"
                            << " matching nbrPoints (the neighbour cell"
                            << " centres), needed for the relative velocity"
                            << " of the neighbour table; extract with"
                            << " extractNeighbourPoints true or with"
                            << " extractNeighbours false" << exit(FatalError);
                    }
                    forAll(fld.v, i)
                    {
                        fld.v[i] = rotL2R(Rb, fld.v[i]) - entNbr[i];
                    }
                }
                else if (base == "gradU" && fld.ncomp == 3)
                {
                    forAll(fld.v, i)
                    {
                        fld.v[i] = rotL2R(Rb, fld.v[i]) - entN[i];
                    }
                }
                else if (base.starts_with("fullGrad") && fld.ncomp == 9)
                {
                    // G' = Rb·G·Rb^T - E0, summed in the (m,n) order of
                    // the reference script (einsum im,kmn,jn->kij)
                    forAll(fld.t, cell)
                    {
                        const tensor G = fld.t[cell];
                        tensor Gp;
                        for (int i = 0; i < 3; ++i)
                        {
                            for (int j = 0; j < 3; ++j)
                            {
                                scalar acc = 0.0;
                                for (int m = 0; m < 3; ++m)
                                {
                                    for (int n = 0; n < 3; ++n)
                                    {
                                        acc +=
                                            Rb[i*3 + m]*G[m*3 + n]
                                           *Rb[j*3 + n];
                                    }
                                }
                                Gp[i*3 + j] = acc - E0[i*3 + j];
                            }
                        }
                        fld.t[cell] = Gp;
                    }
                }
                else if (fld.ncomp == 3)
                {
                    // other transported vector fields: a pure rotation
                    forAll(fld.v, i)
                    {
                        fld.v[i] = rotL2R(Rb, fld.v[i]);
                    }
                }
                else
                {
                    continue;
                }

                const double* dp =
                    (fld.ncomp == 3)
                  ? reinterpret_cast<const double*>(fld.v.cdata())
                  : (fld.ncomp == 9)
                  ? reinterpret_cast<const double*>(fld.t.cdata())
                  : fld.s.cdata();
                writeFieldFileRaw(dout/f, dp, fld.n, fld.ncomp, fld.binary);
            }
        }
        ++nDone;
    }

    // ------------------------------------------------ the headers
    {
        std::ofstream f
        (
            (out/"constant"/"boundaryData"/"frameTransform").c_str()
        );
        f << "FoamFile\n{\n    version     2.0;\n    format      ascii;\n"
             "    class       dictionary;\n"
             "    object      frameTransform;\n}\n\n";
        f << "frameTransformed true;\n";
        f << "omega           " << pyRepr(omega) << ";\n";
        f << "axis            (" << pyRepr(axisRaw.x()) << " "
          << pyRepr(axisRaw.y()) << " " << pyRepr(axisRaw.z()) << ");\n";
        f << "origin          (" << pyRepr(origin.x()) << " "
          << pyRepr(origin.y()) << " " << pyRepr(origin.z()) << ");\n";
        f << "theta0          " << pyRepr(theta0) << ";\n";
        f << "timeStart       " << pyRepr(t0) << ";\n";
        f << "deltaT          " << pyRepr(deltaT) << ";\n";
        f << "nFrames         " << nDone << ";\n";
        f << "sourceCase      \""
          << (haveSrc
              ? std::string(fileName(src).toAbsolute())
              : std::string("<header>"))
          << "\";\n";
        f << "// The time directories at the root of the store "
             "(initial fields)\n// stay in the ABSOLUTE frame "
             "(copied verbatim).\n"
             "// phi (ghost-interior) is the flux RELATIVE to the mesh "
             "(makeRelative in pEqn)\n// = the co-rotating flux: "
             "copied untouched; see entrainmentPhi for reference.\n";
    }
    {
        // the SAME strings as frameTransform => the strict check of the
        // solver compares two files written from the same source (point 5b)
        std::ofstream f
        (
            (out/"constant"/"rotatingFrameProperties").c_str()
        );
        f << "FoamFile\n{\n    version     2.0;\n"
             "    format      ascii;\n    class       dictionary;\n"
             "    object      rotatingFrameProperties;\n}\n\n";
        f << "// written by resimRotorFrame -- do NOT edit by hand\n";
        f << "active  true;\n";
        f << "origin  (" << pyRepr(origin.x()) << " "
          << pyRepr(origin.y()) << " " << pyRepr(origin.z()) << ");\n";
        f << "axis    (" << pyRepr(axisRaw.x()) << " "
          << pyRepr(axisRaw.y()) << " " << pyRepr(axisRaw.z()) << ");\n";
        f << "omega   " << pyRepr(omega) << ";\n";
    }

    Info<< "Transformed: " << nDone << " frames -> " << out << nl
        << "  omega=" << pyRepr(omega).c_str()
        << " axis=" << ax << " origin=" << origin << nl
        << "  theta0=" << pyRepr(theta0).c_str()
        << " t0=" << pyRepr(t0).c_str()
        << " deltaT=" << pyRepr(deltaT).c_str() << nl
        << "End\n" << endl;

    return 0;
}

// ************************************************************************* //
