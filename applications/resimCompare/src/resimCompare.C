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

Application
    resimCompare

Description
    Strict-0 verdict and statistics comparator for resimFoam G3 chains.

    Compares the internal fields of a full-domain "source" case against a
    "window" (subset/replay) case through the window's cell map
    (constant/boundaryData/ghostCells/sourceCellMap: window cell i is source
    cell sourceCellMap[i]).  The map and the fields are read directly from
    disk, ASCII or binary, with the format auto-detected from each file's
    FoamFile header ("format ascii;" / "format binary;").  Binary label
    lists are int32 unless the header's optional arch entry says otherwise
    ("label=64"); binary scalars must be 64-bit.

    Pair mode (default) compares one time instant and issues the STRICT-0
    verdict: PASS if and only if every compared value differs by literally
    0.0.  Per-field max|diff| is reported in full precision (%.17g)
    together with the count of differing scalar values (vector fields count
    3 values per cell).

    Chain mode (-chain, with -dump) reproduces the historical chaincheck
    acceptance sweep:
      [pair]  per written step, per-field max|diff| of source-vs-window
              through the map: this is the strict-0 claim, gated;
      [pair][bit] final step, raw 64-bit word comparison (stricter than
              |diff|: catches -0.0/+0.0 and NaN-payload mismatches), gated;
      [noise] final step, window vs the ORIGINAL dump run (-dump): the
              solver-noise level between the iterative dump flow and the
              reduced/direct pair flow.  Reported only, never gated -- it
              is not part of the pair verdict.

    -zones splits the pair comparison into band cells (the window cells
    listed in constant/boundaryData/ghostCells/ghostCellMap) and interior
    cells -- the diagnostic that localized the phi-IC asymmetry.

    -writeSourceZone <sourceCase> reads the store's sourceGhostCells list
    (window case, constant/boundaryData/ghostCells/sourceGhostCells) and
    writes <sourceCase>/constant/polyMesh/cellZones containing a single
    "ghostCells" cellZone, byte-identical to the zone file the G3
    congruent source re-run consumes.

Usage
    \b resimCompare -source <caseA> -window <caseB>
                    [-time <t|latestTime>] [-fields "(U p)"] [-zones]

    \b resimCompare -chain -source <caseA> -window <caseB> -dump <caseC>
                    [-fields "(p U)"] [-zones]

    \b resimCompare -window <caseB> -writeSourceZone <sourceCase>

    Options:
        -source <dir>   Full-domain source case (the congruent re-run in a
                        G3 pair)
        -window <dir>   Window (subset/replay) case holding the
                        constant/boundaryData/ghostCells store
        -dump <dir>     Original dump run (chain mode noise reference)
        -time <t>       Time to compare, or "latestTime" (default)
        -fields <list>  Fields to compare, e.g. "(U p nut)" (default "(U p)")
        -chain          Chain mode: all-steps pair sweep + final-step bit
                        comparison + dump-run noise level
        -zones          Report band (ghostCellMap) and interior cells
                        separately
        -writeSourceZone <dir>
                        Write constant/polyMesh/cellZones (ghostCells zone)
                        into <dir> from the window store's sourceGhostCells

    Exit status:
        0  STRICT-0 PASS (pair/chain verdict holds), or zone written
        1  comparison ran, at least one compared value differs
        2  error (missing case/file/option, malformed input, ...)

\*---------------------------------------------------------------------------*/

#include "argList.H"
#include "fileName.H"
#include "OSspecific.H"
#include "IOstreams.H"

#include <algorithm>
#include <cctype>
#include <cmath>
#include <cstdarg>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <iostream>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

using namespace Foam;

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

// Error type for all anticipated failures: caught in main() -> exit code 2
struct ResimError : public std::runtime_error
{
    explicit ResimError(const std::string& what)
    :
        std::runtime_error(what)
    {}
};


static std::string vfmt(const char* fs, ...)
{
    char buf[1024];
    va_list ap;
    va_start(ap, fs);
    vsnprintf(buf, sizeof(buf), fs, ap);
    va_end(ap);
    return std::string(buf);
}


// Full-precision rendering of a double (round-trip exact)
static std::string fullPrec(double v)
{
    return vfmt("%.17g", v);
}


// * * * * * * * * * * * * * * * * *  IO  * * * * * * * * * * * * * * * * * //

static std::string readFileBytes(const fileName& path)
{
    std::ifstream is(path.c_str(), std::ios::binary);
    if (!is)
    {
        throw ResimError("cannot open " + path);
    }
    is.seekg(0, std::ios::end);
    const std::streamoff len = is.tellg();
    is.seekg(0, std::ios::beg);
    std::string buf;
    buf.resize(static_cast<size_t>(len));
    if (len && !is.read(&buf[0], len))
    {
        throw ResimError("cannot read " + path);
    }
    return buf;
}


// Little-endian byte assembly: deterministic on any host
static inline uint32_t leU32(const unsigned char* b)
{
    return
        uint32_t(b[0])
      | (uint32_t(b[1]) << 8)
      | (uint32_t(b[2]) << 16)
      | (uint32_t(b[3]) << 24);
}

static inline uint64_t leU64(const unsigned char* b)
{
    return uint64_t(leU32(b)) | (uint64_t(leU32(b + 4)) << 32);
}

static inline double leDouble(const unsigned char* b)
{
    const uint64_t u = leU64(b);
    double d;
    std::memcpy(&d, &u, 8);
    return d;
}

static inline uint64_t doubleBits(double d)
{
    uint64_t u;
    std::memcpy(&u, &d, 8);
    return u;
}


// * * * * * * * * * * * *  FoamFile header parsing  * * * * * * * * * * * * //

struct FoamHeader
{
    bool binary = false;
    int labelBytes = 4;     // arch "label=NN" (default int32, per G3 stores)
    int scalarBytes = 8;    // arch "scalar=NN"
    std::string className;
    size_t end = 0;         // offset just past the FoamFile dictionary '}'
};


// Extract "keyword value;" from the FoamFile dictionary body,
// honouring quoted strings (arch "LSB;label=32;scalar=64" holds ';')
static std::string headerEntry(const std::string& hdr, const std::string& kw)
{
    size_t i = 0;
    const size_t n = hdr.size();

    auto skipWs = [&]()
    {
        while (i < n)
        {
            if (std::isspace(static_cast<unsigned char>(hdr[i])))
            {
                ++i;
            }
            else if (hdr[i] == '/' && i + 1 < n && hdr[i+1] == '/')
            {
                while (i < n && hdr[i] != '\n') ++i;
            }
            else if (hdr[i] == '/' && i + 1 < n && hdr[i+1] == '*')
            {
                i += 2;
                while (i + 1 < n && !(hdr[i] == '*' && hdr[i+1] == '/')) ++i;
                i = (i + 2 < n ? i + 2 : n);
            }
            else
            {
                break;
            }
        }
    };

    while (i < n)
    {
        skipWs();
        if (i >= n) break;

        // keyword token
        size_t s = i;
        while
        (
            i < n
         && !std::isspace(static_cast<unsigned char>(hdr[i]))
         && hdr[i] != ';'
        )
        {
            ++i;
        }
        const std::string tok = hdr.substr(s, i - s);

        // value up to ';', quotes respected
        std::string val;
        skipWs();
        while (i < n && hdr[i] != ';')
        {
            if (hdr[i] == '"')
            {
                const size_t q = i++;
                while (i < n && hdr[i] != '"') ++i;
                if (i < n) ++i;
                val += hdr.substr(q, i - q);
            }
            else
            {
                val += hdr[i++];
            }
        }
        if (i < n) ++i;   // consume ';'

        // trim
        size_t a = val.find_first_not_of(" \t\r\n");
        size_t b = val.find_last_not_of(" \t\r\n");
        if (tok == kw)
        {
            return
            (
                a == std::string::npos
              ? std::string()
              : val.substr(a, b - a + 1)
            );
        }
    }

    return "";
}


static FoamHeader parseFoamHeader(const std::string& buf, const fileName& path)
{
    const size_t fh = buf.find("FoamFile");
    if (fh == std::string::npos)
    {
        throw ResimError("no FoamFile header in " + path);
    }
    const size_t ob = buf.find('{', fh);
    if (ob == std::string::npos)
    {
        throw ResimError("malformed FoamFile header in " + path);
    }

    // matching close brace, quote-aware
    size_t i = ob;
    int depth = 0;
    size_t cb = std::string::npos;
    while (i < buf.size())
    {
        const char c = buf[i];
        if (c == '"')
        {
            ++i;
            while (i < buf.size() && buf[i] != '"') ++i;
        }
        else if (c == '{')
        {
            ++depth;
        }
        else if (c == '}')
        {
            if (--depth == 0)
            {
                cb = i;
                break;
            }
        }
        ++i;
    }
    if (cb == std::string::npos)
    {
        throw ResimError("unterminated FoamFile header in " + path);
    }

    const std::string hdr = buf.substr(ob + 1, cb - ob - 1);

    FoamHeader h;
    h.end = cb + 1;
    h.className = headerEntry(hdr, "class");

    const std::string format = headerEntry(hdr, "format");
    if (format == "binary")
    {
        h.binary = true;
    }
    else if (format == "ascii")
    {
        h.binary = false;
    }
    else
    {
        throw ResimError
        (
            "unsupported format \"" + format + "\" in " + path
        );
    }

    std::string arch = headerEntry(hdr, "arch");
    if (!arch.empty())
    {
        if (arch.find("MSB") != std::string::npos)
        {
            throw ResimError("big-endian (MSB) data unsupported: " + path);
        }
        size_t p = arch.find("label=");
        if (p != std::string::npos)
        {
            h.labelBytes = std::atoi(arch.c_str() + p + 6) / 8;
        }
        p = arch.find("scalar=");
        if (p != std::string::npos)
        {
            h.scalarBytes = std::atoi(arch.c_str() + p + 7) / 8;
        }
    }
    if (h.labelBytes != 4 && h.labelBytes != 8)
    {
        throw ResimError("unsupported label width in " + path);
    }

    return h;
}


// * * * * * * * * * * * * *  token-level cursor * * * * * * * * * * * * * * //

struct Cursor
{
    const char* p;
    const char* e;
    fileName file;

    Cursor(const std::string& buf, size_t off, const fileName& f)
    :
        p(buf.data() + off),
        e(buf.data() + buf.size()),
        file(f)
    {}

    void skipWsComments()
    {
        while (p < e)
        {
            if (std::isspace(static_cast<unsigned char>(*p)))
            {
                ++p;
            }
            else if (*p == '/' && p + 1 < e && p[1] == '/')
            {
                while (p < e && *p != '\n') ++p;
            }
            else if (*p == '/' && p + 1 < e && p[1] == '*')
            {
                p += 2;
                while (p + 1 < e && !(*p == '*' && p[1] == '/')) ++p;
                p = (p + 2 <= e ? p + 2 : e);
            }
            else
            {
                break;
            }
        }
    }

    void expect(char c, const char* what)
    {
        skipWsComments();
        if (p >= e || *p != c)
        {
            throw ResimError
            (
                vfmt
                (
                    "expected '%c' (%s) at byte %ld in ",
                    c, what, long(p - e)
                )
              + file
            );
        }
        ++p;
    }

    size_t parseCount()
    {
        skipWsComments();
        if (p >= e || !std::isdigit(static_cast<unsigned char>(*p)))
        {
            throw ResimError("expected a list size count in " + file);
        }
        size_t v = 0;
        while (p < e && std::isdigit(static_cast<unsigned char>(*p)))
        {
            v = v*10 + size_t(*p - '0');
            ++p;
        }
        return v;
    }

    int64_t parseLabel()
    {
        skipWsComments();
        char* end = nullptr;
        // buffer is a std::string: NUL-terminated at e
        const long long v = std::strtoll(p, &end, 10);
        if (end == p)
        {
            throw ResimError("malformed label in " + file);
        }
        p = end;
        return int64_t(v);
    }

    double parseScalar()
    {
        skipWsComments();
        char* end = nullptr;
        const double v = std::strtod(p, &end);
        if (end == p)
        {
            throw ResimError("malformed scalar in " + file);
        }
        p = end;
        return v;
    }
};


// * * * * * * * * * * * * * *  label lists  * * * * * * * * * * * * * * * * //

struct LabelListData
{
    std::vector<int64_t> values;
    bool binary = false;
    int labelBytes = 4;
};


static LabelListData readLabelList(const fileName& path)
{
    const std::string buf = readFileBytes(path);
    const FoamHeader h = parseFoamHeader(buf, path);

    LabelListData out;
    out.binary = h.binary;
    out.labelBytes = h.labelBytes;

    Cursor c(buf, h.end, path);
    const size_t n = c.parseCount();
    c.expect('(', "start of label list");

    out.values.resize(n);

    if (h.binary)
    {
        const size_t need = n*size_t(h.labelBytes);
        if (size_t(c.e - c.p) < need + 1)
        {
            throw ResimError
            (
                vfmt
                (
                    "binary label list truncated: need %zu+1 bytes, "
                    "have %zu, in ",
                    need, size_t(c.e - c.p)
                )
              + path
            );
        }
        const unsigned char* b =
            reinterpret_cast<const unsigned char*>(c.p);
        for (size_t i = 0; i < n; ++i)
        {
            out.values[i] =
            (
                h.labelBytes == 4
              ? int64_t(int32_t(leU32(b + 4*i)))
              : int64_t(leU64(b + 8*i))
            );
        }
        c.p += need;
        c.expect(')', "end of binary label list");
    }
    else
    {
        for (size_t i = 0; i < n; ++i)
        {
            out.values[i] = c.parseLabel();
        }
        c.expect(')', "end of label list");
    }

    return out;
}


// * * * * * * * * * * * * *  internal fields  * * * * * * * * * * * * * * * //

struct FieldData
{
    int ncomp = 1;               // 1 = scalar, 3 = vector
    bool uniform = false;
    size_t n = 0;                // cells (0 when uniform: count unknown)
    std::vector<double> values;  // uniform: ncomp entries; else n*ncomp
    bool binary = false;

    inline double at(size_t celli, int c) const
    {
        return uniform ? values[c] : values[celli*ncomp + c];
    }
};


static FieldData readInternalField(const fileName& path)
{
    const std::string buf = readFileBytes(path);
    const FoamHeader h = parseFoamHeader(buf, path);

    FieldData f;
    f.binary = h.binary;

    int classNcomp = 0;
    if (h.className == "volScalarField") classNcomp = 1;
    else if (h.className == "volVectorField") classNcomp = 3;

    const size_t kw = buf.find("internalField", h.end);
    if (kw == std::string::npos)
    {
        throw ResimError("no internalField entry in " + path);
    }

    Cursor c(buf, kw + std::strlen("internalField"), path);
    c.skipWsComments();

    // "uniform" or "nonuniform"
    const char* ts = c.p;
    while
    (
        c.p < c.e
     && std::isalpha(static_cast<unsigned char>(*c.p))
    )
    {
        ++c.p;
    }
    const std::string kind(ts, c.p);

    if (kind == "uniform")
    {
        f.uniform = true;
        c.skipWsComments();
        if (c.p < c.e && *c.p == '(')
        {
            ++c.p;
            f.ncomp = 3;
            f.values.resize(3);
            for (int i = 0; i < 3; ++i)
            {
                f.values[i] = c.parseScalar();
            }
            c.expect(')', "end of uniform vector");
        }
        else
        {
            f.ncomp = 1;
            f.values.resize(1);
            f.values[0] = c.parseScalar();
        }
    }
    else if (kind == "nonuniform")
    {
        c.skipWsComments();
        if (size_t(c.e - c.p) < 5 || std::strncmp(c.p, "List<", 5) != 0)
        {
            throw ResimError("expected List<...> in " + path);
        }
        c.p += 5;
        const char* es = c.p;
        while (c.p < c.e && *c.p != '>') ++c.p;
        const std::string elem(es, c.p);
        if (c.p < c.e) ++c.p;   // '>'

        if (elem == "scalar") f.ncomp = 1;
        else if (elem == "vector") f.ncomp = 3;
        else
        {
            throw ResimError
            (
                "unsupported internalField List<" + elem + "> in " + path
            );
        }

        f.n = c.parseCount();
        c.expect('(', "start of field data");
        f.values.resize(f.n*size_t(f.ncomp));

        if (h.binary)
        {
            if (h.scalarBytes != 8)
            {
                throw ResimError
                (
                    "unsupported binary scalar width (scalar!=64) in " + path
                );
            }
            const size_t need = f.n*size_t(f.ncomp)*8;
            if (size_t(c.e - c.p) < need + 1)
            {
                throw ResimError
                (
                    vfmt
                    (
                        "binary internalField truncated: need %zu+1 bytes, "
                        "have %zu, in ",
                        need, size_t(c.e - c.p)
                    )
                  + path
                );
            }
            const unsigned char* b =
                reinterpret_cast<const unsigned char*>(c.p);
            for (size_t i = 0; i < f.n*size_t(f.ncomp); ++i)
            {
                f.values[i] = leDouble(b + 8*i);
            }
            c.p += need;
            c.expect(')', "end of binary field data");
        }
        else if (f.ncomp == 1)
        {
            for (size_t i = 0; i < f.n; ++i)
            {
                f.values[i] = c.parseScalar();
            }
            c.expect(')', "end of field data");
        }
        else
        {
            for (size_t i = 0; i < f.n; ++i)
            {
                c.expect('(', "start of vector");
                for (int k = 0; k < 3; ++k)
                {
                    f.values[3*i + k] = c.parseScalar();
                }
                c.expect(')', "end of vector");
            }
            c.expect(')', "end of field data");
        }
    }
    else
    {
        throw ResimError
        (
            "unsupported internalField kind \"" + kind + "\" in " + path
        );
    }

    if (classNcomp && classNcomp != f.ncomp)
    {
        throw ResimError
        (
            "class " + h.className + " but internalField has "
          + std::to_string(f.ncomp) + " components in " + path
        );
    }

    return f;
}


// * * * * * * * * * * * * * *  comparison core  * * * * * * * * * * * * * * //

struct CmpStats
{
    double maxAbs = 0.0;        // max |a-b| over finite differences
    double sumSq = 0.0;         // sum of (a-b)^2 over finite differences
    uint64_t nDiffVals = 0;     // scalar values with !(a == b)
    uint64_t nDiffWords = 0;    // raw 64-bit words differing
    uint64_t nVals = 0;         // scalar values compared
    uint64_t nNaN = 0;          // comparisons with non-finite difference

    double rms() const
    {
        return nVals ? std::sqrt(sumSq/double(nVals)) : 0.0;
    }

    bool strictZero() const
    {
        return nDiffVals == 0 && nNaN == 0;
    }

    bool bitIdentical() const
    {
        return nDiffWords == 0;
    }
};


// Compare src (restricted through map) against window on the window cells
// given by 'select' (nullptr: all window cells 0..map.size()-1).
static CmpStats compareThroughMap
(
    const FieldData& src,
    const FieldData& win,
    const std::vector<int64_t>& map,
    const std::string& fieldName,
    const std::vector<int64_t>* select = nullptr
)
{
    const size_t N = map.size();

    if (!win.uniform && win.n != N)
    {
        throw ResimError
        (
            vfmt
            (
                "window field %s has %zu cells but sourceCellMap has "
                "%zu entries",
                fieldName.c_str(), win.n, N
            )
        );
    }
    if (src.ncomp != win.ncomp)
    {
        throw ResimError
        (
            "component count mismatch for field " + fieldName
        );
    }

    CmpStats st;
    const size_t M = (select ? select->size() : N);

    for (size_t k = 0; k < M; ++k)
    {
        const size_t i = (select ? size_t((*select)[k]) : k);
        if (i >= N)
        {
            throw ResimError
            (
                "ghostCellMap entry out of range of the window mesh"
            );
        }
        const int64_t si = map[i];
        if (!src.uniform && (si < 0 || size_t(si) >= src.n))
        {
            throw ResimError
            (
                vfmt
                (
                    "sourceCellMap entry %lld out of range for source "
                    "field %s (n=%zu) -- wrong -source case?",
                    static_cast<long long>(si), fieldName.c_str(), src.n
                )
            );
        }

        for (int c = 0; c < win.ncomp; ++c)
        {
            const double a = src.at(size_t(si < 0 ? 0 : si), c);
            const double b = win.at(i, c);

            ++st.nVals;
            if (!(a == b)) ++st.nDiffVals;
            if (doubleBits(a) != doubleBits(b)) ++st.nDiffWords;

            const double d = std::fabs(a - b);
            if (std::isnan(d))
            {
                ++st.nNaN;
            }
            else
            {
                st.sumSq += d*d;
                if (d > st.maxAbs)
                {
                    st.maxAbs = d;
                }
            }
        }
    }

    return st;
}


// * * * * * * * * * * * * * *  time handling  * * * * * * * * * * * * * * * //

struct TimeDirName
{
    std::string name;
    double value;
};


static bool parseFullDouble(const std::string& s, double& v)
{
    if (s.empty()) return false;
    char* end = nullptr;
    v = std::strtod(s.c_str(), &end);
    return end && *end == '\0' && end != s.c_str();
}


static std::vector<TimeDirName> listTimeDirs(const fileName& caseDir)
{
    if (!isDir(caseDir))
    {
        throw ResimError("case directory not found: " + caseDir);
    }
    fileNameList dirs = readDir(caseDir, fileName::DIRECTORY);

    std::vector<TimeDirName> out;
    for (const fileName& d : dirs)
    {
        double v;
        if (parseFullDouble(d, v))
        {
            out.push_back({std::string(d), v});
        }
    }
    std::sort
    (
        out.begin(),
        out.end(),
        [](const TimeDirName& a, const TimeDirName& b)
        {
            return (a.value != b.value ? a.value < b.value : a.name < b.name);
        }
    );
    return out;
}


// Resolve a wanted time (name or numeric value) in a case's time list;
// returns empty string if absent.
static std::string resolveTime
(
    const std::vector<TimeDirName>& times,
    const std::string& wanted
)
{
    for (const auto& t : times)
    {
        if (t.name == wanted) return t.name;
    }
    double w;
    if (parseFullDouble(wanted, w))
    {
        for (const auto& t : times)
        {
            if (t.value == w) return t.name;
        }
    }
    return "";
}


static bool allFieldsPresent
(
    const fileName& caseDir,
    const std::string& timeName,
    const std::vector<std::string>& fields
)
{
    for (const auto& f : fields)
    {
        if (!isFile(caseDir/timeName/f))
        {
            return false;
        }
    }
    return true;
}


// * * * * * * * * * * * * *  option/field parsing * * * * * * * * * * * * * //

static std::vector<std::string> parseFieldList(std::string s)
{
    for (char& c : s)
    {
        if (c == '(' || c == ')' || c == ',') c = ' ';
    }
    std::vector<std::string> out;
    std::istringstream ss(s);
    std::string w;
    while (ss >> w)
    {
        out.push_back(w);
    }
    if (out.empty())
    {
        throw ResimError("empty -fields list");
    }
    return out;
}


static std::string mapFormatDesc(const LabelListData& l)
{
    if (!l.binary) return "ascii";
    return (l.labelBytes == 4 ? "binary int32" : "binary int64");
}


// * * * * * * * * * * * *  band/interior split (-zones)  * * * * * * * * * //

struct ZoneSplit
{
    std::vector<int64_t> band;       // window cells in ghostCellMap
    std::vector<int64_t> interior;   // the complement
};


static ZoneSplit makeZoneSplit
(
    const fileName& windowCase,
    size_t nWinCells
)
{
    const fileName gcm
    (
        windowCase/"constant"/"boundaryData"/"ghostCells"/"ghostCellMap"
    );
    if (!isFile(gcm))
    {
        throw ResimError("-zones: ghostCellMap not found: " + gcm);
    }

    const LabelListData l = readLabelList(gcm);

    std::vector<char> isBand(nWinCells, 0);
    for (const int64_t i : l.values)
    {
        if (i < 0 || size_t(i) >= nWinCells)
        {
            throw ResimError
            (
                vfmt
                (
                    "ghostCellMap entry %lld outside window mesh (n=%zu)",
                    static_cast<long long>(i), nWinCells
                )
            );
        }
        isBand[size_t(i)] = 1;
    }

    ZoneSplit z;
    z.band.assign(l.values.begin(), l.values.end());
    z.interior.reserve(nWinCells - z.band.size());
    for (size_t i = 0; i < nWinCells; ++i)
    {
        if (!isBand[i]) z.interior.push_back(int64_t(i));
    }
    return z;
}


// * * * * * * * * * * * * *  -writeSourceZone  * * * * * * * * * * * * * * //

// Byte-identical to the historical Allrun-g3 python zone writer
static int writeSourceZone
(
    const fileName& windowCase,
    const fileName& targetCase
)
{
    const fileName src
    (
        windowCase/"constant"/"boundaryData"/"ghostCells"/"sourceGhostCells"
    );
    if (!isFile(src))
    {
        throw ResimError("sourceGhostCells not found: " + src);
    }

    const LabelListData l = readLabelList(src);

    if (!isDir(targetCase))
    {
        throw ResimError("target case not found: " + targetCase);
    }
    const fileName outDir(targetCase/"constant"/"polyMesh");
    if (!isDir(outDir) && !mkDir(outDir))
    {
        throw ResimError("cannot create " + outDir);
    }

    std::string zone;
    zone.reserve(64 + 8*l.values.size());
    zone +=
        "FoamFile\n"
        "{\n"
        "    version     2.0;\n"
        "    format      ascii;\n"
        "    class       regIOobject;\n"
        "    location    \"constant/polyMesh\";\n"
        "    object      cellZones;\n"
        "}\n"
        "// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * "
        "* * * * //\n"
        "\n"
        "1\n"
        "(\n"
        "ghostCells\n"
        "{\n"
        "    type cellZone;\n"
        "cellLabels      List<label>\n";
    zone += std::to_string(l.values.size());
    zone += "\n(\n";
    for (size_t i = 0; i < l.values.size(); ++i)
    {
        if (i) zone += '\n';
        zone += std::to_string(static_cast<long long>(l.values[i]));
    }
    zone += "\n)\n;\n}\n)\n";

    const fileName outFile(outDir/"cellZones");
    std::ofstream os(outFile.c_str(), std::ios::binary);
    if (!os || !os.write(zone.data(), std::streamsize(zone.size())))
    {
        throw ResimError("cannot write " + outFile);
    }
    os.close();

    Info<< "wrote " << outFile.c_str() << nl
        << "    ghostCells cellZone: " << label(l.values.size())
        << " cells  [sourceGhostCells: " << mapFormatDesc(l).c_str()
        << "]" << endl;

    return 0;
}


// * * * * * * * * * * * * * * *  pair mode * * * * * * * * * * * * * * * * //

struct PairContext
{
    fileName sourceCase;
    fileName windowCase;
    std::vector<std::string> fields;
    LabelListData map;
    bool zones = false;
};


// Compare all fields at one time; print full-precision report; return stats
static bool pairCompareAt
(
    const PairContext& ctx,
    const std::string& srcTime,
    const std::string& winTime
)
{
    bool allZero = true;

    for (const auto& fld : ctx.fields)
    {
        const FieldData src =
            readInternalField(ctx.sourceCase/srcTime/fld);
        const FieldData win =
            readInternalField(ctx.windowCase/winTime/fld);

        const CmpStats st =
            compareThroughMap(src, win, ctx.map.values, fld);

        Info<< "  " << fld.c_str() << ": max|diff| = "
            << fullPrec(st.maxAbs).c_str()
            << "   rms|diff| = "
            << fullPrec(st.rms()).c_str()
            << "   differing "
            << vfmt
               (
                   "%llu/%llu values",
                   static_cast<unsigned long long>(st.nDiffVals),
                   static_cast<unsigned long long>(st.nVals)
               ).c_str();
        if (st.nNaN)
        {
            Info<< vfmt
                   (
                       "   [%llu non-finite diffs]",
                       static_cast<unsigned long long>(st.nNaN)
                   ).c_str();
        }
        Info<< endl;

        if (ctx.zones)
        {
            const ZoneSplit z =
                makeZoneSplit(ctx.windowCase, ctx.map.values.size());

            const CmpStats bs = compareThroughMap
            (
                src, win, ctx.map.values, fld, &z.band
            );
            const CmpStats is = compareThroughMap
            (
                src, win, ctx.map.values, fld, &z.interior
            );

            Info<< "      band     ("
                << label(z.band.size()) << " cells): max|diff| = "
                << fullPrec(bs.maxAbs).c_str()
                << "   rms|diff| = "
                << fullPrec(bs.rms()).c_str()
                << vfmt
                   (
                       "   differing %llu/%llu",
                       static_cast<unsigned long long>(bs.nDiffVals),
                       static_cast<unsigned long long>(bs.nVals)
                   ).c_str()
                << nl
                << "      interior ("
                << label(z.interior.size()) << " cells): max|diff| = "
                << fullPrec(is.maxAbs).c_str()
                << "   rms|diff| = "
                << fullPrec(is.rms()).c_str()
                << vfmt
                   (
                       "   differing %llu/%llu",
                       static_cast<unsigned long long>(is.nDiffVals),
                       static_cast<unsigned long long>(is.nVals)
                   ).c_str()
                << endl;
        }

        if (!st.strictZero()) allZero = false;
    }

    return allZero;
}


static int runPair(const PairContext& ctx, const std::string& timeOpt)
{
    const auto srcTimes = listTimeDirs(ctx.sourceCase);
    const auto winTimes = listTimeDirs(ctx.windowCase);

    std::string winTime, srcTime;

    if (timeOpt == "latestTime")
    {
        for (auto it = winTimes.rbegin(); it != winTimes.rend(); ++it)
        {
            const std::string s =
                resolveTime(srcTimes, it->name);
            if
            (
                !s.empty()
             && allFieldsPresent(ctx.windowCase, it->name, ctx.fields)
             && allFieldsPresent(ctx.sourceCase, s, ctx.fields)
            )
            {
                winTime = it->name;
                srcTime = s;
                break;
            }
        }
        if (winTime.empty())
        {
            throw ResimError
            (
                "no common time with fields present in both cases"
            );
        }
    }
    else
    {
        winTime = resolveTime(winTimes, timeOpt);
        srcTime = resolveTime(srcTimes, timeOpt);
        if (winTime.empty() || srcTime.empty())
        {
            throw ResimError
            (
                "time " + timeOpt + " not found in "
              + std::string
                (
                    winTime.empty() ? ctx.windowCase : ctx.sourceCase
                )
            );
        }
        if
        (
            !allFieldsPresent(ctx.windowCase, winTime, ctx.fields)
         || !allFieldsPresent(ctx.sourceCase, srcTime, ctx.fields)
        )
        {
            throw ResimError
            (
                "requested field(s) missing at time " + timeOpt
            );
        }
    }

    Info<< "resimCompare: pair strict-0 comparison" << nl
        << "  source : " << ctx.sourceCase.c_str() << nl
        << "  window : " << ctx.windowCase.c_str() << nl
        << "  map    : sourceCellMap ["
        << mapFormatDesc(ctx.map).c_str() << ", "
        << label(ctx.map.values.size()) << " labels]" << nl
        << "  time   : " << winTime.c_str();
    if (srcTime != winTime)
    {
        Info<< " (source dir: " << srcTime.c_str() << ")";
    }
    Info<< nl << endl;

    const bool pass = pairCompareAt(ctx, srcTime, winTime);

    Info<< nl
        << "STRICT-0: "
        << (pass
            ? "PASS (every compared value is exactly 0.0)"
            : "FAIL (differences present)")
        << endl;

    return pass ? 0 : 1;
}


// * * * * * * * * * * * * * * *  chain mode  * * * * * * * * * * * * * * * //

// Bit-level (raw 64-bit word) comparison line at one step, chaincheck-style
static bool bitLineAt
(
    const fileName& aCase,          // restricted through map
    const PairContext& ctx,
    const std::string& aTime,
    const std::string& winTime,
    const char* tag
)
{
    std::string counts, maxs;
    bool allEqual = true;

    for (size_t fi = 0; fi < ctx.fields.size(); ++fi)
    {
        const auto& fld = ctx.fields[fi];

        const FieldData a = readInternalField(aCase/aTime/fld);
        const FieldData w = readInternalField(ctx.windowCase/winTime/fld);

        const CmpStats st = compareThroughMap(a, w, ctx.map.values, fld);

        if (fi)
        {
            counts += ", ";
            maxs += " ";
        }
        counts += vfmt
        (
            "%s words differing %llu/%llu",
            fld.c_str(),
            static_cast<unsigned long long>(st.nDiffWords),
            static_cast<unsigned long long>(st.nVals)
        );
        maxs += vfmt("max|d%s|=%.3e", fld.c_str(), st.maxAbs);

        if (!st.bitIdentical()) allEqual = false;
    }

    Info<< tag << " @ " << winTime.c_str() << ": "
        << counts.c_str() << ", " << maxs.c_str() << endl;

    return allEqual;
}


static int runChain
(
    const PairContext& ctx,
    const fileName& dumpCase
)
{
    const auto srcTimes = listTimeDirs(ctx.sourceCase);
    const auto winTimes = listTimeDirs(ctx.windowCase);

    // All written steps: window time > 0 with a matching source time
    // and all requested fields present on both sides
    std::vector<std::pair<std::string, std::string>> steps; // (win, src)
    for (const auto& t : winTimes)
    {
        if (!(t.value > 0)) continue;
        const std::string s = resolveTime(srcTimes, t.name);
        if (s.empty()) continue;
        if
        (
            allFieldsPresent(ctx.windowCase, t.name, ctx.fields)
         && allFieldsPresent(ctx.sourceCase, s, ctx.fields)
        )
        {
            steps.emplace_back(t.name, s);
        }
    }
    if (steps.empty())
    {
        throw ResimError
        (
            "chain mode: no common written steps between source and window"
        );
    }

    Info<< "resimCompare: chain mode" << nl
        << "  source (pair partner, congruent re-run) : "
        << ctx.sourceCase.c_str() << nl
        << "  window (replay under test)              : "
        << ctx.windowCase.c_str() << nl
        << "  dump   (original dump run, noise ref)   : "
        << dumpCase.c_str() << nl
        << "  map    : sourceCellMap ["
        << mapFormatDesc(ctx.map).c_str() << ", "
        << label(ctx.map.values.size()) << " labels]" << nl
        << "  steps  : " << label(steps.size())
        << " (" << steps.front().first.c_str()
        << " .. " << steps.back().first.c_str() << ")" << nl << endl;

    // -- [pair] strict-0 sweep over all steps (the gated claim)
    bool sweepOK = true;
    double worst = 0.0;

    for (const auto& st : steps)
    {
        std::string line = "[pair] " + st.first + ":";
        for (const auto& fld : ctx.fields)
        {
            const FieldData src =
                readInternalField(ctx.sourceCase/st.second/fld);
            const FieldData win =
                readInternalField(ctx.windowCase/st.first/fld);

            const CmpStats cs =
                compareThroughMap(src, win, ctx.map.values, fld);

            line += vfmt(" %s_max=%.3e", fld.c_str(), cs.maxAbs);
            if (!cs.strictZero()) sweepOK = false;
            if (cs.nNaN) sweepOK = false;
            if (cs.maxAbs > worst) worst = cs.maxAbs;
        }
        Info<< line.c_str() << endl;
    }

    Info<< "[pair] strict-0: "
        << (sweepOK
            ? std::string("PASS 0.0 (all steps)")
            : vfmt("FAIL (worst %.3e)", worst)).c_str()
        << endl;

    // -- [pair][bit] final step, raw words (gated)
    const std::string& winFinal = steps.back().first;
    const std::string& srcFinal = steps.back().second;

    const bool bitOK = bitLineAt
    (
        ctx.sourceCase, ctx, srcFinal, winFinal,
        "[pair][bit] window vs source"
    );

    // -- [noise] final step vs the dump run (reported, never gated)
    const std::string dumpTime =
        resolveTime(listTimeDirs(dumpCase), winFinal);
    if
    (
        !dumpTime.empty()
     && allFieldsPresent(dumpCase, dumpTime, ctx.fields)
    )
    {
        bitLineAt
        (
            dumpCase, ctx, dumpTime, winFinal,
            "[noise] window vs dump (solver noise, informational)"
        );
    }
    else
    {
        Info<< "[noise] dump fields not found at "
            << (dumpCase/winFinal).c_str() << " -- skipped" << endl;
    }

    // -- optional band/interior split of the pair comparison, final step
    if (ctx.zones)
    {
        Info<< nl << "[pair][zones] band/interior split @ "
            << winFinal.c_str() << ":" << endl;
        PairContext zctx(ctx);   // zones already set
        pairCompareAt(zctx, srcFinal, winFinal);
    }

    const bool pass = sweepOK && bitOK;
    Info<< "CHAIN VERDICT: "
        << (pass ? "PASS" : "FAIL")
        << " (pair strict-0 all steps + bit-identical final step"
        << "; dump noise informational)" << endl;

    return pass ? 0 : 1;
}


// * * * * * * * * * * * * * * * * * Main * * * * * * * * * * * * * * * * * //

int main(int argc, char* argv[])
{
    argList::addNote
    (
        "Strict-0 verdict and statistics comparator for resimFoam G3"
        " chains.\n"
        "Compares a full-domain source case against a window (subset)"
        " case\n"
        "through the window store's sourceCellMap"
        " (constant/boundaryData/ghostCells).\n"
        "Field and map files are read directly (ASCII or binary,"
        " auto-detected\n"
        "from the FoamFile header; binary labels int32 unless arch says"
        " label=64).\n\n"
        "Modes:\n"
        "  pair (default)   strict-0 verdict at one time instant\n"
        "  -chain           all-steps pair sweep + final-step bit"
        " comparison\n"
        "                   + solver-noise level vs the original dump run\n"
        "  -writeSourceZone write constant/polyMesh/cellZones (ghostCells"
        " zone)\n"
        "                   into a source case from the store's"
        " sourceGhostCells\n\n"
        "Exit: 0 PASS (or zone written), 1 differences found, 2 error."
    );

    argList::noBanner();
    argList::noParallel();
    argList::noJobInfo();
    argList::noFunctionObjects();
    argList::setAdvanced("case");

    argList::addOption
    (
        "source",
        "dir",
        "Full-domain source case (congruent re-run in a G3 pair)"
    );
    argList::addOption
    (
        "window",
        "dir",
        "Window (subset/replay) case holding constant/boundaryData/"
        "ghostCells"
    );
    argList::addOption
    (
        "dump",
        "dir",
        "Original dump run: chain-mode solver-noise reference"
    );
    argList::addOption
    (
        "time",
        "t|latestTime",
        "Time to compare (default: latestTime)"
    );
    argList::addOption
    (
        "fields",
        "list",
        "Fields to compare, e.g. \"(U p nut)\" (default: \"(U p)\")"
    );
    argList::addBoolOption
    (
        "chain",
        "Chain mode: pair sweep over all written steps, final-step raw-word"
        " comparison, and window-vs-dump noise level (requires -dump)"
    );
    argList::addBoolOption
    (
        "zones",
        "Split the comparison into band (ghostCellMap) and interior cells"
    );
    argList::addOption
    (
        "writeSourceZone",
        "dir",
        "Write <dir>/constant/polyMesh/cellZones with a ghostCells cellZone"
        " from the window store's sourceGhostCells (requires -window)"
    );

    argList args(argc, argv);

    try
    {
        // ---- -writeSourceZone: standalone store operation
        if (args.found("writeSourceZone"))
        {
            if (!args.found("window"))
            {
                throw ResimError
                (
                    "-writeSourceZone requires -window (the case holding "
                    "constant/boundaryData/ghostCells/sourceGhostCells)"
                );
            }
            return writeSourceZone
            (
                args.get<fileName>("window"),
                args.get<fileName>("writeSourceZone")
            );
        }

        // ---- comparison modes
        if (!args.found("source") || !args.found("window"))
        {
            throw ResimError
            (
                "both -source and -window are required (see -help)"
            );
        }

        PairContext ctx;
        ctx.sourceCase = args.get<fileName>("source");
        ctx.windowCase = args.get<fileName>("window");
        ctx.fields = parseFieldList
        (
            args.getOrDefault<string>("fields", "(U p)")
        );
        ctx.zones = args.found("zones");

        if (!isDir(ctx.sourceCase))
        {
            throw ResimError
            (
                "source case not found: " + ctx.sourceCase
            );
        }
        if (!isDir(ctx.windowCase))
        {
            throw ResimError
            (
                "window case not found: " + ctx.windowCase
            );
        }

        const fileName mapFile
        (
            ctx.windowCase/"constant"/"boundaryData"/"ghostCells"
           /"sourceCellMap"
        );
        if (!isFile(mapFile))
        {
            throw ResimError("sourceCellMap not found: " + mapFile);
        }
        ctx.map = readLabelList(mapFile);
        if (ctx.map.values.empty())
        {
            throw ResimError("empty sourceCellMap: " + mapFile);
        }

        if (args.found("chain"))
        {
            if (!args.found("dump"))
            {
                throw ResimError
                (
                    "-chain requires -dump <caseC> (the original dump run)"
                );
            }
            const fileName dumpCase = args.get<fileName>("dump");
            if (!isDir(dumpCase))
            {
                throw ResimError("dump case not found: " + dumpCase);
            }
            return runChain(ctx, dumpCase);
        }

        if (args.found("dump"))
        {
            throw ResimError("-dump is only meaningful with -chain");
        }

        return runPair
        (
            ctx,
            std::string
            (
                args.getOrDefault<string>("time", "latestTime")
            )
        );
    }
    catch (const Foam::error& ex)
    {
        std::cerr<< "resimCompare: error: " << ex.message().c_str()
            << std::endl;
        return 2;
    }
    catch (const std::exception& ex)
    {
        std::cerr<< "resimCompare: error: " << ex.what() << std::endl;
        return 2;
    }
}


// ************************************************************************* //
