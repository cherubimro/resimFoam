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

Namespace
    Foam::resimStoreTables

Description
    Shared low-level machinery for the offline resimFoam store-compression
    utilities (resimQuantize, resimStatic).

    Operates on the time-series face/band tables of an extraction store,
    boundaryData/<patch>/<time>/<field>, IN PLACE, and is a bit-exact C++
    port of the retired Python reference tools (tools/quantize_field.py,
    tools/quantize_ghost_field.py, tools/static_field.py,
    tools/static_gradU.py).  Their behaviour is the specification:

    - Frame discovery: every directory under boundaryData/<patch> whose
      name begins with a digit, ordered by the numeric value of the name.

    - Frame parsing: the file is treated as a byte stream.  The payload is
      located by the first occurrence of the byte pattern
      '\n<digits>\n(' (the OpenFOAM list-count line); the <count>*ncomp*8
      bytes that follow the '(' are reinterpreted as little-endian IEEE-754
      doubles.  This handles binary FoamFile frames and headerless raw
      bodies; a frame whose header declares format ascii is refused (since
      1.2; 1.1 and the Python tools transformed it blindly).  Every
      byte before the payload window and after it is preserved verbatim.

    - Safety guards (per file, checked in the reference order): the file
      must realpath-resolve inside the store case, must not itself be a
      symlink, and must have a hard-link count of exactly 1.  Any failure
      aborts loudly before the file is modified, so a shared store cannot
      be mutilated by accident.

    - Arithmetic: bit-for-bit numpy parity.  Rounding uses round-half-to-
      even (std::rint under the default FE_TONEAREST mode, matching
      numpy.round); the sign-only mode replicates numpy.sign (sign of any
      zero is +0.0); per-block mean magnitudes replicate numpy's pairwise
      8-accumulator summation (numpy pairwise_sum, PW_BLOCKSIZE=128).

SourceFiles
    Header-only; used by resimQuantize.C and resimStatic.C.

\*---------------------------------------------------------------------------*/

#ifndef Foam_resimStoreTables_H
#define Foam_resimStoreTables_H

#include "argList.H"
#include "fileName.H"
#include "fileNameList.H"
#include "OSspecific.H"
#include "List.H"

#include <algorithm>
#include <cerrno>
#include <cfenv>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <limits>
#include <string>
#include <utility>
#include <vector>

#include <climits>          // PATH_MAX
#include <sys/stat.h>       // lstat/stat, st_nlink
#include <unistd.h>

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
namespace resimStoreTables
{

// * * * * * * * * * * * * * * Host requirements * * * * * * * * * * * * * * //

//- The tools splice raw little-endian IEEE-754 doubles into the frame
//- files (exactly as numpy '<f8' did).  Refuse to run on other hosts.
inline void assertHostBinaryFormat()
{
    static_assert
    (
        sizeof(double) == 8 && std::numeric_limits<double>::is_iec559,
        "resimStoreTables requires 64-bit IEEE-754 doubles"
    );

    const uint16_t probe = 0x0102;
    uint8_t bytes[2];
    std::memcpy(bytes, &probe, 2);
    if (bytes[0] != 0x02)
    {
        FatalErrorInFunction
            << "This utility only supports little-endian hosts "
            << "(store payloads are raw little-endian doubles)"
            << exit(FatalError);
    }

    // numpy.round === rint under round-to-nearest-even.  This is the
    // process default; pin it in case a loaded library changed it.
    std::fesetround(FE_TONEAREST);
}


// * * * * * * * * * * * * * * * Path handling * * * * * * * * * * * * * * * //

//- realpath(3) wrapper: fully resolved absolute path (must exist)
inline fileName resolvedPath(const fileName& path, const char* what)
{
    char buf[PATH_MAX];
    if (!::realpath(path.c_str(), buf))
    {
        FatalErrorInFunction
            << "ABORT: cannot resolve " << what << " '" << path
            << "' : " << std::strerror(errno)
            << exit(FatalError);
    }
    return fileName(buf);
}


//- Per-file safety guard, replicating the Python reference tools
//- (same checks, same order):
//-   1. realpath(file) must lie inside caseReal (prefix caseReal + '/')
//-   2. the file itself must not be a symlink
//-   3. the file must have hard-link count st_nlink == 1
//- Any failure aborts loudly; the file is never opened for writing first.
inline void guardStoreFile(const fileName& caseReal, const fileName& file)
{
    const fileName resolved(resolvedPath(file, "store file"));

    const std::string prefix(caseReal + "/");
    if (resolved.compare(0, prefix.size(), prefix) != 0)
    {
        FatalErrorInFunction
            << "ABORT: file escapes the case directory" << nl
            << "    file    : " << file << nl
            << "    resolves: " << resolved << nl
            << "    case    : " << caseReal << nl
            << "Refusing to modify data outside the store."
            << exit(FatalError);
    }

    struct stat st;

    if (::lstat(file.c_str(), &st) != 0)
    {
        FatalErrorInFunction
            << "ABORT: cannot lstat '" << file << "' : "
            << std::strerror(errno) << exit(FatalError);
    }
    if (S_ISLNK(st.st_mode))
    {
        FatalErrorInFunction
            << "ABORT: '" << file << "' is a symlink." << nl
            << "Refusing to modify a store through a symlink."
            << exit(FatalError);
    }

    if (::stat(file.c_str(), &st) != 0)
    {
        FatalErrorInFunction
            << "ABORT: cannot stat '" << file << "' : "
            << std::strerror(errno) << exit(FatalError);
    }
    if (st.st_nlink != 1)
    {
        FatalErrorInFunction
            << "ABORT: '" << file << "' is hard-linked (st_nlink = "
            << label(st.st_nlink) << ")." << nl
            << "This store shares data with another location "
            << "(e.g. a cp -al copy); refusing to modify it."
            << exit(FatalError);
    }
}


// * * * * * * * * * * * * * * Frame discovery * * * * * * * * * * * * * * * //

//- Time-frame subdirectories of a table directory: names beginning with
//- a digit, sorted by their numeric value (stable for exact ties).
//- Equivalent to the reference
//-     sorted([d for d in listdir if re.match('^[0-9]',d) and isdir], key=float)
inline fileNameList frameTimes(const fileName& tableDir)
{
    if (!isDir(tableDir))
    {
        FatalErrorInFunction
            << "ABORT: no such table directory: " << tableDir << nl
            << "Expected <case>/constant/boundaryData/<patch>."
            << exit(FatalError);
    }

    const fileNameList dirs
    (
        readDir(tableDir, fileName::DIRECTORY, false, true)
    );

    std::vector<std::pair<double, fileName>> keyed;
    keyed.reserve(dirs.size());

    for (const fileName& d : dirs)
    {
        // Reference filter: re.match('^[0-9]', name)
        if (d.empty() || d[0] < '0' || d[0] > '9')
        {
            continue;
        }

        // Numeric sort key; the name must parse completely as a float
        // (the Python float() would raise otherwise; abort likewise).
        errno = 0;
        char* endp = nullptr;
        const double key = std::strtod(d.c_str(), &endp);
        if (endp == d.c_str() || *endp != '\0')
        {
            FatalErrorInFunction
                << "ABORT: frame directory name '" << d
                << "' in " << tableDir
                << " is not a valid time value" << exit(FatalError);
        }
        keyed.emplace_back(key, d);
    }

    std::stable_sort
    (
        keyed.begin(),
        keyed.end(),
        [](const std::pair<double, fileName>& a,
           const std::pair<double, fileName>& b)
        {
            return a.first < b.first;
        }
    );

    fileNameList frames(label(keyed.size()));
    forAll(frames, i)
    {
        frames[i] = keyed[i].second;
    }
    return frames;
}


// * * * * * * * * * * * * * * * Frame file I/O  * * * * * * * * * * * * * * //

//- One table frame file, loaded whole, with the located payload window.
//
//  Layout of 'bytes':
//      [0, begin)                      preserved verbatim (header, count)
//      [begin, begin + nDoubles*8)     payload: little-endian doubles
//      [tailBegin, size)               preserved verbatim (delimiters etc)
//  where tailBegin = min(size, begin + declaredCount*ncomp*8), matching
//  the reference splice  b[:s] + payload + b[s + n*NC*8:]  exactly.
struct frameFile
{
    fileName file;
    std::string bytes;
    size_t begin = 0;           //!< first payload byte (just past '(')
    size_t tailBegin = 0;       //!< first preserved tail byte
    uint64_t declaredCount = 0; //!< <count> parsed from the list-count line
    size_t nDoubles = 0;        //!< doubles actually present in the window
};


//- Read a frame file and locate its payload window.
//
//  The payload is located via the first occurrence of '\n<digits>\n('
//  (leftmost match, exactly like re.search(rb'\n(\d+)\n\(')); the window
//  is the following declaredCount*ncomp*8 bytes, clipped to the end of
//  the file.  A clipped window whose length is not a multiple of 8
//  aborts (numpy.frombuffer would have raised at the same point).
inline frameFile readFrame(const fileName& file, const label ncomp)
{
    frameFile f;
    f.file = file;

    {
        std::ifstream is(file.c_str(), std::ios::in | std::ios::binary);
        if (!is)
        {
            FatalErrorInFunction
                << "ABORT: cannot open '" << file << "' for reading"
                << exit(FatalError);
        }
        std::ostringstream buf;
        buf << is.rdbuf();
        if (is.bad())
        {
            FatalErrorInFunction
                << "ABORT: read error on '" << file << "'"
                << exit(FatalError);
        }
        f.bytes = buf.str();
    }

    // v1.2: a frame whose FoamFile header declares "format ascii" is refused.  Its text would be read
    // as raw doubles and the table rewritten as garbage, in silence (the Python reference tools did the
    // same; the codecs refuse such a store since 1.2 too).  Binary frames and raw headerless bodies are
    // read exactly as before.
    {
        const size_t ff = f.bytes.find("FoamFile");
        const size_t he = (ff == std::string::npos) ? std::string::npos : f.bytes.find('}', ff);
        if (he != std::string::npos)
        {
            const std::string hdr(f.bytes, ff, he - ff);
            const size_t fm = hdr.find("format");
            if (fm != std::string::npos)
            {
                const size_t sc = hdr.find(';', fm);
                const size_t as = hdr.find("ascii", fm);
                if (as != std::string::npos && as < sc)
                {
                    FatalErrorInFunction
                        << "ABORT: '" << file << "' is an ASCII table (FoamFile format ascii)" << nl
                        << "The tools rewrite the raw doubles of a binary store; run them on a"
                        << " store written with writeFormat binary." << exit(FatalError);
                }
            }
        }
    }

    const char* p = f.bytes.data();
    const size_t len = f.bytes.size();

    // Leftmost '\n<digits>\n(' — identical to the reference regex
    bool found = false;
    for (size_t i = 0; i + 3 < len; ++i)
    {
        if (p[i] != '\n')
        {
            continue;
        }
        size_t j = i + 1;
        while (j < len && p[j] >= '0' && p[j] <= '9')
        {
            ++j;
        }
        if (j == i + 1 || j + 1 >= len || p[j] != '\n' || p[j + 1] != '(')
        {
            continue;
        }

        // Parse <digits> with saturation (cannot overflow the window
        // arithmetic; an oversized count is clipped to the file end,
        // exactly as the reference byte-slices were)
        uint64_t n = 0;
        constexpr uint64_t nMax = (uint64_t(1) << 60);
        for (size_t k = i + 1; k < j; ++k)
        {
            n = n * 10 + uint64_t(p[k] - '0');
            if (n > nMax)
            {
                n = nMax;
                break;
            }
        }
        f.declaredCount = n;
        f.begin = j + 2;
        found = true;
        break;
    }

    if (!found)
    {
        FatalErrorInFunction
            << "ABORT: no '\\n<count>\\n(' table marker found in '"
            << file << "'" << nl
            << "The file is not a recognisable boundaryData table frame "
            << "(is it a uniform-list ascii frame or an encrypted store?)"
            << exit(FatalError);
    }

    const uint64_t avail = uint64_t(len) - uint64_t(f.begin);
    uint64_t window = f.declaredCount;
    // saturating window = declaredCount * ncomp * 8
    constexpr uint64_t winMax = (uint64_t(1) << 62);
    window *= uint64_t(ncomp);
    window = (window > winMax ? winMax : window) * 8u;

    const uint64_t take = (window < avail ? window : avail);
    if (take % 8u != 0u)
    {
        FatalErrorInFunction
            << "ABORT: truncated payload in '" << file << "': "
            << label(take) << " bytes available for "
            << "count=" << label(f.declaredCount)
            << " x ncomp=" << ncomp
            << " doubles is not a multiple of 8"
            << exit(FatalError);
    }

    f.nDoubles = size_t(take / 8u);
    f.tailBegin = size_t
    (
        window < avail ? uint64_t(f.begin) + window : uint64_t(len)
    );

    if (f.nDoubles > size_t(labelMax))
    {
        FatalErrorInFunction
            << "ABORT: frame '" << file << "' holds "
            << float(f.nDoubles) << " doubles, beyond this build's "
            << "label range (" << labelMax << ")"
            << exit(FatalError);
    }

    return f;
}


//- Extract the payload window as doubles (little-endian host)
inline void payloadDoubles(const frameFile& f, List<double>& x)
{
    x.resize(label(f.nDoubles));
    if (f.nDoubles)
    {
        std::memcpy
        (
            x.data(),
            f.bytes.data() + f.begin,
            f.nDoubles*sizeof(double)
        );
    }
}


//- Write the frame back in place:  bytes[0,begin) + payload + tail.
//- Truncates and rewrites the existing inode (like open(dst,'wb')), so
//- ownership/permissions are preserved and guards remain meaningful.
inline void writeFrame(const frameFile& f, const List<double>& x)
{
    std::ofstream os
    (
        f.file.c_str(),
        std::ios::out | std::ios::binary | std::ios::trunc
    );
    if (!os)
    {
        FatalErrorInFunction
            << "ABORT: cannot open '" << f.file << "' for writing"
            << exit(FatalError);
    }

    os.write(f.bytes.data(), std::streamsize(f.begin));
    if (x.size())
    {
        os.write
        (
            reinterpret_cast<const char*>(x.cdata()),
            std::streamsize(size_t(x.size())*sizeof(double))
        );
    }
    if (f.tailBegin < f.bytes.size())
    {
        os.write
        (
            f.bytes.data() + f.tailBegin,
            std::streamsize(f.bytes.size() - f.tailBegin)
        );
    }

    os.close();
    if (os.fail())
    {
        FatalErrorInFunction
            << "ABORT: write error on '" << f.file << "'"
            << exit(FatalError);
    }
}


// * * * * * * * * * * * * numpy-parity arithmetic * * * * * * * * * * * * * //

//- Sum of n contiguous doubles, bit-for-bit identical to numpy's
//- pairwise summation (numpy/core/src/umath/loops: pairwise_sum_DOUBLE,
//- PW_BLOCKSIZE = 128).  Order of operations is load-bearing: do not
//- "simplify" this function.
inline double numpyPairwiseSum(const double* a, const int64_t n)
{
    if (n < 8)
    {
        double res = 0.0;
        for (int64_t i = 0; i < n; ++i)
        {
            res += a[i];
        }
        return res;
    }
    else if (n <= 128)
    {
        double r0 = a[0];
        double r1 = a[1];
        double r2 = a[2];
        double r3 = a[3];
        double r4 = a[4];
        double r5 = a[5];
        double r6 = a[6];
        double r7 = a[7];

        int64_t i = 8;
        for (; i < n - (n % 8); i += 8)
        {
            r0 += a[i + 0];
            r1 += a[i + 1];
            r2 += a[i + 2];
            r3 += a[i + 3];
            r4 += a[i + 4];
            r5 += a[i + 5];
            r6 += a[i + 6];
            r7 += a[i + 7];
        }

        double res =
            ((r0 + r1) + (r2 + r3)) + ((r4 + r5) + (r6 + r7));

        for (; i < n; ++i)
        {
            res += a[i];
        }
        return res;
    }
    else
    {
        int64_t n2 = n/2;
        n2 -= n2 % 8;
        return numpyPairwiseSum(a, n2) + numpyPairwiseSum(a + n2, n - n2);
    }
}


//- numpy.sign for doubles: +1, -1, +0.0 for any zero, NaN preserved
inline double numpySign(const double x)
{
    if (std::isnan(x))
    {
        return std::numeric_limits<double>::quiet_NaN();
    }
    if (x > 0.0)
    {
        return 1.0;
    }
    if (x < 0.0)
    {
        return -1.0;
    }
    return 0.0;    // sign(+0.0) == sign(-0.0) == +0.0 (numpy semantics)
}


//- Block-floating-point quantization, in place, over the flat scalar
//- stream x (components are NOT separated: blocks of 'block' consecutive
//- stored doubles, exactly like the reference bq()).
//
//  The stream is conceptually zero-padded to a whole number of blocks:
//    mant == 1 : per-block magnitude = numpy-mean(|x|) over the FULL
//                padded block; each value becomes sign(x)*magnitude
//                (the padding zeros deflate the mean of the last,
//                partial block — reference behaviour, kept bit-exact).
//    mant >= 2 : per-block scale s = max|x| (s==0 -> s=1);
//                L = 2^(mant-1) - 1;
//                x := rint(x/s*L)/L*s   (round-half-to-even)
inline void blockQuantize
(
    List<double>& x,
    const label mant,
    const label block
)
{
    const int64_t n = x.size();
    const int64_t B = block;
    if (n == 0)
    {
        return;
    }

    const int64_t nBlocks = (n + B - 1)/B;

    if (mant == 1)
    {
        // sign-only + per-block mean magnitude
        std::vector<double> magBuf(size_t(B), 0.0);

        for (int64_t b = 0; b < nBlocks; ++b)
        {
            const int64_t i0 = b*B;
            const int64_t m = (n - i0 < B ? n - i0 : B);

            for (int64_t j = 0; j < m; ++j)
            {
                magBuf[size_t(j)] = std::fabs(x[label(i0 + j)]);
            }
            for (int64_t j = m; j < B; ++j)
            {
                magBuf[size_t(j)] = 0.0;   // reference zero padding
            }

            const double mean = numpyPairwiseSum(magBuf.data(), B)/double(B);

            for (int64_t j = 0; j < m; ++j)
            {
                const label idx(i0 + j);
                x[idx] = numpySign(x[idx])*mean;
            }
        }
        return;
    }

    // L = 2^(mant-1) - 1, evaluated in double exactly like the numpy
    // int->float64 conversion (correctly rounded for any mant)
    const double L = std::ldexp(1.0, int(mant - 1)) - 1.0;

    for (int64_t b = 0; b < nBlocks; ++b)
    {
        const int64_t i0 = b*B;
        const int64_t m = (n - i0 < B ? n - i0 : B);

        // per-block scale: max|x| with numpy NaN propagation
        double sc = 0.0;
        bool hasNan = false;
        for (int64_t j = 0; j < m; ++j)
        {
            const double av = std::fabs(x[label(i0 + j)]);
            if (std::isnan(av))
            {
                hasNan = true;
            }
            else if (av > sc)
            {
                sc = av;
            }
        }
        if (hasNan)
        {
            sc = std::numeric_limits<double>::quiet_NaN();
        }
        else if (sc == 0.0)
        {
            sc = 1.0;   // reference: sc[sc==0] = 1
        }

        for (int64_t j = 0; j < m; ++j)
        {
            const label idx(i0 + j);
            // exact reference operation order: round(x/sc*L)/L*sc
            const double t1 = x[idx]/sc;
            const double t2 = t1*L;
            const double t3 = std::rint(t2);    // numpy.round: half-to-even
            const double t4 = t3/L;
            x[idx] = t4*sc;
        }
    }
}


// * * * * * * * * * * * * * * * Diagnostics * * * * * * * * * * * * * * * * //

//- printf-style helper for the summary lines (e.g. "%.3e");
//- NaN prints as "nan" regardless of its sign bit (numpy-style)
inline std::string formatted(const char* fmt, const double v)
{
    if (std::isnan(v))
    {
        return std::string("nan");
    }
    char buf[64];
    std::snprintf(buf, sizeof(buf), fmt, v);
    return std::string(buf);
}


//- Relative L2 quantization error of one frame:
//- ||xq - x|| / max(||x||, 1e-30)   (diagnostic only)
inline double relativeError(const List<double>& x0, const List<double>& xq)
{
    double num = 0.0;
    double den = 0.0;
    forAll(x0, i)
    {
        const double d = xq[i] - x0[i];
        num += d*d;
        den += x0[i]*x0[i];
    }
    const double nn = std::sqrt(num);
    const double nd = std::sqrt(den);
    return nn/(nd > 1e-30 ? nd : 1e-30);
}


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace resimStoreTables
} // End namespace Foam

#endif

// ************************************************************************* //
