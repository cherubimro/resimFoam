/*---------------------------------------------------------------------------*\
  resimFoam unit test: resimStoreTables.H -- the frame reader / writer and the
  numerics of resimQuantize and resimStatic.  Files in a scratch directory
  (-dir).  Properties:
    the frame directories sorted by their time value, files and other names
    left out
    a binary frame: count, payload; written back, the header and the tail
    unchanged, the payload replaced; a payload cut short is refused
    numpyPairwiseSum equal to the bit to numpy's add.reduce (values computed
    with numpy 1.17 and written here as hexadecimal doubles)
    numpySign as numpy.sign (+0.0 for both zeros, NaN kept)
    blockQuantize: error within s/(2L) per block, idempotent, the sign coding
    the guards: a symlink, a file with two hard links, a file outside the case
    are refused
  An ASCII frame is refused (v1.2; the Python reference transformed it
  blindly); a raw body without a header is read as before.
\*---------------------------------------------------------------------------*/

#include "resimStoreTables.H"
#include "unitCheck.H"
#include <fstream>
#include <sys/stat.h>
#include <unistd.h>

using namespace Foam;
using namespace Foam::resimStoreTables;
using namespace resimUnit;

static void writeBytes(const std::string& f, const std::string& b) { std::ofstream os(f, std::ios::binary); os.write(b.data(), b.size()); }
static std::string readBytes(const std::string& f) { std::ifstream is(f, std::ios::binary); return std::string((std::istreambuf_iterator<char>(is)), std::istreambuf_iterator<char>()); }
static std::string header(const char* fmt) { return std::string("/*--------*\\\nFoamFile\n{\n    version     2.0;\n    format      ") + fmt + ";\n    class       vectorField;\n    object      values;\n}\n// * * //\n\n"; }

int main(int argc, char *argv[])
{
    argList::addOption("dir", "path", "scratch directory");
    argList::noParallel();
    argList::noCheckProcessorDirectories();
    argList args(argc, argv, false, false, false);
    const fileName D = args.get<fileName>("dir");
    rmDir(D); mkDir(D);

    Info<< "### the frame directories" << endl;
    {
        const fileName T = D/"table";
        for (const char* d : {"0.0201", "0.02", "1e-3", "0.1", "abc", "constant"}) mkDir(T/d);
        writeBytes(T/"0.5", "not a directory");
        const fileNameList ft(frameTimes(T));
        bool ok = ft.size() == 4 && ft[0] == "1e-3" && ft[1] == "0.02" && ft[2] == "0.0201" && ft[3] == "0.1";
        std::string got; for (const fileName& f : ft) got += std::string(f) + " ";
        check(ok, "sorted by value, files and other names left out: " + got);
    }

    Info<< "### a binary frame" << endl;
    {
        std::vector<double> v(15); for (size_t i = 0; i < v.size(); ++i) v[i] = 0.25*double(i) - 1.0/3.0;
        const std::string tail = ")\n\n\n// ****** //\n";
        const std::string body = header("binary") + "5\n(" + std::string(reinterpret_cast<const char*>(v.data()), 8*v.size()) + tail;
        const fileName f = D/"U";
        writeBytes(f, body);
        frameFile fr = readFrame(f, 3);
        List<double> x; payloadDoubles(fr, x);
        bool same = label(x.size()) == 15; for (label i = 0; same && i < 15; ++i) same = x[i] == v[i];
        check(fr.declaredCount == 5 && fr.nDoubles == 15 && same, "count 5, 15 doubles, the payload exactly");
        forAll(x, i) x[i] = -x[i];
        writeFrame(fr, x);
        const std::string after = readBytes(f);
        check(after.size() == body.size() && after.substr(0, fr.begin) == body.substr(0, fr.begin) && after.substr(fr.begin + 120) == body.substr(fr.begin + 120),
              "written back: the header and the tail unchanged");
        frameFile fr2 = readFrame(f, 3); List<double> y; payloadDoubles(fr2, y);
        bool neg = true; forAll(y, i) neg = neg && y[i] == -v[i];
        check(neg, "the new payload reads back");
        writeBytes(D/"cut", header("binary") + "5\n(" + std::string(reinterpret_cast<const char*>(v.data()), 8*7 + 3));
        check(throwsFatal([&]{ readFrame(D/"cut", 3); }), "a payload cut short (not a whole number of doubles) is refused");
        writeBytes(D/"nomark", header("binary") + "nothing here");
        check(throwsFatal([&]{ readFrame(D/"nomark", 3); }), "a file without the table marker is refused");
        writeBytes(D/"asc", header("ascii") + "5\n(\n(1 2 3)\n(4 5 6)\n(7 8 9)\n(1 1 1)\n(2 2 2)\n)\n");
        check(throwsFatal([&]{ readFrame(D/"asc", 3); }), "an ASCII frame (format ascii) is refused");
        // a realistic one: its text is longer than the binary payload, so the old reader took it in silence
        std::string big = header("ascii") + "50\n(\n";
        for (int i = 0; i < 50; ++i) big += "(0.123456789012 -0.98765432109 " + std::to_string(i) + ".000000000001)\n";
        big += ")\n";
        writeBytes(D/"ascBig", big);
        check(throwsFatal([&]{ readFrame(D/"ascBig", 3); }), "a realistic ASCII frame (50 vectors, text longer than the payload) is refused");
        writeBytes(D/"raw", "\n5\n(" + std::string(reinterpret_cast<const char*>(v.data()), 8*v.size()) + ")\n");
        frameFile fr3 = readFrame(D/"raw", 3); List<double> z; payloadDoubles(fr3, z);
        bool rawOk = label(z.size()) == 15; for (label i = 0; rawOk && i < 15; ++i) rawOk = z[i] == v[i];
        check(fr3.declaredCount == 5 && rawOk, "a raw body without a header is still read (the documented second form)");
    }

    Info<< "### numpyPairwiseSum against numpy" << endl;
    {
        struct R { int n; const char* hex; };
        const R refs[] = {{1, "-0x1.b06eb3e45306fp-2"}, {2, "0x1.245306eb3e453p-2"}, {7, "0x1.1bbacf914c1bbp+3"}, {8, "0x1.9f914c1bacf90p+0"},
            {9, "-0x1.e606eb3e45307p+4"}, {127, "-0x1.4ce48a60dd67ep+9"}, {128, "-0x1.4722cf914c1bcp+9"}, {129, "-0x1.40003759f2298p+9"},
            {255, "-0x1.135d67c8a60e0p+9"}, {256, "-0x1.13a06eb3e4531p+9"}, {257, "-0x1.146c8a60dd67ep+9"}, {1000, "-0x1.87506eb3e4510p+6"},
            {4097, "-0x1.b79c8a60dd679p+9"}};
        int bad = 0; double seqDiff = 0;
        for (const R& r : refs)
        {
            std::vector<double> x(r.n);
            for (int i = 0; i < r.n; ++i) x[i] = (((int64_t(i)*7919) % 1000) - 500)/37.0*std::ldexp(1.0, (i % 11) - 5);
            const double s = numpyPairwiseSum(x.data(), r.n), e = std::strtod(r.hex, nullptr);
            if (std::memcmp(&s, &e, 8) != 0) { ++bad; Info<< "    n " << r.n << ": got " << s << ", numpy " << e << endl; }
            double q = 0; for (double v : x) q += v; if (r.n == 4097) seqDiff = std::fabs(q - e);
        }
        check(bad == 0 && seqDiff > 0, "13 lengths (1 to 4097, across the 128 block) equal to the bit; a plain loop differs at 4097 (" + num(seqDiff) + ")");
    }

    Info<< "### numpySign" << endl;
    {
        const double ps = numpySign(0.0), ns = numpySign(-0.0);
        check(numpySign(3.0) == 1 && numpySign(-1e-300) == -1 && ps == 0 && ns == 0 && !std::signbit(ps) && !std::signbit(ns) && std::isnan(numpySign(std::nan(""))),
              "+1, -1, +0.0 for both zeros, NaN kept");
    }

    Info<< "### blockQuantize" << endl;
    {
        const label n = 64*9 + 17, B = 64;
        List<double> x(n); for (label i = 0; i < n; ++i) x[i] = std::sin(0.37*i)*std::pow(10.0, double(i % 5) - 2);
        for (label i = 64*3; i < 64*4; ++i) x[i] = 0;
        for (const label m : {2, 3, 6, 8, 12})
        {
            List<double> q(x); blockQuantize(q, m, B);
            const double L = std::ldexp(1.0, int(m - 1)) - 1.0;
            bool bound = true;
            for (label b = 0; b*B < n; ++b)
            {
                double s = 0; for (label i = b*B; i < min(n, (b + 1)*B); ++i) s = std::fmax(s, std::fabs(x[i]));
                if (s == 0) s = 1;
                for (label i = b*B; i < min(n, (b + 1)*B); ++i) bound = bound && std::fabs(q[i] - x[i]) <= 0.5*s/L*(1 + 1e-12);
            }
            List<double> q2(q); blockQuantize(q2, m, B);
            bool idem = true; forAll(q, i) idem = idem && std::memcmp(&q[i], &q2[i], 8) == 0;
            check(bound && idem, std::to_string(m) + " bits: |error| <= s/(2L) in every block, a second pass changes no bit");
        }
        List<double> q(x); blockQuantize(q, 1, B);
        bool sg = true;
        for (label b = 0; b*B < n; ++b)
        {
            std::vector<double> mag(B, 0.0); for (label i = b*B; i < min(n, (b + 1)*B); ++i) mag[i - b*B] = std::fabs(x[i]);
            const double mean = numpyPairwiseSum(mag.data(), B)/double(B);
            for (label i = b*B; i < min(n, (b + 1)*B); ++i) sg = sg && q[i] == numpySign(x[i])*mean;
        }
        check(sg, "1 bit: sign times the mean |x| of the block (the last block padded with zeros)");
    }

    Info<< "### the guards" << endl;
    {
        const fileName C = D/"case"; mkDir(C/"constant");
        const fileName real = resolvedPath(C, "case");
        writeBytes(C/"constant"/"good", "x");
        check(!throwsFatal([&]{ guardStoreFile(real, C/"constant"/"good"); }), "a plain file inside the case passes");
        if (::symlink((C/"constant"/"good").c_str(), (C/"constant"/"link").c_str()) == 0)
            check(throwsFatal([&]{ guardStoreFile(real, C/"constant"/"link"); }), "a symlink is refused");
        writeBytes(C/"constant"/"h1", "y");
        if (::link((C/"constant"/"h1").c_str(), (C/"constant"/"h2").c_str()) == 0)
            check(throwsFatal([&]{ guardStoreFile(real, C/"constant"/"h1"); }), "a file with two hard links is refused");
        writeBytes(D/"outside", "z");
        check(throwsFatal([&]{ guardStoreFile(real, D/"outside"); }), "a file outside the case is refused");
    }

    rmDir(D);
    return unitSummary("storeTables");
}
