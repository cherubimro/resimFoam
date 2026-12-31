/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | resimFoam: 4D simulation-window reconstruction
   \\    /   O peration     | built on OpenFOAM
    \\  /    A nd           | https://dev.cs.upt.ro/alin.anton/resimFoam
     \\/     M anipulation  |
-------------------------------------------------------------------------------
License
    GPL v3 or later (see COPYING).

Description
    Unit tests of the codec core (applications/resimCodec/core/
    resimCodecCore.H): byte buffers, the order-0 rANS coder, the block-float
    quantizers, the coded-vector serialisation, the Catmull-Rom prediction,
    the binary store frame I/O and the time step of a store.  Plain C++, no
    OpenFOAM:

        g++ -std=c++17 -ffp-contract=off -I../core unitCodecCore.C -o unitCodecCore
        ./unitCodecCore [scratch dir]          (exit 0 when every check passes)

    tests/validate-codecs.sh builds and runs it.  Every check is a property
    (a round trip, an error bound, an exception on a damaged input), not a
    golden file.

\*---------------------------------------------------------------------------*/

#include "resimCodecCore.H"

#include <cstdio>
#include <iostream>
#include <limits>
#include <random>
#include <sstream>
#include <sys/stat.h>
#include <unistd.h>

using namespace rcodec;

namespace
{

int nPass = 0, nFail = 0;

void check(const bool ok, const std::string& what)
{
    if (ok) { ++nPass; std::cout << "  PASS: " << what << "\n"; }
    else { ++nFail; std::cout << "  FAIL: " << what << "\n"; }
}

//- true when f() throws std::runtime_error (whose message contains `part`, when given)
template<class F>
bool throwsRuntime(F f, const std::string& part = "")
{
    try { f(); }
    catch (const std::runtime_error& e) { return part.empty() || std::string(e.what()).find(part) != std::string::npos; }
    catch (...) { return false; }
    return false;
}

//- deterministic pseudo-random numbers (raw mt19937 output: the same on every platform)
struct Rng
{
    std::mt19937 g;
    explicit Rng(uint32_t s) : g(s) {}
    double uni() { return double(g())/4294967296.0; }                        // [0, 1)
    double sym() { return 2*uni() - 1; }                                     // [-1, 1)
    int32_t below(uint32_t n) { return int32_t(g() % n); }
};

std::vector<int32_t> roundTrip(const std::vector<int32_t>& s)
{
    const std::string b = encodeSymbols(s); ByteReader r(b); std::vector<int32_t> d = decodeSymbols(r);
    if (r.p != b.size()) d.push_back(int32_t(0x7fffffff));                  // trailing bytes: make the comparison fail
    return d;
}

// a binary boundaryData-like frame: FoamFile header, count, '(' payload ')'
std::string frameBytes(const std::vector<double>& v, int nc, const char* format = "binary")
{
    std::ostringstream os;
    os << "/*--------------------------------*- C++ -*----------------------------------*\\\n"
       << "FoamFile\n{\n    version     2.0;\n    format      " << format << ";\n"
       << "    arch        \"LSB;label=32;scalar=64\";\n    class       " << (nc == 3 ? "vectorField" : "scalarField") << ";\n"
       << "    object      values;\n}\n// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //\n\n"
       << v.size()/size_t(nc) << "\n(";
    std::string s = os.str(); s.append(reinterpret_cast<const char*>(v.data()), 8*v.size()); s.append(")\n\n\n// ***** //\n");
    return s;
}

} // namespace


int main(int argc, char* argv[])
{
    const std::string tmp = (argc > 1 ? std::string(argv[1]) : std::string("/tmp")) + "/unitCodecCore." + std::to_string(::getpid());
    ::mkdir(tmp.c_str(), 0755);

    std::cout << "### byte buffers\n";
    {
        ByteWriter w;
        const std::vector<uint64_t> uv = {0, 1, 127, 128, 255, 16383, 16384, uint64_t(1) << 32, std::numeric_limits<uint64_t>::max()};
        const std::vector<int64_t> sv = {0, 1, -1, 63, -64, 64, -65, std::numeric_limits<int64_t>::max(), std::numeric_limits<int64_t>::min()};
        for (uint64_t x : uv) w.varint(x);
        for (int64_t x : sv) w.svarint(x);
        w.f64(-0.0); w.f64(3.141592653589793); w.f64(std::numeric_limits<double>::denorm_min()); w.u8(0xab); w.bytes("abc\0def"); w.bytes(std::string("x\0y", 3));
        ByteReader r(w.b); bool ok = true;
        for (uint64_t x : uv) ok = ok && r.varint() == x;
        for (int64_t x : sv) ok = ok && r.svarint() == x;
        const double z = r.f64(); ok = ok && z == 0.0 && std::signbit(z) && r.f64() == 3.141592653589793 && r.f64() == std::numeric_limits<double>::denorm_min();
        ok = ok && r.u8() == 0xab && r.bytes() == "abc" && r.bytes() == std::string("x\0y", 3) && r.p == w.b.size();
        check(ok, "varint / svarint / f64 / u8 / bytes round trip (limits of 64 bits, -0.0, a denormal, embedded zero bytes)");
        ByteWriter v1; v1.varint(300);                                       // two bytes
        check(v1.b.size() == 2 && uint8_t(v1.b[0]) == 0xac && uint8_t(v1.b[1]) == 0x02, "varint 300 is the LEB128 bytes ac 02");
        ByteWriter v2; v2.svarint(-1); check(v2.b.size() == 1 && v2.b[0] == 1, "svarint -1 is the zig-zag byte 01");
        const std::string cut = v1.b.substr(0, 1);
        check(throwsRuntime([&]{ ByteReader q(cut); q.varint(); }, "truncated"), "a truncated varint throws");
        const std::string s7(7, '\0');
        check(throwsRuntime([&]{ ByteReader q(s7); q.f64(); }, "truncated"), "a truncated f64 throws");
        ByteWriter v3; v3.varint(10); v3.b.append("abc");
        check(throwsRuntime([&]{ ByteReader q(v3.b); q.bytes(); }, "truncated"), "a byte string longer than the buffer throws");
    }

    std::cout << "### order-0 rANS coder\n";
    {
        check(roundTrip({}).empty() && encodeSymbols({}).size() == 1, "the empty sequence: one byte, decodes to empty");
        const std::vector<int32_t> one(1000, -7);
        check(roundTrip(one) == one && encodeSymbols(one).size() < 8, "a single repeated symbol: no payload (count + symbol only)");
        Rng g(12345); bool ok = true;
        for (int trial = 0; trial < 40; ++trial)
        {
            const size_t n = 1 + size_t(g.below(5000)); const int kind = trial % 5; std::vector<int32_t> s(n);
            for (size_t i = 0; i < n; ++i)
            {
                switch (kind)
                {
                    case 0: s[i] = g.below(2); break;                                          // binary
                    case 1: s[i] = g.below(2000) - 1000; break;                                // wide uniform
                    case 2: s[i] = (g.uni() < 0.999) ? 0 : int32_t(g.below(50)) - 25; break;   // very skewed
                    case 3: s[i] = int32_t(std::lround(8*std::log(g.uni() + 1e-12))); break;   // geometric-like
                    default: s[i] = (i % 3 == 0) ? std::numeric_limits<int32_t>::min() + 1 : std::numeric_limits<int32_t>::max() - int32_t(g.below(3)); // extreme values
                }
            }
            ok = ok && roundTrip(s) == s;
        }
        check(ok, "40 random sequences (binary, wide, skewed, geometric, extreme int32 values) round trip exactly");
        {
            std::vector<int32_t> u(200000); for (auto& x : u) x = g.below(256);
            const double ratio = double(encodeSymbols(u).size())/(entropyBits(u)/8.0);
            check(roundTrip(u) == u && ratio > 0.999 && ratio < 1.01, "200000 uniform bytes code within 1 % of their order-0 entropy, table included (ratio " + std::to_string(ratio) + ")");
        }
        // a symbol of frequency 1 in 200000: its normalised frequency is clamped to 1/65536 and the others are reduced
        std::vector<int32_t> rare(200000, 3); rare[123456] = -9; rare[7] = 11;
        check(roundTrip(rare) == rare, "rare symbols (1 in 200000) keep a nonzero frequency and round trip");
        // 65536 distinct symbols at most: the frequency table cannot hold more (every present symbol >= 1/65536)
        std::vector<int32_t> many(70000); for (size_t i = 0; i < many.size(); ++i) many[i] = int32_t(i);
        check(throwsRuntime([&]{ encodeSymbols(many); }, "normalisation"), "more than 65536 distinct symbols: refused with an exception (not a silent wrong stream)");
        std::vector<int32_t> edge(65536); for (size_t i = 0; i < edge.size(); ++i) edge[i] = int32_t(i) - 30000;
        check(roundTrip(edge) == edge, "exactly 65536 distinct symbols round trip");
        // damaged streams
        std::vector<int32_t> s(3000); Rng h(7); for (auto& x : s) x = h.below(20);
        const std::string b = encodeSymbols(s);
        const std::string bt = b.substr(0, b.size() - 5);   // a named string: ByteReader keeps a reference
        check(throwsRuntime([&]{ ByteReader r(bt); decodeSymbols(r); }), "a truncated rANS stream throws");
        { ByteWriter w; w.varint(10); w.varint(2); w.svarint(1); w.varint(uint64_t(1) << 32); w.svarint(1); w.varint(65536); w.bytes("xxxx");
          check(throwsRuntime([&]{ ByteReader r(w.b); decodeSymbols(r); }, "frequency table"), "a frequency that wraps the 32-bit sum to 65536 throws (no write outside the table)"); }
        { ByteWriter w; w.varint(10); w.varint(2); w.svarint(1); w.varint(100); w.svarint(1); w.varint(100); w.bytes("xxxx");
          check(throwsRuntime([&]{ ByteReader r(w.b); decodeSymbols(r); }, "frequency table"), "a frequency table not summing to 65536 throws"); }
        { ByteWriter w; w.varint(50); w.varint(2); w.svarint(1); w.varint(32768); w.svarint(1); w.varint(32768); w.bytes(std::string(4, '\x80'));
          check(throwsRuntime([&]{ ByteReader r(w.b); decodeSymbols(r); }, "underrun"), "a payload too short for the symbol count throws (rANS underrun)"); }
        std::vector<int32_t> two = {0, 0, 1, 0}; check(std::fabs(entropyBits(two) - 4*0.8112781244591328) < 1e-12 && entropyBits({}) == 0, "entropyBits: n H of the empirical distribution");
    }

    std::cout << "### block float with 8-bit log scales\n";
    {
        Rng g(99); const size_t n = 64*37 + 13;                           // a partial last block
        std::vector<double> x(n); for (size_t i = 0; i < n; ++i) x[i] = g.sym()*std::pow(10.0, 6*g.uni() - 3)*((i/64) % 5 == 4 ? 0.0 : 1.0);
        for (size_t i = 64*7; i < 64*8; ++i) x[i] = 0;                    // a zero block
        x[64*9] = 1.0; for (size_t i = 64*9 + 1; i < 64*10; ++i) x[i] = 1e-9;  // a block whose max is a power of the scale (e = 0)
        for (int m : {2, 4, 6, 8, 12, 16, 24})
        {
            std::vector<double> xh, xd; const std::vector<int> none; const Coded C = qMax(x, m, none, xh); dqMax(C, m, none, xd);
            bool bound = true, exact = (xd == xh), zero = true, range = true; const double L = Lof(m);
            for (size_t b = 0; b*64 < n; ++b)
            {
                const size_t i0 = b*64, i1 = std::min(n, i0 + 64); double s = 0; for (size_t i = i0; i < i1; ++i) s = std::max(s, std::fabs(x[i]));
                if (s == 0) { zero = zero && C.exps[b] == zeroBlock; for (size_t i = i0; i < i1; ++i) zero = zero && xh[i] == 0; continue; }
                const double sq = scaleOf(C.exps[b]); bound = bound && sq >= s*(1 - 1e-15) && sq < s*std::exp2(1.0/16)*(1 + 1e-15);
                for (size_t i = i0; i < i1; ++i) { bound = bound && std::fabs(xh[i] - x[i]) <= 0.5*sq/L*(1 + 1e-12); range = range && std::abs(C.q[i]) <= L; }
            }
            check(bound && exact && zero && range, "qMax/dqMax " + std::to_string(m) + " bits: |x - x^| <= s/(2L), scale in [max, max 2^(1/16)), |q| <= L, zero block exact, decode = encoder's x^");
        }
        // per-value bit classes (A12 / A13)
        std::vector<int> mv(n); for (size_t i = 0; i < n; ++i) mv[i] = (i % 3) ? 12 : 13;
        std::vector<double> xh, xd; const Coded C = qMax(x, 99, mv, xh); dqMax(C, 99, mv, xd); bool ok = (xd == xh);
        for (size_t i = 0; i < n; ++i) { const int32_t e = C.exps[i/64]; if (e != zeroBlock) ok = ok && std::fabs(xh[i] - x[i]) <= 0.5*scaleOf(e)/Lof(mv[i])*(1 + 1e-12); }
        check(ok, "qMax with per-value classes (12 / 13 bits): each value within its own class step");
        // sign coding
        std::vector<double> sh, sd; const Coded S = qSign(x, sh); dqSign(S, sd); bool sg = (sd == sh);
        for (size_t b = 0; b*64 < n; ++b)
        {
            const size_t i0 = b*64, i1 = std::min(n, i0 + 64); double sum = 0; for (size_t i = i0; i < i1; ++i) sum += std::fabs(x[i]);
            const double mag = sum/64.0;
            for (size_t i = i0; i < i1; ++i)
            {
                sg = sg && ((x[i] > 0) - (x[i] < 0)) == ((sh[i] > 0) - (sh[i] < 0));
                if (x[i] != 0 && mag > 0) sg = sg && std::fabs(std::fabs(sh[i])/mag - 1) <= std::exp2(1.0/32) - 1 + 1e-12;
            }
        }
        check(sg, "qSign/dqSign: the sign of every value kept, magnitude = block mean |x| within half a 1/16 octave, decode = encoder's x^");
        // residual coding against a prediction
        std::vector<double> P(n); for (size_t i = 0; i < n; ++i) P[i] = x[i] + 0.01*g.sym()*std::fabs(x[i]);
        std::vector<double> rh, rd; const Coded R = qResid(x, P, 8, std::vector<int>(), rh); dqResid(R, P, 8, std::vector<int>(), rd); bool rk = (rd == rh);
        for (size_t i = 0; i < n; ++i) { const int32_t e = R.exps[i/64]; const double step = (e == zeroBlock ? 1.0 : scaleOf(e))/Lof(8); rk = rk && std::fabs(rh[i] - x[i]) <= 0.5*step*(1 + 1e-9); }
        check(rk, "qResid/dqResid: |x - x^| <= step/2 with the step of x's own block float");
        // serialisation
        ByteWriter w; double bits = 0; putCoded(w, C, mv, bits); putCoded(w, S, std::vector<int>(), bits);
        ByteReader r(w.b); const Coded C2 = getCoded(r, n, mv), S2 = getCoded(r, n, std::vector<int>());
        check(C2.exps == C.exps && C2.q == C.q && S2.exps == S.exps && S2.q == S.q && r.p == w.b.size() && bits > 0, "putCoded/getCoded round trip (two bit classes, then one)");
        ByteWriter ws; double b2 = 0; putCoded(ws, S, std::vector<int>(), b2);
        check(throwsRuntime([&]{ ByteReader q(ws.b); getCoded(q, n + 64, std::vector<int>()); }, "class size mismatch"), "getCoded asked for more values than the stream holds throws (no read past the stream)");
        check(throwsRuntime([&]{ ByteReader q(ws.b); getCoded(q, n - 13, std::vector<int>()); }, "mismatch"), "getCoded asked for fewer values throws");
        std::vector<int> mvShort(mv); mvShort[5] = 14;                    // a class the stream does not have
        check(throwsRuntime([&]{ ByteReader q(w.b); getCoded(q, n, mvShort); }, "mismatch"), "getCoded with other bit classes than the stream throws");
    }

    std::cout << "### Catmull-Rom prediction\n";
    {
        const long N = 10, last = 60; std::map<long, std::vector<double>> Klin, Kq;
        for (long s = 0; s <= last; s += N) { Klin[s] = {2.0 + 0.5*s, -1.0*s}; Kq[s] = {0.01*s*s}; }
        bool nodes = true, lin = true, quad = true, ends = true; std::vector<double> o;
        for (long st = 0; st <= last; ++st)
        {
            crPredict(Klin, N, last, st, o); lin = lin && std::fabs(o[0] - (2.0 + 0.5*st)) < 1e-12 && std::fabs(o[1] + st) < 1e-12;
            if (st % N == 0) nodes = nodes && o == Klin.at(st);
            crPredict(Kq, N, last, st, o);
            const bool interior = st > N && st < last - N;
            if (interior) quad = quad && std::fabs(o[0] - 0.01*st*st) < 1e-11;
            else if (st % N) { const long a = st/N*N; const double u = double(st - a)/N; ends = ends && std::fabs(o[0] - ((1 - u)*0.01*a*a + u*0.01*(a + N)*(a + N))) < 1e-12; }
        }
        check(nodes, "crPredict returns the node values at the nodes");
        check(lin, "crPredict reproduces a linear signal in every segment");
        check(quad, "crPredict reproduces a quadratic in the interior segments (central tangents)");
        check(ends, "crPredict is linear in the first and the last segment");
    }

    std::cout << "### store frame I/O\n";
    {
        std::vector<double> v(3*101); for (size_t i = 0; i < v.size(); ++i) v[i] = 0.001*i - 0.1;
        const std::string f = tmp + "/U"; writeFile(f, frameBytes(v, 3));
        Frame F; F.read(f, 3); check(F.count == 101 && F.ncomp == 3 && F.values() == v, "Frame::read: count 101, 3 components, the payload bytes");
        std::vector<double> w(v.size()); for (size_t i = 0; i < w.size(); ++i) w[i] = -v[i];
        F.write(tmp + "/U2", w); const std::string a = readFile(f), b = readFile(tmp + "/U2");
        check(a.size() == b.size() && a.substr(0, F.start) == b.substr(0, F.start) && a.substr(F.start + 8*v.size()) == b.substr(F.start + 8*v.size()),
              "Frame::write keeps the header and the footer bytes, replaces only the payload");
        Frame G; G.read(tmp + "/U2", 3); check(G.values() == w, "the written frame reads back");
        check(throwsRuntime([&]{ F.write(tmp + "/U3", std::vector<double>(5)); }, "size mismatch"), "Frame::write with the wrong length throws");
        writeFile(tmp + "/a", frameBytes(v, 3, "ascii"));
        check(throwsRuntime([&]{ Frame H; H.read(tmp + "/a", 3); }, "ASCII"), "an ASCII table is refused");
        const std::string full = frameBytes(v, 3); writeFile(tmp + "/t", full.substr(0, full.size() - 100));
        check(throwsRuntime([&]{ Frame H; H.read(tmp + "/t", 3); }, "truncated"), "a truncated frame is refused");
        writeFile(tmp + "/n", "no header at all\n3\n(abc)");
        check(throwsRuntime([&]{ Frame H; H.read(tmp + "/n", 1); }, "FoamFile"), "a file without a FoamFile header is refused");
        check(throwsRuntime([&]{ Frame H; H.read(tmp + "/missing", 1); }, "cannot read"), "a missing frame is refused");
        check(throwsRuntime([&]{ readFile(tmp + "/missing"); }, "cannot read"), "readFile of a missing file throws");
        check(throwsRuntime([&]{ writeFile(tmp + "/no/such/dir/x", "1"); }, "cannot write"), "writeFile into a missing directory throws");
    }

    std::cout << "### the time step of a store\n";
    {
        const std::string s = tmp + "/bd"; ::mkdir(s.c_str(), 0755); ::mkdir((s + "/oldInternalFaces").c_str(), 0755); ::mkdir((s + "/ghostCells").c_str(), 0755);
        writeFile(s + "/oldInternalFaces/extractionMetadata", "FoamFile{}\ndeltaTOld 7;\n  deltaT   -1;\ndeltaTx 3;\n    deltaT\t2.5e-4;\nwriteInterval 1;\n");
        double dt = 0; const bool a = readStoreDeltaT(s + "/oldInternalFaces/extractionMetadata", dt);
        check(a && dt == 2.5e-4, "readStoreDeltaT: the entry 'deltaT', not deltaTOld / deltaTx, not a negative value");
        double d2 = 0; check(storeDeltaT(s + "/ghostCells", d2) && d2 == 2.5e-4, "storeDeltaT: falls back to the sibling oldInternalFaces/extractionMetadata");
        writeFile(s + "/ghostCells/extractionMetadata", "deltaT 1e-4;\n"); double d3 = 0;
        check(storeDeltaT(s + "/ghostCells", d3) && d3 == 1e-4, "storeDeltaT: the store's own extractionMetadata first");
        double d4 = 9; check(!readStoreDeltaT(s + "/none", d4) && d4 == 9 && !storeDeltaT("nodir", d4), "no metadata: false, the value untouched");
        writeFile(s + "/bad", "deltaT abc;\ndeltaT 0;\n"); double d5 = 9; check(!readStoreDeltaT(s + "/bad", d5) && d5 == 9, "a non-numeric or zero deltaT is ignored");
    }

    std::cout << "### end to end: one frame through quantize -> rANS -> decode\n";
    {
        Rng g(2026); const size_t n = 3*1999; std::vector<double> U(n); for (size_t i = 0; i < n; ++i) U[i] = 0.5*(i % 3 == 0) + 0.05*g.sym();
        std::vector<double> xh, xd; const Coded C = qMax(U, 6, std::vector<int>(), xh);
        ByteWriter w; double bits = 0; putCoded(w, C, std::vector<int>(), bits);
        ByteReader r(w.b); dqMax(getCoded(r, n, std::vector<int>()), 6, std::vector<int>(), xd);
        check(xd == xh && double(w.b.size()) < 0.15*8*n, "6-bit frame: bit-exact decode, " + std::to_string(w.b.size()) + " bytes for " + std::to_string(8*n) + " raw (< 15 %)");
    }

    std::remove((tmp + "/U").c_str()); std::remove((tmp + "/U2").c_str()); std::remove((tmp + "/a").c_str()); std::remove((tmp + "/t").c_str()); std::remove((tmp + "/n").c_str());
    std::remove((tmp + "/bd/oldInternalFaces/extractionMetadata").c_str()); std::remove((tmp + "/bd/ghostCells/extractionMetadata").c_str()); std::remove((tmp + "/bd/bad").c_str());
    ::rmdir((tmp + "/bd/oldInternalFaces").c_str()); ::rmdir((tmp + "/bd/ghostCells").c_str()); ::rmdir((tmp + "/bd").c_str()); ::rmdir(tmp.c_str());

    std::cout << "UNIT resimCodecCore: " << nPass << " passed, " << nFail << " failed\n";
    return nFail ? 1 : 0;
}
