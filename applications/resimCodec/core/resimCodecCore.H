/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | resimFoam: 4D simulation-window reconstruction
   \\    /   O peration     | built on OpenFOAM
    \\  /    A nd           | https://dev.cs.upt.ro/alin.anton/resimFoam
     \\/     M anipulation  |
-------------------------------------------------------------------------------
    Copyright (C) 2026 Alin-Adrian Anton <alin.anton@upt.ro>
-------------------------------------------------------------------------------
License
    GPL v3 or later (see COPYING).

Description
    resimCodec core, shared by resimCodec3p (mode 3+) and resimCodec2a
    (mode 2, layers 1-2 + hierarchical + A13 on the outlet):

      * block-floating-point quantization in blocks of 64 consecutive
        values with 8-bit logarithmic block scales (1/16 octave):
          max-scaled  (m > 1): e = ceil(16 log2 max|x|), s = 2^(e/16),
                                q = rint(x/s*L), x^ = q/L*s, L = 2^(m-1)-1
          mean-scaled (m = 1): e = rint(16 log2 mean|x|), x^ = sign(x) 2^(e/16)
        (zero blocks: s = 1 resp. 0, exponent sentinel), per-value mantissa
        bits allowed (A12 / A13 classes);
      * hierarchical time coding: nodes every N steps, the knots in between
        coded as a remainder over the uniform Catmull-Rom prediction of the
        decoded nodes (linear in the first and last segment);
      * order-0 entropy coding: static-model rANS (32-bit state, byte
        renormalisation, 16-bit probabilities), one stream per field,
        frame and mantissa class, frequency table stored with the stream;
      * binary store frame I/O that keeps the OpenFOAM header/footer bytes.

    Numerical parity with the Python reference (tools/m3p25/m3plus25.py,
    tools/a13_34/m2a13_34.py): same operation order, round-half-even
    (std::nearbyint under FE_TONEAREST), std::pow for x**3, no FMA
    contraction (build with -ffp-contract=off).  Known last-ulp sources:
    log2/exp2 implementations (torch SLEEF vs glibc) and reduction order of
    sums (torch vectorised sums vs sequential sums).

\*---------------------------------------------------------------------------*/

#ifndef resimCodecCore_H
#define resimCodecCore_H

#include <algorithm>
#include <cctype>
#include <cmath>
#include <iterator>
#include <cstdint>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <map>
#include <stdexcept>
#include <string>
#include <vector>

namespace rcodec
{

static constexpr int blockSize = 64;
static constexpr int32_t zeroBlock = -1000000;      // exponent sentinel of an all-zero block

// * * * * * * * * * * * * * * * Byte buffers * * * * * * * * * * * * * * * //

struct ByteWriter
{
    std::string b;
    void u8(uint8_t v) { b.push_back(char(v)); }
    void varint(uint64_t v) { while (v >= 0x80) { u8(uint8_t(v) | 0x80); v >>= 7; } u8(uint8_t(v)); }
    void svarint(int64_t v) { varint((uint64_t(v) << 1) ^ uint64_t(v >> 63)); }
    void f64(double x) { char c[8]; std::memcpy(c, &x, 8); b.append(c, 8); }
    void bytes(const std::string& s) { varint(s.size()); b.append(s); }
};

struct ByteReader
{
    const std::string& b; size_t p = 0;
    explicit ByteReader(const std::string& s) : b(s) {}
    // it keeps a reference: a temporary would be destroyed before the reads (refused at compile time)
    ByteReader(const std::string&&) = delete;
    uint8_t u8() { if (p >= b.size()) throw std::runtime_error("resimCodec: truncated stream"); return uint8_t(b[p++]); }
    uint64_t varint() { uint64_t v = 0; int s = 0; for (;;) { const uint8_t c = u8(); v |= uint64_t(c & 0x7f) << s; if (!(c & 0x80)) break; s += 7; } return v; }
    int64_t svarint() { const uint64_t u = varint(); return int64_t(u >> 1) ^ -int64_t(u & 1); }
    double f64() { double x; if (p + 8 > b.size()) throw std::runtime_error("resimCodec: truncated stream"); std::memcpy(&x, b.data() + p, 8); p += 8; return x; }
    std::string bytes() { const size_t n = varint(); if (p + n > b.size()) throw std::runtime_error("resimCodec: truncated stream"); std::string s = b.substr(p, n); p += n; return s; }
};

// * * * * * * * * * * * * * * Order-0 rANS coder * * * * * * * * * * * * * //

static constexpr uint32_t probBits = 16, probScale = 1u << probBits, ransL = 1u << 23;

//- Encode a symbol sequence: table (distinct symbols + normalised frequencies) + rANS payload
inline std::string encodeSymbols(const std::vector<int32_t>& sym)
{
    ByteWriter w; w.varint(sym.size());
    if (sym.empty()) return w.b;
    std::map<int32_t, uint64_t> cnt; for (int32_t s : sym) ++cnt[s];
    w.varint(cnt.size());
    if (cnt.size() == 1) { w.svarint(cnt.begin()->first); return w.b; }
    // normalise to probScale, every present symbol >= 1
    std::vector<int32_t> keys; std::vector<uint32_t> f; uint64_t tot = sym.size();
    for (const auto& kv : cnt) { keys.push_back(kv.first); f.push_back(std::max<uint32_t>(1, uint32_t((kv.second*probScale + tot/2)/tot))); }
    int64_t diff = int64_t(probScale); for (uint32_t x : f) diff -= x;
    while (diff != 0)
    {
        // adjust the largest frequency (or the largest > 1 when reducing)
        size_t k = 0; for (size_t i = 1; i < f.size(); ++i) if (f[i] > f[k]) k = i;
        if (diff > 0) { f[k] += uint32_t(diff); diff = 0; }
        else { const uint32_t take = uint32_t(std::min<int64_t>(-diff, int64_t(f[k]) - 1)); f[k] -= take; diff += take; if (take == 0) throw std::runtime_error("resimCodec: frequency normalisation failed"); }
    }
    int32_t prev = 0;
    for (size_t i = 0; i < keys.size(); ++i) { w.svarint(int64_t(keys[i]) - prev); prev = keys[i]; w.varint(f[i]); }
    std::map<int32_t, std::pair<uint32_t, uint32_t>> fc; uint32_t c = 0;
    for (size_t i = 0; i < keys.size(); ++i) { fc[keys[i]] = {f[i], c}; c += f[i]; }
    std::string out; uint32_t x = ransL;
    for (size_t i = sym.size(); i-- > 0;)
    {
        const auto& q = fc[sym[i]]; const uint32_t fr = q.first, cu = q.second;
        const uint64_t xmax = uint64_t((ransL >> probBits) << 8)*fr;
        while (x >= xmax) { out.push_back(char(x & 0xff)); x >>= 8; }
        x = ((x/fr) << probBits) + (x % fr) + cu;
    }
    for (int k = 0; k < 4; ++k) { out.push_back(char(x & 0xff)); x >>= 8; }
    std::reverse(out.begin(), out.end());
    w.bytes(out); return w.b;
}

inline std::vector<int32_t> decodeSymbols(ByteReader& r)
{
    const size_t n = r.varint(); std::vector<int32_t> sym(n);
    if (!n) return sym;
    const size_t nd = r.varint();
    if (nd == 1) { const int32_t s = int32_t(r.svarint()); std::fill(sym.begin(), sym.end(), s); return sym; }
    if (nd > probScale) throw std::runtime_error("resimCodec: bad frequency table (more than 65536 symbols)");
    std::vector<int32_t> keys(nd); std::vector<uint32_t> f(nd), cu(nd); int32_t prev = 0; uint64_t c = 0;
    for (size_t i = 0; i < nd; ++i) { prev = int32_t(prev + r.svarint()); keys[i] = prev; const uint64_t fi = r.varint(); if (fi > probScale) throw std::runtime_error("resimCodec: bad frequency table"); f[i] = uint32_t(fi); cu[i] = uint32_t(c); c += fi; }
    if (c != probScale) throw std::runtime_error("resimCodec: bad frequency table");
    std::vector<uint32_t> slot2(probScale); for (size_t i = 0; i < nd; ++i) for (uint32_t s = cu[i]; s < cu[i] + f[i]; ++s) slot2[s] = uint32_t(i);
    const std::string pay = r.bytes(); size_t p = 0;
    auto byte = [&]() -> uint32_t { if (p >= pay.size()) throw std::runtime_error("resimCodec: rANS underrun"); return uint8_t(pay[p++]); };
    uint32_t x = 0; for (int k = 0; k < 4; ++k) x = (x << 8) | byte();
    for (size_t i = 0; i < n; ++i)
    {
        const uint32_t s = x & (probScale - 1); const uint32_t k = slot2[s];
        sym[i] = keys[k]; x = f[k]*(x >> probBits) + s - cu[k];
        while (x < ransL) x = (x << 8) | byte();
    }
    return sym;
}

//- Zero-order entropy (bits) of a symbol sequence (the Python accounting)
inline double entropyBits(const std::vector<int32_t>& sym)
{
    if (sym.empty()) return 0;
    std::map<int32_t, uint64_t> cnt; for (int32_t s : sym) ++cnt[s];
    double h = 0; const double n = double(sym.size());
    for (const auto& kv : cnt) { const double p = double(kv.second)/n; h -= p*std::log2(p); }
    return h*n;
}

// * * * * * * * * * * * * Block-float with log scales * * * * * * * * * * * //

//- Coded form of one vector: per-block exponents, per-value mantissas (split by class on output)
struct Coded
{
    std::vector<int32_t> exps;      // one per block
    std::vector<int32_t> q;         // one per value
};

inline double scaleOf(int32_t e) { return std::exp2(double(e)/16.0); }
inline double Lof(int m) { return std::pow(2.0, double(m - 1)) - 1.0; }

//- Max-scaled block float (m > 1), per-value bits mv (empty: all m). Returns x^ in xh.
inline Coded qMax(const std::vector<double>& x, int m, const std::vector<int>& mv, std::vector<double>& xh)
{
    const size_t n = x.size(), nb = (n + blockSize - 1)/blockSize; Coded C; C.exps.resize(nb); C.q.resize(n); xh.resize(n);
    for (size_t b = 0; b < nb; ++b)
    {
        const size_t i0 = b*blockSize, i1 = std::min(n, i0 + blockSize); double s = 0;
        for (size_t i = i0; i < i1; ++i) s = std::max(s, std::fabs(x[i]));
        double sq; if (s > 0) { const int32_t e = int32_t(std::ceil(16.0*std::log2(std::max(s, 1e-300)))); C.exps[b] = e; sq = scaleOf(e); } else { C.exps[b] = zeroBlock; sq = 1.0; }
        for (size_t i = i0; i < i1; ++i)
        {
            const double L = Lof(mv.empty() ? m : mv[i]); const double q = std::nearbyint(x[i]/sq*L);
            C.q[i] = int32_t(q); xh[i] = q/L*sq;
        }
    }
    return C;
}
inline void dqMax(const Coded& C, int m, const std::vector<int>& mv, std::vector<double>& xh)
{
    const size_t n = C.q.size(); xh.resize(n);
    for (size_t i = 0; i < n; ++i)
    {
        const int32_t e = C.exps[i/blockSize]; const double sq = (e == zeroBlock) ? 1.0 : scaleOf(e); const double L = Lof(mv.empty() ? m : mv[i]);
        xh[i] = double(C.q[i])/L*sq;
    }
}

//- Mean-scaled sign coding (m = 1): x^ = sign(x) 2^(e/16), e = rint(16 log2 mean|x|) (the mean includes the zero padding)
inline Coded qSign(const std::vector<double>& x, std::vector<double>& xh)
{
    const size_t n = x.size(), nb = (n + blockSize - 1)/blockSize; Coded C; C.exps.resize(nb); C.q.resize(n); xh.resize(n);
    for (size_t b = 0; b < nb; ++b)
    {
        const size_t i0 = b*blockSize, i1 = std::min(n, i0 + blockSize); double sum = 0;
        for (size_t i = i0; i < i1; ++i) sum += std::fabs(x[i]);
        const double mag = sum/double(blockSize);
        double sq; if (mag > 0) { const int32_t e = int32_t(std::nearbyint(16.0*std::log2(std::max(mag, 1e-300)))); C.exps[b] = e; sq = scaleOf(e); } else { C.exps[b] = zeroBlock; sq = 0.0; }
        for (size_t i = i0; i < i1; ++i) { const int32_t q = (x[i] > 0) - (x[i] < 0); C.q[i] = q; xh[i] = double(q)*sq; }
    }
    return C;
}
inline void dqSign(const Coded& C, std::vector<double>& xh)
{
    const size_t n = C.q.size(); xh.resize(n);
    for (size_t i = 0; i < n; ++i) { const int32_t e = C.exps[i/blockSize]; const double sq = (e == zeroBlock) ? 0.0 : scaleOf(e); xh[i] = double(C.q[i])*sq; }
}

//- Residual coding at the precision of X's own m-bit block float: step = s/L with s from max|X| (8-bit log scale),
//  q = rint((X - P)/step), x^ = P + q step  (mode 2: "A12 step, residual vs nodes")
inline Coded qResid(const std::vector<double>& x, const std::vector<double>& P, int m, const std::vector<int>& mv, std::vector<double>& xh)
{
    const size_t n = x.size(), nb = (n + blockSize - 1)/blockSize; Coded C; C.exps.resize(nb); C.q.resize(n); xh.resize(n);
    for (size_t b = 0; b < nb; ++b)
    {
        const size_t i0 = b*blockSize, i1 = std::min(n, i0 + blockSize); double s = 0;
        for (size_t i = i0; i < i1; ++i) s = std::max(s, std::fabs(x[i]));
        double sq; if (s > 0) { const int32_t e = int32_t(std::ceil(16.0*std::log2(std::max(s, 1e-300)))); C.exps[b] = e; sq = scaleOf(e); } else { C.exps[b] = zeroBlock; sq = 1.0; }
        for (size_t i = i0; i < i1; ++i)
        {
            const double step = sq/Lof(mv.empty() ? m : mv[i]); const double q = std::nearbyint((x[i] - P[i])/step);
            C.q[i] = int32_t(q); xh[i] = P[i] + q*step;
        }
    }
    return C;
}
inline void dqResid(const Coded& C, const std::vector<double>& P, int m, const std::vector<int>& mv, std::vector<double>& xh)
{
    const size_t n = C.q.size(); xh.resize(n);
    for (size_t i = 0; i < n; ++i)
    {
        const int32_t e = C.exps[i/blockSize]; const double sq = (e == zeroBlock) ? 1.0 : scaleOf(e);
        const double step = sq/Lof(mv.empty() ? m : mv[i]); xh[i] = P[i] + double(C.q[i])*step;
    }
}

//- Serialise a Coded vector: exponents stream + one mantissa stream per bit class
inline void putCoded(ByteWriter& w, const Coded& C, const std::vector<int>& mv, double& bitsEntropyModel)
{
    w.b.append(encodeSymbols(C.exps)); bitsEntropyModel += 8.0*double(C.exps.size());
    std::vector<int> cls; if (mv.empty()) cls.push_back(0); else { cls = mv; std::sort(cls.begin(), cls.end()); cls.erase(std::unique(cls.begin(), cls.end()), cls.end()); }
    w.varint(cls.size());
    for (int c : cls)
    {
        std::vector<int32_t> s; for (size_t i = 0; i < C.q.size(); ++i) if (mv.empty() || mv[i] == c) s.push_back(C.q[i]);
        w.svarint(c); w.b.append(encodeSymbols(s)); bitsEntropyModel += entropyBits(s);
    }
}
inline Coded getCoded(ByteReader& r, size_t n, const std::vector<int>& mv)
{
    Coded C; C.exps = decodeSymbols(r); C.q.assign(n, 0);
    const size_t nc = r.varint();
    for (size_t k = 0; k < nc; ++k)
    {
        const int c = int(r.svarint()); const std::vector<int32_t> s = decodeSymbols(r); size_t j = 0;
        // v1.2: a stream with fewer values than the caller expects (damaged, or another store) is refused here; it
        // was read past the end of s before the size check below
        for (size_t i = 0; i < n; ++i) if (mv.empty() || mv[i] == c) { if (j >= s.size()) throw std::runtime_error("resimCodec: class size mismatch"); C.q[i] = s[j++]; }
        if (j != s.size()) throw std::runtime_error("resimCodec: class size mismatch");
    }
    if (C.exps.size() != (n + blockSize - 1)/blockSize) throw std::runtime_error("resimCodec: block count mismatch");
    return C;
}

// * * * * * * * * * * * * * Catmull-Rom prediction * * * * * * * * * * * * //

//- Uniform Catmull-Rom weights at u (Python: 0.5*(-u + 2*u*u - u**3), ...), linear in the end segments.
//  Prediction at step st from node values K (map step -> vector, node spacing N, last node step lastStep).
inline void crPredict(const std::map<long, std::vector<double>>& K, long N, long lastStep, long st, std::vector<double>& out)
{
    const long a = st/N, jj = st % N; const double u = double(jj)/double(N); const long last = lastStep/N;
    const std::vector<double>& k1 = K.at(a*N);
    out.resize(k1.size());
    if (jj == 0) { out = k1; return; }
    const std::vector<double>& k2 = K.at((a + 1)*N);
    if (a == 0 || a + 2 > last) { for (size_t i = 0; i < out.size(); ++i) out[i] = (1 - u)*k1[i] + u*k2[i]; return; }
    const std::vector<double>& k0 = K.at((a - 1)*N); const std::vector<double>& k3 = K.at((a + 2)*N);
    const double u3 = std::pow(u, 3.0);
    const double w0 = 0.5*((-u + 2*u*u) - u3), w1 = 1 + 0.5*(-5*u*u + 3*u3), w2 = 0.5*((u + 4*u*u) - 3*u3), w3 = 0.5*(-u*u + u3);
    for (size_t i = 0; i < out.size(); ++i) out[i] = w0*k0[i] + w1*k1[i] + w2*k2[i] + w3*k3[i];
}

// * * * * * * * * * * * * * Store frame file I/O * * * * * * * * * * * * * //

//- One binary store frame field: the payload (count x ncomp doubles) after the "(\d+)\s*(" marker
//  that follows the FoamFile header; head/tail bytes kept verbatim.
struct Frame
{
    std::string bytes; size_t start = 0; size_t count = 0; int ncomp = 1;
    void read(const std::string& path, int nc)
    {
        std::ifstream is(path, std::ios::binary); if (!is) throw std::runtime_error("resimCodec: cannot read " + path);
        bytes.assign((std::istreambuf_iterator<char>(is)), std::istreambuf_iterator<char>()); ncomp = nc;
        const size_t ff = bytes.find("FoamFile"); if (ff == std::string::npos) throw std::runtime_error("resimCodec: no FoamFile header in " + path);
        size_t i = bytes.find('}', ff) + 1;
        // v1.2: an ASCII table was read as raw doubles, in silence (garbage); the codecs need a binary store
        {
            const std::string hdr = bytes.substr(ff, i - ff); const size_t fm = hdr.find("format");
            if (fm != std::string::npos && hdr.find("ascii", fm) != std::string::npos && hdr.find("ascii", fm) < hdr.find(';', fm))
                throw std::runtime_error("resimCodec: " + path + " is an ASCII table; the codecs need a binary store (resimExtract writeFormat binary)");
        }
        while (i < bytes.size() && !std::isdigit(static_cast<unsigned char>(bytes[i]))) ++i;
        size_t j = i; while (j < bytes.size() && std::isdigit(static_cast<unsigned char>(bytes[j]))) ++j;
        count = std::stoul(bytes.substr(i, j - i));
        while (j < bytes.size() && std::isspace(static_cast<unsigned char>(bytes[j]))) ++j;
        if (j >= bytes.size() || bytes[j] != '(') throw std::runtime_error("resimCodec: no list payload in " + path);
        start = j + 1;
        if (bytes.size() < start + 8*count*size_t(nc)) throw std::runtime_error("resimCodec: truncated " + path);
    }
    std::vector<double> values() const { std::vector<double> v(count*ncomp); std::memcpy(v.data(), bytes.data() + start, 8*v.size()); return v; }
    void write(const std::string& path, const std::vector<double>& v) const
    {
        if (v.size() != count*size_t(ncomp)) throw std::runtime_error("resimCodec: size mismatch writing " + path);
        std::string out(bytes); std::memcpy(&out[start], v.data(), 8*v.size());
        std::ofstream os(path, std::ios::binary | std::ios::trunc); if (!os) throw std::runtime_error("resimCodec: cannot write " + path); os.write(out.data(), out.size());
    }
};

//- v1.2: the time step of a store from its extractionMetadata (the dictionary entry "deltaT <value>;" written by
//  the extractor).  The codecs number the frames by round((t - t0)/deltaT): a wrong step mis-numbers the knots, so
//  the step is taken from the store when -deltaT is not given (the former defaults were the step of one case).
//  Returns false when the file or the entry is missing or not a positive number.
inline bool readStoreDeltaT(const std::string& metaPath, double& dt)
{
    std::ifstream is(metaPath.c_str());
    if (!is.good()) return false;
    std::string line;
    while (std::getline(is, line))
    {
        size_t i = 0;
        while (i < line.size() && std::isspace(static_cast<unsigned char>(line[i]))) ++i;
        if (line.compare(i, 6, "deltaT") != 0) continue;
        i += 6;
        if (i >= line.size() || !std::isspace(static_cast<unsigned char>(line[i]))) continue;   // another keyword
        const char* b = line.c_str() + i;
        char* end = nullptr;
        const double v = std::strtod(b, &end);
        if (end == b || !(v > 0)) continue;
        dt = v;
        return true;
    }
    return false;
}

//- the step of the store directory <store> (a table directory below constant/boundaryData): its own
//  extractionMetadata, else the one of the sibling oldInternalFaces directory
inline bool storeDeltaT(const std::string& store, double& dt)
{
    if (readStoreDeltaT(store + "/extractionMetadata", dt)) return true;
    const size_t s = store.find_last_of('/');
    if (s == std::string::npos) return false;
    return readStoreDeltaT(store.substr(0, s) + "/oldInternalFaces/extractionMetadata", dt);
}

inline void writeFile(const std::string& path, const std::string& b)
{ std::ofstream os(path, std::ios::binary | std::ios::trunc); if (!os) throw std::runtime_error("resimCodec: cannot write " + path); os.write(b.data(), b.size()); }
inline std::string readFile(const std::string& path)
{ std::ifstream is(path, std::ios::binary); if (!is) throw std::runtime_error("resimCodec: cannot read " + path); return std::string((std::istreambuf_iterator<char>(is)), std::istreambuf_iterator<char>()); }

} // namespace rcodec

#endif
