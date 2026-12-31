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

Application
    resimCodec2a

Group
    grpPreProcessingUtilities

Description
    Mode-2 band codec "layers 1-2 + hierarchical + A13 on the outlet"
    (development study, section 34, 0.133 x of the uncompressed Catmull-Rom
    store at N = 50), on top of the v1.1 vector potential:

      * input: the minimum-norm-gauge vector potential A of every knot frame,
        as written by the v1.1 tool  resimPotential -encode -mant 0  (sidecar
        <time>/A, raw float64; the gauge solve is resimPotential's own), and
        the band p of the knot frames;
      * kept edges: all edges of the faces of band layers 1-2 (edge layer
        <= 2, layer 1 = the band cells on the window interface); the edges
        lying purely inside the outer layer are dropped and the outer-layer
        cells receive the time mean of their U (stored once);
      * A: 12-bit precision everywhere, 13 bits on the outlet edges (face
        group xhi of the window box), v1.1 edge order and 64-value block
        layout, 8-bit log block scales; nodes every -node steps coded as
        block float, the knots in between as integers of (A - Catmull-Rom
        prediction of the decoded nodes) at the knot's own A12/A13 step;
      * p: 8-bit block float with 8-bit log scales at every knot;
      * all integers order-0 rANS entropy coded.

    Decoding: A (dropped edges zero) -> phi = d1 A -> Green-Gauss (the v1.1
    reconstruction) -> band U; outer layer -> stored mean; written into the
    -out store as U and p frames (replay with the mode-2 band reader).

    Numerical parity: reproduces tools/a13_34/m2a13_34.py ('write') when
    fed the same A; see resimCodecCore.H for the last-ulp sources.  The band
    complex below is copied from resimPotential.C (v1.1, numpy parity) and
    extended with edge end points, cell centres, band layers and face
    groups (tools/a13_34/bandcomplex.py).

Usage
    resimCodec2a -case <window case> (-encode | -decode -out <dir>)
                 [-zone ghostCells] [-deltaT 0.0008] [-knot 50] [-node 150]
                 [-maxStep 15000] [-meanStore dir] [-meanStride 5]
                 [-boxLo "(0.06 -0.3 0.04)"] [-boxHi "(0.38 0.3 0.12)"]

\*---------------------------------------------------------------------------*/

#include "argList.H"
#include "Time.H"
#include "polyMesh.H"
#include "OSspecific.H"
#include "resimCodecCore.H"
#include <unordered_map>

using namespace Foam;
using namespace rcodec;

namespace
{

//- Band complex (copy of resimPotential.C BandComplex::build / buildGreenGauss / curl / reconstruct, numpy parity),
//  extended with edge end points, face point-average centres, cell centres, layers and box face groups.
struct Band
{
    labelList band, bfaces, ownerBand, neighBand, ifaceLocal;
    List<vector> Sf, fc; labelList d1Start, d1Col; scalarField d1Val; label nE = 0;
    labelList eLo, eHi; labelList incCell, incFace; List<vector> incW;
    labelList layer, elayer, cgrp, egrp; List<vector> cC;

    void build(const polyMesh& mesh, const word& zoneName)
    {
        const label zoneI = mesh.cellZones().findZoneID(zoneName);
        if (zoneI < 0) FatalErrorInFunction << "cellZone " << zoneName << " not found" << exit(FatalError);
        band = mesh.cellZones()[zoneI];
        const labelList& owner = mesh.faceOwner(); const labelList& neigh = mesh.faceNeighbour();
        const label nFaces = mesh.nFaces(), nInt = mesh.nInternalFaces();
        labelList cellPos(mesh.nCells(), -1); forAll(band, i) cellPos[band[i]] = i;
        labelList faceLocal(nFaces, -1); DynamicList<label> bf(nFaces/2);
        for (label f = 0; f < nFaces; ++f) { const bool oin = cellPos[owner[f]] >= 0, nin = (f < nInt) && cellPos[neigh[f]] >= 0; if (oin || nin) { faceLocal[f] = bf.size(); bf.append(f); } }
        bfaces.transfer(bf); const label nbf = bfaces.size();
        ownerBand.setSize(nbf); neighBand.setSize(nbf);
        forAll(bfaces, lf) { const label f = bfaces[lf]; ownerBand[lf] = cellPos[owner[f]]; neighBand[lf] = (f < nInt) ? cellPos[neigh[f]] : -1; }
        { DynamicList<label> il; for (label f = 0; f < nInt; ++f) { if ((cellPos[owner[f]] >= 0) != (cellPos[neigh[f]] >= 0)) il.append(faceLocal[f]); } ifaceLocal.transfer(il); }
        const pointField& pts = mesh.points(); const faceList& faces = mesh.faces();
        Sf.setSize(nbf); fc.setSize(nbf);
        forAll(bfaces, lf)
        {
            const face& f = faces[bfaces[lf]]; const label n = f.size(); scalar cx = 0, cy = 0, cz = 0;
            for (label i = 0; i < n; ++i) { const point& p = pts[f[i]]; cx += p.x(); cy += p.y(); cz += p.z(); }
            const scalar dn = scalar(n); cx /= dn; cy /= dn; cz /= dn; fc[lf] = vector(cx, cy, cz);
            scalar sx = 0, sy = 0, sz = 0;
            for (label i = 0; i < n; ++i)
            {
                const point& pa = pts[f[i]]; const point& pb = pts[f[(i + 1) % n]];
                const scalar ax = pa.x() - cx, ay = pa.y() - cy, az = pa.z() - cz, bx = pb.x() - cx, by = pb.y() - cy, bz = pb.z() - cz;
                sx += ay*bz - az*by; sy += az*bx - ax*bz; sz += ax*by - ay*bx;
            }
            Sf[lf] = vector(0.5*sx, 0.5*sy, 0.5*sz);
        }
        std::unordered_map<uint64_t, label> edgeId; edgeId.reserve(4*size_t(nbf));
        d1Start.setSize(nbf + 1); DynamicList<label> cols(4*nbf); DynamicList<scalar> vals(4*nbf); DynamicList<label> lo_(2*nbf), hi_(2*nbf);
        std::vector<std::pair<label, scalar>> row; d1Start[0] = 0;
        forAll(bfaces, lf)
        {
            const face& f = faces[bfaces[lf]]; const label n = f.size(); row.clear();
            for (label i = 0; i < n; ++i)
            {
                const label a = f[i], b = f[(i + 1) % n], lo = (a < b) ? a : b, hi = (a < b) ? b : a; const scalar s = (a < b) ? 1.0 : -1.0;
                const uint64_t key = (uint64_t(uint32_t(lo)) << 32) | uint64_t(uint32_t(hi));
                auto ins = edgeId.emplace(key, label(edgeId.size())); if (ins.second) { lo_.append(lo); hi_.append(hi); }
                row.emplace_back(ins.first->second, s);
            }
            std::sort(row.begin(), row.end(), [](const auto& x, const auto& y){ return x.first < y.first; });
            for (const auto& rc : row) { cols.append(rc.first); vals.append(rc.second); }
            d1Start[lf + 1] = cols.size();
        }
        d1Col.transfer(cols); d1Val.setSize(vals.size()); forAll(d1Val, i) d1Val[i] = vals[i]; nE = edgeId.size(); eLo.transfer(lo_); eHi.transfer(hi_);
        DynamicList<label> ic(2*nbf), ifc(2*nbf);
        forAll(bfaces, lf) { if (ownerBand[lf] >= 0) { ic.append(ownerBand[lf]); ifc.append(lf); } if (neighBand[lf] >= 0) { ic.append(neighBand[lf]); ifc.append(lf); } }
        incCell.transfer(ic); incFace.transfer(ifc);
        buildGreenGauss();
        // cell centres: mean of the point-average centres of the cell's band faces, accumulated in incidence order
        const label nc = band.size(); cC.setSize(nc, vector::zero); labelList cnt(nc, Zero);
        forAll(incCell, k) { cC[incCell[k]] += fc[incFace[k]]; ++cnt[incCell[k]]; }
        forAll(cC, c) cC[c] /= scalar(cnt[c]);
        // layers from the interface (bandcomplex.py)
        layer.setSize(nc, 0);
        forAll(ifaceLocal, i) { const label lf = ifaceLocal[i]; if (ownerBand[lf] >= 0) layer[ownerBand[lf]] = 1; if (neighBand[lf] >= 0) layer[neighBand[lf]] = 1; }
        for (label L = 2; L <= 5; ++L)
        {
            DynamicList<label> c2;
            forAll(bfaces, lf)
            {
                const label a = ownerBand[lf], b = neighBand[lf]; if (a < 0 || b < 0) continue;
                if (layer[a] == L - 1 && layer[b] == 0) c2.append(b);
                if (layer[b] == L - 1 && layer[a] == 0) c2.append(a);
            }
            for (const label c : c2) layer[c] = L;
        }
        forAll(layer, c) if (layer[c] == 0) layer[c] = 9;
        elayer.setSize(nE, 99);
        forAll(bfaces, lf)
        {
            const label lo = ownerBand[lf] >= 0 ? layer[ownerBand[lf]] : 99, ln = neighBand[lf] >= 0 ? layer[neighBand[lf]] : 99, fl = std::min(lo, ln);
            for (label p = d1Start[lf]; p < d1Start[lf + 1]; ++p) elayer[d1Col[p]] = std::min(elayer[d1Col[p]], fl);
        }
    }

    void groups(const vector& lo, const vector& hi, const pointField& pts)
    {
        auto grp = [&](const vector& X) { const scalar d[6] = {std::fabs(X.x() - lo.x()), std::fabs(X.y() - lo.y()), std::fabs(X.z() - lo.z()), std::fabs(hi.x() - X.x()), std::fabs(hi.y() - X.y()), std::fabs(hi.z() - X.z())};
            label k = 0; for (label i = 1; i < 6; ++i) if (d[i] < d[k]) k = i; return k; };
        cgrp.setSize(cC.size()); forAll(cC, c) cgrp[c] = grp(cC[c]);
        egrp.setSize(nE); for (label e = 0; e < nE; ++e) egrp[e] = grp(0.5*(pts[eLo[e]] + pts[eHi[e]]));
    }

    void buildGreenGauss()
    {
        const label nc = band.size(); List<FixedList<scalar, 9>> M(nc, FixedList<scalar, 9>(Zero));
        forAll(incCell, k) { const vector& s = Sf[incFace[k]]; FixedList<scalar, 9>& m = M[incCell[k]]; const scalar v[3] = {s.x(), s.y(), s.z()}; for (int i = 0; i < 3; ++i) for (int j = 0; j < 3; ++j) m[3*i + j] += v[i]*v[j]; }
        scalar trSum = 0; forAll(M, c) trSum += M[c][0] + M[c][4] + M[c][8];
        const scalar eps = 1e-12*(trSum/scalar(nc)); forAll(M, c) { M[c][0] += eps; M[c][4] += eps; M[c][8] += eps; }
        List<FixedList<scalar, 9>> Minv(nc);
        forAll(M, c)
        {
            const FixedList<scalar, 9>& m = M[c]; const scalar a = m[0], b = m[1], cc = m[2], d = m[3], e = m[4], f = m[5], g = m[6], h = m[7], i = m[8];
            const scalar A0 = (e*i - f*h), A1 = -(d*i - f*g), A2 = (d*h - e*g), det = a*A0 + b*A1 + cc*A2; FixedList<scalar, 9>& inv = Minv[c];
            inv[0] = A0/det; inv[1] = -(b*i - cc*h)/det; inv[2] = (b*f - cc*e)/det; inv[3] = A1/det; inv[4] = (a*i - cc*g)/det; inv[5] = -(a*f - cc*d)/det;
            inv[6] = A2/det; inv[7] = -(a*h - b*g)/det; inv[8] = (a*e - b*d)/det;
        }
        incW.setSize(incCell.size());
        forAll(incCell, k) { const FixedList<scalar, 9>& m = Minv[incCell[k]]; const vector& s = Sf[incFace[k]];
            incW[k] = vector((m[0]*s.x() + m[2]*s.z()) + m[1]*s.y(), (m[3]*s.x() + m[5]*s.z()) + m[4]*s.y(), (m[6]*s.x() + m[8]*s.z()) + m[7]*s.y()); }
    }

    //- U = Green-Gauss(d1 A), cell-major xyz
    std::vector<double> recon(const std::vector<double>& A) const
    {
        const label nbf = bfaces.size(); std::vector<double> phi(nbf);
        for (label lf = 0; lf < nbf; ++lf) { scalar s = 0; for (label p = d1Start[lf]; p < d1Start[lf + 1]; ++p) s += d1Val[p]*A[d1Col[p]]; phi[lf] = s; }
        std::vector<double> U(3*band.size(), 0.0);
        forAll(incCell, k) { const label c = incCell[k]; const scalar p = phi[incFace[k]]; U[3*c] += incW[k].x()*p; U[3*c + 1] += incW[k].y()*p; U[3*c + 2] += incW[k].z()*p; }
        return U;
    }
};

//- v1.1 resimPotential sidecar, lossless (m = 0): 64-byte header, nE float64
std::vector<double> readSidecarRaw(const std::string& path, label nE)
{
    const std::string b = readFile(path);
    if (b.size() < 64 || std::memcmp(b.data(), "RSPOTA1\n", 8) != 0) FatalErrorInFunction << path << " is not a resimPotential sidecar" << exit(FatalError);
    uint32_t m; std::memcpy(&m, b.data() + 8, 4); uint64_t n; std::memcpy(&n, b.data() + 16, 8);
    if (m != 0) FatalErrorInFunction << path << ": mantissa " << m << "; resimCodec2a needs the lossless A (resimPotential -encode -mant 0)" << exit(FatalError);
    if (label(n) != nE || b.size() < 64 + 8*n) FatalErrorInFunction << path << ": " << n << " edges, band has " << nE << exit(FatalError);
    std::vector<double> A(n); std::memcpy(A.data(), b.data() + 64, 8*n); return A;
}

}

//- the codec itself; main() below turns the exceptions of the codec core into an OpenFOAM error
static int codecMain(int argc, char *argv[])
{
    argList::addNote("Mode-2 band codec: A (v1.1 minimum-norm gauge) on layers 1-2, hierarchical, A13 on the outlet, 8-bit log scales, rANS.");
    argList::noParallel();
    argList::addBoolOption("encode", "encode (needs the lossless A sidecars of the knot frames)");
    argList::addBoolOption("decode", "decode into -out");
    argList::addOption("out", "dir", "output store directory for -decode");
    argList::addOption("zone", "name", "band cellZone (default ghostCells)");
    argList::addOption("deltaT", "dt", "solver time step (default: the deltaT of the store's extractionMetadata; 0.0008 when it has none)");
    argList::addOption("knot", "n", "knot spacing in steps (default 50)");
    argList::addOption("node", "n", "node spacing in steps (default 150)");
    argList::addOption("maxStep", "n", "last step used (default 15000)");
    argList::addOption("meanStore", "dir", "store whose frames give the outer-layer time mean (default: the case store)");
    argList::addOption("meanStride", "n", "frame stride in steps for the outer-layer mean (default 5)");
    argList::addOption("a13Patch", "name", "A13 (13 bits) on the edges of the band faces lying on this patch instead of the box outlet group (Francis: no box); 'none' = A12 everywhere");
    argList::addOption("a13Group", "k", "the box face group that gets A13 (0 xlo 1 ylo 2 zlo 3 xhi 4 yhi 5 zhi; default 3 = the sqc outlet; Francis: the outlet is the low-z end -> 2)");
    argList::addOption("keepLayers", "n", "the band layers whose edges are kept (default 2: layers 1-2 + the outer layer's time mean); 9 = every edge, no time mean (rotating windows)");
    argList::addOption("boxLo", "vector", "window box low corner (default (0.06 -0.3 0.04))");
    argList::addOption("aBits", "bits", "A mantissa bits (default 12; the A13 edges get aBits + 1; codec-search 2026-10-24)");
    argList::addOption("pBits", "bits", "band p block-float bits (default 8)");
    argList::addOption("pBits1", "bits", "band p bits on layer 1 (the band cells in contact with the window interior; default pBits)");
    argList::addOption("boxHi", "vector", "window box high corner (default (0.38 0.3 0.12))");
    #include "setRootCase.H"
    #include "createTime.H"
    const bool enc = args.found("encode"), dec = args.found("decode");
    if (enc == dec) FatalErrorInFunction << "exactly one of -encode / -decode" << exit(FatalError);
    const word zone = args.getOrDefault<word>("zone", "ghostCells");
    // v1.2: without -deltaT the step recorded in the store (0.0008, the square-cylinder step, when it records none)
    double dtStore = 0.0008;
    const bool dtFromStore =
        !args.found("deltaT") && storeDeltaT(std::string(runTime.path()/"constant"/"boundaryData"/zone), dtStore);
    const scalar dt = args.getOrDefault<scalar>("deltaT", dtStore);
    Info<< "resimCodec2a: deltaT " << dt
        << (args.found("deltaT") ? " (-deltaT)" : dtFromStore ? " (the store's extractionMetadata)" : " (no deltaT in the store's extractionMetadata: the default; give -deltaT)")
        << endl;
    const long knot = args.getOrDefault<label>("knot", 50), node = args.getOrDefault<label>("node", 150), maxStep = args.getOrDefault<label>("maxStep", 15000);
    const int aB = args.getOrDefault<label>("aBits", 12), pB = args.getOrDefault<label>("pBits", 8), pB1 = args.getOrDefault<label>("pBits1", pB);
    if (aB < 4 || aB > 30 || pB < 2 || pB > 30 || pB1 < 2 || pB1 > 30) FatalErrorInFunction << "-aBits / -pBits / -pBits1 out of range" << exit(FatalError);
    const bool nonDefault = (aB != 12 || pB != 8 || pB1 != 8);
    const vector lo = args.getOrDefault<vector>("boxLo", vector(0.06, -0.3, 0.04)), hi = args.getOrDefault<vector>("boxHi", vector(0.38, 0.3, 0.12));
    const fileName store = runTime.path()/"constant"/"boundaryData"/zone;
    auto frames = [&](const fileName& dir, long stride)
    {
        fileNameList dirs = readDir(dir, fileName::DIRECTORY); std::vector<std::pair<scalar, word>> tl;
        for (const fileName& d : dirs) { scalar v; if (readScalar(d, v)) tl.push_back({v, d}); }
        std::sort(tl.begin(), tl.end()); std::map<long, word> out; if (tl.empty()) return out;
        const scalar t0 = tl.front().first;
        for (const auto& p : tl) { const long st = std::lround((p.first - t0)/dt); if (st % stride == 0 && st <= maxStep) out[st] = p.second; }
        return out;
    };
    const std::map<long, word> kn = frames(store, knot);
    if (kn.empty()) FatalErrorInFunction << "no knot frames in " << store << exit(FatalError);
    const long lastStep = kn.rbegin()->first;
    if (lastStep % node) FatalErrorInFunction << "last knot step is not a node" << exit(FatalError);

    polyMesh mesh(IOobject(polyMesh::defaultRegion, runTime.timeName(), runTime, IOobject::MUST_READ));
    Band B; B.build(mesh, zone); B.groups(lo, hi, mesh.points());
    if (args.found("a13Patch"))
    {
        // Francis (stage 52): the window is not a box -- the 13-bit edges are those of the band faces on the named patch
        const word a13 = args.get<word>("a13Patch");
        forAll(B.egrp, e) B.egrp[e] = 0;
        if (a13 != "none")
        {
            const label pid = mesh.boundaryMesh().findPatchID(a13);
            if (pid < 0) FatalErrorInFunction << "no patch " << a13 << " for -a13Patch" << exit(FatalError);
            const polyPatch& pp = mesh.boundaryMesh()[pid]; label nMark = 0;
            forAll(B.bfaces, lf)
            {
                const label f = B.bfaces[lf];
                if (f < pp.start() || f >= pp.start() + pp.size()) continue;
                for (label q = B.d1Start[lf]; q < B.d1Start[lf + 1]; ++q) { if (B.egrp[B.d1Col[q]] != 3) ++nMark; B.egrp[B.d1Col[q]] = 3; }
            }
            Info<< "resimCodec2a: A13 on " << nMark << " edges of the band faces on patch " << a13 << endl;
        }
        else Info<< "resimCodec2a: A12 on every edge (-a13Patch none)" << endl;
    }
    {
        // stage 52 (Francis): the outlet group selectable (the sqc outlet is the box face xhi = group 3)
        const label a13g = args.getOrDefault<label>("a13Group", 3);
        if (a13g != 3 && !args.found("a13Patch"))
        {
            forAll(B.egrp, e) B.egrp[e] = (B.egrp[e] == a13g) ? 3 : 0;
            Info<< "resimCodec2a: A13 on the edges of box face group " << a13g << " (0 xlo 1 ylo 2 zlo 3 xhi 4 yhi 5 zhi)" << endl;
        }
    }
    const label nc = B.band.size(), nE = B.nE;
    std::vector<label> keep; std::vector<int> mv;
    const label keepL = args.getOrDefault<label>("keepLayers", 2);
    for (label e = 0; e < nE; ++e) if (B.elayer[e] <= keepL) { keep.push_back(e); mv.push_back(B.egrp[e] == 3 ? aB + 1 : aB); }
    label nOut = 0; forAll(B.layer, c) if (B.layer[c] > keepL) ++nOut;
    label nA13 = 0; for (int m : mv) nA13 += (m == 13);
    Info<< "resimCodec2a: " << nc << " band cells, " << nE << " edges, kept (layers 1-2) " << keep.size() << ", A13 (outlet) " << nA13
        << ", outer-layer cells " << nOut << "; " << kn.size() << " knots, nodes every " << node << " steps" << endl;
    const std::vector<int> none;
    std::vector<int> mvp; if (pB1 != pB) { mvp.resize(nc); forAll(B.layer, c) mvp[c] = (B.layer[c] == 1) ? pB1 : pB; }
    if (nonDefault) Info<< "resimCodec2a: A " << aB << " bits (" << aB + 1 << " on the A13 edges), band p " << pB << " bits, layer 1 " << pB1 << " bits" << endl;

    if (enc)
    {
        // outer-layer time mean of U
        const fileName ms = args.getOrDefault<fileName>("meanStore", store); const long mstr = args.getOrDefault<label>("meanStride", 5);
        const std::map<long, word> mf = frames(ms, mstr); std::vector<double> sum(3*nc, 0.0);
        for (const auto& kv : mf) { Frame f; f.read(ms/kv.second/"U", 3); const std::vector<double> u = f.values(); for (label i = 0; i < 3*nc; ++i) sum[i] += u[i]; }
        Info<< "resimCodec2a: outer-layer mean over " << mf.size() << " frames (every " << mstr << " steps) of " << ms << endl;
        std::map<long, std::vector<double>> K; double bitsModel = 0, bytes = 0;
        auto sub = [&](const std::vector<double>& A) { std::vector<double> s(keep.size()); for (size_t i = 0; i < keep.size(); ++i) s[i] = A[keep[i]]; return s; };
        for (const auto& kv : kn) if (kv.first % node == 0) { std::vector<double> xh; qMax(sub(readSidecarRaw(store/kv.second/"A", nE)), 12, mv, xh); K[kv.first] = xh; }
        for (const auto& kv : kn)
        {
            const long st = kv.first; const bool isNode = (st % node == 0);
            const std::vector<double> a = sub(readSidecarRaw(store/kv.second/"A", nE)); Frame fp; fp.read(store/kv.second/"p", 1);
            ByteWriter w; w.b.append("RSC2A01\n"); w.svarint(st); w.u8(isNode); std::vector<double> xh, P;
            if (isNode) putCoded(w, qMax(a, 12, mv, xh), mv, bitsModel);
            else { crPredict(K, node, lastStep, st, P); putCoded(w, qResid(a, P, 12, mv, xh), mv, bitsModel); }
            putCoded(w, qMax(fp.values(), pB, mvp, xh), mvp, bitsModel);
            writeFile(store/kv.second/"R2A", w.b); bytes += w.b.size();
        }
        ByteWriter m; if (!nonDefault) m.b.append("RSC2AM1\n"); else { m.b.append("RSC2AM2\n"); m.varint(aB); m.varint(pB); m.varint(pB1); } m.varint(knot); m.varint(node); m.varint(lastStep); m.f64(dt); m.varint(nE); m.varint(keep.size()); m.varint(nOut);
        forAll(B.layer, c) if (B.layer[c] > keepL) for (int d = 0; d < 3; ++d) m.f64(sum[3*c + d]/double(mf.size()));
        writeFile(store/"R2A.meta", m.b); bytes += m.b.size(); bitsModel += 64.0*3*nOut;
        Info<< "resimCodec2a: encoded " << kn.size() << " knots: " << bytes/1e6 << " MB written (rANS), model accounting " << bitsModel/8e6 << " MB" << endl;
    }
    else
    {
        if (!args.found("out")) FatalErrorInFunction << "-decode needs -out" << exit(FatalError);
        const fileName out = args.get<fileName>("out"); mkDir(out);
        const std::string metaBytes = readFile(store/"R2A.meta"); ByteReader r0(metaBytes); std::string mg; for (int i = 0; i < 8; ++i) mg.push_back(char(r0.u8()));
        if (mg == "RSC2AM2\n") { const int a = int(r0.varint()), b = int(r0.varint()), c = int(r0.varint()); if (a != aB || b != pB || c != pB1) FatalErrorInFunction << "R2A.meta: aBits / pBits / pBits1 " << a << ' ' << b << ' ' << c << " differ from the options" << exit(FatalError); }
        else if (mg != "RSC2AM1\n" || nonDefault) FatalErrorInFunction << "bad R2A.meta (or default meta with non-default bit options)" << exit(FatalError);
        const long mk = r0.varint(), mn = r0.varint(), ls = r0.varint(); r0.f64(); const label mE = r0.varint(), mK = r0.varint(), mO = r0.varint();
        if (mk != knot || mn != node || ls != lastStep || mE != nE || mK != label(keep.size()) || mO != nOut) FatalErrorInFunction << "meta does not match" << exit(FatalError);
        std::vector<double> om(3*nOut); for (auto& x : om) x = r0.f64();
        std::map<long, std::vector<double>> K, DA, DP;
        auto rd = [&](long st, bool wantNode)
        {
            const std::string b = readFile(store/kn.at(st)/"R2A"); ByteReader r(b); std::string g; for (int i = 0; i < 8; ++i) g.push_back(char(r.u8()));
            if (g != "RSC2A01\n" || r.svarint() != st || bool(r.u8()) != wantNode) FatalErrorInFunction << "bad R2A at step " << st << exit(FatalError);
            std::vector<double> a, P, p; const Coded ca = getCoded(r, keep.size(), mv);
            if (wantNode) dqMax(ca, 12, mv, a); else { crPredict(K, node, lastStep, st, P); dqResid(ca, P, 12, mv, a); }
            dqMax(getCoded(r, nc, mvp), pB, mvp, p); DA[st] = a; DP[st] = p;
        };
        for (const auto& kv : kn) if (kv.first % node == 0) { rd(kv.first, true); K[kv.first] = DA[kv.first]; }
        for (const auto& kv : kn) if (kv.first % node) rd(kv.first, false);
        for (const auto& kv : kn)
        {
            std::vector<double> A(nE, 0.0); const std::vector<double>& a = DA[kv.first]; for (size_t i = 0; i < keep.size(); ++i) A[keep[i]] = a[i];
            std::vector<double> U = B.recon(A); label o = 0;
            forAll(B.layer, c) if (B.layer[c] > keepL) { for (int d = 0; d < 3; ++d) U[3*c + d] = om[3*o + d]; ++o; }
            mkDir(out/kv.second); Frame t; t.read(store/kv.second/"U", 3); t.write(out/kv.second/"U", U); t.read(store/kv.second/"p", 1); t.write(out/kv.second/"p", DP[kv.first]);
            // v1.2: band tables this codec does not code (nut, k, omega, phi, optional tables) go into the
            // decoded store unchanged
            for (const fileName& f : readDir(store/kv.second, fileName::FILE))
            {
                const word n(f.name());
                if (n == "U" || n == "p" || n == "A" || n == "R2A" || n == "R3N" || n == "R3P") continue;
                Foam::cp(store/kv.second/f, out/kv.second/f);
            }
        }
        Info<< "resimCodec2a: decoded " << kn.size() << " knots into " << out << endl;
    }
    Info<< "End" << endl;
    return 0;
}


// v1.2: the codec core throws std::runtime_error on a damaged or unexpected input (a truncated sidecar, an ASCII
// table, a frame of another size); uncaught it ended the program with an abort and a core dump.  It is now reported
// as an OpenFOAM error: the message, exit code 1.
int main(int argc, char *argv[])
{
    try
    {
        return codecMain(argc, argv);
    }
    catch (const std::exception& e)
    {
        FatalErrorInFunction
            << "resimCodec2a: " << e.what() << exit(FatalError);
    }
    return 1;
}
