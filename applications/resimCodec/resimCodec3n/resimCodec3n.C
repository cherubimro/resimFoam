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
    resimCodec3n

Group
    grpPreProcessingUtilities

Description
    "Mode 3+" codec extended to the rim NEIGHBOUR tables of the pure mode-3
    rim (Francis-99, stage 52): the store's oldInternalFaces/<time>/
    {U, p, nbrU, nbrp, nbrk, nbromega} -- the face table of U (the second-
    order inflow convection), the neighbour cell's U and p (the internal
    faces of U and p) and the neighbour cell's k and omega (the internal
    faces of the turbulence), with the same machinery as resimCodec3p
    (development study, sections 26 / 27):

      * knots every -knot steps, nodes every -node steps; U / nbrU / p /
        nbrp: nodes a 6-bit block float with 8-bit log scales, the knots in
        between a -remainder-bit block float of (truth - Catmull-Rom
        prediction of the decoded nodes);
      * nbrk / nbromega: coded in LOG space (ln of max(x, floor)) the same
        way, so the quantisation error is relative (k and omega span orders
        of magnitude across the guide-vane wakes);
      * optional per-knot global net-flux correction of the decoded U table
        (-fluxCorrection; the face geometry of the case patch): off by
        default on a rotating window, whose faces at points0 do not carry
        the absolute-frame orientation of the table;
      * all mantissas and block exponents order-0 rANS entropy coded.

    The decoded store (-decode -out dir) holds the knot frames as a regular
    mode-3 store with the neighbour tables (the gradU / gradp / k / omega
    face tables are not needed by the internal-face rim and are not coded);
    the one-time files (points, nbrDistance, nbrCells, extractionMetadata)
    are copied.  The replay interpolates in time between knots.

Usage
    resimCodec3n -case <window case> (-encode | -decode -out <dir>)
                 [-patch oldInternalFaces] [-store dir] [-deltaT <the store's>]
                 [-knot 5] [-node 15] [-remainder 6] [-maxStep 100000]
                 [-fluxCorrection] [-logFloor 1e-12] [-nodeBits 8]
                 [-decode: -everyStep | -check [-checkStride n]] [-exactKnots]

    Defaults (codec search F1, 2026-10-23, the three Francis windows against the
    full domain, 390 steps): knots every 5 steps, nodes every 15, nodes 8 bits,
    remainder 6 bits, the per-step level table: U / k within 0.4-3 % of the
    lossless knots (rotor +1.1 % U, +2.1 % k against the dense store; torque
    2.20 % = lossless knots), 0.018-0.019 of the dense rim tables.  The former
    4 / 6 bits cost +6..22 % U (DT / rotor / vaneless) and +19 % k (rotor).
    -nodeBits: node mantissa bits (6 writes the old meta, otherwise the meta
    carries them).  -exactKnots
    (decode): the store's true knot frames in place of the decoded ones (the
    lossless-knot null control of the same interpolation and level path).
    -check (decode): no output; RMS error of every frame against the store's
    true frames (knots / between), relative to the field RMS, and the net-flux
    error of U (codec search, 2026-10-24).

    -encode writes <patch>/<time>/R3N into every knot frame and <patch>/R3N.meta.

\*---------------------------------------------------------------------------*/

#include "argList.H"
#include "Time.H"
#include "polyMesh.H"
#include "OSspecific.H"
#include "OStringStream.H"
#include "resimCodecCore.H"
#include <sstream>

using namespace Foam;
using namespace rcodec;

//- the replay classes' centripetal Catmull-Rom (Barry-Goldman) between frames at t1 <= t <= t2
static inline double crBG(double p0, double p1, double p2, double p3, double t0, double t1, double t2, double t3, double t)
{
    const double eps = 1e-15;
    const double k0 = 0, k1 = k0 + std::max(std::sqrt(std::fabs(t1 - t0)), eps), k2 = k1 + std::max(std::sqrt(std::fabs(t2 - t1)), eps), k3 = k2 + std::max(std::sqrt(std::fabs(t3 - t2)), eps);
    const double alpha = (t - t1)/(t2 - t1 + eps), u = k1 + alpha*(k2 - k1);
    const double A1 = (k1 - u)/(k1 - k0 + eps)*p0 + (u - k0)/(k1 - k0 + eps)*p1;
    const double A2 = (k2 - u)/(k2 - k1 + eps)*p1 + (u - k1)/(k2 - k1 + eps)*p2;
    const double A3 = (k3 - u)/(k3 - k2 + eps)*p2 + (u - k2)/(k3 - k2 + eps)*p3;
    const double B1 = (k2 - u)/(k2 - k0 + eps)*A1 + (u - k0)/(k2 - k0 + eps)*A2;
    const double B2 = (k3 - u)/(k3 - k1 + eps)*A2 + (u - k1)/(k3 - k1 + eps)*A3;
    return (k2 - u)/(k2 - k1 + eps)*B1 + (u - k1)/(k2 - k1 + eps)*B2;
}

//- the codec itself; main() below turns the exceptions of the codec core into an OpenFOAM error
static int codecMain(int argc, char *argv[])
{
    argList::addNote("Mode 3+ codec with the rim neighbour tables (hierarchical block float, 8-bit log scales, rANS; k / omega in log space).");
    argList::noParallel();
    argList::addBoolOption("encode", "encode the knot frames (writes R3N sidecars and R3N.meta)");
    argList::addBoolOption("decode", "decode into -out");
    argList::addOption("out", "dir", "output store directory for -decode (its constant/boundaryData/<patch>)");
    argList::addOption("patch", "name", "table directory below constant/boundaryData (default oldInternalFaces)");
    argList::addOption("store", "dir", "the store's boundaryData/<patch> directory (default <case>/constant/boundaryData/<patch>)");
    argList::addOption("deltaT", "dt", "solver time step (default: the deltaT of the store's extractionMetadata; 1.25e-4 when it has none)");
    argList::addOption("knot", "n", "knot spacing in steps (default 5)");
    argList::addOption("node", "n", "node spacing in steps (default 15)");
    argList::addOption("remainder", "bits", "remainder mantissa bits (default 6; codec search 2026-10-24: 4 cost +11 % U / +19 % k on the rotor window)");
    argList::addOption("maxStep", "n", "last step used (default 100000)");
    argList::addOption("logFloor", "x", "floor of k / omega before the logarithm (default 1e-12)");
    argList::addBoolOption("fluxCorrection", "per-knot global net-flux correction of the decoded U table (static windows)");
    argList::addOption("nodeBits", "bits", "node mantissa bits (default 8; codec search 2026-10-24)");
    argList::addBoolOption("exactKnots", "-decode: use the store's TRUE knot frames instead of decoding R3N (the lossless-knot null control: the same interpolation and level restoration as the coded path; no R3N needed)");
    argList::addBoolOption("check", "-decode: write nothing; compare every frame up to the last node (knots decoded, the frames between interpolated, the level restored as -everyStep) with the store's true frames; prints RESIMCODEC3N_CHECK lines");
    argList::addOption("checkStride", "n", "-check: compare every n-th step only (default 1)");
    argList::addOption("knotStore", "dir", "-exactKnots: read the knot frames from this store instead (e.g. a quantized copy: the v1.1 codecs through the same check / decode path)");
    argList::addOption("tables", "list", "the coded tables as name:components:log, e.g. \"U:3:0 p:1:0 k:1:1 omega:1:1\" -- with -patch ghostCells the mode-2 band (every layer, U coded directly, k / omega in log space); default: the rim tables");
    argList::addBoolOption("noLevel", "-decode: do not restore the per-step pressure level between the knots (the replay's own interpolation of a knot store)");
    argList::addBoolOption("everyStep", "-decode: write EVERY frame up to the last node (the knots decoded, the frames in between the centripetal Catmull-Rom interpolation of the decoded knots, as the replay would compute it) with the per-frame pressure LEVEL of p / nbrp restored from the level table of R3N.meta (the source's step-to-step level noise is not reproducible from knots)");
    #include "setRootCase.H"
    #include "createTime.H"
    const bool enc = args.found("encode"), dec = args.found("decode");
    if (enc == dec) FatalErrorInFunction << "exactly one of -encode / -decode" << exit(FatalError);
    const word patch = args.getOrDefault<word>("patch", "oldInternalFaces");
    const long knot = args.getOrDefault<label>("knot", 5), node = args.getOrDefault<label>("node", 15), maxStep = args.getOrDefault<label>("maxStep", 100000);
    const int mr = args.getOrDefault<label>("remainder", 6), mNode = args.getOrDefault<label>("nodeBits", 8);
    if (mNode < 2 || mNode > 24 || mr < 2 || mr > 24) FatalErrorInFunction << "-nodeBits / -remainder outside [2, 24]" << exit(FatalError);
    const double lf = args.getOrDefault<scalar>("logFloor", 1e-12);
    const bool fluxCorr = args.found("fluxCorrection"); const bool everyStep = args.found("everyStep");
    if (node % knot) FatalErrorInFunction << "-node must be a multiple of -knot" << exit(FatalError);

    const fileName store = args.found("store") ? fileName(args.get<fileName>("store")) : fileName(runTime.path()/"constant"/"boundaryData"/patch);
    // v1.2: without -deltaT the step recorded in the store (1.25e-4, the step of the Francis-99 windows, when it
    // records none)
    double dtStore = 1.25e-4;
    const bool dtFromStore = !args.found("deltaT") && storeDeltaT(std::string(store), dtStore);
    const scalar dt = args.getOrDefault<scalar>("deltaT", dtStore);
    Info<< "resimCodec3n: deltaT " << dt
        << (args.found("deltaT") ? " (-deltaT)" : dtFromStore ? " (the store's extractionMetadata)" : " (no deltaT in the store's extractionMetadata: the default; give -deltaT)")
        << endl;
    fileNameList dirs = readDir(store, fileName::DIRECTORY);
    std::vector<std::pair<scalar, word>> tl; for (const fileName& d : dirs) { scalar v; if (readScalar(d, v)) tl.push_back({v, d}); }
    std::sort(tl.begin(), tl.end());
    if (tl.empty()) FatalErrorInFunction << "no frames in " << store << exit(FatalError);
    const scalar t0 = tl.front().first;
    std::map<long, word> kn;
    for (const auto& p : tl) { const long st = std::lround((p.first - t0)/dt); if (st % knot == 0 && st <= maxStep) kn[st] = p.second; }
    long lastStep = kn.rbegin()->first;
    while (lastStep % node && kn.size() > 1) { kn.erase(lastStep); lastStep = kn.rbegin()->first; }   // the last knot must be a node
    if (kn.size() < 2 || lastStep % node) FatalErrorInFunction << "fewer than 2 knots ending on a node (knot " << knot << ", node " << node << ")" << exit(FatalError);
    Info<< "resimCodec3n: " << kn.size() << " knots (every " << knot << " steps, nodes every " << node << "), last step " << lastStep
        << " of " << tl.size() << " frames; store " << store << endl;

    // the face geometry (the net-flux correction): the case patch, as resimCodec3p
    polyMesh mesh(IOobject(polyMesh::defaultRegion, runTime.timeName(), runTime, IOobject::MUST_READ));
    const label pi = mesh.boundaryMesh().findPatchID(patch);
    if (pi < 0 && !args.found("tables")) FatalErrorInFunction << "no patch " << patch << exit(FatalError);
    // the mode-2 band (-tables, no patch of that name): the entry count from the first frame's U / first table, no face geometry
    label nBand = 0;
    if (pi < 0) { std::istringstream is(std::string(args.get<string>("tables"))); std::string w; is >> w; const std::string n0 = w.substr(0, w.find(':')); const int c0 = std::stoi(w.substr(w.find(':') + 1, 1));
        Frame f; f.read(store/tl.front().second/n0, c0); nBand = label(f.count); if (fluxCorr) FatalErrorInFunction << "-fluxCorrection needs the rim patch" << exit(FatalError); }
    const label nF = (pi >= 0) ? mesh.boundaryMesh()[pi].size() : nBand; const pointField& pts = mesh.points();
    std::vector<double> Sf(3*nF), nhat(3*nF); double Asum = 0;
    for (label k = 0; pi >= 0 && k < nF; ++k)
    {
        const face& f = mesh.boundaryMesh()[pi][k]; const label n = f.size(); double c[3] = {0, 0, 0};
        for (label i = 0; i < n; ++i) for (int d = 0; d < 3; ++d) c[d] += pts[f[i]][d];
        for (int d = 0; d < 3; ++d) c[d] /= double(n);
        double s[3] = {0, 0, 0};
        for (label i = 0; i < n; ++i)
        {
            const point& A = pts[f[i]]; const point& B = pts[f[(i + 1) % n]];
            const double a0 = A.x() - c[0], a1 = A.y() - c[1], a2 = A.z() - c[2], b0 = B.x() - c[0], b1 = B.y() - c[1], b2 = B.z() - c[2];
            s[0] += 0.5*(a1*b2 - a2*b1); s[1] += 0.5*(a2*b0 - a0*b2); s[2] += 0.5*(a0*b1 - a1*b0);
        }
        const double A = std::sqrt(s[0]*s[0] + s[1]*s[1] + s[2]*s[2]);
        for (int d = 0; d < 3; ++d) { Sf[3*k + d] = s[d]; nhat[3*k + d] = s[d]/A; }
        Asum += A;
    }
    auto netflux = [&](const std::vector<double>& U) { double q = 0; for (label k = 0; k < nF; ++k) for (int d = 0; d < 3; ++d) q += U[3*k + d]*Sf[3*k + d]; return q; };
    auto toLog = [&](std::vector<double> v) { for (double& x : v) x = std::log(std::max(x, lf)); return v; };
    auto fromLog = [&](std::vector<double> v) { for (double& x : v) x = std::exp(x); return v; };

    // the coded tables: name, components, log space
    struct tab { word name; int nc; bool lg; };
    std::vector<tab> tabs = {{"U", 3, false}, {"nbrU", 3, false}, {"p", 1, false}, {"nbrp", 1, false}, {"nbrk", 1, true}, {"nbromega", 1, true}};
    if (args.found("tables"))
    {
        tabs.clear(); std::istringstream is(std::string(args.get<string>("tables"))); std::string w;
        while (is >> w)
        {
            const auto a = w.find(':'), b = w.rfind(':'); if (a == std::string::npos || b == a) FatalErrorInFunction << "-tables entry " << w << " is not name:components:log" << exit(FatalError);
            tab t; t.name = word(w.substr(0, a)); t.nc = std::stoi(w.substr(a + 1, b - a - 1)); t.lg = (w.substr(b + 1) == "1"); tabs.push_back(t);
        }
    }
    // v1.2: without -tables, every OTHER binary table of the knot frames is coded too, as it is stored (the
    // neighbour-gradient tables nbrGrad<field> / nbrGradMagSqr<field>, nbrnut, the optional flux tables, ...): the
    // number of components is taken from the file size.  (Before, such tables were left out of the coded store in
    // silence.)  The sidecars of the codecs and gradU / gradp of the v1.1 faces (resimCodec3p codes those) are not tables.
    if (!args.found("tables"))
    {
        const fileName d0 = store/kn.begin()->second;
        fileNameList fs = readDir(d0, fileName::FILE); std::sort(fs.begin(), fs.end());
        for (const fileName& f : fs)
        {
            const word n(f.name()); bool known = (n == "R3N" || n == "R3P" || n == "R2A" || n == "gradU" || n == "gradp" || n.starts_with("A"));
            for (const tab& t : tabs) if (t.name == n) known = true;
            if (known) continue;
            const std::string by = readFile(d0/f);
            const size_t ff = by.find("FoamFile"); if (ff == std::string::npos) continue;
            size_t i = by.find('}', ff) + 1; while (i < by.size() && !std::isdigit(static_cast<unsigned char>(by[i]))) ++i;
            size_t j = i; while (j < by.size() && std::isdigit(static_cast<unsigned char>(by[j]))) ++j;
            if (j == i) continue;
            const size_t cnt = std::stoul(by.substr(i, j - i)); const size_t par = by.find('(', j);
            if (cnt != size_t(nF) || par == std::string::npos) continue;
            const size_t payload = by.size() - par - 1; int nc = 0;
            for (int c : {1, 3, 6, 9}) if (payload >= 8*cnt*c && payload <= 8*cnt*c + 64) nc = c;
            if (!nc) continue;
            tabs.push_back({n, nc, false});
            Info<< "resimCodec3n: optional table " << n << " (" << nc << " components) is coded too" << endl;
        }
    }
    std::vector<tab> present;
    for (const tab& t : tabs) if (isFile(store/kn.begin()->second/t.name)) present.push_back(t);
    {
        OStringStream os; for (const tab& t : present) os << t.name << ' ';
        Info<< "resimCodec3n: tables " << os.str() << "(" << nF << " faces)" << endl;
    }
    if (present.empty()) FatalErrorInFunction << "no table of the codec in " << store/kn.begin()->second << exit(FatalError);
    const std::vector<int> none;

    if (enc)
    {
        // the nodes first (decoded values: the prediction basis)
        std::map<word, std::map<long, std::vector<double>>> K;
        double bitsModel = 0, bytes = 0, rawKnots = 0, rawAll = 0;
        for (const auto& kv : kn) if (kv.first % node == 0)
        {
            for (const tab& t : present)
            {
                Frame f; f.read(store/kv.second/t.name, t.nc);
                if (label(f.count) != nF) FatalErrorInFunction << store/kv.second/t.name << " has " << f.count << " entries, patch " << nF << exit(FatalError);
                std::vector<double> xh; qMax(t.lg ? toLog(f.values()) : f.values(), mNode, none, xh); K[t.name][kv.first] = xh;
            }
        }
        for (const auto& kv : kn)
        {
            const long st = kv.first; const bool isNode = (st % node == 0);
            ByteWriter w; w.b.append("RSC3N01\n"); w.svarint(st); w.u8(isNode); w.varint(present.size());
            std::vector<double> Uraw;
            for (const tab& t : present)
            {
                Frame f; f.read(store/kv.second/t.name, t.nc); rawKnots += 8.0*f.count*t.nc;
                std::vector<double> x = t.lg ? toLog(f.values()) : f.values();
                if (t.name == "U") Uraw = f.values();
                std::vector<double> xh;
                if (isNode) putCoded(w, qMax(x, mNode, none, xh), none, bitsModel);
                else
                {
                    std::vector<double> P, r(x.size()); crPredict(K.at(t.name), node, lastStep, st, P);
                    for (size_t i = 0; i < x.size(); ++i) r[i] = x[i] - P[i];
                    putCoded(w, qMax(r, mr, none, xh), none, bitsModel);
                }
            }
            w.u8(fluxCorr && Uraw.size() ? 1 : 0);
            if (fluxCorr && Uraw.size()) { w.f64(netflux(Uraw)); bitsModel += 64; }
            writeFile(store/kv.second/"R3N", w.b); bytes += w.b.size();
        }
        for (size_t i = 0; i < tl.size(); ++i) for (const tab& t : present) rawAll += 8.0*double(nF)*t.nc;
        ByteWriter m; if (mNode == 6) m.b.append("RSC3NM1\n"); else { m.b.append("RSC3NM2\n"); m.varint(mNode); } m.varint(knot); m.varint(node); m.varint(mr); m.varint(lastStep); m.f64(dt); m.varint(nF); m.f64(lf); m.varint(present.size());
        for (const tab& t : present) { m.bytes(std::string(t.name)); m.varint(t.nc); m.u8(t.lg); }
        // the per-frame pressure LEVEL (the mean of p and of nbrp over the rim) for every frame up to the last node: 8 bytes
        // per table per step -- the source's level noise cannot be interpolated from the knots
        {
            std::vector<long> ls; std::vector<double> mp, mn;
            for (const auto& p : tl) { const long st = std::lround((p.first - t0)/dt); if (st > lastStep) continue; double a = 0, b = 0;
                if (isFile(store/p.second/"p")) { Frame f; f.read(store/p.second/"p", 1); const std::vector<double> v = f.values(); for (double x : v) a += x; a /= double(v.size()); }
                if (isFile(store/p.second/"nbrp")) { Frame f; f.read(store/p.second/"nbrp", 1); const std::vector<double> v = f.values(); for (double x : v) b += x; b /= double(v.size()); }
                ls.push_back(st); mp.push_back(a); mn.push_back(b); }
            m.varint(ls.size()); for (size_t i = 0; i < ls.size(); ++i) { m.varint(ls[i]); m.f64(mp[i]); m.f64(mn[i]); }
            double jit = 0; for (size_t i = 1; i < mp.size(); ++i) jit = std::max(jit, std::fabs(mp[i] - mp[i - 1]));
            Info<< "resimCodec3n: level table of " << ls.size() << " frames (mean rim p and nbrp per step; max step-to-step change of the mean p " << jit << ")" << endl;
        }
        writeFile(store/"R3N.meta", m.b); bytes += m.b.size();
        Info<< "resimCodec3n: encoded " << kn.size() << " knots: " << bytes/1e6 << " MB written (rANS), model accounting " << bitsModel/8e6
            << " MB; the uncompressed coded tables: " << rawKnots/1e6 << " MB at the knots, " << rawAll/1e6 << " MB over all " << tl.size()
            << " frames (ratio " << bytes/rawKnots << " of the knots, " << bytes/rawAll << " of every frame)" << endl;
        Info<< "RESIMCODEC3N_RATIO knots " << bytes/rawKnots << " everyframe " << bytes/rawAll << " bytes " << bytes << endl;
    }
    else
    {
        const bool exact = args.found("exactKnots"), check = args.found("check"); const long cStride = args.getOrDefault<label>("checkStride", 1);
        if (!check && !args.found("out")) FatalErrorInFunction << "-decode needs -out (or -check)" << exit(FatalError);
        const fileName out = check ? fileName("") : args.get<fileName>("out"); if (!check) mkDir(out);
        auto meanOf = [&](const fileName& f) { Frame fr; fr.read(f, 1); const std::vector<double> v = fr.values(); double a = 0; for (double x : v) a += x; return a/double(v.size()); };
        std::vector<tab> mt; std::map<long, std::pair<double, double>> level; int mrr = mr, mNd = mNode;
        if (!exact)
        {
            const std::string metaBytes = readFile(store/"R3N.meta"); ByteReader r0(metaBytes); std::string mg; for (int i = 0; i < 8; ++i) mg.push_back(char(r0.u8()));
            if (mg == "RSC3NM2\n") mNd = int(r0.varint()); else if (mg != "RSC3NM1\n") FatalErrorInFunction << "bad R3N.meta" << exit(FatalError); else mNd = 6;
            const long mk = r0.varint(), mn = r0.varint(); mrr = int(r0.varint()); const long ls = r0.varint(); r0.f64(); const label nFm = r0.varint(); r0.f64(); const size_t nt = r0.varint();
            if (mk != knot || mn != node || ls != lastStep || nFm != nF) FatalErrorInFunction << "R3N.meta does not match the store / options" << exit(FatalError);
            for (size_t i = 0; i < nt; ++i) { tab t; t.name = word(r0.bytes()); t.nc = int(r0.varint()); t.lg = r0.u8(); mt.push_back(t); }
            if (r0.p < metaBytes.size()) { const size_t nL = r0.varint(); for (size_t i = 0; i < nL; ++i) { const long st = long(r0.varint()); const double a = r0.f64(), b = r0.f64(); level[st] = {a, b}; } }
        }
        else
        {
            // the lossless-knot null control: the tables present, the level of every frame from the store itself
            mt = present;
            for (const auto& p : tl) { const long st = std::lround((p.first - t0)/dt); if (st > lastStep) continue;
                const double a = isFile(store/p.second/"p") ? meanOf(store/p.second/"p") : 0, b = isFile(store/p.second/"nbrp") ? meanOf(store/p.second/"nbrp") : 0; level[st] = {a, b}; }
            Info<< "resimCodec3n: -exactKnots: the true knot frames, the level of " << level.size() << " frames from the store" << endl;
        }
        // -check accumulators per table: knots / between; error RMS and field RMS (deviation from the face mean)
        struct Acc { double eK = 0, rK = 0, eB = 0, rB = 0; long nK = 0, nB = 0; double qK = 0, qB = 0, aK = 0, aB = 0; };
        std::map<word, Acc> acc;
        auto emit = [&](long st, const word& tn, const tab& tb, const std::vector<double>& x, bool isKnot)
        {
            if (!check) { mkDir(out/tn); Frame f; f.read(store/tn/tb.name, tb.nc); f.write(out/tn/tb.name, x); return; }
            if (st % cStride) return;
            Frame f; f.read(store/tn/tb.name, tb.nc); const std::vector<double> y = f.values(); const size_t n = y.size(); const int nc = tb.nc;
            std::vector<double> mean(nc, 0.0); for (size_t i = 0; i < n; ++i) mean[i % nc] += y[i]; for (double& v : mean) v /= double(n/nc);
            double e = 0, r = 0; for (size_t i = 0; i < n; ++i) { e += (x[i] - y[i])*(x[i] - y[i]); r += (y[i] - mean[i % nc])*(y[i] - mean[i % nc]); }
            e = std::sqrt(e/double(n)); r = std::sqrt(r/double(n)); Acc& a = acc[tb.name];
            double dq = 0, aq = 0; if (tb.name == "U") { dq = std::fabs(netflux(x) - netflux(y)); for (label k = 0; k < nF; ++k) { double u = 0; for (int d = 0; d < 3; ++d) u += y[3*k + d]*Sf[3*k + d]; aq += std::fabs(u); } }
            if (isKnot) { a.eK += e; a.rK += r; ++a.nK; a.qK += dq; a.aK += aq; } else { a.eB += e; a.rB += r; ++a.nB; a.qB += dq; a.aB += aq; }
        };
        std::map<word, std::map<long, std::vector<double>>> K;
        struct Dec { std::map<word, std::vector<double>> v; bool fc = false; double qT = 0; };
        std::map<long, Dec> D;
        auto readKnot = [&](long st, bool wantNode)
        {
            const std::string b = readFile(store/kn.at(st)/"R3N"); ByteReader r(b); std::string g2; for (int i = 0; i < 8; ++i) g2.push_back(char(r.u8()));
            if (g2 != "RSC3N01\n" || r.svarint() != st) FatalErrorInFunction << "bad R3N at step " << st << exit(FatalError);
            const bool isNode = r.u8(); if (isNode != wantNode) FatalErrorInFunction << "node flag mismatch at step " << st << exit(FatalError);
            const size_t n = r.varint(); if (n != mt.size()) FatalErrorInFunction << "table count mismatch at step " << st << exit(FatalError);
            Dec d;
            for (const tab& t : mt)
            {
                const Coded c = getCoded(r, size_t(t.nc)*nF, none); std::vector<double> x;
                if (isNode) dqMax(c, mNd, none, x);
                else { std::vector<double> P, rr; crPredict(K.at(t.name), node, lastStep, st, P); dqMax(c, mrr, none, rr); x.resize(rr.size()); for (size_t i = 0; i < rr.size(); ++i) x[i] = P[i] + rr[i]; }
                d.v[t.name] = x;
            }
            d.fc = r.u8(); if (d.fc) d.qT = r.f64();
            return d;
        };
        if (exact)
        {
            const fileName ks = args.found("knotStore") ? fileName(args.get<fileName>("knotStore")) : store;
            for (const auto& kv : kn) { Dec d; for (const tab& t : mt) { Frame f; f.read(ks/kv.second/t.name, t.nc); d.v[t.name] = t.lg ? toLog(f.values()) : f.values(); } D[kv.first] = d; }
        }
        else
        {
            for (const auto& kv : kn) if (kv.first % node == 0) { D[kv.first] = readKnot(kv.first, true); for (const tab& t : mt) K[t.name][kv.first] = D[kv.first].v[t.name]; }
            for (const auto& kv : kn) if (kv.first % node) D[kv.first] = readKnot(kv.first, false);
        }
        std::map<long, std::map<word, std::vector<double>>> W;   // the written knot tables (linear space, flux-corrected)
        for (auto& kv : D)
        {
            Dec& d = kv.second; const word& tn = kn.at(kv.first);
            for (const tab& t : mt)
            {
                std::vector<double> x = t.lg ? fromLog(d.v[t.name]) : d.v[t.name];
                if (t.name == "U" && d.fc) { const double c = (d.qT - netflux(x))/Asum; for (label k = 0; k < nF; ++k) for (int q = 0; q < 3; ++q) x[3*k + q] += c*nhat[3*k + q]; }
                emit(kv.first, tn, t, x, true);
                W[kv.first][t.name] = x;
            }
        }
        if (everyStep || check)
        {
            // the frames between the knots: the replay's own interpolation of the decoded knots, written out, p / nbrp with the
            // source's per-step level restored
            std::vector<long> ks; for (const auto& kv : W) ks.push_back(kv.first);
            long nE = 0, nLev = 0; double maxShift = 0;
            for (const auto& p : tl)
            {
                const long st = std::lround((p.first - t0)/dt); if (st > lastStep || W.count(st)) continue;
                size_t i1 = 0; while (i1 + 1 < ks.size() && ks[i1 + 1] <= st) ++i1; const size_t i2 = i1 + 1; if (i2 >= ks.size()) continue;
                const size_t i0 = (i1 > 0) ? i1 - 1 : i1, i3 = (i2 + 1 < ks.size()) ? i2 + 1 : i2; const bool cubic = (i0 != i1) && (i2 != i3);
                const double t = p.first, t0_ = t0 + ks[i0]*dt, t1 = t0 + ks[i1]*dt, t2 = t0 + ks[i2]*dt, t3 = t0 + ks[i3]*dt, alpha = (t - t1)/(t2 - t1);
                for (const tab& tb : mt)
                {
                    const std::vector<double>& f1 = W.at(ks[i1]).at(tb.name); const std::vector<double>& f2 = W.at(ks[i2]).at(tb.name);
                    std::vector<double> x(f1.size());
                    if (cubic) { const std::vector<double>& f0 = W.at(ks[i0]).at(tb.name); const std::vector<double>& f3 = W.at(ks[i3]).at(tb.name); for (size_t i = 0; i < x.size(); ++i) x[i] = crBG(f0[i], f1[i], f2[i], f3[i], t0_, t1, t2, t3, t); }
                    else for (size_t i = 0; i < x.size(); ++i) x[i] = (1 - alpha)*f1[i] + alpha*f2[i];
                    if ((tb.name == "p" || tb.name == "nbrp") && level.count(st) && !args.found("noLevel"))
                    {
                        double mean = 0; for (double v : x) mean += v; mean /= double(x.size());
                        const double target = (tb.name == "p") ? level.at(st).first : level.at(st).second, shift = target - mean;
                        for (double& v : x) v += shift; maxShift = std::max(maxShift, std::fabs(shift)); ++nLev;
                    }
                    emit(st, p.second, tb, x, false);
                }
                ++nE;
            }
            Info<< "resimCodec3n: every-step decode: " << nE << " interpolated frames written, the pressure level restored on " << nLev
                << " tables (max |level shift| " << maxShift << ")" << endl;
        }
        if (check)
        {
            for (const tab& t : mt)
            {
                const Acc& a = acc[t.name];
                Info<< "RESIMCODEC3N_CHECK " << t.name << " knots " << (a.rK > 0 ? a.eK/a.rK : 0) << " between " << (a.rB > 0 ? a.eB/a.rB : 0)
                    << " nK " << a.nK << " nB " << a.nB;
                if (t.name == "U") Info<< " netflux_knots " << (a.aK > 0 ? a.qK/a.aK : 0) << " netflux_between " << (a.aB > 0 ? a.qB/a.aB : 0);
                Info<< (exact ? " (exact knots)" : "") << endl;
            }
            Info<< "End" << endl; return 0;
        }
        // the one-time files of the rim
        for (const word& f : {word("points"), word("nbrDistance"), word("nbrCells"), word("extractionMetadata"), word("upwindCell"), word("bandDistance")})
        {
            if (isFile(store/f)) writeFile(out/f, readFile(store/f));
        }
        Info<< "resimCodec3n: decoded " << D.size() << " knots into " << out << endl;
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
            << "resimCodec3n: " << e.what() << exit(FatalError);
    }
    return 1;
}
