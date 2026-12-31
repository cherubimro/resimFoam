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
    resimCodec3p

Group
    grpPreProcessingUtilities

Description
    "Mode 3+" codec of the mode-3 rim face table
    constant/boundaryData/oldInternalFaces/<time>/{U,p,gradU,gradp}
    (development study, sections 26/27, 0.031 x of the uncompressed Catmull-Rom
    store at N = 50):

      * knots every -knot steps (default 50), nodes every -node steps
        (default 150); U and p: nodes 6-bit block float with 8-bit log
        scales, the knots in between a -remainder-bit (default 4) block
        float of (truth - Catmull-Rom prediction of the decoded nodes);
      * gradU: 1-bit sign coding (block mean |x| as the 8-bit log scale)
        at every knot; gradp: the time mean of the knots (stored once);
      * per-knot global net-flux correction: the true net volume flux
        sum_f U_f . S_f is stored (one double); the decoder shifts the
        decoded U along the face normals by c = (q_true - q_dec)/sum|S_f|;
      * all mantissas and block exponents order-0 rANS entropy coded.

    The decoded store (-decode -out dir) is a regular mode-3 store whose
    frames every -knot steps replay with the v1.1 rim boundary condition
    (time interpolation by the reader, as for any mode-3 store).

    Numerical parity: reproduces tools/m3p25/m3plus25.py ('write 4') to the
    last ulp; see resimCodecCore.H for the known last-ulp sources.

Usage
    resimCodec3p -case <window case> (-encode | -decode -out <dir>)
                 [-patch oldInternalFaces] [-deltaT <the store's>]
                 [-knot 50] [-node 150] [-remainder 4] [-maxStep 15000]

    -encode writes <patch>/<time>/R3P into every knot frame and
    <patch>/R3P.meta; -decode reads them and writes U, p, gradU, gradp
    frames under <dir>/<time>/ (headers copied from the case frames).
    Face geometry (S_f, point-average fan, as the reference) comes from the
    case polyMesh patch <patch>; the data order must be the patch order.
    On a rotating window (the store written with frameAngles true) the
    normals can be turned to the angle of every frame, so -fluxCorrection
    works there (v1.2).  It stays off by default on every moving
    window: on the runner-channel window of francis99BEP (8 node bits,
    1000 steps) the replay from the store coded with it was at 10.4 %
    pressure next to the faces, against 1.6 % from the uncoded knots.

\*---------------------------------------------------------------------------*/

#include "argList.H"
#include "Time.H"
#include "polyMesh.H"
#include "IFstream.H"
#include "dictionary.H"
#include <sstream>
#include <fstream>
#include <cmath>
#include "OSspecific.H"
#include "resimCodecCore.H"

using namespace Foam;
using namespace rcodec;

//- the codec itself; main() below turns the exceptions of the codec core into an OpenFOAM error
static int codecMain(int argc, char *argv[])
{
    argList::addNote("Mode 3+ codec of the rim face table (hierarchical block float, 8-bit log scales, rANS, net-flux correction).");
    argList::noParallel();
    argList::addBoolOption("encode", "encode the knot frames (writes R3P sidecars and R3P.meta)");
    argList::addBoolOption("decode", "decode into -out");
    argList::addOption("out", "dir", "output store directory for -decode");
    argList::addOption("patch", "name", "table directory below constant/boundaryData (default oldInternalFaces)");
    argList::addOption("deltaT", "dt", "solver time step (default: the deltaT of the store's extractionMetadata; 0.0008 when it has none)");
    argList::addOption("knot", "n", "knot spacing in steps (default 50)");
    argList::addOption("node", "n", "node spacing in steps (default 150)");
    argList::addOption("remainder", "bits", "remainder mantissa bits (default 4)");
    argList::addOption("maxStep", "n", "last step used (default 15000)");
    argList::addOption("nodeBits", "bits", "node mantissa bits of U and p (default 6, which writes the first meta format of the codec; e.g. 8 where the 6-bit velocity is the loss)");
    argList::addBoolOption("fluxCorrection", "-encode: force the net-flux correction of the decoded U (default: on for a store at the case's own geometry, off for a moving window; on a rotating store with frameAngles it uses the face normals at the angle of every frame, in a co-rotating case the case patch)");
    argList::addBoolOption("noFluxCorrection", "-encode: no net-flux correction of the decoded U");
    #include "setRootCase.H"
    #include "createTime.H"
    const bool enc = args.found("encode"), dec = args.found("decode");
    if (enc == dec) FatalErrorInFunction << "exactly one of -encode / -decode" << exit(FatalError);
    const word patch = args.getOrDefault<word>("patch", "oldInternalFaces");
    const long knot = args.getOrDefault<label>("knot", 50), node = args.getOrDefault<label>("node", 150), maxStep = args.getOrDefault<label>("maxStep", 15000);
    const int mr = args.getOrDefault<label>("remainder", 4); int mNode = args.getOrDefault<label>("nodeBits", 6);
    if (mNode < 2 || mNode > 24 || mr < 2 || mr > 24) FatalErrorInFunction << "-nodeBits / -remainder outside [2, 24]" << exit(FatalError);
    bool fluxCorr = true;
    bool orderOk = true;
    if (node % knot) FatalErrorInFunction << "-node must be a multiple of -knot" << exit(FatalError);

    const fileName store = runTime.path()/"constant"/"boundaryData"/patch;
    // v1.2: without -deltaT the step recorded in the store (0.0008, the square-cylinder step, when it records none)
    double dtStore = 0.0008;
    const bool dtFromStore = !args.found("deltaT") && storeDeltaT(std::string(store), dtStore);
    const scalar dt = args.getOrDefault<scalar>("deltaT", dtStore);
    Info<< "resimCodec3p: deltaT " << dt
        << (args.found("deltaT") ? " (-deltaT)" : dtFromStore ? " (the store's extractionMetadata)" : " (no deltaT in the store's extractionMetadata: the default; give -deltaT)")
        << endl;
    // frames: numeric directories, step index from the first one
    fileNameList dirs = readDir(store, fileName::DIRECTORY);
    std::vector<std::pair<scalar, word>> tl; for (const fileName& d : dirs) { scalar v; if (readScalar(d, v)) tl.push_back({v, d}); }
    std::sort(tl.begin(), tl.end());
    if (tl.empty()) FatalErrorInFunction << "no frames in " << store << exit(FatalError);
    const scalar t0 = tl.front().first;
    std::map<long, word> kn;
    for (const auto& p : tl) { const long st = std::lround((p.first - t0)/dt); if (st % knot == 0 && st <= maxStep) kn[st] = p.second; }
    const long lastStep = kn.rbegin()->first;
    if (lastStep % node) FatalErrorInFunction << "last knot step " << lastStep << " is not a node" << exit(FatalError);
    Info<< "resimCodec3p: " << kn.size() << " knots (every " << knot << " steps, nodes every " << node << "), last step " << lastStep << endl;

    // geometry: the patch faces, S_f = sum_i 0.5*((p_i - c) x (p_{i+1} - c)) with c the point average (reference m3plus25.py)
    polyMesh mesh(IOobject(polyMesh::defaultRegion, runTime.timeName(), runTime, IOobject::MUST_READ));
    const label pi = mesh.boundaryMesh().findPatchID(patch);
    if (pi < 0) FatalErrorInFunction << "no patch " << patch << exit(FatalError);
    const polyPatch& pp = mesh.boundaryMesh()[pi]; const pointField& pts = mesh.points(); const label nF = pp.size();
    std::vector<double> Sf(3*nF), nhat(3*nF), Cf(3*nF); double Asum = 0;
    for (label k = 0; k < nF; ++k)
    {
        const face& f = pp[k]; const label n = f.size(); double c[3] = {0, 0, 0};
        for (label i = 0; i < n; ++i) for (int d = 0; d < 3; ++d) c[d] += pts[f[i]][d];
        for (int d = 0; d < 3; ++d) { c[d] /= double(n); Cf[3*k + d] = c[d]; }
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
    // v1.2: a ROTATING window.  rotA[st] is the angle by which the case patch must be turned about the motion axis to
    // stand where the window stood at knot st; empty for a store at the case's own geometry.
    bool rotating = false; double rax[3] = {0, 0, 1}; std::map<long, double> rotA;
    {
        Frame P; P.read(store/"points", 3); const std::vector<double> pc = P.values(); double dm = 0;
        if (label(P.count) != nF) FatalErrorInFunction << "points has " << P.count << " entries, patch " << nF << exit(FatalError);
        // v1.2: the store's points are the face centres of the source mesh (area-weighted centroids), so they are
        // compared with the centroids of the case patch.  The point average used before differs from the centroid on a
        // non-uniform face by a fraction of the face size (8.8e-5 m on the runner-channel window of francis99BEP): the order
        // check failed there although the order was right.
        const vectorField fc(pp.faceCentres());
        std::vector<double> Cc(3*nF); for (label k = 0; k < nF; ++k) for (int d = 0; d < 3; ++d) Cc[3*k + d] = fc[k][d];
        for (size_t i = 0; i < pc.size(); ++i) dm = std::max(dm, std::fabs(pc[i] - Cc[i]));
        Info<< "resimCodec3p: " << nF << " faces, max |data point - face centre| " << dm << endl;
        if (dm > 1e-9)
        {
            // The store of a ROTATING / co-rotating window has its points at the angle of the extraction, the case mesh at
            // another one.  The order is checked with quantities that a rigid motion leaves unchanged: the distance of every
            // face centre from the mean centre and from the next face centre.
            double mp[3] = {0, 0, 0}, mc[3] = {0, 0, 0}, sc = 0, dr = 0;
            for (label k = 0; k < nF; ++k) for (int d = 0; d < 3; ++d) { mp[d] += pc[3*k + d]/double(nF); mc[d] += Cc[3*k + d]/double(nF); }
            auto dist = [](const double* a, const double* b) { return std::sqrt((a[0]-b[0])*(a[0]-b[0]) + (a[1]-b[1])*(a[1]-b[1]) + (a[2]-b[2])*(a[2]-b[2])); };
            for (label k = 0; k < nF; ++k)
            {
                const double rp = dist(&pc[3*k], mp), rc = dist(&Cc[3*k], mc); sc = std::max(sc, rc);
                dr = std::max(dr, std::fabs(rp - rc));
                const label k1 = (k + 1) % nF;
                dr = std::max(dr, std::fabs(dist(&pc[3*k], &pc[3*k1]) - dist(&Cc[3*k], &Cc[3*k1])));
            }
            Info<< "resimCodec3p: the store's points are not at the case's geometry (a moving window): rigid-motion check of the order, max difference "
                << dr << " (window size " << sc << ")" << endl;
            orderOk = (dr <= 1e-7*std::max(sc, 1e-30));
            fluxCorr = false;
            if (!orderOk)
            {
                // e.g. a window mesh rebuilt from the source by resimInit: the replay finds the faces by position.
                // The coding itself needs no geometry; only the net-flux correction does.
                Info<< "resimCodec3p: the tables are not in the order of the patch faces: coded as stored, without the net-flux correction" << endl;
            }
            else
            {
                // The net-flux correction needs the face normals at the angle of every frame.  A store written with
                // frameAngles true gives them: frameRotating (axis, origin, the angle of the store's points) and frameAngles
                // (the angle of every frame).  The angle between the store's points and the case patch is fitted and must
                // turn the one onto the other.  In a co-rotating case (constant/corotFrameProperties) the vector tables are
                // already in the basis of the case mesh: the case patch is used as it is.
                const fileName base = store.path();
                if (isFile(runTime.path()/"constant"/"corotFrameProperties"))
                {
                    Info<< "resimCodec3p: a co-rotating case (constant/corotFrameProperties): the tables are in the basis of the case mesh; the net-flux correction (only with -fluxCorrection) uses the case patch" << endl;
                }
                else if (isFile(base/"frameRotating") && isFile(base/"frameAngles"))
                {
                    IFstream fis(base/"frameRotating"); const dictionary frd(fis); const dictionary& mo = frd.subDict("motion");
                    const vector ax0 = mo.get<vector>("axis"), org = mo.get<vector>("origin"); const vector ax = ax0/mag(ax0);
                    const double thSel = frd.get<scalar>("theta0");
                    for (int d = 0; d < 3; ++d) rax[d] = ax[d];
                    double sS = 0, sC = 0;
                    for (label k = 0; k < nF; ++k)
                    {
                        vector a(pc[3*k] - org.x(), pc[3*k + 1] - org.y(), pc[3*k + 2] - org.z()), b(Cc[3*k] - org.x(), Cc[3*k + 1] - org.y(), Cc[3*k + 2] - org.z());
                        a -= ax*(ax & a); b -= ax*(ax & b); sS += ax & (a ^ b); sC += a & b;
                    }
                    const double phi0 = std::atan2(sS, sC), c0 = std::cos(phi0), s0 = std::sin(phi0); double res = 0;
                    for (label k = 0; k < nF; ++k)
                    {
                        const vector a(pc[3*k] - org.x(), pc[3*k + 1] - org.y(), pc[3*k + 2] - org.z()), b(Cc[3*k] - org.x(), Cc[3*k + 1] - org.y(), Cc[3*k + 2] - org.z());
                        const vector ra = a*c0 + (ax ^ a)*s0 + ax*(ax & a)*(1 - c0); res = std::max(res, double(mag(ra - b)));
                    }
                    // the angle of every knot
                    std::vector<std::pair<double, double>> fa;
                    { std::ifstream is((base/"frameAngles").c_str()); std::string line;
                      while (std::getline(is, line)) { if (line.empty() || line[0] == '#') continue; std::istringstream ls(line); double t = 0, th = 0; if (ls >> t >> th) fa.push_back({t, th}); } }
                    auto thetaAt = [&](const double t, double& th) { for (const auto& q : fa) if (std::fabs(q.first - t) <= 1e-9*std::max(1.0, std::fabs(t))) { th = q.second; return true; } return false; };
                    bool all = true;
                    for (const auto& kv : kn) { scalar tv = 0; double th = 0; if (readScalar(kv.second, tv) && thetaAt(tv, th)) rotA[kv.first] = th - thSel - phi0; else all = false; }
                    Info<< "resimCodec3p: a rotating window (frameRotating, frameAngles): the case patch is the store's points turned by " << phi0
                        << " rad about the motion axis (max residual " << res << "); frame angles for " << label(rotA.size()) << " of " << label(kn.size()) << " knots" << endl;
                    if (res <= 1e-7*std::max(sc, 1e-30) && all) rotating = true;   // the correction itself only with -fluxCorrection
                    else
                    {
                        rotA.clear();
                        Info<< "resimCodec3p: the rotation does not turn the store's points onto the case patch, or a knot has no frame angle: without the net-flux correction" << endl;
                    }
                }
                else Info<< "resimCodec3p: no frameRotating / frameAngles beside the store (resimExtract frameAngles true): the face normals of the frames are not known, without the net-flux correction" << endl;
            }
        }
        if (args.found("fluxCorrection"))
        {
            if (!orderOk) FatalErrorInFunction << "data order is not the patch order: -fluxCorrection is not possible" << exit(FatalError);
            fluxCorr = true;
        }
        if (args.found("noFluxCorrection")) fluxCorr = false;
    }
    // a vector turned by the angle a about the motion axis
    auto turn = [&](const double* v, const double a, double* o)
    {
        const double c = std::cos(a), s = std::sin(a), nv = rax[0]*v[0] + rax[1]*v[1] + rax[2]*v[2];
        const double x[3] = { rax[1]*v[2] - rax[2]*v[1], rax[2]*v[0] - rax[0]*v[2], rax[0]*v[1] - rax[1]*v[0] };
        for (int d = 0; d < 3; ++d) o[d] = v[d]*c + x[d]*s + rax[d]*nv*(1 - c);
    };
    // S_f and the unit normals at knot st (the case patch itself on a fixed window)
    auto geomAt = [&](const long st, std::vector<double>& S, std::vector<double>& N)
    {
        S = Sf; N = nhat; if (!rotating) return;
        const double a = rotA.at(st);
        for (label k = 0; k < nF; ++k) { turn(&Sf[3*k], a, &S[3*k]); turn(&nhat[3*k], a, &N[3*k]); }
    };
    double worstNet = 0;
    auto netflux = [&](const std::vector<double>& U, const std::vector<double>& S) { double q = 0; for (label k = 0; k < nF; ++k) for (int d = 0; d < 3; ++d) q += U[3*k + d]*S[3*k + d]; return q; };

    const std::vector<int> none;
    if (enc)
    {
        std::map<long, std::vector<double>> KU, KP;           // decoded nodes (before the flux fix)
        std::vector<double> gp(nF, 0.0); double bitsModel = 0, bytes = 0;
        // nodes first
        for (const auto& kv : kn) if (kv.first % node == 0)
        {
            Frame fu, fp; fu.read(store/kv.second/"U", 3); fp.read(store/kv.second/"p", 1);
            std::vector<double> xh; qMax(fu.values(), mNode, none, xh); KU[kv.first] = xh; qMax(fp.values(), mNode, none, xh); KP[kv.first] = xh;
        }
        for (const auto& kv : kn)
        {
            const long st = kv.first; const bool isNode = (st % node == 0);
            Frame fu, fp, fg, fq; fu.read(store/kv.second/"U", 3); fp.read(store/kv.second/"p", 1); fg.read(store/kv.second/"gradU", 3); fq.read(store/kv.second/"gradp", 1);
            const std::vector<double> U = fu.values(), p = fp.values(), gU = fg.values(), gP = fq.values();
            for (label k = 0; k < nF; ++k) gp[k] += gP[k];
            ByteWriter w; w.b.append("RSC3P01\n"); w.svarint(st); w.u8(isNode);
            std::vector<double> xh, Pu, Pp, r(U.size());
            if (isNode) { putCoded(w, qMax(U, mNode, none, xh), none, bitsModel); putCoded(w, qMax(p, mNode, none, xh), none, bitsModel); }
            else
            {
                crPredict(KU, node, lastStep, st, Pu); crPredict(KP, node, lastStep, st, Pp);
                for (size_t i = 0; i < U.size(); ++i) r[i] = U[i] - Pu[i];
                putCoded(w, qMax(r, mr, none, xh), none, bitsModel);
                std::vector<double> rp(p.size()); for (size_t i = 0; i < p.size(); ++i) rp[i] = p[i] - Pp[i];
                putCoded(w, qMax(rp, mr, none, xh), none, bitsModel);
            }
            putCoded(w, qSign(gU, xh), none, bitsModel);
            if (rotating)
            {
                std::vector<double> Sk, Nk; geomAt(st, Sk, Nk); const double q = netflux(U, Sk); double g = 0;
                for (label k = 0; k < nF; ++k) g += std::fabs(U[3*k]*Sk[3*k] + U[3*k + 1]*Sk[3*k + 1] + U[3*k + 2]*Sk[3*k + 2]);
                worstNet = std::max(worstNet, std::fabs(q)/std::max(g, 1e-300));
                w.f64(q);
            }
            else w.f64(netflux(U, Sf));
            bitsModel += 64;
            writeFile(store/kv.second/"R3P", w.b); bytes += w.b.size();
        }
        // the v1.1 meta when nothing differs from v1.1 (6 node bits, flux correction on): a fixed window gives the same bytes
        ByteWriter m; if (mNode == 6 && fluxCorr) m.b.append("RSC3PM1\n"); else { m.b.append("RSC3PM2\n"); m.varint(mNode); m.u8(fluxCorr); }
        Info<< "resimCodec3p: node bits " << mNode << ", remainder bits " << mr << ", net-flux correction " << (fluxCorr ? "on" : "off") << endl;
        if (rotating) Info<< "resimCodec3p: rotating window, the stored net flux of a knot is at most " << worstNet << " of the flux exchanged through the faces (a wrong frame angle would show here)" << endl;
        m.varint(knot); m.varint(node); m.varint(mr); m.varint(lastStep); m.f64(dt); m.varint(nF);
        for (label k = 0; k < nF; ++k) m.f64(gp[k]/double(kn.size()));
        writeFile(store/"R3P.meta", m.b); bytes += m.b.size(); bitsModel += 64.0*nF;
        Info<< "resimCodec3p: encoded " << kn.size() << " knots: " << bytes/1e6 << " MB written (rANS), model accounting " << bitsModel/8e6 << " MB" << endl;
    }
    else
    {
        if (!args.found("out")) FatalErrorInFunction << "-decode needs -out" << exit(FatalError);
        const fileName out = args.get<fileName>("out"); mkDir(out);
        const std::string metaBytes = readFile(store/"R3P.meta"); ByteReader mr_(metaBytes); std::string mg; for (int i = 0; i < 8; ++i) mg.push_back(char(mr_.u8()));
        if (mg != "RSC3PM1\n" && mg != "RSC3PM2\n") FatalErrorInFunction << "bad R3P.meta" << exit(FatalError);
        if (mg == "RSC3PM2\n") { mNode = int(mr_.varint()); fluxCorr = mr_.u8(); } else { mNode = 6; fluxCorr = true; }
        if (fluxCorr && !orderOk) FatalErrorInFunction << "R3P.meta asks for the net-flux correction, but the tables are not in the order of the patch faces" << exit(FatalError);
        Info<< "resimCodec3p: node bits " << mNode << ", net-flux correction " << (fluxCorr ? "on" : "off") << " (from R3P.meta)" << endl;
        const long mk = mr_.varint(), mn = mr_.varint(); const int mrr = int(mr_.varint()); const long ls = mr_.varint(); mr_.f64(); const label nFm = mr_.varint();
        if (mk != knot || mn != node || ls != lastStep || nFm != nF) FatalErrorInFunction << "meta does not match the store / options" << exit(FatalError);
        std::vector<double> gpm(nF); for (label k = 0; k < nF; ++k) gpm[k] = mr_.f64();
        label nPass = 0;
        struct Dec { std::vector<double> U, p, g; double qT; };
        std::map<long, Dec> D; std::map<long, std::vector<double>> KU, KP;
        auto readKnot = [&](long st, bool wantNode)
        {
            const std::string b = readFile(store/kn.at(st)/"R3P"); ByteReader r(b); std::string mg2; for (int i = 0; i < 8; ++i) mg2.push_back(char(r.u8()));
            if (mg2 != "RSC3P01\n" || r.svarint() != st) FatalErrorInFunction << "bad R3P at step " << st << exit(FatalError);
            const bool isNode = r.u8(); if (isNode != wantNode) FatalErrorInFunction << "node flag mismatch at step " << st << exit(FatalError);
            Dec d; const Coded cu = getCoded(r, 3*nF, none), cp = getCoded(r, nF, none);
            if (isNode) { dqMax(cu, mNode, none, d.U); dqMax(cp, mNode, none, d.p); }
            else
            {
                std::vector<double> Pu, Pp, ru, rp; crPredict(KU, node, lastStep, st, Pu); crPredict(KP, node, lastStep, st, Pp);
                dqMax(cu, mrr, none, ru); dqMax(cp, mrr, none, rp); d.U.resize(ru.size()); d.p.resize(rp.size());
                for (size_t i = 0; i < ru.size(); ++i) d.U[i] = Pu[i] + ru[i];
                for (size_t i = 0; i < rp.size(); ++i) d.p[i] = Pp[i] + rp[i];
            }
            dqSign(getCoded(r, 3*nF, none), d.g); d.qT = r.f64(); return d;
        };
        for (const auto& kv : kn) if (kv.first % node == 0) { D[kv.first] = readKnot(kv.first, true); KU[kv.first] = D[kv.first].U; KP[kv.first] = D[kv.first].p; }
        for (const auto& kv : kn) if (kv.first % node) D[kv.first] = readKnot(kv.first, false);
        for (auto& kv : D)
        {
            Dec& d = kv.second; double c = 0.0;
            if (fluxCorr && rotating)
            {
                std::vector<double> Sk, Nk; geomAt(kv.first, Sk, Nk); c = (d.qT - netflux(d.U, Sk))/Asum;
                for (size_t i = 0; i < d.U.size(); ++i) d.U[i] = d.U[i] + c*Nk[i];
            }
            else if (fluxCorr) { c = (d.qT - netflux(d.U, Sf))/Asum; for (size_t i = 0; i < d.U.size(); ++i) d.U[i] = d.U[i] + c*nhat[i]; }
            worstNet = std::max(worstNet, std::fabs(c));
            const word& tn = kn.at(kv.first); mkDir(out/tn);
            Frame t; t.read(store/tn/"U", 3); t.write(out/tn/"U", d.U);
            t.read(store/tn/"p", 1); t.write(out/tn/"p", d.p);
            t.read(store/tn/"gradU", 3); t.write(out/tn/"gradU", d.g);
            t.read(store/tn/"gradp", 1); t.write(out/tn/"gradp", gpm);
            // v1.2: tables this codec does not code (neighbour tables, optional tables) go into the decoded
            // store unchanged, so that nothing of the store is lost in silence
            for (const fileName& f : readDir(store/tn, fileName::FILE))
            {
                const word n(f.name());
                if (n == "U" || n == "p" || n == "gradU" || n == "gradp" || n == "R3P" || n == "R3N" || n == "R2A") continue;
                Foam::cp(store/tn/f, out/tn/f); ++nPass;
            }
        }
        Info<< "resimCodec3p: decoded " << D.size() << " knots into " << out << endl;
        if (fluxCorr) Info<< "resimCodec3p: net-flux correction applied" << (rotating ? " with the face normals at the angle of every frame" : "") << ", largest shift along the normals " << worstNet << " m/s" << endl;
        if (nPass) Info<< "resimCodec3p: " << nPass << " files of tables that the codec does not code were copied unchanged" << endl;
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
            << "resimCodec3p: " << e.what() << exit(FatalError);
    }
    return 1;
}
