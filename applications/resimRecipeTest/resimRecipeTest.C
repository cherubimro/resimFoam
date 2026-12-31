/*---------------------------------------------------------------------------*\
  resimFoam: resimRecipeTest -- test of the spatial recipe of a refined /
  coarsened window (resimWindowRecipe: the 'surface' recipe and the 'box'
  recipe of spatialInterpolation2D in flat form).  GPL v3 or later.

  Run in a window case (after resimInit [-refineLevel N | -coarsenLevel N]
  -mode3BC): reads the store's oldInternalFaces/points (+ nbrDistance) and the
  window patch, builds the recipe and reports, with all digits:

    1. a constant and a linear field (scalar and vector) carried from the
       source faces to the window faces: the largest error, and the errors
       binned by the distance of the window face from the edges of its box
       face (in source face spacings);
    2. the internal-face value of a linear field, (1 - f) L(C_P) + f sum_j
       w_j L(N_j), N_j = source face centre + dN_j n, f = dP/(dP + dN), for
       dN copied from the parent face, dN interpolated by the recipe and dN
       rescaled by the mesh ratio, against L at the window face centre.

  -method auto|box|surface: the recipe's method (resimWindowRecipe; default
  auto, as the replays).

  -synthetic: no case data; rims made in memory -- an axis-aligned box, the
  same box rotated (uniform and graded), a ring (hollow cylinder: two curved
  walls, two flat lids) and the staircase rim of the cubes inside a sphere --
  each with its 2 x refinement (every quadrilateral cut in four through its
  edge midpoints, as resimInit -refineLevel does).  For both directions
  (source coarse -> window fine, source fine -> window coarse) and both
  methods: the constant, the linear field, the weights, the build time.
  -bigN <n>: in addition the timing on a box of n^3 cells (6 n^2 faces).
  -timeOld: time the box method on the -bigN box too (slow for large n).

  2026-11-18: -synthetic also runs, per shape and direction,
    surface2   the surface method with the second layer (the centres of the
               outside cells, here face centre + half a face size along the
               normal): the rows of the face centres and the rows of the
               neighbour points, the linear field at both, the weights and the
               largest sum of |weights| of a row;
    limiter    a positive field with a jump (1e-6 below, 1 above a plane)
               through the rows, plain and with the limiter: the smallest
               value and the number of values that are not positive;
    rotation   (ring and staircase) the window faces turned by the angle a
               rotatingMotion with the Francis omega table gives between two
               times: the rows without and with the rotation of the store's
               points (faces far from every source face, the linear field).
  In a case: the store's nbrPoints / pointsTime and the case's dynamicMeshDict
  are used as in the replay (rotationFromCase, two layers).
\*---------------------------------------------------------------------------*/

#include "fvCFD.H"
#include "argList.H"
#include "Time.H"
#include "fvMesh.H"
#include "resimWindowRecipe.H"
#include "StringStream.H"
#include "primitiveEntry.H"
#include "Function1.H"
#include <fstream>
#include <sstream>
#include <cstring>
#include <cstdio>
#include <algorithm>
#include <chrono>
#include "mathematicalConstants.H"
#include "tensor.H"

using namespace Foam;

// ---------------------------------------------------------------- synthetic rims
struct rim { std::vector<vector> C, S; };       // face centres, area vectors

// centre and area vector of a quadrilateral (the triangle fan about the vertex average, as an OpenFOAM face)
static void quadGeom(const vector p[4], vector& C, vector& S)
{
    const vector c0 = 0.25*(p[0] + p[1] + p[2] + p[3]);
    vector sumN(Zero), sumAc(Zero); scalar sumA = 0;
    for (int i = 0; i < 4; ++i)
    {
        const vector& a = p[i]; const vector& b = p[(i + 1) % 4];
        const vector n = 0.5*((b - a) ^ (c0 - a));
        const scalar A = mag(n);
        sumN += n; sumA += A; sumAc += A*(a + b + c0)/3.0;
    }
    C = (sumA > VSMALL) ? vector(sumAc/sumA) : c0; S = sumN;
}

// a quadrilateral into the coarse rim, its four children into the fine rim
static void addQuad(rim& co, rim& fi, const vector p[4])
{
    vector C, S; quadGeom(p, C, S); co.C.push_back(C); co.S.push_back(S);
    const vector c0 = 0.25*(p[0] + p[1] + p[2] + p[3]);
    const vector m01 = 0.5*(p[0] + p[1]), m12 = 0.5*(p[1] + p[2]), m23 = 0.5*(p[2] + p[3]), m30 = 0.5*(p[3] + p[0]);
    const vector q[4][4] = {{p[0], m01, c0, m30}, {m01, p[1], m12, c0}, {c0, m12, p[2], m23}, {m30, c0, m23, p[3]}};
    for (int k = 0; k < 4; ++k) { quadGeom(q[k], C, S); fi.C.push_back(C); fi.S.push_back(S); }
}

// a structured patch of nu x nv quadrilaterals of the surface P(u, v), u, v in [0, 1]; normal along dP/du x dP/dv
// (flip: the opposite)
template<class Surf>
static void addPatch(rim& co, rim& fi, label nu, label nv, const Surf& P, bool flip)
{
    for (label i = 0; i < nu; ++i)
    {
        for (label j = 0; j < nv; ++j)
        {
            const scalar u0 = scalar(i)/nu, u1 = scalar(i + 1)/nu, v0 = scalar(j)/nv, v1 = scalar(j + 1)/nv;
            vector p[4] = {P(u0, v0), P(u1, v0), P(u1, v1), P(u0, v1)};
            if (flip) { const vector t = p[1]; p[1] = p[3]; p[3] = t; }
            addQuad(co, fi, p);
        }
    }
}

// a box of nx x ny x nz cells, sides L, turned by the tensor Rm about the origin and shifted; grade > 0: the
// vertices crowd towards the low end of every direction (ratio exp(grade) between the last and the first cell)
static void makeBox(rim& co, rim& fi, label nx, label ny, label nz, const vector& L, const tensor& Rm, const vector& shift, scalar grade)
{
    auto g = [=](scalar u) { return (grade > 0) ? (Foam::exp(grade*u) - 1)/(Foam::exp(grade) - 1) : u; };
    auto X = [&](scalar a, scalar b, scalar c) { return vector(shift + (Rm & vector(L.x()*g(a), L.y()*g(b), L.z()*g(c)))); };
    addPatch(co, fi, ny, nz, [&](scalar u, scalar v) { return X(0, u, v); }, true);
    addPatch(co, fi, ny, nz, [&](scalar u, scalar v) { return X(1, u, v); }, false);
    addPatch(co, fi, nx, nz, [&](scalar u, scalar v) { return X(u, 0, v); }, false);
    addPatch(co, fi, nx, nz, [&](scalar u, scalar v) { return X(u, 1, v); }, true);
    addPatch(co, fi, nx, ny, [&](scalar u, scalar v) { return X(u, v, 0); }, true);
    addPatch(co, fi, nx, ny, [&](scalar u, scalar v) { return X(u, v, 1); }, false);
}

// a ring (hollow cylinder) about z: radii r0 < r1, z0 < z1
static void makeRing(rim& co, rim& fi, scalar r0, scalar r1, scalar z0, scalar z1, label nt, label nr, label nz)
{
    const scalar tp = constant::mathematical::twoPi;
    addPatch(co, fi, nt, nz, [&](scalar u, scalar v) { return vector(r1*Foam::cos(tp*u), r1*Foam::sin(tp*u), z0 + v*(z1 - z0)); }, false);
    addPatch(co, fi, nt, nz, [&](scalar u, scalar v) { return vector(r0*Foam::cos(tp*u), r0*Foam::sin(tp*u), z0 + v*(z1 - z0)); }, true);
    addPatch(co, fi, nt, nr, [&](scalar u, scalar v) { const scalar r = r0 + v*(r1 - r0); return vector(r*Foam::cos(tp*u), r*Foam::sin(tp*u), z1); }, true);
    addPatch(co, fi, nt, nr, [&](scalar u, scalar v) { const scalar r = r0 + v*(r1 - r0); return vector(r*Foam::cos(tp*u), r*Foam::sin(tp*u), z0); }, false);
}

// the staircase rim of the cubes (side h, n per direction) whose centres lie inside a sphere
static void makeStair(rim& co, rim& fi, label n, scalar h, const vector& c, scalar rad)
{
    auto inside = [&](label i, label j, label k)
    {
        if (i < 0 || j < 0 || k < 0 || i >= n || j >= n || k >= n) return false;
        return mag(vector((i + 0.5)*h, (j + 0.5)*h, (k + 0.5)*h) - c) <= rad;
    };
    for (label i = 0; i < n; ++i) for (label j = 0; j < n; ++j) for (label k = 0; k < n; ++k)
    {
        if (!inside(i, j, k)) continue;
        const vector cc((i + 0.5)*h, (j + 0.5)*h, (k + 0.5)*h);
        for (int a = 0; a < 3; ++a) for (int sg = -1; sg <= 1; sg += 2)
        {
            label o[3] = {i, j, k}; o[a] += sg;
            if (inside(o[0], o[1], o[2])) continue;
            vector ea(Zero), eb(Zero), ec(Zero); ea[a] = 1; eb[(a + 1) % 3] = 1; ec[(a + 2) % 3] = 1;
            const vector fc = cc + 0.5*h*sg*ea;
            vector p[4] = {fc + 0.5*h*(-eb - ec), fc + 0.5*h*(eb - ec), fc + 0.5*h*(eb + ec), fc + 0.5*h*(-eb + ec)};
            if (sg < 0) { const vector t = p[1]; p[1] = p[3]; p[3] = t; }
            addQuad(co, fi, p);
        }
    }
}

static vectorField toField(const std::vector<vector>& v) { vectorField f(label(v.size())); forAll(f, i) f[i] = v[i]; return f; }

// the constant and the linear field through rows (indices, weights) given per window face
struct rowStat { scalar eConst = 0, eLin = 0, wsMin = GREAT, wsMax = -GREAT, wMin = GREAT; label nBad = 0, nEmpty = 0, maxRow = 0; };

template<class Rows, class Weights>
static rowStat rowErrors(const Rows& si, const Weights& sw, const vectorField& src, const vectorField& tgt)
{
    const scalar c0 = 1.2345678901234567; const vector g(0.7, -1.3, 2.1);
    rowStat r;
    forAll(tgt, i)
    {
        if (si[i].size() == 0) { ++r.nEmpty; ++r.nBad; continue; }
        scalar a = 0, b = 0, ws = 0;
        forAll(si[i], j) { a += sw[i][j]*c0; b += sw[i][j]*(0.5 + (g & src[si[i][j]])); ws += sw[i][j]; r.wMin = min(r.wMin, sw[i][j]); }
        const scalar el = mag(b - (0.5 + (g & tgt[i])));
        r.eConst = max(r.eConst, mag(a - c0)); r.eLin = max(r.eLin, el);
        if (el > 1e-12) ++r.nBad;
        r.wsMin = min(r.wsMin, ws); r.wsMax = max(r.wsMax, ws); r.maxRow = max(r.maxRow, label(si[i].size()));
    }
    return r;
}

static void printStat(const char* shape, const char* dir, const char* method, label nS, label nT, const rowStat& r, scalar secs)
{
    std::printf("SYN %-14s %-7s %-7s src %7ld tgt %7ld | const max %.17g | linear max %.17g, faces above 1e-12: %ld of %ld (exact on %.2f %%)"
        " | weight sum [%.17g, %.17g] min weight %.6g max row %ld empty %ld | build %.4f s\n",
        shape, dir, method, long(nS), long(nT), r.eConst, r.eLin, long(r.nBad), long(nT), 100.0*scalar(nT - r.nBad)/scalar(max(nT, label(1))),
        r.wsMin, r.wsMax, r.wMin, long(r.maxRow), long(r.nEmpty), secs);
    std::fflush(stdout);
}

// flat rows (rowStart, idx, w) over sample positions pos against the target points: the linear field, the weights
struct flatStat { scalar eLin = 0, wMin = GREAT, wMax = -GREAT, wAbs = 0, wsMin = GREAT, wsMax = -GREAT; label nBad = 0; };
static flatStat flatErrors
(
    const std::vector<int>& rs, const std::vector<int>& ix, const std::vector<double>& ww,
    const vectorField& pos, const vectorField& target
)
{
    const vector g(0.7, -1.3, 2.1);
    flatStat r;
    forAll(target, i)
    {
        scalar b = 0, ws = 0, wa = 0;
        for (int j = rs[i]; j < rs[i + 1]; ++j)
        {
            b += ww[j]*(0.5 + (g & pos[ix[j]])); ws += ww[j]; wa += mag(ww[j]);
            r.wMin = min(r.wMin, ww[j]); r.wMax = max(r.wMax, ww[j]);
        }
        const scalar el = mag(b - (0.5 + (g & target[i])));
        r.eLin = max(r.eLin, el); if (el > 1e-12) ++r.nBad;
        r.wAbs = max(r.wAbs, wa); r.wsMin = min(r.wsMin, ws); r.wsMax = max(r.wsMax, ws);
    }
    return r;
}

// the centres of the outside cells of a rim made in memory: face centre + half a face size along the normal
static vectorField nbrOf(const rim& s)
{
    vectorField n(label(s.C.size()));
    forAll(n, i) { const scalar a = mag(s.S[i]); n[i] = s.C[i] + 0.5*Foam::sqrt(a)*s.S[i]/max(a, VSMALL); }
    return n;
}

// the surface method with the second layer; the limiter on a positive field with a jump
static void runTwoLayer(const char* shape, const char* dir, const rim& s, const rim& t)
{
    const vectorField src(toField(s.C)), tgt(toField(t.C)), tSf(toField(t.S)), nbr(nbrOf(s));
    resimWindowRecipe R;
    R.buildSurface(src, tgt, tSf, &nbr);
    const label nS = src.size(), nT = tgt.size();
    // sample positions of the combined array, the neighbour points of the window faces
    vectorField pos(R.twoLayer ? 2*nS : nS);
    forAll(src, j) { pos[j] = src[j]; if (R.twoLayer) pos[nS + j] = nbr[j]; }
    vectorField tgtN(nT);
    forAll(tgt, i)
    {
        const vector n(tSf[i]/max(mag(tSf[i]), VSMALL));
        const label jp = R.parent[i];
        tgtN[i] = tgt[i] + (n & (nbr[jp] - src[jp]))*n;
    }
    const flatStat f = flatErrors(R.rowStart, R.idx, R.w, pos, tgt);
    std::printf("SYN %-14s %-7s surface2 face-centre rows: two layers %s, %ld faces over both layers (%ld without three directions) | linear max %.17g,"
        " exact on %.2f %% | weights [%.6g, %.6g], largest sum of |w| %.6g, weight sum [%.17g, %.17g] | build %.4f s\n",
        shape, dir, R.twoLayer ? "yes" : "no (not needed)", long(R.nCloud), long(R.nCloudBad), f.eLin,
        100.0*scalar(nT - f.nBad)/scalar(max(nT, label(1))), f.wMin, f.wMax, f.wAbs, f.wsMin, f.wsMax, R.buildSeconds);
    flatStat fn;
    if (R.twoLayer) fn = flatErrors(R.rowStartN, R.idxN, R.wN, pos, tgtN);
    else
    {
        // one layer: the same rows on the neighbour table (positions: the outside cell centres)
        fn = flatErrors(R.rowStart, R.idx, R.w, nbr, tgtN);
    }
    std::printf("SYN %-14s %-7s surface2 neighbour-point rows: linear max %.17g, exact on %.2f %% | weights [%.6g, %.6g], largest sum of |w| %.6g,"
        " weight sum [%.17g, %.17g]\n", shape, dir, fn.eLin, 100.0*scalar(nT - fn.nBad)/scalar(max(nT, label(1))),
        fn.wMin, fn.wMax, fn.wAbs, fn.wsMin, fn.wsMax);
    // ---- the limiter: a positive field, 1e-6 below a plane through the middle of the rim and 1 above it
    {
        const vector g(0.7, -1.3, 2.1);
        scalar gm = 0; forAll(src, j) gm += (g & src[j]); gm /= nS;
        auto P = [&](const point& x) { return ((g & x) > gm) ? 1.0 : 1e-6; };
        const size_t nI = size_t(R.nIndexed());
        std::vector<double> val(nI), raw(nT), lim(nT);
        for (size_t j = 0; j < nI; ++j) val[j] = P(pos[label(j)]);
        const auto& rs = R.twoLayer ? R.rowStartN : R.rowStart; const auto& ix = R.twoLayer ? R.idxN : R.idx;
        const auto& ww = R.twoLayer ? R.wN : R.w;
        if (!R.twoLayer) for (label j = 0; j < nS; ++j) val[j] = P(nbr[j]);
        resimWindowRecipe::applyRows(rs, ix, ww, nT, val.data(), raw.data(), 1, false);
        resimWindowRecipe::applyRows(rs, ix, ww, nT, val.data(), lim.data(), 1, true);
        scalar rmin = GREAT, rmax = -GREAT, lmin = GREAT, lmax = -GREAT; label nNeg = 0, nBelow = 0, nAbove = 0, nCh = 0;
        for (label i = 0; i < nT; ++i)
        {
            rmin = min(rmin, raw[i]); rmax = max(rmax, raw[i]); lmin = min(lmin, lim[i]); lmax = max(lmax, lim[i]);
            if (raw[i] <= 0) ++nNeg;
            if (raw[i] < 1e-6*(1 - 1e-9)) ++nBelow;
            if (raw[i] > 1 + 1e-9) ++nAbove;
            if (mag(raw[i] - lim[i]) > 1e-12) ++nCh;
        }
        std::printf("SYN %-14s %-7s limiter  field 1e-6 | 1 through the neighbour-point rows: plain [%.6g, %.6g], %ld values not positive,"
            " %ld below the smallest source value, %ld above the largest; limited [%.6g, %.6g], %ld of %ld values corrected\n",
            shape, dir, rmin, rmax, long(nNeg), long(nBelow), long(nAbove), lmin, lmax, long(nCh), long(nT));
    }
    std::fflush(stdout);
}

// a rotating window: the store's points at the angle of time tP, the window faces at the angle of time tNow (the
// rotatingMotion of the Francis runner: the omega table); the rows without and with the rotation of the store's points
static void runRotation(const char* shape, const rim& s, const rim& t, const Time& runTime)
{
    IStringStream cis
    (
        "origin (0.01 -0.02 0.005); axis (0 0 1);"
        " omega table ((0 -34.8287433552) (0.39 -34.8287433552) (0.89 -42.5371645296) (100 -42.5371645296));"
    );
    const dictionary coeffs(cis);
    const scalar tP = 0.44, tNow = 0.4525;
    autoPtr<Function1<scalar>> om(Function1<scalar>::New("omega", coeffs, &runTime));
    const scalar angle = om->integrate(tP, tNow);
    const vector axis(coeffs.get<vector>("axis")), origin(coeffs.get<vector>("origin"));
    const vectorField src(toField(s.C)), nbr(nbrOf(s));
    vectorField tgt(toField(t.C)), tSf(toField(t.S));
    resimWindowRecipe::rotatePoints(tgt, angle, axis, origin);
    resimWindowRecipe::rotatePoints(tSf, angle, axis, Zero);
    for (int withRot = 0; withRot < 2; ++withRot)
    {
        resimWindowRecipe R;
        vectorField s2(src), n2(nbr);
        if (withRot) { resimWindowRecipe::rotatePoints(s2, angle, axis, origin); resimWindowRecipe::rotatePoints(n2, angle, axis, origin); }
        R.buildSurface(s2, tgt, tSf, &n2);
        if (!R.active())
        {
            std::printf("SYN %-14s rotation %s: angle %.17g rad: the window faces coincide with the source faces (no rows needed)\n",
                shape, withRot ? "store points rotated " : "store points as written", angle);
            continue;
        }
        vectorField pos(R.twoLayer ? 2*s2.size() : s2.size());
        forAll(s2, j) { pos[j] = s2[j]; if (R.twoLayer) pos[s2.size() + j] = n2[j]; }
        const flatStat f = flatErrors(R.rowStart, R.idx, R.w, pos, tgt);
        std::printf("SYN %-14s rotation %s: angle %.17g rad between t = %g and t = %g (omega table), %ld of %ld window faces farther than"
            " 3 face sizes from every source face | linear max %.17g, exact on %.2f %% | weights [%.6g, %.6g]\n",
            shape, withRot ? "store points rotated " : "store points as written", angle, tP, tNow, long(R.nFar), long(tgt.size()),
            f.eLin, 100.0*scalar(tgt.size() - f.nBad)/scalar(max(tgt.size(), label(1))), f.wMin, f.wMax);
    }
    std::fflush(stdout);
}

// both methods on a pair (source faces, window faces)
static void runPair(const char* shape, const char* dir, const rim& s, const rim& t, bool oldToo)
{
    const vectorField src(toField(s.C)), tgt(toField(t.C)), tSf(toField(t.S));
    runTwoLayer(shape, dir, s, t);
    {
        resimWindowRecipe R;
        R.buildSurface(src, tgt, tSf);
        // rows of the flat form
        labelListList si(tgt.size()); List<scalarList> sw(tgt.size());
        forAll(tgt, i)
        {
            const label n = R.rowStart[i + 1] - R.rowStart[i];
            si[i].setSize(n); sw[i].setSize(n);
            for (label j = 0; j < n; ++j) { si[i][j] = R.idx[R.rowStart[i] + j]; sw[i][j] = R.w[R.rowStart[i] + j]; }
        }
        printStat(shape, dir, "surface", src.size(), tgt.size(), rowErrors(si, sw, src, tgt), R.buildSeconds);
        std::printf("SYN %-14s %-7s surface kinds: on a source face %ld, averaged %ld, fitted %ld (no two directions %ld, off plane %ld, nearest only %ld),"
            " far %ld, weights [%.6g, %.6g], reach %.4g\n", shape, dir, long(R.nExact), long(R.nAveraged), long(R.nFitted), long(R.nReduced),
            long(R.nOffPlane), long(R.nNearest), long(R.nFar), R.wMin, R.wMax, R.tMax);
    }
    if (oldToo)
    {
        boundBox bb(src); bb.grow(1e-4*bb.mag());
        const auto c0 = std::chrono::steady_clock::now();
        const spatialInterpolation2D interp(src, tgt, bb);
        const scalar secs = std::chrono::duration<double>(std::chrono::steady_clock::now() - c0).count();
        printStat(shape, dir, "box", src.size(), tgt.size(), rowErrors(interp.sourceIndices(), interp.weights(), src, tgt), secs);
    }
}

static void synthetic(label bigN, bool timeOld, const Time& runTime)
{
    const tensor I3(1, 0, 0, 0, 1, 0, 0, 0, 1);
    // a rotation: 20 degrees about z, then 35 about y, then 50 about x
    auto rot = [](int ax, scalar deg)
    {
        const scalar a = deg*constant::mathematical::pi/180, c = Foam::cos(a), s = Foam::sin(a);
        if (ax == 0) return tensor(1, 0, 0, 0, c, -s, 0, s, c);
        if (ax == 1) return tensor(c, 0, s, 0, 1, 0, -s, 0, c);
        return tensor(c, -s, 0, s, c, 0, 0, 0, 1);
    };
    const tensor Rm = rot(0, 50) & rot(1, 35) & rot(2, 20);
    const vector L(0.16, 0.16, 0.08);
    {
        rim co, fi; makeBox(co, fi, 24, 24, 12, L, I3, vector(0.06, -0.08, 0.04), 0);
        runPair("box", "refine", co, fi, true); runPair("box", "coarsen", fi, co, true);
    }
    {
        rim co, fi; makeBox(co, fi, 24, 24, 12, L, I3, vector(0.06, -0.08, 0.04), 1.5);
        runPair("box-graded", "refine", co, fi, true); runPair("box-graded", "coarsen", fi, co, true);
    }
    {
        rim co, fi; makeBox(co, fi, 24, 24, 12, L, Rm, vector(0.06, -0.08, 0.04), 0);
        runPair("rotbox", "refine", co, fi, true); runPair("rotbox", "coarsen", fi, co, true);
    }
    {
        rim co, fi; makeBox(co, fi, 24, 24, 12, L, Rm, vector(0.06, -0.08, 0.04), 1.5);
        runPair("rotbox-graded", "refine", co, fi, false); runPair("rotbox-graded", "coarsen", fi, co, false);
    }
    {
        // the size of the Francis vaneless-space window: r 0.315 .. 0.38 m, |z| < 0.03 m
        rim co, fi; makeRing(co, fi, 0.315, 0.38, -0.03, 0.03, 360, 10, 8);
        runPair("ring", "refine", co, fi, false); runPair("ring", "coarsen", fi, co, false);
        runRotation("ring", co, fi, runTime); runRotation("ring-same", co, co, runTime);
    }
    {
        rim co, fi; makeRing(co, fi, 0.315, 0.38, -0.03, 0.03, 60, 4, 4);
        runPair("ring-coarse", "refine", co, fi, false); runPair("ring-coarse", "coarsen", fi, co, false);
    }
    {
        rim co, fi; makeStair(co, fi, 32, 0.01, vector(0.161, 0.158, 0.163), 0.123);
        runPair("staircase", "refine", co, fi, false); runPair("staircase", "coarsen", fi, co, false);
        runRotation("staircase", co, fi, runTime);
    }
    {
        // the staircase of a test window: the cubes of 0.01 m inside a sphere of radius 0.045 m
        rim co, fi; makeStair(co, fi, 16, 0.01, vector(0.08, 0.08, 0.08), 0.045);
        runPair("staircase-small", "refine", co, fi, false); runPair("staircase-small", "coarsen", fi, co, false);
    }
    if (bigN > 0)
    {
        for (label n : {bigN/2, bigN})
        {
            rim co, fi; makeBox(co, fi, n, n, n, vector(1, 1, 1), Rm, Zero, 0);
            char nm[64]; std::snprintf(nm, sizeof(nm), "rotbox-%ld", long(n));
            runPair(nm, "refine", co, fi, false); runPair(nm, "coarsen", fi, co, false);
            if (timeOld)
            {
                rim co2, fi2; makeBox(co2, fi2, n, n, n, vector(1, 1, 1), I3, Zero, 0);
                std::snprintf(nm, sizeof(nm), "box-%ld", long(n));
                runPair(nm, "refine", co2, fi2, true);
            }
        }
    }
    std::printf("RECIPE_SYNTHETIC_DONE\n");
}

static void readDoubles(const fileName& f, std::vector<double>& out, label n, int nc)
{
    std::ifstream is(f.c_str(), std::ios::binary);
    if (!is.good()) FatalErrorInFunction << "cannot read " << f << exit(FatalError);
    std::string d((std::istreambuf_iterator<char>(is)), std::istreambuf_iterator<char>());
    const size_t hdr = d.find('}', d.find("FoamFile")) + 1;
    const bool binary = d.substr(0, hdr).find("binary") != std::string::npos;
    size_t i = hdr;
    while (i < d.size() && !isdigit(static_cast<unsigned char>(d[i]))) ++i;
    size_t j = i;
    while (j < d.size() && isdigit(static_cast<unsigned char>(d[j]))) ++j;
    const label cnt = std::stol(d.substr(i, j - i));
    const size_t k = d.find('(', j) + 1;
    if (cnt != n) FatalErrorInFunction << f << " has " << cnt << " entries, expected " << n << exit(FatalError);
    out.resize(size_t(n)*nc);
    if (binary) std::memcpy(out.data(), d.data() + k, out.size()*sizeof(double));
    else
    {
        std::string body = d.substr(k);
        for (char& c : body) if (c == '(' || c == ')') c = ' ';
        std::istringstream ss(body);
        for (size_t a = 0; a < out.size(); ++a) ss >> out[a];
    }
}

int main(int argc, char *argv[])
{
    argList::addOption("patch", "name", "window rim patch (oldInternalFaces)");
    argList::addOption("dataDir", "dir", "store (constant/boundaryData)");
    argList::addOption("method", "word", "surface (default) | surfaceFaces | box | auto");
    argList::addBoolOption("synthetic", "rims made in memory (no case data)");
    argList::addOption("bigN", "n", "with -synthetic: also time a box of n^3 cells");
    argList::addBoolOption("timeOld", "with -synthetic -bigN: time the box method too");
    #include "setRootCase.H"
    #include "createTime.H"
    if (args.found("synthetic"))
    {
        synthetic(args.getOrDefault<label>("bigN", 0), args.found("timeOld"), runTime);
        return 0;
    }
    #include "createMesh.H"

    const word patchName = args.getOrDefault<word>("patch", "oldInternalFaces");
    const fileName pdir = runTime.path()/args.getOrDefault<fileName>("dataDir", "constant/boundaryData")/patchName;
    const label patchi = mesh.boundaryMesh().findPatchID(patchName);
    if (patchi < 0) FatalErrorInFunction << "no patch " << patchName << exit(FatalError);
    const fvPatch& fp = mesh.boundary()[patchi];
    const vectorField tgt(fp.Cf());
    const vectorField Cn(fp.Cn());
    const vectorField nHat(fp.nf());
    const scalarField dP(1.0/fp.deltaCoeffs());
    const label nT = tgt.size();

    resimWindowRecipe R;
    const vectorField tgtSf(fp.Sf());
    // as the replay: the rotation of the store's points (a rotating window), then the rows (default surface)
    const int rot = R.rotationFromCase(mesh, fp.faceCells(), pdir, Info.stream(), "resimRecipeTest");
    std::printf("RECIPE rotation: %s\n", rot == 1 ? "the store's points turned to the window position" : rot == 0 ? "none (the window does not rotate)" : "the window rotates but the store has no pointsTime");
    R.buildFromStore(pdir, tgt, &tgtSf, args.getOrDefault<word>("method", "surface"));
    R.report(Info.stream(), "resimRecipeTest");
    const label nS = R.nSrc;
    std::printf("RECIPE mode %s  method %s  source faces %ld  window faces %ld  built in %.4f s\n", R.mode.c_str(), R.method.c_str(),
        long(nS), long(nT), R.buildSeconds);
    if (R.method == "surface")
    {
        std::printf("RECIPE surface kinds: on a source face %ld, averaged %ld, fitted %ld (no two directions %ld, off plane %ld, nearest only %ld),"
            " far %ld, weights [%.6g, %.6g], reach %.4g\n", long(R.nExact), long(R.nAveraged), long(R.nFitted), long(R.nReduced),
            long(R.nOffPlane), long(R.nNearest), long(R.nFar), R.wMin, R.wMax, R.tMax);
    }
    if (!R.active())
    {
        std::printf("RECIPE identity: the points coincide (1e-10), no interpolation; the replay takes the path without a recipe\n");
        return 0;
    }
    std::printf("RECIPE entries %zu  max per face %ld  weight sum min %.17g max %.17g  parent within %.17g\n",
        R.idx.size(), long(R.maxRow), R.wSumMin, R.wSumMax, R.parentDistMax);
    const vectorField& src = R.srcPoints;
    if (R.twoLayer)
    {
        // two layers: the rows index [face centres ; outside cell centres]
        vectorField pos(2*nS), tgtN(nT);
        forAll(src, j) { pos[j] = src[j]; pos[nS + j] = R.srcNbrPoints[j]; }
        forAll(tgt, i) { const label jp = R.parent[i]; tgtN[i] = tgt[i] + (nHat[i] & (R.srcNbrPoints[jp] - src[jp]))*nHat[i]; }
        const flatStat f = flatErrors(R.rowStart, R.idx, R.w, pos, tgt);
        const flatStat fn = flatErrors(R.rowStartN, R.idxN, R.wN, pos, tgtN);
        std::printf("TWOLAYER %ld faces over both layers (%ld without three directions)\n", long(R.nCloud), long(R.nCloudBad));
        std::printf("TWOLAYER face-centre rows: linear max %.17g, faces above 1e-12: %ld of %ld | weights [%.6g, %.6g], largest sum of |w| %.6g\n",
            f.eLin, long(f.nBad), long(nT), f.wMin, f.wMax, f.wAbs);
        std::printf("TWOLAYER neighbour-point rows: linear max %.17g, faces above 1e-12: %ld of %ld | weights [%.6g, %.6g], largest sum of |w| %.6g\n",
            fn.eLin, long(fn.nBad), long(nT), fn.wMin, fn.wMax, fn.wAbs);
        std::printf("RECIPE_TEST_DONE\n");
        return 0;
    }

    // box of the source face centres; the distance of a window face from the edges of its box face
    boundBox bb(src);
    const scalar area = 2*(bb.span().x()*bb.span().y() + bb.span().y()*bb.span().z() + bb.span().x()*bb.span().z());
    const scalar hS = Foam::sqrt(area/nS);
    std::printf("RECIPE box (%.9g %.9g %.9g) (%.9g %.9g %.9g)  mean source face spacing %.9g  mean window face spacing %.9g\n",
        bb.min().x(), bb.min().y(), bb.min().z(), bb.max().x(), bb.max().y(), bb.max().z(), hS, Foam::sqrt(area/nT));
    scalarField dEdge(nT);
    forAll(tgt, i)
    {
        scalar d[6] = {mag(tgt[i].x() - bb.min().x()), mag(tgt[i].x() - bb.max().x()), mag(tgt[i].y() - bb.min().y()),
                       mag(tgt[i].y() - bb.max().y()), mag(tgt[i].z() - bb.min().z()), mag(tgt[i].z() - bb.max().z())};
        std::sort(d, d + 6);
        dEdge[i] = d[1]/hS;      // d[0]: its own plane
    }
    const double edges[7] = {0, 0.5, 1, 2, 4, 8, 1e300};
    auto binned = [&](const char* name, const scalarField& err)
    {
        scalar emax = 0; label imax = 0, nBad = 0;
        forAll(err, i) { if (err[i] > emax) { emax = err[i]; imax = i; } if (err[i] > 1e-12) ++nBad; }
        std::printf("%s: max |error| %.17g (face %ld, %.3f spacings from the edge), faces above 1e-12: %ld of %ld\n",
            name, emax, long(imax), dEdge[imax], long(nBad), long(nT));
        for (int b = 0; b < 6; ++b)
        {
            scalar m = 0, s = 0; label n = 0;
            forAll(err, i) if (dEdge[i] >= edges[b] && dEdge[i] < edges[b + 1]) { m = max(m, err[i]); s += err[i]; ++n; }
            std::printf("    edge distance [%g, %s) spacings: %7ld faces, max %.17g, mean %.17g\n", edges[b],
                b == 5 ? "inf" : std::to_string(edges[b + 1]).substr(0, 3).c_str(), long(n), m, n ? s/n : 0.0);
        }
    };

    // ---- 1. constant and linear fields through the recipe
    const scalar c0 = 1.2345678901234567;
    const vector g(0.7, -1.3, 2.1);           // gradient of the scalar linear field
    const tensor A(0.3, -0.8, 1.1, 0.9, 0.4, -0.6, -1.2, 0.5, 0.2);   // gradient of the vector linear field
    const vector b0(0.11, -0.22, 0.33);
    auto L = [&](const vector& x) { return 0.5 + (g & x); };
    auto LV = [&](const vector& x) { return vector(b0 + (A & x)); };
    {
        std::vector<double> s(nS, c0), o(nT);
        R.apply(s.data(), o.data(), 1);
        scalarField e(nT); forAll(e, i) e[i] = mag(o[i] - c0);
        binned("CONSTANT 1.2345678901234567", e);
    }
    {
        std::vector<double> s(nS), o(nT);
        forAll(src, k) s[k] = L(src[k]);
        R.apply(s.data(), o.data(), 1);
        scalarField e(nT); forAll(e, i) e[i] = mag(o[i] - L(tgt[i]));
        binned("LINEAR scalar 0.5 + (0.7 -1.3 2.1).x", e);
    }
    {
        std::vector<double> s(3*size_t(nS)), o(3*size_t(nT));
        forAll(src, k) { const vector v = LV(src[k]); for (int c = 0; c < 3; ++c) s[3*k + c] = v[c]; }
        R.apply(s.data(), o.data(), 3);
        scalarField e(nT); forAll(e, i) e[i] = mag(vector(o[3*i], o[3*i + 1], o[3*i + 2]) - LV(tgt[i]));
        binned("LINEAR vector b + A.x", e);
    }

    // ---- 2. the internal-face value of a linear field with the three dN rules
    if (isFile(pdir/"nbrDistance"))
    {
        std::vector<double> dn; readDoubles(pdir/"nbrDistance", dn, nS, 1);
        std::vector<double> dnCopy(nT), dnInt(nT);
        R.copyFromParent(dn.data(), dnCopy.data(), 1);
        R.apply(dn.data(), dnInt.data(), 1);
        const scalar ratio = Foam::sqrt(scalar(nS)/scalar(nT));     // window spacing / source spacing
        scalar dnMin = GREAT, dnMax = -GREAT, dpMin = GREAT, dpMax = -GREAT;
        for (label k = 0; k < nS; ++k) { dnMin = min(dnMin, dn[k]); dnMax = max(dnMax, dn[k]); }
        forAll(dP, i) { dpMin = min(dpMin, dP[i]); dpMax = max(dpMax, dP[i]); }
        std::printf("FACE dN of the store [%.17g, %.17g], dP of the window [%.17g, %.17g], mesh ratio (window/source spacing) %.9g\n",
            dnMin, dnMax, dpMin, dpMax, ratio);
        const char* nm[3] = {"FACE dN copied from the parent face", "FACE dN interpolated by the recipe", "FACE dN rescaled by the mesh ratio"};
        for (int v = 0; v < 3; ++v)
        {
            scalarField e(nT);
            scalar fmin = 1, fmax = 0;
            forAll(tgt, i)
            {
                // the neighbour value as the replay forms it: the recipe's row of the source neighbour values,
                // each at its own source face centre + dN n (n: the window face's outward normal)
                scalar uN = 0;
                for (int j = R.rowStart[i]; j < R.rowStart[i + 1]; ++j)
                {
                    const label k = R.idx[j];
                    uN += R.w[j]*L(src[k] + dn[k]*nHat[i]);
                }
                const scalar d = (v == 0) ? dnCopy[i] : (v == 1) ? dnInt[i] : dnCopy[i]*ratio;
                const scalar f = dP[i]/(dP[i] + d);
                fmin = min(fmin, f); fmax = max(fmax, f);
                e[i] = mag((1 - f)*L(Cn[i]) + f*uN - L(tgt[i]));
            }
            std::printf("%s: valueFraction in [%.17g, %.17g]\n", nm[v], fmin, fmax);
            binned(nm[v], e);
        }
    }
    std::printf("RECIPE_TEST_DONE\n");
    return 0;
}

// spatialInterpolation2D of libresimFoam, compiled in as it is
#include "spatialInterpolation2D.C"
