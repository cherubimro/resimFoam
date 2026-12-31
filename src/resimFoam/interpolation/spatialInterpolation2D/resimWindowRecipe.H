/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | resimFoam: 4D simulation-window reconstruction
   \\    /   O peration     | built on OpenFOAM
    \\  /    A nd           |
     \\/     M anipulation  |
-------------------------------------------------------------------------------
License
    GPL v3 or later (as libresimFoam).

Class
    Foam::resimWindowRecipe

Description
    The spatial recipe of a window replayed on a mesh finer or coarser than
    the source (resimInit -refineLevel / -coarsenLevel), flattened: per
    window rim face a row of source-face indices and weights
    (CSR), built once at start by spatialInterpolation2D (not re-implemented
    here: identity / exact subset / barycentric / averaging are its
    decisions) from the store's face centres (oldInternalFaces/points) and
    the window patch's face centres.

    value_window[i] = sum_j w[j] * value_source[idx[j]],
                      j in [rowStart[i], rowStart[i+1])

    summed in the stored order from 0 (the order of
    spatialInterpolation2D::interpolate, so that the two agree bit by bit
    without FMA).

    parent[i] is the source face a window face comes from (the nearest source
    face centre among the row's entries; ties: the first): per-face constants
    that must not be blended (the neighbour distance, the sign of the stored
    pressure gradient) are copied from it.

    Two ways to build the rows (buildFromStore, method):

      box      spatialInterpolation2D (the window is an axis-aligned box:
               barycentric on the six box faces / averaging), as before;
      surface  buildSurface below, for a rim of any shape (a rotated box, a
               ring, the staircase rim of a cellZone window): per window face
               a local linear fit over the nearby source faces of the same
               orientation (constants always exact; fields linear in space
               exact wherever the stencil spans the directions needed; no
               clamping of the weights, so the faces beside an edge are
               extrapolated linearly instead of shifted);
      surfaceFaces  the surface method on the store's face centres alone
               (the method of 2026-11-17; what a store without nbrPoints
               gets);
      auto     box when every window face is axis-aligned and lies on a face
               of the bounding box of the patch, else surface.

    Default of the replays since 2026-11-18: surface (also for axis-aligned
    boxes; spatialRecipe box selects the former class).

    Two layers (a store with oldInternalFaces/nbrPoints, the centres of the
    outside cells of the rim faces; method surface).  On a stepped rim (a
    cellZone window cut out of a mesh that does not follow the rim) the
    centres of the source faces of one orientation can lie in a plane that
    does not contain the centre of a refined face (a regular staircase: all
    of them on the tilted plane through the steps), so no weights over face
    centres alone reproduce a linear field there.  The store holds a second
    sample per face, the outside cell's value at nbrPoints; for the window
    faces whose face-centre fit is not exact the rows are fitted over both
    layers (rows over the combined array [face table ; neighbour table],
    2 nSrc entries), separately for the face centre (rowStart / idx / w) and
    for the neighbour point of the window face, centre + dN n (rowStartN /
    idxN / wN).  All other faces keep the face-centre rows, the neighbour
    rows being the same rows shifted by nSrc.  twoLayer false (no nbrPoints,
    or no face needs it): one set of rows over one table, as before.

    A co-rotating window (constant/corotFrameProperties, a static mesh at the
    window's start position): rotationFromCorot() turns the store's points by
    thetaRef - theta(pointsTime), once.

    A rotating window: the store's points are written once, at pointsTime
    (oldInternalFaces/pointsTime); rotationFromCase() finds the solid-body
    rotation of the window in constant/dynamicMeshDict and turns the store's
    points by the angle between pointsTime and the present time before the
    rows are built.  A store without pointsTime: no rotation, a warning.

    Limiter (bounded rows): the value of a row clamped to the smallest and
    the largest of the source values it uses -- for quantities that must
    stay positive (k, omega, ...): the weights of a linear fit can be
    negative (extrapolation beside an edge or a step).

    Header-only.

\*---------------------------------------------------------------------------*/

#ifndef resimWindowRecipe_H
#define resimWindowRecipe_H

#include "spatialInterpolation2D.H"
#include "IFstream.H"
#include "OSspecific.H"
#include "dictionary.H"
#include "token.H"
#include "polyMesh.H"
#include "Time.H"
#include "Function1.H"
#include "Switch.H"
#include "bitSet.H"
#include "Pstream.H"
#include "PstreamReduceOps.H"
#include <functional>
#include <vector>
#include <chrono>
#include <cmath>
#include <algorithm>
#include <utility>

namespace Foam
{

struct resimWindowRecipe
{
    label nSrc = 0, nTgt = 0;
    word mode{"none"};                    // none | barycentric | averaging | subset | surface
    word method{"box"};                   // box | surface (what built the rows)
    std::vector<int> rowStart, idx, parent;
    std::vector<double> w;
    label maxRow = 0;
    scalar wSumMin = 0, wSumMax = 0, parentDistMax = 0;
    vectorField srcPoints;
    // the build: wall time; surface method: faces by kind and the extremes of the weights
    scalar buildSeconds = 0, wMin = 0, wMax = 0, tMax = 0;
    label nExact = 0, nAveraged = 0, nFitted = 0, nReduced = 0, nOffPlane = 0, nNearest = 0, nFar = 0;
    // two layers: the rows of the neighbour point of every window face over [face table ; neighbour table] (2 nSrc);
    // rowStart / idx / w then index the combined array too.  nCloud: faces fitted over both layers; nCloudBad: of
    // these, not linear-exact even so; wAbsMax: the largest sum of |weights| of a row (1: a convex row)
    bool twoLayer = false;
    std::vector<int> rowStartN, idxN;
    std::vector<double> wN;
    vectorField srcNbrPoints;
    label nCloud = 0, nCloudBad = 0, nTgtAll = 0;
    scalar wMinN = 0, wMaxN = 0, wAbsMax = 0, wAbsMaxN = 0, tMaxN = 0;
    // a rotating window: the store's points turned from their time to the present position of the window
    bool rotated = false;
    //- The box method with the v1.1 search radius of spatialInterpolation2D (its legacySearchRadius: controlDict
    //  resimLegacy, as resimValue / resimPressure / resimTable build it on the CPU); default off (the squared radius)
    bool legacyRadius = false;
    scalar rotAngle = 0, pointsTime = 0;
    vector rotAxis{0, 0, 1}, rotOrigin{0, 0, 0};

    bool active() const noexcept { return !rowStart.empty(); }

    //- number of entries of the array the rows index (one table, or [face table ; neighbour table])
    label nIndexed() const noexcept { return twoLayer ? 2*nSrc : nSrc; }

    //- points turned by angle (rad) about the axis through origin (Rodrigues)
    static void rotatePoints(vectorField& pts, const scalar angle, const vector& axisIn, const vector& origin)
    {
        const vector a(axisIn/max(mag(axisIn), VSMALL));
        const scalar c = std::cos(angle), sn = std::sin(angle);
        forAll(pts, i)
        {
            const vector q(pts[i] - origin);
            pts[i] = origin + c*q + sn*(a ^ q) + (1 - c)*(a & q)*a;
        }
    }

    //- A CO-ROTATING window (v1.2): the mesh is static, at the position the window had at the angle thetaRef of
    //  constant/corotFrameProperties (written by resimCorotCase: the angle of the window start), and the store's points
    //  were written at pointsTime.  The rotation that brings the store's points onto the window mesh is therefore
    //  thetaRef - theta(pointsTime), theta(t) = the integral of the frame's omega from 0 to t (the definition used by
    //  corotFrame), about the frame's axis through its origin; it does not change during the run.  Returns 1: rotation
    //  set; 0: no active co-rotating frame in the case; -1: an active frame but a store without pointsTime.
    int rotationFromCorot(const Time& runTime, const fileName& patchDir, Ostream& os, const char* who)
    {
        const fileName f = (Pstream::parRun() ? runTime.globalPath() : runTime.path())/"constant"/"corotFrameProperties";
        if (!isFile(f)) return 0;
        IFstream is(f);
        if (!is.good()) return 0;
        const dictionary cd(is);
        if (!cd.getOrDefault<Switch>("active", Switch::ON)) return 0;
        const fileName pt = patchDir/"pointsTime";
        if (!isFile(pt))
        {
            os  << who << ": WARNING: the window is co-rotating (corotFrameProperties) but the store does not say at what"
                << " time its points were written (no " << pt << "). The points are used as they are: right only when"
                << " the window starts at the time of the store's points" << endl;
            return -1;
        }
        {
            IFstream pis(pt);
            const dictionary pd(pis);
            pointsTime = pd.get<scalar>("pointsTime");
        }
        autoPtr<Function1<scalar>> om(Function1<scalar>::New("omega", cd, &runTime));
        const scalar thetaRef = cd.getOrDefault<scalar>("thetaRef", om->integrate(0, runTime.startTime().value()));
        rotAngle = thetaRef - om->integrate(0, pointsTime);
        rotAxis = cd.get<vector>("axis"); rotAxis /= max(mag(rotAxis), VSMALL);
        rotOrigin = cd.get<vector>("origin");
        rotated = true;
        const unsigned int op = os.precision(17);
        os  << who << ": co-rotating window (corotFrameProperties, thetaRef " << thetaRef << " rad): the store's points,"
            << " written at t = " << pointsTime << ", are turned by " << rotAngle << " rad about " << rotAxis << " through "
            << rotOrigin << " to the fixed position of the window mesh" << endl;
        os.precision(op);
        return 1;
    }

    //- A rotating window: the rotation that brings the store's points, written at the time in
    //  <patchDir>/pointsTime, to the position of the window mesh now (mesh.time().value()), from the solid-body
    //  rotatingMotion of the case's constant/dynamicMeshDict whose cellZone holds the cells beside the window faces
    //  (no cellZone: the whole mesh).  Returns 1: rotation set (applied by buildFromStore); 0: the window does not
    //  rotate; -1: it rotates but the store has no pointsTime (an older store): no rotation, a warning.
    int rotationFromCase(const polyMesh& mesh, const labelUList& faceCells, const fileName& patchDir, Ostream& os, const char* who)
    {
        rotated = false; rotAngle = 0;
        const Time& runTime = mesh.time();
        {
            // a co-rotating window (constant/corotFrameProperties) has a static mesh and no dynamicMeshDict
            const int c = rotationFromCorot(runTime, patchDir, os, who);
            if (c != 0) return c;
        }
        const fileName f = (Pstream::parRun() ? runTime.globalPath() : runTime.path())/"constant"/"dynamicMeshDict";
        if (!isFile(f)) return 0;
        IFstream is(f);
        if (!is.good()) return 0;
        const dictionary dmd(is);
        struct rotEntry { const dictionary* coeffs; word zone; };
        std::vector<rotEntry> found;
        std::function<void(const dictionary&, const word&)> scan = [&](const dictionary& d, const word& zoneIn)
        {
            word zone(zoneIn);
            if (d.found("cellZone"))
            {
                ITstream& zs = d.lookup("cellZone");
                if (zs.size() == 1 && zs[0].isWord()) zone = zs[0].wordToken();
            }
            if
            (
                d.found("solidBodyMotionFunction") && d.get<word>("solidBodyMotionFunction") == "rotatingMotion"
            )
            {
                // the coefficients in rotatingMotionCoeffs, or inline beside the function name (both are read by
                // OpenFOAM; the test case of the co-rotating window writes the inline form)
                found.push_back({&d.optionalSubDict("rotatingMotionCoeffs"), zone});
            }
            for (const entry& e : d) if (e.isDict()) scan(e.dict(), zone);
        };
        scan(dmd, word::null);
        const dictionary* coeffs = nullptr; word zoneUsed;
        label nAll = faceCells.size(); reduce(nAll, sumOp<label>());
        for (const rotEntry& e : found)
        {
            if (e.zone.empty() || e.zone == "none") { coeffs = e.coeffs; zoneUsed = "(whole mesh)"; break; }
            const label zi = mesh.cellZones().findZoneID(e.zone);
            if (zi < 0) continue;
            bitSet in(mesh.nCells()); in.set(mesh.cellZones()[zi]);
            label nIn = 0;
            for (const label c : faceCells) if (in.test(c)) ++nIn;
            reduce(nIn, sumOp<label>());
            if (nIn == nAll) { coeffs = e.coeffs; zoneUsed = e.zone; break; }
            if (nIn > 0)
            {
                os  << who << ": WARNING: only " << nIn << " of the " << nAll << " window faces lie beside cells of the rotating"
                    << " cellZone " << e.zone << " of dynamicMeshDict: the store's points are not rotated" << endl;
                return 0;
            }
        }
        if (!coeffs) return 0;
        const fileName pt = patchDir/"pointsTime";
        if (!isFile(pt))
        {
            os  << who << ": WARNING: the window rotates (dynamicMeshDict, cellZone " << zoneUsed << ") but the store does not"
                << " say at what time its points were written (no " << pt << ": a store written before 2026-11-18)."
                << " The points are used as they are: right only when the replay starts at the time of the store's points" << endl;
            return -1;
        }
        {
            IFstream pis(pt);
            const dictionary pd(pis);
            pointsTime = pd.get<scalar>("pointsTime");
        }
        const scalar tNow = runTime.value();
        autoPtr<Function1<scalar>> om(Function1<scalar>::New("omega", *coeffs, &runTime));
        rotAngle = om->integrate(pointsTime, tNow);
        rotAxis = coeffs->get<vector>("axis"); rotAxis /= max(mag(rotAxis), VSMALL);
        rotOrigin = coeffs->get<vector>("origin");
        rotated = true;
        const unsigned int op = os.precision(17);
        os  << who << ": rotating window (dynamicMeshDict, cellZone " << zoneUsed << "): the store's points, written at t = "
            << pointsTime << ", are turned by " << rotAngle << " rad about " << rotAxis << " through " << rotOrigin
            << " to the window position at t = " << tNow << endl;
        os.precision(op);
        return 1;
    }

    //- The store's face centres (FoamFile header optional, ASCII or binary),
    //  read as resimValue::initSpatialInterpolation does
    static vectorField readPoints(const fileName& f)
    {
        IFstream is(f);
        if (!is.good())
        {
            FatalErrorInFunction << "resimWindowRecipe: cannot read " << f << exit(FatalError);
        }
        {
            token firstTok(is);
            if (firstTok.isWord() && firstTok.wordToken() == "FoamFile")
            {
                dictionary headerDict(is);
                if (headerDict.found("format"))
                {
                    is.format
                    (
                        headerDict.get<word>("format") == "binary"
                      ? IOstreamOption::BINARY
                      : IOstreamOption::ASCII
                    );
                }
            }
            else
            {
                is.stdStream().clear();
                is.stdStream().seekg(0);
            }
        }
        return vectorField(is);
    }

    //- rows (indices, weights per window face) -> the flat form, the parent face, the statistics
    void flatten(const labelListList& si, const List<scalarList>& sw, const vectorField& src, const vectorField& tgt)
    {
        rowStart.assign(size_t(nTgt) + 1, 0);
        parent.assign(size_t(nTgt), -1);
        idx.clear(); w.clear();
        maxRow = 0; wSumMin = GREAT; wSumMax = -GREAT; parentDistMax = 0; wMin = GREAT; wMax = -GREAT; wAbsMax = 0;
        const label nIdx = nIndexed();
        forAll(si, i)
        {
            const labelList& r = si[i];
            if (r.empty() || r.size() != sw[i].size())
            {
                FatalErrorInFunction << "resimWindowRecipe: window face " << i << " at " << tgt[i]
                    << " has no source faces (a box face of the store with fewer than 3 points, or a"
                       " window that is not the store's box)" << exit(FatalError);
            }
            scalar s = 0, sa = 0, best = GREAT; label bj = -1;
            forAll(r, j)
            {
                if (r[j] < 0 || r[j] >= nIdx)
                {
                    FatalErrorInFunction << "resimWindowRecipe: source index " << r[j] << " of window face " << i << exit(FatalError);
                }
                idx.push_back(int(r[j])); w.push_back(sw[i][j]);
                s += sw[i][j]; sa += mag(sw[i][j]);
                wMin = min(wMin, sw[i][j]); wMax = max(wMax, sw[i][j]);
                if (r[j] >= nSrc) continue;      // an entry of the neighbour layer: not a parent face
                const scalar d = magSqr(src[r[j]] - tgt[i]);
                if (d < best) { best = d; bj = r[j]; }
            }
            parent[i] = int(bj);
            if (bj >= 0) parentDistMax = max(parentDistMax, Foam::sqrt(best));
            maxRow = max(maxRow, r.size());
            wSumMin = min(wSumMin, s); wSumMax = max(wSumMax, s); wAbsMax = max(wAbsMax, sa);
            rowStart[i + 1] = int(idx.size());
        }
    }

    //- the rows of the neighbour points -> the flat form (two layers)
    void flattenN(const labelListList& si, const List<scalarList>& sw)
    {
        rowStartN.assign(size_t(nTgt) + 1, 0);
        idxN.clear(); wN.clear();
        wMinN = GREAT; wMaxN = -GREAT; wAbsMaxN = 0;
        forAll(si, i)
        {
            scalar sa = 0;
            forAll(si[i], j)
            {
                idxN.push_back(int(si[i][j])); wN.push_back(sw[i][j]);
                wMinN = min(wMinN, sw[i][j]); wMaxN = max(wMaxN, sw[i][j]); sa += mag(sw[i][j]);
            }
            wAbsMaxN = max(wAbsMaxN, sa);
            maxRow = max(maxRow, si[i].size());
            rowStartN[i + 1] = int(idxN.size());
        }
    }

    //- Build from the source and the window face centres (the box method: spatialInterpolation2D)
    void build(const vectorField& src, const vectorField& tgt, const boundBox& bb)
    {
        const auto c0 = std::chrono::steady_clock::now();
        nSrc = src.size(); nTgt = tgt.size();
        srcPoints = src;
        method = "box";
        const spatialInterpolation2D interp(src, tgt, bb, legacyRadius);
        rowStart.clear(); idx.clear(); w.clear(); parent.clear();
        rowStartN.clear(); idxN.clear(); wN.clear(); twoLayer = false; srcNbrPoints.clear(); nTgtAll = nTgt;
        if (!interp.needsInterpolation()) { mode = "none"; return; }
        const labelListList& si = interp.sourceIndices();
        const List<scalarList>& sw = interp.weights();
        flatten(si, sw, src, tgt);
        bool allOne = true;
        forAll(si, i) if (si[i].size() != 1 || sw[i][0] != 1.0) { allOne = false; break; }
        mode = allOne ? "subset" : (interp.isRefinement() ? "barycentric" : "averaging");
        buildSeconds = std::chrono::duration<double>(std::chrono::steady_clock::now() - c0).count();
    }

    //- eigenvalues (descending) and eigenvectors (columns of V) of a symmetric 3x3 matrix: cyclic Jacobi
    static void eig3(double A[3][3], double lam[3], double V[3][3])
    {
        for (int i = 0; i < 3; ++i) for (int j = 0; j < 3; ++j) V[i][j] = (i == j) ? 1.0 : 0.0;
        for (int sweep = 0; sweep < 40; ++sweep)
        {
            const double off = A[0][1]*A[0][1] + A[0][2]*A[0][2] + A[1][2]*A[1][2];
            const double dia = A[0][0]*A[0][0] + A[1][1]*A[1][1] + A[2][2]*A[2][2];
            if (off <= 1e-40*dia || off == 0.0) break;
            for (int p = 0; p < 2; ++p)
            {
                for (int q = p + 1; q < 3; ++q)
                {
                    // (an off-diagonal term below the round-off of the diagonal: no rotation; it also keeps theta finite
                    //  under the solvers' floating-point traps)
                    if (std::fabs(A[p][q]) <= 1e-17*(std::fabs(A[p][p]) + std::fabs(A[q][q])) || A[p][q] == 0.0)
                    {
                        A[p][q] = 0.0; A[q][p] = 0.0;
                        continue;
                    }
                    const double theta = (A[q][q] - A[p][p])/(2.0*A[p][q]);
                    const double t = (theta >= 0 ? 1.0 : -1.0)/(std::fabs(theta) + std::sqrt(theta*theta + 1.0));
                    const double c = 1.0/std::sqrt(t*t + 1.0), sn = t*c;
                    for (int k = 0; k < 3; ++k) { const double a = A[k][p], b = A[k][q]; A[k][p] = c*a - sn*b; A[k][q] = sn*a + c*b; }
                    for (int k = 0; k < 3; ++k) { const double a = A[p][k], b = A[q][k]; A[p][k] = c*a - sn*b; A[q][k] = sn*a + c*b; }
                    for (int k = 0; k < 3; ++k) { const double a = V[k][p], b = V[k][q]; V[k][p] = c*a - sn*b; V[k][q] = sn*a + c*b; }
                }
            }
        }
        int o[3] = {0, 1, 2};
        std::sort(o, o + 3, [&](int a, int b) { return A[a][a] > A[b][b]; });
        double l2[3], V2[3][3];
        for (int k = 0; k < 3; ++k) { l2[k] = A[o[k]][o[k]]; for (int i = 0; i < 3; ++i) V2[i][k] = V[i][o[k]]; }
        for (int k = 0; k < 3; ++k) { lam[k] = l2[k]; for (int i = 0; i < 3; ++i) V[i][k] = V2[i][k]; }
    }

    //- the weights of a local linear fit at the origin over the offsets d (already divided by the local length), with
    //  the positive kernel weights D: the principal axes of the kernel-weighted offsets about their mean; along every
    //  axis with extent (nDir of them) the offsets are centred and scaled to unit kernel variance (c), so that the
    //  weighted fit is in closed form: w_j = D_j/S (1 + sum_k c_jk t_k), t the origin in the same coordinates.  Then
    //  sum w = 1 and sum w_j d_j = 0 along the kept axes: a constant and (along those axes) a linear field are exact.
    //  Returns the number of axes kept (0: the kernel mean); offPlane: the origin's distance from the kept axes' span.
    static int fitWeights
    (
        const std::vector<vector>& d, const std::vector<double>& D, std::vector<double>& wOut,
        double& tAbsMax, double& offPlane, const double thirdMin = 1e-12
    )
    {
        const size_t n = d.size();
        wOut.assign(n, 0.0);
        double S = 0; vector m(Zero);
        for (size_t j = 0; j < n; ++j) { S += D[j]; m += D[j]*d[j]; }
        m /= S;
        double A[3][3] = {{0, 0, 0}, {0, 0, 0}, {0, 0, 0}};
        for (size_t j = 0; j < n; ++j)
        {
            const vector e(d[j] - m);
            for (int a = 0; a < 3; ++a) for (int b = 0; b < 3; ++b) A[a][b] += D[j]*e[a]*e[b];
        }
        double lam[3], V[3][3];
        eig3(A, lam, V);
        // axes kept: in the surface (ratio of the extents above 0.05: no fit along a direction the stencil hardly
        // spans) and, third, across it (a curved or stepped stencil; above 1e-6 of the largest extent)
        int nDir = 0;
        if (lam[0] > 0) { nDir = 1; if (lam[1] > 2.5e-3*lam[0]) { nDir = 2; if (lam[2] > thirdMin*lam[0] && n >= 5) nDir = 3; } }
        double t[3] = {0, 0, 0}, sg[3] = {1, 1, 1};
        vector ax[3];
        for (int k = 0; k < 3; ++k) ax[k] = vector(V[0][k], V[1][k], V[2][k]);
        for (;;)
        {
            for (int k = 0; k < nDir; ++k) { sg[k] = std::sqrt(lam[k]/S); t[k] = -(ax[k] & m)/sg[k]; }
            // an origin far outside the stencil across the surface (more than 4 extents): the third axis is dropped
            if (nDir == 3 && std::fabs(t[2]) > 4.0) { nDir = 2; continue; }
            break;
        }
        tAbsMax = 0; for (int k = 0; k < nDir; ++k) tAbsMax = std::max(tAbsMax, std::fabs(t[k]));
        offPlane = 0;
        {
            vector r(-m);
            for (int k = 0; k < nDir; ++k) r -= (r & ax[k])*ax[k];
            offPlane = mag(r);
        }
        std::vector<double> c(3*n, 0.0);
        for (size_t j = 0; j < n; ++j)
        {
            const vector e(d[j] - m);
            double f = 1.0;
            for (int k = 0; k < nDir; ++k) { c[3*j + k] = (ax[k] & e)/sg[k]; f += c[3*j + k]*t[k]; }
            wOut[j] = D[j]/S*f;
        }
        // one correction of the round-off of the conditions (sum w = 1, sum w_j c_jk = t_k)
        {
            double r0 = -1.0, r[3] = {-t[0], -t[1], -t[2]};
            for (size_t j = 0; j < n; ++j) { r0 += wOut[j]; for (int k = 0; k < nDir; ++k) r[k] += wOut[j]*c[3*j + k]; }
            for (size_t j = 0; j < n; ++j)
            {
                double f = r0;
                for (int k = 0; k < nDir; ++k) f += c[3*j + k]*r[k];
                wOut[j] -= D[j]/S*f;
            }
        }
        return nDir;
    }

    //- Build for a rim of any shape (the surface method) from the source face centres and the window faces
    //  (centres tgt, area vectors tgtSf).  Per window face i, with h the local face size:
    //    1. a source face centre within 1e-6 h: that face alone, weight 1 (a same-mesh or carved-subset face);
    //    2. three or more source faces whose nearest window face is i (a coarser window): the linear fit over
    //       them with equal kernel weights -- their plain mean when they sit symmetrically about the centre;
    //    3. else (a finer window): the linear fit over the source faces within a radius (1.75 h, grown until four
    //       or more span the surface) that have the orientation of face i, kernel (1 - d/r)^2 / (d^2 + (0.1 h)^2).
    //  A source face has no stored normal: it takes the normal of its nearest window face (its child or the coarse
    //  face containing it); orientation agrees when the normals' product is above 0.8.  This keeps the two sides of
    //  an edge, of a step or of a thin window apart, as the six box faces do in the box method.
    //
    //  srcNbr (the centres of the outside cells of the source faces, the store's nbrPoints): the window faces whose
    //  fit over the face centres is not exact for a linear field (the nearest face only, fewer than two directions,
    //  the face centre off the stencil's plane) are fitted over BOTH layers -- the face centres and the outside cell
    //  centres of the source faces within the radius, of any orientation except the opposite one (normals' product
    //  above -0.5), the kernel by the distance from the point wanted: the face centre (rows rowStart / idx / w) and
    //  the neighbour point of the window face, centre + dN n with dN of the nearest source face (rows rowStartN /
    //  idxN / wN).  The rows then index [face table ; neighbour table] (twoLayer).
    //  forceRows: rows also when the window faces are the source faces in the same order (the parallel build).
    void buildSurface
    (
        const vectorField& src, const vectorField& tgt, const vectorField& tgtSf,
        const vectorField* srcNbr = nullptr, const bool forceRows = false
    )
    {
        const auto c0 = std::chrono::steady_clock::now();
        nSrc = src.size(); nTgt = tgt.size();
        srcPoints = src;
        method = "surface"; mode = "surface";
        rowStart.clear(); idx.clear(); w.clear(); parent.clear();
        rowStartN.clear(); idxN.clear(); wN.clear(); twoLayer = false; nCloud = nCloudBad = 0; tMaxN = 0;
        srcNbrPoints.clear(); nTgtAll = nTgt;
        nExact = nAveraged = nFitted = nReduced = nOffPlane = nNearest = nFar = 0; tMax = 0;
        if (nSrc == 0 || nTgt == 0 || tgtSf.size() != nTgt)
        {
            FatalErrorInFunction << "resimWindowRecipe: surface method with " << nSrc << " source faces, " << nTgt
                << " window faces, " << tgtSf.size() << " area vectors" << exit(FatalError);
        }
        if (nSrc == nTgt && !forceRows)
        {
            bool identical = true;
            forAll(src, i) if (mag(src[i] - tgt[i]) > 1e-10) { identical = false; break; }
            if (identical) { mode = "none"; return; }
        }
        vectorField nT(nTgt); scalarField hT(nTgt);
        forAll(tgt, i) { const scalar a = mag(tgtSf[i]); nT[i] = tgtSf[i]/max(a, VSMALL); hT[i] = Foam::sqrt(a); }

        treeBoundBox bbS(src); bbS.grow(1e-3*bbS.mag() + SMALL);
        treeBoundBox bbT(tgt); bbT.grow(1e-3*bbT.mag() + SMALL);
        const indexedOctree<treeDataPoint> treeS(treeDataPoint(src), bbS, 8, 10, 3.0);
        const indexedOctree<treeDataPoint> treeT(treeDataPoint(tgt), bbT, 8, 10, 3.0);

        // every source face: its nearest window face (the normal it takes; the faces it is averaged into)
        labelList srcTgt(nSrc, -1);
        labelList nChild(nTgt, 0);
        forAll(src, j)
        {
            const pointIndexHit hit = treeT.findNearest(src[j], GREAT);
            if (!hit.hit()) FatalErrorInFunction << "resimWindowRecipe: no window face near the source face " << j << exit(FatalError);
            srcTgt[j] = hit.index(); ++nChild[hit.index()];
        }
        labelList childStart(nTgt + 1, 0);
        forAll(nChild, i) childStart[i + 1] = childStart[i] + nChild[i];
        labelList childList(nSrc), fill(nTgt, 0);
        forAll(src, j) { const label i = srcTgt[j]; childList[childStart[i] + fill[i]++] = j; }
        // every window face: its nearest source face; the size of a source face from the window faces nearest to it
        labelList tgtSrc(nTgt, -1);
        scalarField aSrc(nSrc, 0.0);
        forAll(tgt, i)
        {
            const pointIndexHit hit = treeS.findNearest(tgt[i], GREAT);
            if (!hit.hit()) FatalErrorInFunction << "resimWindowRecipe: no source face near the window face " << i << exit(FatalError);
            tgtSrc[i] = hit.index(); aSrc[hit.index()] += mag(tgtSf[i]);
        }
        scalarField hS(nSrc);
        forAll(src, j)
        {
            if (aSrc[j] > 0) hS[j] = Foam::sqrt(aSrc[j]);
            else { const label i = srcTgt[j]; hS[j] = hT[i]/Foam::sqrt(scalar(max(nChild[i], label(1)))); }
        }

        labelListList si(nTgt);
        List<scalarList> sw(nTgt);
        std::vector<vector> d; std::vector<double> D, wl;
        std::vector<std::pair<scalar, label>> acc;
        DynamicList<label> bad;      // faces whose row over the face centres is not exact for a linear field
        forAll(tgt, i)
        {
            const label jn = tgtSrc[i];
            const scalar dn = mag(src[jn] - tgt[i]);
            const scalar h = max(hT[i], hS[jn]);
            if (dn > 3.0*h) ++nFar;
            if (dn < 1e-6*hT[i])
            {
                si[i] = labelList(1, jn); sw[i] = scalarList(1, scalar(1)); ++nExact;
                continue;
            }
            double tA = 0, off = 0; int nDir = 0; bool done = false;
            if (nChild[i] >= 3)
            {
                d.clear(); D.clear();
                for (label a = childStart[i]; a < childStart[i + 1]; ++a) { d.push_back((src[childList[a]] - tgt[i])/h); D.push_back(1.0); }
                nDir = fitWeights(d, D, wl, tA, off);
                if (nDir >= 2)
                {
                    si[i].setSize(nChild[i]); sw[i].setSize(nChild[i]);
                    for (label a = 0; a < nChild[i]; ++a) { si[i][a] = childList[childStart[i] + a]; sw[i][a] = wl[a]; }
                    ++nAveraged; done = true;
                }
            }
            if (!done)
            {
                scalar r = 1.75*h;
                for (int it = 0; it < 16; ++it, r *= 1.4)
                {
                    const labelList cand(treeS.findSphere(tgt[i], sqr(r)));
                    acc.clear();
                    for (const label j : cand)
                    {
                        if ((nT[srcTgt[j]] & nT[i]) >= 0.8) acc.push_back({magSqr(src[j] - tgt[i]), j});
                    }
                    if (acc.size() < 4 && it < 15) continue;
                    if (acc.empty()) break;
                    std::sort(acc.begin(), acc.end());
                    if (acc.size() > 96) acc.resize(96);
                    const scalar rr = (acc.size() == 96) ? 1.0001*Foam::sqrt(acc.back().first) : r;
                    d.clear(); D.clear();
                    for (const auto& q : acc)
                    {
                        const scalar dj = Foam::sqrt(q.first), u = max(scalar(0), 1 - dj/rr);
                        d.push_back((src[q.second] - tgt[i])/h);
                        D.push_back(max(u*u, scalar(1e-12))/(q.first/(h*h) + 0.01));
                    }
                    nDir = fitWeights(d, D, wl, tA, off);
                    if (nDir < 2 && it < 15 && acc.size() < 96) continue;
                    si[i].setSize(label(acc.size())); sw[i].setSize(label(acc.size()));
                    forAll(si[i], a) { si[i][a] = acc[a].second; sw[i][a] = wl[a]; }
                    ++nFitted; done = true;
                    break;
                }
            }
            if (!done)
            {
                // no source face of this orientation anywhere near: the nearest source face
                si[i] = labelList(1, jn); sw[i] = scalarList(1, scalar(1)); ++nNearest;
                bad.append(i);
                continue;
            }
            if (nDir < 2) ++nReduced;
            if (off > 1e-9) ++nOffPlane;
            if (nDir < 2 || off > 1e-9) bad.append(i);
            tMax = max(tMax, scalar(tA));
        }
        labelListList siN;
        List<scalarList> swN;
        if (srcNbr && srcNbr->size() == nSrc && bad.size())
        {
            // ---- two layers
            const vectorField& nbr = *srcNbr;
            twoLayer = true; srcNbrPoints = nbr;
            vectorField nS(nSrc);
            forAll(src, j) { const vector e(nbr[j] - src[j]); nS[j] = e/max(mag(e), VSMALL); }
            siN.setSize(nTgt); swN.setSize(nTgt);
            forAll(si, i) { siN[i] = si[i]; swN[i] = sw[i]; forAll(siN[i], a) siN[i][a] += nSrc; }
            std::vector<label> ids;
            // the fit over both layers for the point wanted; true when three directions were kept
            auto cloudRow = [&](const label i, const point& target, labelList& ri, scalarList& rw, double& tA, double& off) -> bool
            {
                const scalar h = max(hT[i], hS[tgtSrc[i]]);
                scalar r = 1.75*h;
                for (int it = 0; it < 16; ++it, r *= 1.4)
                {
                    const labelList cand(treeS.findSphere(tgt[i], sqr(r)));
                    acc.clear();
                    for (const label j : cand) if ((nS[j] & nT[i]) > -0.5) acc.push_back({magSqr(src[j] - tgt[i]), j});
                    if (acc.size() < 3 && it < 15) continue;
                    if (acc.empty()) return false;
                    std::sort(acc.begin(), acc.end());
                    if (acc.size() > 48) acc.resize(48);
                    scalar dmax = 0;
                    for (const auto& q : acc) dmax = max(dmax, max(mag(src[q.second] - target), mag(nbr[q.second] - target)));
                    const scalar rr = 1.05*dmax + VSMALL;
                    d.clear(); D.clear(); ids.clear();
                    for (const auto& q : acc)
                    {
                        for (int layer = 0; layer < 2; ++layer)
                        {
                            const point& pt = layer ? nbr[q.second] : src[q.second];
                            const scalar dj = mag(pt - target), u = max(scalar(0), 1 - dj/rr);
                            d.push_back((pt - target)/h);
                            D.push_back(max(u*u, scalar(1e-12))/(sqr(dj/h) + 0.01));
                            ids.push_back(layer ? q.second + nSrc : q.second);
                        }
                    }
                    const int nDir = fitWeights(d, D, wl, tA, off, 1e-3);
                    if (nDir < 3 && it < 15 && acc.size() < 48) continue;
                    ri.setSize(label(ids.size())); rw.setSize(label(ids.size()));
                    forAll(ri, a) { ri[a] = ids[a]; rw[a] = wl[a]; }
                    return nDir == 3;
                }
                return false;
            };
            for (const label i : bad)
            {
                const label jp = tgtSrc[i];
                const scalar dNi = nT[i] & (nbr[jp] - src[jp]);
                labelList rF, rN; scalarList wF, wNn;
                double tF = 0, oF = 0, tN = 0, oN = 0;
                const bool okF = cloudRow(i, tgt[i], rF, wF, tF, oF);
                const bool okN = cloudRow(i, tgt[i] + dNi*nT[i], rN, wNn, tN, oN);
                ++nCloud;
                if (!(okF && okN)) ++nCloudBad;
                if (rF.size()) { si[i].transfer(rF); sw[i].transfer(wF); tMax = max(tMax, scalar(tF)); }
                if (rN.size()) { siN[i].transfer(rN); swN[i].transfer(wNn); tMaxN = max(tMaxN, scalar(tN)); }
            }
        }
        flatten(si, sw, src, tgt);
        if (twoLayer)
        {
            flattenN(siN, swN);
            for (const label i : bad) parent[i] = int(tgtSrc[i]);
        }
        if (nExact == nTgt) mode = "subset";
        buildSeconds = std::chrono::duration<double>(std::chrono::steady_clock::now() - c0).count();
    }

    //- auto: the box method fits when every window face is axis-aligned and lies on a face of the patch's bounding box
    static bool isAxisBox(const vectorField& tgt, const vectorField& tgtSf)
    {
        if (tgt.empty() || tgtSf.size() != tgt.size()) return true;
        const boundBox bb(tgt);
        const scalar tol = 1e-6*max(bb.mag(), SMALL);
        forAll(tgt, i)
        {
            const scalar a = mag(tgtSf[i]);
            int c = 0;
            for (int k = 1; k < 3; ++k) if (mag(tgtSf[i][k]) > mag(tgtSf[i][c])) c = k;
            if (mag(tgtSf[i][c]) < (1 - 1e-8)*a) return false;
            const scalar x = tgt[i][c];
            if (mag(x - bb.min()[c]) > tol && mag(x - bb.max()[c]) > tol) return false;
        }
        return true;
    }

    //- Build from the store directory of the patch (points, extractionMetadata boundingBox; nbrPoints for the two
    //  layers of the surface method).  method: box (spatialInterpolation2D; the only one without the faces' area
    //  vectors), surface, surfaceFaces (surface without the neighbour layer), auto.  A rotation set by
    //  rotationFromCase() is applied to the store's points first.
    void buildFromStore
    (
        const fileName& patchDir, const vectorField& tgt,
        const vectorField* tgtSf = nullptr, const word& methodWanted = "box", const bool forceRows = false
    )
    {
        if (methodWanted != "box" && methodWanted != "surface" && methodWanted != "surfaceFaces" && methodWanted != "auto")
        {
            FatalErrorInFunction << "resimWindowRecipe: spatialRecipe " << methodWanted
                << " (surface, surfaceFaces, box, auto)" << exit(FatalError);
        }
        const fileName pf = patchDir/"points";
        if (!isFile(pf))
        {
            FatalErrorInFunction << "resimWindowRecipe: the tables of " << patchDir << " have another size than the window"
                " patch (" << tgt.size() << " faces) and the store has no points file " << pf
                << ": the spatial recipe cannot be built" << exit(FatalError);
        }
        vectorField src(readPoints(pf));
        if (rotated) rotatePoints(src, rotAngle, rotAxis, rotOrigin);
        if
        (
            tgtSf
         && (
                methodWanted == "surface" || methodWanted == "surfaceFaces"
             || (methodWanted == "auto" && !isAxisBox(tgt, *tgtSf))
            )
        )
        {
            vectorField nbr;
            if (methodWanted != "surfaceFaces" && isFile(patchDir/"nbrPoints"))
            {
                nbr = readPoints(patchDir/"nbrPoints");
                if (nbr.size() != src.size())
                {
                    FatalErrorInFunction << "resimWindowRecipe: " << patchDir/"nbrPoints" << " has " << nbr.size()
                        << " entries, points " << src.size() << exit(FatalError);
                }
                if (rotated) rotatePoints(nbr, rotAngle, rotAxis, rotOrigin);
            }
            buildSurface(src, tgt, *tgtSf, nbr.size() ? &nbr : nullptr, forceRows);
            return;
        }
        boundBox bb;
        const fileName md = patchDir/"extractionMetadata";
        if (isFile(md) && !rotated)
        {
            IFstream mis(md);
            if (mis.good())
            {
                const dictionary meta(mis);
                if (meta.found("boundingBox")) bb = meta.get<boundBox>("boundingBox");
            }
        }
        if (bb.empty())
        {
            bb = boundBox(src);
            bb.grow(1e-4*bb.mag());
        }
        build(src, tgt, bb);
    }

    //- The same on several processes: the rows are built on the window faces of ALL processes (in the order of the
    //  processes, the same list on every one) and each process keeps the rows of its own faces -- the rows of a face
    //  do not depend on how the window was decomposed (up to the rounding of the face sizes summed in another order).
    //  One process: buildFromStore.
    void buildFromStoreParallel
    (
        const fileName& patchDir, const vectorField& tgt, const vectorField& tgtSf, const word& methodWanted
    )
    {
        if (!Pstream::parRun()) { buildFromStore(patchDir, tgt, &tgtSf, methodWanted); return; }
        List<vectorField> allC(Pstream::nProcs()), allS(Pstream::nProcs());
        allC[Pstream::myProcNo()] = tgt; allS[Pstream::myProcNo()] = tgtSf;
        Pstream::allGatherList(allC); Pstream::allGatherList(allS);
        label n = 0, start = 0;
        forAll(allC, p) { if (p == Pstream::myProcNo()) start = n; n += allC[p].size(); }
        vectorField gC(n), gS(n);
        n = 0;
        forAll(allC, p) forAll(allC[p], i) { gC[n] = allC[p][i]; gS[n] = allS[p][i]; ++n; }
        buildFromStore(patchDir, gC, &gS, methodWanted, true);
        if (!active())
        {
            FatalErrorInFunction << "resimWindowRecipe: no rows on " << Pstream::nProcs() << " processes (spatialRecipe "
                << methodWanted << "): use spatialRecipe surface" << exit(FatalError);
        }
        slice(start, tgt.size());
    }

    //- keep the rows of the window faces [start, start + n) (the faces of this process)
    void slice(const label start, const label n)
    {
        auto cut = [&](std::vector<int>& rs, std::vector<int>& ix, std::vector<double>& ww)
        {
            if (rs.empty()) return;
            const int a = rs[start], b = rs[start + n];
            std::vector<int> rs2(size_t(n) + 1), ix2(ix.begin() + a, ix.begin() + b);
            std::vector<double> ww2(ww.begin() + a, ww.begin() + b);
            for (label i = 0; i <= n; ++i) rs2[i] = rs[start + i] - a;
            rs.swap(rs2); ix.swap(ix2); ww.swap(ww2);
        };
        cut(rowStart, idx, w); cut(rowStartN, idxN, wN);
        std::vector<int> p2(parent.begin() + start, parent.begin() + start + n);
        parent.swap(p2);
        nTgtAll = nTgt; nTgt = n;
    }

    //- rows applied to an array (nc components per entry), in the stored order from 0;
    //  bounded: the value clamped to the smallest and the largest of the row's source values (the limiter)
    static void applyRows
    (
        const std::vector<int>& rs, const std::vector<int>& ix, const std::vector<double>& ww, const label n,
        const double* src, double* out, const int nc, const bool bounded
    )
    {
        for (label i = 0; i < n; ++i)
        {
            for (int k = 0; k < nc; ++k)
            {
                double s = 0.0;
                for (int j = rs[i]; j < rs[i + 1]; ++j) s += ww[j]*src[size_t(ix[j])*nc + k];
                if (bounded && rs[i + 1] > rs[i])
                {
                    double lo = src[size_t(ix[rs[i]])*nc + k], hi = lo;
                    for (int j = rs[i] + 1; j < rs[i + 1]; ++j)
                    {
                        const double v = src[size_t(ix[j])*nc + k];
                        lo = (v < lo) ? v : lo; hi = (v > hi) ? v : hi;
                    }
                    s = (s < lo) ? lo : ((s > hi) ? hi : s);
                }
                out[size_t(i)*nc + k] = s;
            }
        }
    }

    //- The tables of a step onto the window faces: face / nbr are the store's face table and neighbour table (nSrc
    //  entries of nc components each); nbrRows: the value at the neighbour point of the window face (else at its
    //  centre).  One layer: the one table through the rows; two layers: the rows over [face ; nbr] (work: scratch)
    void applyTables
    (
        const double* face, const double* nbr, double* out, const int nc, const bool nbrRows, const bool bounded,
        std::vector<double>& work
    ) const
    {
        if (!twoLayer)
        {
            applyRows(rowStart, idx, w, nTgt, nbrRows ? nbr : face, out, nc, bounded);
            return;
        }
        const size_t m = size_t(nSrc)*nc;
        work.resize(2*m);
        std::copy(face, face + m, work.begin()); std::copy(nbr, nbr + m, work.begin() + m);
        if (nbrRows) applyRows(rowStartN, idxN, wN, nTgt, work.data(), out, nc, bounded);
        else applyRows(rowStart, idx, w, nTgt, work.data(), out, nc, bounded);
    }

    //- Host application of the face-centre rows (nc components per entry; src: one table, or with two layers the
    //  combined array of nIndexed() entries), in the stored order
    void apply(const double* src, double* out, int nc) const
    {
        for (label i = 0; i < nTgt; ++i)
        {
            for (int k = 0; k < nc; ++k)
            {
                double s = 0.0;
                for (int j = rowStart[i]; j < rowStart[i + 1]; ++j) s += w[j]*src[size_t(idx[j])*nc + k];
                out[size_t(i)*nc + k] = s;
            }
        }
    }

    //- A per-face constant of the source copied from the parent face
    void copyFromParent(const double* src, double* out, int nc) const
    {
        for (label i = 0; i < nTgt; ++i)
        {
            for (int k = 0; k < nc; ++k) out[size_t(i)*nc + k] = src[size_t(parent[i])*nc + k];
        }
    }

    void report(Ostream& os, const char* who) const
    {
        os  << who << ": spatial recipe " << mode << " (method " << method << "): " << nSrc << " source faces -> " << nTgtAll
            << " window faces, " << idx.size() << " entries (max " << maxRow << " per face), weight sums in [" << wSumMin
            << ", " << wSumMax << "], parent face within " << parentDistMax << ", built in " << buildSeconds << " s" << endl;
        if (method == "surface" && active())
        {
            os  << who << ": surface recipe: " << nExact << " faces on a source face, " << nAveraged << " averaged over their"
                << " source faces, " << nFitted << " fitted over the neighbourhood (" << nReduced << " without two directions, "
                << nOffPlane << " off the stencil's plane, " << nNearest << " nearest face only), weights in [" << wMin << ", "
                << wMax << "], largest reach " << tMax << " stencil extents" << endl;
            if (twoLayer)
            {
                os  << who << ": surface recipe, two layers (the store's nbrPoints): " << nCloud << " faces fitted over the"
                    << " face centres and the outside cell centres (" << nCloudBad << " of them still without three"
                    << " directions); rows of the neighbour points: weights in [" << wMinN << ", " << wMaxN
                    << "], largest sum of |weights| " << wAbsMaxN << " (face-centre rows " << wAbsMax << "), largest reach "
                    << tMaxN << endl;
            }
            if (nFar > 0)
            {
                os  << who << ": WARNING: " << nFar << " window faces are farther than 3 face sizes from every source face: the"
                    << " store's points are not where the window patch is (another geometry, or a rotating window that"
                    << " starts away from the position of the store's points)" << endl;
            }
        }
    }
};

}

#endif
