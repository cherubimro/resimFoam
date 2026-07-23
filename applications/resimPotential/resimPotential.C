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
    resimPotential

Group
    grpPreProcessingUtilities

Description
    Discrete vector-potential (A) codec for the mode-2 ghost-band velocity
    of a resimFoam extraction store: conservation-safe compression of the
    band U by storing one circulation per mesh edge instead of the velocity
    itself.

    The band cellZone (default: ghostCells) of the window case's polyMesh
    defines a chain complex

        edges --d1--> faces --d2--> cells,     d2.d1 = 0   (exactly)

    where d1 is the signed edge->face incidence (discrete curl) and d2 the
    signed face->cell incidence (discrete divergence).  Per stored frame:

      1. target face fluxes phi* are formed from the stored band velocity
         (face value = mean of the adjacent band-cell values, dotted with
         the face area vector Sf);
      2. A = argmin ||d1 A - phi*||_2 is fitted by LSQR (PETSc KSPLSQR).
         Starting from x0 = 0 the Krylov space lies in range(d1^T), so the
         converged solution is the minimum-norm one: a well-defined gauge.
         The least-squares residual is the non-divergence-free part of the
         interpolated flux, correctly discarded;
      3. A is quantized block-floating-point: blocks of B=64 values share a
         scale s_b = max|A_b|; each value becomes an m-bit signed mantissa
         q = round(A/s_b * L), L = 2^(m-1)-1 (round-half-even);
      4. the band velocity is reconstructed from the quantized curl,
         phi = d1 Aq, by Green-Gauss:  U_c = M_c^{-1} sum_f Sf phi_f  with
         M_c = sum_f Sf Sf^T, and written back into the store frames.

    Because d2.d1 = 0 holds algebraically, div(d1 Aq) is the rounding of an
    exactly-zero sum: the discrete divergence of the reconstruction stays at
    machine zero (~1e-15 relative) for ANY mantissa depth, while rounding
    the flux or the velocity directly (e.g. to float32) raises it to ~1e-7
    -- the level at which a divergence-locked band run crashes.  Stability
    is thereby decoupled from accuracy: only the velocity VALUE error grows
    as m shrinks.

    Band pressure carries no divergence constraint and is deliberately NOT
    handled here: quantize it directly with resimQuantize (the A12 + p8
    production recipe stores A via this tool and p via resimQuantize).

Usage
    resimPotential [-case dir] (-encode | -reconstruct | -roundtrip | -report)
                   [-mant bits[,bits...]] [-frames n|all] [-stride n]
                   [-store dir] [-zone name] [-lsqrTol tol] [-lsqrMaxIter n]
                   [-writePhi dir] [-diag dir]

    Exactly one mode is required:
      -encode       fit + quantize; write the A sidecar into each frame dir
      -reconstruct  read the A sidecars; overwrite the band U in each frame
      -roundtrip    encode + reconstruct in one pass (the production path)
      -report       read-only diagnostics: per-frame LSQR residual and a
                    divergence/error/size table over precision arms
                    (A-f64, A-f32, A-block-m per requested m, phi-f32)

    The store is <case>/constant/boundaryData/ghostCells by default; the
    frame files must be in binary writeFormat (the extraction default).

Notes
    Numerical parity: the geometry, target-flux, quantization and
    reconstruction kernels reproduce the retired numpy reference pipeline
    bit-for-bit (see the "numpy parity" comments); keep -ffp-contract=off.
    The LSQR fit itself is solver-dependent at the stopping-tolerance level
    (PETSc LSQR vs scipy LSMR); both converge on the normal-equations
    criterion ||d1^T r|| <= tol * ||d1|| * ||r||.

    PETSc is required at build time; at run time the fit (encode, roundtrip,
    report) exercises it, while -reconstruct never calls into PETSc.

\*---------------------------------------------------------------------------*/

#include "argList.H"
#include "Time.H"
#include "polyMesh.H"
#include "IOmanip.H"
#include "OSspecific.H"

#include <petscksp.h>

#include <algorithm>
#include <cfenv>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <fstream>
#include <limits>
#include <string>
#include <unordered_map>
#include <vector>

using namespace Foam;

// * * * * * * * * * * * * * * * * Constants * * * * * * * * * * * * * * * * //

//- Block size of the block-floating-point quantizer (fixed, matches the
//  validated A12 recipe and resimQuantize)
static constexpr label blockSize = 64;

//- Sidecar file name inside each frame directory
static const char* const sidecarName = "A";

//- Sidecar magic (8 bytes)
static const char sidecarMagic[8] =
    {'R','S','P','O','T','A','1','\n'};


// * * * * * * * * * * * * * * Small numeric helpers * * * * * * * * * * * * //

namespace
{

//- max(|x|) of a field
scalar maxAbs(const scalarField& x)
{
    scalar m = 0;
    forAll(x, i) { const scalar a = std::fabs(x[i]); if (a > m) m = a; }
    return m;
}

//- 2-norm (sequential accumulation; diagnostics only)
scalar norm2(const scalarField& x)
{
    scalar s = 0;
    forAll(x, i) s += x[i]*x[i];
    return std::sqrt(s);
}

//- median(|x|).  numpy parity: np.median averages the two middle values
//  for even n.
scalar medianAbs(const scalarField& x)
{
    if (x.empty()) return 0;
    std::vector<scalar> v(x.size());
    forAll(x, i) v[i] = std::fabs(x[i]);
    std::sort(v.begin(), v.end());
    const size_t n = v.size();
    if (n % 2)
    {
        return v[n/2];
    }
    return 0.5*(v[n/2 - 1] + v[n/2]);
}

//- Frobenius norm of an n x 3 field (diagnostics only)
scalar normF3(const List<vector>& x)
{
    scalar s = 0;
    forAll(x, i)
    {
        s += x[i].x()*x[i].x() + x[i].y()*x[i].y() + x[i].z()*x[i].z();
    }
    return std::sqrt(s);
}


// * * * * * * * * * * * * * * * Band complex  * * * * * * * * * * * * * * * //

//- The discrete chain complex of the ghost band:
//  d1 (band faces x band edges): signed edge circulation sums (curl),
//  d2 (band cells x band faces): signed face incidence (divergence),
//  with d2.d1 = 0 exactly.  All orderings are canonical and deterministic:
//    * band cells: cellZone label order (== ghost store frame order),
//    * band faces: ascending mesh face id,
//    * edges: first-encounter order over (face, in-face loop) traversal,
//    * CSR columns: sorted ascending per row (scipy tocsr canonical form).
struct BandComplex
{
    // Band cells in STORE ORDER (cellZone label order)
    labelList band;

    // Band faces, ascending mesh face id
    labelList bfaces;

    // Per band face: local band-cell index of owner / neighbour (-1 if
    // outside the band); boundary faces have no neighbour
    labelList ownerBand;
    labelList neighBand;

    // Face area vectors (numpy-parity Newell fan, NOT mesh.faceAreas())
    List<vector> Sf;

    // d1 CSR (nbf rows)
    labelList d1Start, d1Col;
    scalarField d1Val;

    // d2 CSR (ncells rows)
    labelList d2Start, d2Col;
    scalarField d2Val;

    // band<->interior interface faces (internal faces with exactly one
    // band cell), ascending; global ids and local band-face index
    labelList ifaceIds, ifaceLocal;

    // Green-Gauss reconstruction: incidence list (face-major: for each
    // band face its owner entry then its neighbour entry) and the
    // per-incidence weight w = M_c^{-1} Sf
    labelList incCell, incFace;
    List<vector> incW;

    label nCells() const { return band.size(); }
    label nFaces() const { return bfaces.size(); }
    label nEdges() const { return d1Start.empty() ? 0 : d1ColMax_ + 1; }

    label d1ColMax_ = -1;

    void build(const polyMesh& mesh, const word& zoneName);
    void buildGreenGauss();

    //- max |(d2.d1)_{ce}| over all products (exactness proof)
    scalar d2d1MaxAbs() const;

    //- phi* from band-cell velocities: face value = mean of adjacent band
    //  cells, dotted with Sf.  numpy parity: einsum('ij,ij->i').
    void targetFlux(const List<vector>& U, scalarField& phiT) const;

    //- phi = d1 A (per-row accumulation over ascending edge ids)
    void curl(const scalarField& A, scalarField& phi) const;

    //- div = d2 phi (per-row accumulation over ascending band-face ids)
    void div(const scalarField& phi, scalarField& d) const;

    //- U_c = M_c^{-1} sum_f Sf phi_f via the precomputed weights
    void reconstruct(const scalarField& phi, List<vector>& U) const;
};


void BandComplex::build(const polyMesh& mesh, const word& zoneName)
{
    const label zoneI = mesh.cellZones().findZoneID(zoneName);
    if (zoneI < 0)
    {
        FatalErrorInFunction
            << "cellZone '" << zoneName << "' not found in "
            << mesh.cellZones().names() << nl
            << "The window case must be built by resimInit -ghostCells."
            << exit(FatalError);
    }

    // Store order == cellZone label order (resimInit writes the zone and
    // the ghostCellMap from the same sorted source-cell traversal)
    band = mesh.cellZones()[zoneI];

    const labelList& owner = mesh.faceOwner();
    const labelList& neigh = mesh.faceNeighbour();
    const label nFaces = mesh.nFaces();
    const label nInt = mesh.nInternalFaces();

    // cell -> band position (-1 outside)
    labelList cellPos(mesh.nCells(), -1);
    forAll(band, i)
    {
        if (cellPos[band[i]] != -1)
        {
            FatalErrorInFunction
                << "duplicate cell " << band[i] << " in cellZone "
                << zoneName << exit(FatalError);
        }
        cellPos[band[i]] = i;
    }

    // Band faces: owner OR neighbour in the band; ascending face id
    labelList faceLocal(nFaces, -1);
    DynamicList<label> bf(nFaces/2);
    for (label f = 0; f < nFaces; ++f)
    {
        const bool oin = cellPos[owner[f]] >= 0;
        const bool nin = (f < nInt) && cellPos[neigh[f]] >= 0;
        if (oin || nin)
        {
            faceLocal[f] = bf.size();
            bf.append(f);
        }
    }
    bfaces.transfer(bf);
    const label nbf = bfaces.size();

    ownerBand.setSize(nbf);
    neighBand.setSize(nbf);
    forAll(bfaces, lf)
    {
        const label f = bfaces[lf];
        ownerBand[lf] = cellPos[owner[f]];
        neighBand[lf] = (f < nInt) ? cellPos[neigh[f]] : -1;
    }

    // Interface faces: internal, exactly one band cell; ascending
    {
        DynamicList<label> ids(nbf/4);
        for (label f = 0; f < nInt; ++f)
        {
            const bool oin = cellPos[owner[f]] >= 0;
            const bool nin = cellPos[neigh[f]] >= 0;
            if (oin != nin) ids.append(f);
        }
        ifaceIds.transfer(ids);
        ifaceLocal.setSize(ifaceIds.size());
        forAll(ifaceIds, i) ifaceLocal[i] = faceLocal[ifaceIds[i]];
    }

    // Face area vectors.
    // numpy parity (retired stage2_* pipeline): the centre is the plain
    // point average (sequential sum / n) and the area the fan
    //     Sf = 0.5 * sum_i (p_i - c) x (p_{i+1} - c)
    // for ALL n (no triangle special case).  This is NOT mesh.faceAreas():
    // OpenFOAM's face geometry uses a different (algebraically equal)
    // formula whose rounding differs in the last bits.
    const pointField& pts = mesh.points();
    const faceList& faces = mesh.faces();
    Sf.setSize(nbf);
    forAll(bfaces, lf)
    {
        const face& fc = faces[bfaces[lf]];
        const label n = fc.size();

        scalar cx = 0, cy = 0, cz = 0;
        for (label i = 0; i < n; ++i)
        {
            const point& p = pts[fc[i]];
            cx += p.x(); cy += p.y(); cz += p.z();
        }
        const scalar dn = scalar(n);
        cx /= dn; cy /= dn; cz /= dn;

        scalar sx = 0, sy = 0, sz = 0;
        for (label i = 0; i < n; ++i)
        {
            const point& pa = pts[fc[i]];
            const point& pb = pts[fc[(i + 1) % n]];
            const scalar ax = pa.x() - cx, ay = pa.y() - cy, az = pa.z() - cz;
            const scalar bx = pb.x() - cx, by = pb.y() - cy, bz = pb.z() - cz;
            sx += ay*bz - az*by;
            sy += az*bx - ax*bz;
            sz += ax*by - ay*bx;
        }
        Sf[lf] = vector(0.5*sx, 0.5*sy, 0.5*sz);
    }

    // d1: one circulation per edge; edge ids by first encounter over the
    // (ascending band face, in-face loop order) traversal; canonical edge
    // direction low-id -> high-id vertex, sign +1 when traversed that way.
    {
        std::unordered_map<uint64_t, label> edgeId;
        edgeId.reserve(4*size_t(nbf));

        d1Start.setSize(nbf + 1);
        DynamicList<label> cols(4*nbf);
        DynamicList<scalar> vals(4*nbf);

        // scratch for per-row canonical (ascending-column) sort
        std::vector<std::pair<label, scalar>> row;

        d1Start[0] = 0;
        forAll(bfaces, lf)
        {
            const face& fc = faces[bfaces[lf]];
            const label n = fc.size();
            row.clear();
            for (label i = 0; i < n; ++i)
            {
                const label a = fc[i];
                const label b = fc[(i + 1) % n];
                const label lo = (a < b) ? a : b;
                const label hi = (a < b) ? b : a;
                const scalar s = (a < b) ? 1.0 : -1.0;
                const uint64_t key =
                    (uint64_t(uint32_t(lo)) << 32) | uint64_t(uint32_t(hi));

                auto ins = edgeId.emplace(key, label(edgeId.size()));
                const label e = ins.first->second;
                if (e > d1ColMax_) d1ColMax_ = e;
                row.emplace_back(e, s);
            }
            // canonical CSR: sorted ascending columns (scipy tocsr)
            std::sort
            (
                row.begin(), row.end(),
                [](const auto& x, const auto& y){ return x.first < y.first; }
            );
            for (const auto& rc : row)
            {
                cols.append(rc.first);
                vals.append(rc.second);
            }
            d1Start[lf + 1] = cols.size();
        }
        d1Col.transfer(cols);
        d1Val.setSize(vals.size());
        forAll(d1Val, i) d1Val[i] = vals[i];
    }

    // d2: +1 owner, -1 neighbour; per cell the faces arrive ascending
    // (canonical CSR)
    {
        const label nc = band.size();
        labelList cnt(nc, Zero);
        forAll(bfaces, lf)
        {
            if (ownerBand[lf] >= 0) ++cnt[ownerBand[lf]];
            if (neighBand[lf] >= 0) ++cnt[neighBand[lf]];
        }
        d2Start.setSize(nc + 1);
        d2Start[0] = 0;
        for (label c = 0; c < nc; ++c) d2Start[c+1] = d2Start[c] + cnt[c];
        d2Col.setSize(d2Start[nc]);
        d2Val.setSize(d2Start[nc]);
        labelList fill(nc, Zero);
        forAll(bfaces, lf)
        {
            if (ownerBand[lf] >= 0)
            {
                const label c = ownerBand[lf];
                const label p = d2Start[c] + fill[c]++;
                d2Col[p] = lf; d2Val[p] = 1.0;
            }
            if (neighBand[lf] >= 0)
            {
                const label c = neighBand[lf];
                const label p = d2Start[c] + fill[c]++;
                d2Col[p] = lf; d2Val[p] = -1.0;
            }
        }
    }

    // Green-Gauss incidence (face-major: owner then neighbour), the order
    // in which the retired pipeline accumulated cell sums
    {
        DynamicList<label> ic(2*nbf), iface(2*nbf);
        forAll(bfaces, lf)
        {
            if (ownerBand[lf] >= 0) { ic.append(ownerBand[lf]); iface.append(lf); }
            if (neighBand[lf] >= 0) { ic.append(neighBand[lf]); iface.append(lf); }
        }
        incCell.transfer(ic);
        incFace.transfer(iface);
    }
}


void BandComplex::buildGreenGauss()
{
    const label nc = band.size();

    // M_c = sum Sf Sf^T accumulated in incidence order, then the retired
    // pipeline's relative regularization  M += I * 1e-12 * mean_c tr(M_c).
    // (numpy computed the mean with pairwise summation; the sequential sum
    // here differs by O(1e-16) RELATIVE ON THE 1e-12 EPSILON, i.e. an
    // O(1e-28) relative effect on U -- far below any acceptance floor.)
    List<FixedList<scalar, 9>> M(nc, FixedList<scalar, 9>(Zero));
    forAll(incCell, k)
    {
        const vector& s = Sf[incFace[k]];
        FixedList<scalar, 9>& m = M[incCell[k]];
        const scalar v[3] = {s.x(), s.y(), s.z()};
        for (int i = 0; i < 3; ++i)
            for (int j = 0; j < 3; ++j)
                m[3*i + j] += v[i]*v[j];
    }

    scalar trSum = 0;
    forAll(M, c) trSum += M[c][0] + M[c][4] + M[c][8];
    const scalar eps = 1e-12*(trSum/scalar(nc));
    forAll(M, c) { M[c][0] += eps; M[c][4] += eps; M[c][8] += eps; }

    // w = M^{-1} Sf per incidence.  3x3 inverse by adjugate/determinant
    // (numpy used LAPACK LU: identical to O(1e-16) relative, below the
    // acceptance floor; documented deviation).
    List<FixedList<scalar, 9>> Minv(nc);
    forAll(M, c)
    {
        const FixedList<scalar, 9>& m = M[c];
        const scalar a = m[0], b = m[1], cc = m[2];
        const scalar d = m[3], e = m[4], f = m[5];
        const scalar g = m[6], h = m[7], i = m[8];
        const scalar A0 =  (e*i - f*h);
        const scalar A1 = -(d*i - f*g);
        const scalar A2 =  (d*h - e*g);
        const scalar det = a*A0 + b*A1 + cc*A2;
        FixedList<scalar, 9>& inv = Minv[c];
        inv[0] = A0/det;
        inv[1] = -(b*i - cc*h)/det;
        inv[2] =  (b*f - cc*e)/det;
        inv[3] = A1/det;
        inv[4] =  (a*i - cc*g)/det;
        inv[5] = -(a*f - cc*d)/det;
        inv[6] = A2/det;
        inv[7] = -(a*h - b*g)/det;
        inv[8] =  (a*e - b*d)/det;
    }

    incW.setSize(incCell.size());
    forAll(incCell, k)
    {
        const FixedList<scalar, 9>& m = Minv[incCell[k]];
        const vector& s = Sf[incFace[k]];
        // numpy parity: einsum('kij,kj->ki') over the length-3 j axis uses
        // the same 2-way unrolled sum-of-products as the flux einsum:
        // (p0 + p2) + p1 (verified bitwise against numpy 1.26)
        incW[k] = vector
        (
            (m[0]*s.x() + m[2]*s.z()) + m[1]*s.y(),
            (m[3]*s.x() + m[5]*s.z()) + m[4]*s.y(),
            (m[6]*s.x() + m[8]*s.z()) + m[7]*s.y()
        );
    }
}


scalar BandComplex::d2d1MaxAbs() const
{
    // sparse product row by row with a dense accumulator over edges
    const label nE = nEdges();
    scalarField acc(nE, Zero);
    DynamicList<label> touched(256);
    scalar worst = 0;

    for (label c = 0; c < nCells(); ++c)
    {
        touched.clear();
        for (label p = d2Start[c]; p < d2Start[c+1]; ++p)
        {
            const label lf = d2Col[p];
            const scalar s2 = d2Val[p];
            for (label q = d1Start[lf]; q < d1Start[lf+1]; ++q)
            {
                const label e = d1Col[q];
                if (acc[e] == 0) touched.append(e);
                acc[e] += s2*d1Val[q];
            }
        }
        for (const label e : touched)
        {
            const scalar a = std::fabs(acc[e]);
            if (a > worst) worst = a;
            acc[e] = 0;
        }
    }
    return worst;
}


void BandComplex::targetFlux(const List<vector>& U, scalarField& phiT) const
{
    const label nbf = bfaces.size();
    phiT.setSize(nbf);
    for (label lf = 0; lf < nbf; ++lf)
    {
        const label oc = ownerBand[lf];
        const label nc = neighBand[lf];
        scalar ux, uy, uz;
        if (oc >= 0 && nc >= 0)
        {
            // numpy parity: 0.5*(U[oc]+U[nc]) -- add THEN halve
            ux = 0.5*(U[oc].x() + U[nc].x());
            uy = 0.5*(U[oc].y() + U[nc].y());
            uz = 0.5*(U[oc].z() + U[nc].z());
        }
        else if (oc >= 0)
        {
            ux = U[oc].x(); uy = U[oc].y(); uz = U[oc].z();
        }
        else
        {
            ux = U[nc].x(); uy = U[nc].y(); uz = U[nc].z();
        }
        const vector& s = Sf[lf];
        // numpy parity: einsum('ij,ij->i') over a length-3 contiguous
        // axis uses the 2-way unrolled sum-of-products
        //     acc0 = p0; acc1 = p1; acc0 += p2; result = acc0 + acc1
        // i.e. (p0 + p2) + p1 -- verified bitwise against numpy 1.26
        // (NOT left-to-right).
        phiT[lf] = (ux*s.x() + uz*s.z()) + uy*s.y();
    }
}


void BandComplex::curl(const scalarField& A, scalarField& phi) const
{
    const label nbf = bfaces.size();
    phi.setSize(nbf);
    for (label lf = 0; lf < nbf; ++lf)
    {
        scalar s = 0;
        for (label p = d1Start[lf]; p < d1Start[lf+1]; ++p)
        {
            s += d1Val[p]*A[d1Col[p]];
        }
        phi[lf] = s;
    }
}


void BandComplex::div(const scalarField& phi, scalarField& d) const
{
    const label nc = band.size();
    d.setSize(nc);
    for (label c = 0; c < nc; ++c)
    {
        scalar s = 0;
        for (label p = d2Start[c]; p < d2Start[c+1]; ++p)
        {
            s += d2Val[p]*phi[d2Col[p]];
        }
        d[c] = s;
    }
}


void BandComplex::reconstruct(const scalarField& phi, List<vector>& U) const
{
    U.setSize(band.size());
    forAll(U, c) U[c] = vector::zero;
    // face-ascending accumulation per cell component: identical add order
    // to the retired pipeline's canonical CSR (R @ phi) matvec
    forAll(incCell, k)
    {
        const label c = incCell[k];
        const scalar p = phi[incFace[k]];
        U[c].x() += incW[k].x()*p;
        U[c].y() += incW[k].y()*p;
        U[c].z() += incW[k].z()*p;
    }
}


// * * * * * * * * * * * * Block-float quantization * * * * * * * * * * * * //

//- Block-floating-point quantization of A.
//  numpy parity (stage2 quant()): pad to blocks of 64 with zeros;
//  s_b = max|block| (0 -> 1); L = 2^(m-1)-1; q = round(x/s*L) with
//  round-half-even (np.round == rint under FE_TONEAREST -- use
//  std::nearbyint, NOT std::round); dequant x^ = (q/L)*s.
struct Quantized
{
    label mant = 0;              // 0 = lossless (raw f64)
    std::vector<int32_t> q;      // mantissas (empty when mant == 0)
    std::vector<double> scales;  // per-block scales
    scalarField raw;             // only for mant == 0

    void quantize(const scalarField& A, const label m)
    {
        mant = m;
        if (m == 0)
        {
            raw = A;
            q.clear();
            scales.clear();
            return;
        }
        const label n = A.size();
        const label nBlocks = (n + blockSize - 1)/blockSize;
        q.resize(n);
        scales.resize(nBlocks);
        const double L = double((label(1) << (m - 1)) - 1);
        for (label b = 0; b < nBlocks; ++b)
        {
            const label i0 = b*blockSize;
            const label i1 = std::min(n, i0 + blockSize);
            double sc = 0;
            for (label i = i0; i < i1; ++i)
            {
                const double a = std::fabs(A[i]);
                if (a > sc) sc = a;
            }
            if (sc == 0) sc = 1;
            scales[b] = sc;
            for (label i = i0; i < i1; ++i)
            {
                q[i] = int32_t(std::nearbyint((A[i]/sc)*L));
            }
        }
    }

    void dequantize(scalarField& A) const
    {
        if (mant == 0)
        {
            A = raw;
            return;
        }
        const label n = q.size();
        A.setSize(n);
        const double L = double((label(1) << (mant - 1)) - 1);
        for (label i = 0; i < n; ++i)
        {
            // numpy parity: (q/L)*s
            A[i] = (double(q[i])/L)*scales[i/blockSize];
        }
    }
};


// * * * * * * * * * * * * * * Sidecar file format * * * * * * * * * * * * * //

// Little-endian binary (matching the store's own binary frames):
//   0   8  magic "RSPOTA1\n"
//   8   4  int32  mant (0 = raw float64 A, no scales/mantissas)
//   12  4  int32  blockSize (64)
//   16  8  int64  nEdges
//   24  8  int64  nBlocks
//   32  8  int64  nBandFaces  (mesh signature)
//   40  8  int64  nBandCells  (mesh signature)
//   48  8  int64  payload bytes (packed mantissas, or 8*nEdges when mant=0)
//   56  8  reserved (zero)
//   64      scales: nBlocks x float64
//           mantissas: MSB-first m-bit codes of (q + 2^(m-1)),
//           zero-padded to a whole byte
// Deterministic: no timestamps, no environment-dependent content.

void putLE(char* p, uint64_t v, int nb)
{
    for (int i = 0; i < nb; ++i) p[i] = char((v >> (8*i)) & 0xFF);
}

uint64_t getLE(const char* p, int nb)
{
    uint64_t v = 0;
    for (int i = 0; i < nb; ++i) v |= uint64_t(uint8_t(p[i])) << (8*i);
    return v;
}


label sidecarBytes(const label nEdges, const label m)
{
    if (m == 0) return 64 + 8*nEdges;
    const label nBlocks = (nEdges + blockSize - 1)/blockSize;
    const label packed = (nEdges*m + 7)/8;
    return 64 + 8*nBlocks + packed;
}


void writeSidecar
(
    const fileName& path,
    const Quantized& Q,
    const label nEdges,
    const label nBandFaces,
    const label nBandCells
)
{
    std::string buf;
    {
        char hdr[64];
        std::memset(hdr, 0, 64);
        std::memcpy(hdr, sidecarMagic, 8);
        putLE(hdr + 8, uint64_t(Q.mant), 4);
        putLE(hdr + 12, uint64_t(blockSize), 4);
        putLE(hdr + 16, uint64_t(nEdges), 8);
        putLE(hdr + 24, uint64_t(Q.scales.size()), 8);
        putLE(hdr + 32, uint64_t(nBandFaces), 8);
        putLE(hdr + 40, uint64_t(nBandCells), 8);
        const label payload =
            (Q.mant == 0) ? 8*nEdges : (nEdges*Q.mant + 7)/8;
        putLE(hdr + 48, uint64_t(payload), 8);
        buf.assign(hdr, 64);
    }

    if (Q.mant == 0)
    {
        buf.append
        (
            reinterpret_cast<const char*>(Q.raw.cdata()),
            8*size_t(Q.raw.size())
        );
    }
    else
    {
        buf.append
        (
            reinterpret_cast<const char*>(Q.scales.data()),
            8*Q.scales.size()
        );
        // MSB-first bit packing
        const uint32_t offset = 1u << (Q.mant - 1);
        uint32_t acc = 0;
        int nbits = 0;
        std::string packed;
        packed.reserve((Q.q.size()*Q.mant + 7)/8);
        for (const int32_t qi : Q.q)
        {
            const uint32_t v = uint32_t(qi + int32_t(offset))
                & ((1u << Q.mant) - 1);
            acc = (acc << Q.mant) | v;
            nbits += Q.mant;
            while (nbits >= 8)
            {
                nbits -= 8;
                packed.push_back(char((acc >> nbits) & 0xFF));
            }
        }
        if (nbits > 0)
        {
            packed.push_back(char((acc << (8 - nbits)) & 0xFF));
        }
        buf.append(packed);
    }

    std::ofstream os(path.c_str(), std::ios::binary | std::ios::trunc);
    if (!os)
    {
        FatalErrorInFunction
            << "cannot write sidecar " << path << exit(FatalError);
    }
    os.write(buf.data(), buf.size());
    os.close();
    if (!os)
    {
        FatalErrorInFunction
            << "short write on sidecar " << path << exit(FatalError);
    }
}


void readSidecar
(
    const fileName& path,
    const label nEdges,
    const label nBandFaces,
    const label nBandCells,
    Quantized& Q
)
{
    std::ifstream is(path.c_str(), std::ios::binary);
    if (!is)
    {
        FatalErrorInFunction
            << "cannot read sidecar " << path << nl
            << "(run resimPotential -encode first)" << exit(FatalError);
    }
    std::string buf
    (
        (std::istreambuf_iterator<char>(is)),
        std::istreambuf_iterator<char>()
    );
    if (buf.size() < 64 || std::memcmp(buf.data(), sidecarMagic, 8) != 0)
    {
        FatalErrorInFunction
            << path << " is not a resimPotential A sidecar"
            << exit(FatalError);
    }
    const label m = label(getLE(buf.data() + 8, 4));
    const label bs = label(getLE(buf.data() + 12, 4));
    const label ne = label(getLE(buf.data() + 16, 8));
    const label nb = label(getLE(buf.data() + 24, 8));
    const label nbfSig = label(getLE(buf.data() + 32, 8));
    const label ncSig = label(getLE(buf.data() + 40, 8));
    const label payload = label(getLE(buf.data() + 48, 8));

    if (ne != nEdges || nbfSig != nBandFaces || ncSig != nBandCells)
    {
        FatalErrorInFunction
            << path << " was encoded for a different band complex:" << nl
            << "  sidecar: edges " << ne << " faces " << nbfSig
            << " cells " << ncSig << nl
            << "  mesh:    edges " << nEdges << " faces " << nBandFaces
            << " cells " << nBandCells << exit(FatalError);
    }
    if (m != 0 && (m < 2 || m > 16 || bs != blockSize))
    {
        FatalErrorInFunction
            << path << ": unsupported mant " << m << " / block " << bs
            << exit(FatalError);
    }

    Q.mant = m;
    if (m == 0)
    {
        if (label(buf.size()) < 64 + 8*nEdges || payload != 8*nEdges)
        {
            FatalErrorInFunction
                << path << " truncated" << exit(FatalError);
        }
        Q.raw.setSize(nEdges);
        std::memcpy(Q.raw.data(), buf.data() + 64, 8*size_t(nEdges));
        Q.q.clear();
        Q.scales.clear();
        return;
    }

    const label expBlocks = (nEdges + blockSize - 1)/blockSize;
    const label packedBytes = (nEdges*m + 7)/8;
    if
    (
        nb != expBlocks
     || payload != packedBytes
     || label(buf.size()) < 64 + 8*nb + packedBytes
    )
    {
        FatalErrorInFunction
            << path << " truncated or inconsistent" << exit(FatalError);
    }

    Q.scales.resize(nb);
    std::memcpy(Q.scales.data(), buf.data() + 64, 8*size_t(nb));

    Q.q.resize(nEdges);
    const char* p = buf.data() + 64 + 8*nb;
    const int32_t offset = int32_t(1) << (m - 1);
    uint32_t acc = 0;
    int nbits = 0;
    size_t ip = 0;
    for (label i = 0; i < nEdges; ++i)
    {
        while (nbits < m)
        {
            acc = (acc << 8) | uint8_t(p[ip++]);
            nbits += 8;
        }
        nbits -= m;
        const uint32_t v = (acc >> nbits) & ((1u << m) - 1);
        Q.q[i] = int32_t(v) - offset;
    }
}


// * * * * * * * * * * * * Store frame file handling * * * * * * * * * * * * //

//- Read a whole file into a byte string
bool slurp(const fileName& path, std::string& bytes)
{
    std::ifstream is(path.c_str(), std::ios::binary);
    if (!is) return false;
    bytes.assign
    (
        (std::istreambuf_iterator<char>(is)),
        std::istreambuf_iterator<char>()
    );
    return true;
}


//- Locate the binary list payload: first occurrence of "\n<digits>\n("
//  (the count line of the OpenFOAM binary List), matching the retired
//  pipeline's regex.  Returns count and the payload byte offset.
bool findListPayload
(
    const std::string& b,
    label& count,
    size_t& payloadStart
)
{
    const size_t n = b.size();
    for (size_t i = 0; i + 2 < n; ++i)
    {
        if (b[i] != '\n') continue;
        size_t j = i + 1;
        if (!std::isdigit(static_cast<unsigned char>(b[j]))) continue;
        uint64_t v = 0;
        while (j < n && std::isdigit(static_cast<unsigned char>(b[j])))
        {
            v = v*10 + uint64_t(b[j] - '0');
            ++j;
        }
        if (j + 1 < n && b[j] == '\n' && b[j+1] == '(')
        {
            count = label(v);
            payloadStart = j + 2;
            return true;
        }
    }
    return false;
}


//- Read the band U of one frame (binary store).  Keeps the surrounding
//  bytes so the payload can be spliced back verbatim.
struct FrameU
{
    std::string bytes;
    size_t payloadStart = 0;
    label count = 0;

    void read(const fileName& path, const label nExpected)
    {
        if (!slurp(path, bytes))
        {
            FatalErrorInFunction
                << "cannot read frame field " << path << exit(FatalError);
        }
        if (bytes.find("format      binary") == std::string::npos
         && bytes.find("format binary") == std::string::npos)
        {
            FatalErrorInFunction
                << path << " is not a binary-format store frame." << nl
                << "resimPotential handles the production binary store "
                << "(extraction writeFormat binary, the default)."
                << exit(FatalError);
        }
        if (!findListPayload(bytes, count, payloadStart))
        {
            FatalErrorInFunction
                << "no binary list payload found in " << path
                << exit(FatalError);
        }
        if (count != nExpected)
        {
            FatalErrorInFunction
                << path << " holds " << count << " cells; the "
                << "band cellZone has " << nExpected << nl
                << "(store and window case are inconsistent)"
                << exit(FatalError);
        }
        if (bytes.size() < payloadStart + 24*size_t(count))
        {
            FatalErrorInFunction
                << path << " truncated" << exit(FatalError);
        }
    }

    void get(List<vector>& U) const
    {
        U.setSize(count);
        std::memcpy
        (
            reinterpret_cast<char*>(U.data()),
            bytes.data() + payloadStart,
            24*size_t(count)
        );
    }

    //- Splice a new payload and rewrite the file (head and tail verbatim)
    void splice(const fileName& path, const List<vector>& U) const
    {
        std::string out;
        out.reserve(bytes.size());
        out.append(bytes, 0, payloadStart);
        out.append
        (
            reinterpret_cast<const char*>(U.cdata()),
            24*size_t(U.size())
        );
        out.append(bytes, payloadStart + 24*size_t(count), std::string::npos);

        const fileName tmp(path + ".resimPotential~");
        std::ofstream os(tmp.c_str(), std::ios::binary | std::ios::trunc);
        if (!os)
        {
            FatalErrorInFunction
                << "cannot write " << tmp << exit(FatalError);
        }
        os.write(out.data(), out.size());
        os.close();
        if (!os || std::rename(tmp.c_str(), path.c_str()) != 0)
        {
            FatalErrorInFunction
                << "cannot replace " << path << exit(FatalError);
        }
    }
};


//- Dump a raw little-endian float64 array (diagnostics)
void dumpF64(const fileName& path, const scalarField& x)
{
    std::ofstream os(path.c_str(), std::ios::binary | std::ios::trunc);
    os.write(reinterpret_cast<const char*>(x.cdata()), 8*size_t(x.size()));
    if (!os)
    {
        FatalErrorInFunction << "cannot write " << path << exit(FatalError);
    }
}


// * * * * * * * * * * * * * * * LSQR (PETSc)  * * * * * * * * * * * * * * * //

#define PCHK(call)                                                            \
    {                                                                         \
        const PetscErrorCode ierr_ = (call);                                  \
        if (ierr_)                                                            \
        {                                                                     \
            FatalErrorInFunction                                              \
                << "PETSc error " << label(ierr_) << " in " << #call          \
                << exit(FatalError);                                          \
        }                                                                     \
    }

//- min ||d1 A - b||_2 by PETSc KSPLSQR (PCNONE, x0 = 0 => minimum-norm
//  gauge).  Convergence: KSPLSQRConvergedDefault's normal-equations
//  criterion ||d1^T r|| < rtol ||d1|| ||r|| -- the same family as scipy
//  lsmr's atol test.  Deterministic: sequential PETSc objects only, no
//  KSPSetFromOptions (environment cannot alter the solve).
class LsqrFit
{
    Mat A_ = nullptr;
    Vec b_ = nullptr, x_ = nullptr;
    KSP ksp_ = nullptr;
    label nRows_ = 0, nCols_ = 0;
    bool petscInitHere_ = false;

public:

    void init
    (
        const BandComplex& bc,
        const scalar rtol,
        const label maxIter
    )
    {
        PetscBool inited = PETSC_FALSE;
        PCHK(PetscInitialized(&inited));
        if (!inited)
        {
            PCHK(PetscInitializeNoArguments());
            petscInitHere_ = true;
        }

        nRows_ = bc.nFaces();
        nCols_ = bc.nEdges();

        std::vector<PetscInt> nnz(nRows_);
        for (label r = 0; r < nRows_; ++r)
        {
            nnz[r] = PetscInt(bc.d1Start[r+1] - bc.d1Start[r]);
        }
        PCHK(MatCreateSeqAIJ
        (
            PETSC_COMM_SELF,
            PetscInt(nRows_), PetscInt(nCols_),
            0, nnz.data(), &A_
        ));
        std::vector<PetscInt> cbuf;
        std::vector<PetscScalar> vbuf;
        for (label r = 0; r < nRows_; ++r)
        {
            const label p0 = bc.d1Start[r], p1 = bc.d1Start[r+1];
            cbuf.clear(); vbuf.clear();
            for (label p = p0; p < p1; ++p)
            {
                cbuf.push_back(PetscInt(bc.d1Col[p]));
                vbuf.push_back(PetscScalar(bc.d1Val[p]));
            }
            const PetscInt pr = r;
            PCHK(MatSetValues
            (
                A_, 1, &pr, PetscInt(cbuf.size()),
                cbuf.data(), vbuf.data(), INSERT_VALUES
            ));
        }
        PCHK(MatAssemblyBegin(A_, MAT_FINAL_ASSEMBLY));
        PCHK(MatAssemblyEnd(A_, MAT_FINAL_ASSEMBLY));

        PCHK(VecCreateSeq(PETSC_COMM_SELF, PetscInt(nRows_), &b_));
        PCHK(VecCreateSeq(PETSC_COMM_SELF, PetscInt(nCols_), &x_));

        PCHK(KSPCreate(PETSC_COMM_SELF, &ksp_));
        PCHK(KSPSetOperators(ksp_, A_, A_));
        PCHK(KSPSetType(ksp_, KSPLSQR));
        PC pc;
        PCHK(KSPGetPC(ksp_, &pc));
        PCHK(PCSetType(pc, PCNONE));
        PCHK(KSPSetTolerances
        (
            ksp_, PetscReal(rtol), 1e-50, PETSC_DEFAULT, PetscInt(maxIter)
        ));
    }

    //- Solve; returns iteration count
    label solve(const scalarField& rhs, scalarField& sol)
    {
        PetscScalar* arr = nullptr;
        PCHK(VecGetArray(b_, &arr));
        for (label i = 0; i < nRows_; ++i) arr[i] = rhs[i];
        PCHK(VecRestoreArray(b_, &arr));

        PCHK(VecZeroEntries(x_));
        PCHK(KSPSolve(ksp_, b_, x_));

        KSPConvergedReason reason;
        PCHK(KSPGetConvergedReason(ksp_, &reason));
        if (reason < 0)
        {
            FatalErrorInFunction
                << "KSPLSQR diverged, reason " << label(reason)
                << exit(FatalError);
        }

        PetscInt its = 0;
        PCHK(KSPGetIterationNumber(ksp_, &its));

        const PetscScalar* xa = nullptr;
        PCHK(VecGetArrayRead(x_, &xa));
        sol.setSize(nCols_);
        for (label i = 0; i < nCols_; ++i) sol[i] = xa[i];
        PCHK(VecRestoreArrayRead(x_, &xa));

        return label(its);
    }

    ~LsqrFit()
    {
        if (ksp_) KSPDestroy(&ksp_);
        if (b_) VecDestroy(&b_);
        if (x_) VecDestroy(&x_);
        if (A_) MatDestroy(&A_);
        if (petscInitHere_) PetscFinalize();
    }
};

} // End anonymous namespace


// * * * * * * * * * * * * * * * * * main  * * * * * * * * * * * * * * * * * //

int main(int argc, char *argv[])
{
    argList::addNote
    (
        "Discrete vector-potential codec for the mode-2 ghost-band velocity\n"
        "of a resimFoam store.  Builds the band chain complex (d2.d1 = 0),\n"
        "fits curl A = phi* per frame by LSQR (min-norm gauge), quantizes A\n"
        "block-floating-point, and reconstructs the band U = curl A by\n"
        "Green-Gauss: the divergence of the reconstruction stays at machine\n"
        "zero for any mantissa depth.  Band p is NOT handled here: quantize\n"
        "it directly with resimQuantize (A12 + p8 production recipe).\n"
        "See also resimQuantize(1) and resimStatic(1)."
    );

    argList::noParallel();
    argList::noFunctionObjects();

    argList::addBoolOption
    (
        "encode",
        "Fit + quantize A; write the 'A' sidecar into each frame directory"
    );
    argList::addBoolOption
    (
        "reconstruct",
        "Read the 'A' sidecars and overwrite the band U in each frame"
    );
    argList::addBoolOption
    (
        "roundtrip",
        "encode + reconstruct in one pass (the production path)"
    );
    argList::addBoolOption
    (
        "report",
        "Read-only: per-frame residual, divergence/error/size table "
        "(A-f64, A-f32, A-block-m, phi-f32 arms)"
    );
    argList::addOption
    (
        "mant", "bits[,bits...]",
        "Mantissa depth (0 = lossless float64, else 2..16; default 12 = "
        "the validated A12).  -report accepts a comma-separated list"
    );
    argList::addOption
    (
        "frames", "n|all",
        "Process only the first n frames (default: all)"
    );
    argList::addOption
    (
        "stride", "n",
        "Take every n-th frame of the store (default: 1)"
    );
    argList::addOption
    (
        "store", "dir",
        "Store directory holding the <time>/U frames "
        "(default: <case>/constant/boundaryData/ghostCells)"
    );
    argList::addOption
    (
        "zone", "name",
        "Band cellZone name in the case polyMesh (default: ghostCells)"
    );
    argList::addOption
    (
        "lsqrTol", "tol",
        "LSQR normal-equations relative tolerance (default: 1e-13; the "
        "achieved level then matches scipy lsmr at atol 1e-12, whose "
        "estimated-norm test stops later than PETSc's at equal nominal tol)"
    );
    argList::addOption
    (
        "lsqrMaxIter", "n",
        "LSQR iteration cap (default: 4000)"
    );
    argList::addOption
    (
        "writePhi", "dir",
        "Also export the interface fluxes of the (quantized) curl: "
        "ghostInteriorFaceIDs.txt, frames.txt, phi_<time>.bin"
    );
    argList::addOption
    (
        "diag", "dir",
        "Dump per-frame diagnostics: phiTarget_<time>.bin and "
        "Afit_<time>.f64.bin (raw little-endian float64)"
    );

    #include "setRootCase.H"

    // numpy-parity rounding: nearbyint under round-to-nearest-even
    std::fesetround(FE_TONEAREST);

    #include "createTime.H"
    #include "createPolyMesh.H"

    // ---- mode selection
    const bool modeEncode = args.found("encode");
    const bool modeReconstruct = args.found("reconstruct");
    const bool modeRoundtrip = args.found("roundtrip");
    const bool modeReport = args.found("report");
    if
    (
        label(modeEncode) + label(modeReconstruct)
      + label(modeRoundtrip) + label(modeReport) != 1
    )
    {
        FatalErrorInFunction
            << "exactly one of -encode | -reconstruct | -roundtrip | -report "
            << "is required (see -help)" << exit(FatalError);
    }

    const bool doFit = modeEncode || modeRoundtrip || modeReport;
    const bool doWriteSidecar = modeEncode || modeRoundtrip;
    const bool doWriteU = modeReconstruct || modeRoundtrip;

    // ---- options
    labelList mants;
    {
        const string mantStr = args.getOrDefault<string>("mant", "12");
        DynamicList<label> ml;
        std::stringstream ss(mantStr);
        std::string tok;
        while (std::getline(ss, tok, ','))
        {
            if (tok.empty()) continue;
            ml.append(label(std::atoi(tok.c_str())));
        }
        mants.transfer(ml);
        if (mants.empty())
        {
            FatalErrorInFunction
                << "empty -mant list" << exit(FatalError);
        }
        for (const label m : mants)
        {
            if (m != 0 && (m < 2 || m > 16))
            {
                FatalErrorInFunction
                    << "-mant " << m << " out of range (0 or 2..16)"
                    << exit(FatalError);
            }
        }
        if (!modeReport && mants.size() != 1)
        {
            FatalErrorInFunction
                << "a -mant list is only meaningful with -report"
                << exit(FatalError);
        }
    }
    const label mant = mants[0];

    label maxFrames = labelMax;
    {
        const string fs = args.getOrDefault<string>("frames", "all");
        if (fs != "all")
        {
            maxFrames = label(std::atoi(fs.c_str()));
            if (maxFrames <= 0)
            {
                FatalErrorInFunction
                    << "-frames must be a positive count or 'all'"
                    << exit(FatalError);
            }
        }
    }
    const label stride = args.getOrDefault<label>("stride", 1);
    if (stride < 1)
    {
        FatalErrorInFunction << "-stride must be >= 1" << exit(FatalError);
    }

    const word zoneName = args.getOrDefault<word>("zone", "ghostCells");
    const scalar lsqrTol = args.getOrDefault<scalar>("lsqrTol", 1e-13);
    const label lsqrMaxIter = args.getOrDefault<label>("lsqrMaxIter", 4000);

    fileName storeDir = args.getOrDefault<fileName>
    (
        "store",
        fileName("constant")/"boundaryData"/"ghostCells"
    );
    if (!storeDir.isAbsolute())
    {
        storeDir = args.globalPath()/storeDir;
    }
    storeDir.clean();
    if (!isDir(storeDir))
    {
        FatalErrorInFunction
            << "store directory not found: " << storeDir << nl
            << "(expected the resimExtract ghost-band store)"
            << exit(FatalError);
    }

    fileName phiDir, diagDir;
    const bool doWritePhi = args.readIfPresent("writePhi", phiDir);
    const bool doDiag = args.readIfPresent("diag", diagDir);
    if (doWritePhi && modeReconstruct)
    {
        FatalErrorInFunction
            << "-writePhi needs the fit (use -encode/-roundtrip/-report)"
            << exit(FatalError);
    }
    if (doWritePhi) mkDir(phiDir);
    if (doDiag) mkDir(diagDir);

    // ---- band complex
    Info<< "Band complex from cellZone '" << zoneName << "':" << endl;
    BandComplex bc;
    bc.build(mesh, zoneName);
    bc.buildGreenGauss();
    Info<< "    band cells      " << bc.nCells() << nl
        << "    band faces      " << bc.nFaces() << nl
        << "    band edges      " << bc.nEdges() << nl
        << "    interface faces " << bc.ifaceIds.size() << nl
        << "    edge/cell DOF   "
        << scalar(bc.nEdges())/scalar(3*bc.nCells()) << endl;

    const scalar d2d1 = bc.d2d1MaxAbs();
    Info<< "    max |d2.d1|     " << d2d1
        << (d2d1 == 0 ? "  (chain complex exact)" : "  (NOT exact!)")
        << endl;
    if (d2d1 != 0)
    {
        FatalErrorInFunction
            << "d2.d1 != 0: the band complex is inconsistent"
            << exit(FatalError);
    }

    // ---- frames
    List<word> frames;
    {
        fileNameList dirs = readDir(storeDir, fileName::DIRECTORY);
        DynamicList<Tuple2<scalar, word>> tv(dirs.size());
        forAll(dirs, i)
        {
            const fileName& d = dirs[i];
            // match the retired pipeline's ^[0-9] frame-dir filter
            if (d.empty() || !std::isdigit((unsigned char)d[0])) continue;
            scalar v;
            if (readScalar(d, v))
            {
                tv.append(Tuple2<scalar, word>(v, word(d)));
            }
        }
        std::stable_sort
        (
            tv.begin(), tv.end(),
            [](const Tuple2<scalar, word>& a, const Tuple2<scalar, word>& b)
            {
                return
                    a.first() < b.first()
                 || (a.first() == b.first() && a.second() < b.second());
            }
        );
        DynamicList<word> keep(tv.size());
        for (label i = 0; i < tv.size(); i += stride)
        {
            if (keep.size() >= maxFrames) break;
            keep.append(tv[i].second());
        }
        frames.transfer(keep);
    }
    if (frames.empty())
    {
        FatalErrorInFunction
            << "no frame directories under " << storeDir << exit(FatalError);
    }
    Info<< nl << frames.size() << " frame(s) selected under " << storeDir
        << nl << endl;

    // ---- LSQR
    LsqrFit lsqr;
    if (doFit)
    {
        lsqr.init(bc, lsqrTol, lsqrMaxIter);
        Info<< "LSQR (PETSc KSPLSQR): rtol " << lsqrTol
            << ", maxIter " << lsqrMaxIter
            << "  [||d1^T r|| < rtol ||d1|| ||r||]" << nl << endl;
    }

    // ---- writePhi statics (plain text, one value per line, matching the
    //      retired pipeline's np.savetxt layout)
    std::ofstream framesTxt;
    if (doWritePhi)
    {
        std::ofstream ids
        (
            (phiDir/"ghostInteriorFaceIDs.txt").c_str(),
            std::ios::trunc
        );
        forAll(bc.ifaceIds, i) ids << bc.ifaceIds[i] << '\n';
        framesTxt.open((phiDir/"frames.txt").c_str(), std::ios::trunc);
    }

    // ---- per-frame work
    scalar meanUerr = 0, worstDiv = 0, worstResid = 0;
    label nUerr = 0;

    // report accumulators: per arm sums of div and uerr
    List<word> armNames;
    if (modeReport)
    {
        DynamicList<word> an;
        an.append("A-f64");
        an.append("A-f32");
        for (const label m : mants)
        {
            if (m != 0) an.append(word("A-b" + Foam::name(m)));
        }
        an.append("phi-f32");
        armNames.transfer(an);
    }
    scalarField armDivMax(armNames.size(), Zero);
    scalarField armDivMaxN(armNames.size(), Zero);
    scalarField armUerrSum(armNames.size(), Zero);

    forAll(frames, k)
    {
        const word& t = frames[k];
        const fileName frameDir = storeDir/t;
        const fileName uPath = frameDir/"U";

        FrameU fu;
        fu.read(uPath, bc.nCells());
        List<vector> Ustore;
        fu.get(Ustore);

        scalarField phiT;
        bc.targetFlux(Ustore, phiT);
        const scalar phiMed = medianAbs(phiT);
        const scalar phiNorm = norm2(phiT);

        if (doDiag)
        {
            dumpF64(diagDir/("phiTarget_" + t + ".bin"), phiT);
        }

        scalarField A;
        label its = 0;
        if (doFit)
        {
            its = lsqr.solve(phiT, A);
            if (doDiag)
            {
                dumpF64(diagDir/("Afit_" + t + ".f64.bin"), A);
            }
        }

        if (modeReport)
        {
            // residual of the fit
            scalarField phiFit;
            bc.curl(A, phiFit);
            scalarField r(phiFit - phiT);
            const scalar relres = norm2(r)/phiNorm;
            if (relres > worstResid) worstResid = relres;

            // interface pinned-vs-raw change
            scalar pinNum = 0, pinDen = 0;
            forAll(bc.ifaceLocal, i)
            {
                const label lf = bc.ifaceLocal[i];
                const scalar d = phiFit[lf] - phiT[lf];
                pinNum += d*d;
                pinDen += phiT[lf]*phiT[lf];
            }

            Info<< "frame " << t
                << ":  lsqr its " << its
                << ", ||d1A-phi*||/||phi*|| " << relres
                << ", iface pin-vs-raw "
                << std::sqrt(pinNum)/std::sqrt(pinDen) << nl;
            Info<< "    arm        div/med|phi*|   div/max|phi*|   "
                << "U-err (rel)     sidecar bytes" << nl;

            // Two normalizations of the same max|d2 phi|: the retired
            // pipeline's median|phi*| (grading-sensitive: a graded band
            // inflates it by max|phi|/median|phi|) and max|phi*| (the
            // uniform-band figure the ~1e-15 claim refers to).
            const scalar phiMax = maxAbs(phiT);
            const scalar uNorm = normF3(Ustore);
            label arm = 0;
            auto evalArm =
                [&](const word& nm, const scalarField& phiQ, label bytes)
            {
                scalarField dv;
                bc.div(phiQ, dv);
                const scalar dvMax = maxAbs(dv);
                const scalar divRel = dvMax/phiMed;
                List<vector> Ur;
                bc.reconstruct(phiQ, Ur);
                scalar es = 0;
                forAll(Ur, c)
                {
                    const vector d = Ur[c] - Ustore[c];
                    es += d.x()*d.x() + d.y()*d.y() + d.z()*d.z();
                }
                const scalar uerr = std::sqrt(es)/uNorm;
                if (divRel > armDivMax[arm]) armDivMax[arm] = divRel;
                if (dvMax/phiMax > armDivMaxN[arm])
                {
                    armDivMaxN[arm] = dvMax/phiMax;
                }
                armUerrSum[arm] += uerr;
                Info<< "    " << nm;
                for (label s = nm.size(); s < 11; ++s) Info<< " ";
                Info<< setw(12) << divRel << "    "
                    << setw(12) << dvMax/phiMax << "    "
                    << setw(12) << uerr << "    ";
                if (bytes >= 0) Info<< bytes;
                else Info<< "-";
                Info<< nl;
                ++arm;
            };

            // A-f64
            evalArm("A-f64", phiFit, sidecarBytes(bc.nEdges(), 0));

            // A-f32
            {
                scalarField Aq(A.size());
                forAll(A, i) Aq[i] = scalar(float(A[i]));
                scalarField phiQ;
                bc.curl(Aq, phiQ);
                evalArm("A-f32", phiQ, -1);
            }

            // block arms
            for (const label m : mants)
            {
                if (m == 0) continue;
                Quantized Q;
                Q.quantize(A, m);
                scalarField Aq;
                Q.dequantize(Aq);
                scalarField phiQ;
                bc.curl(Aq, phiQ);
                evalArm
                (
                    word("A-b" + Foam::name(m)),
                    phiQ,
                    sidecarBytes(bc.nEdges(), m)
                );
            }

            // the contrast row: round the (divergence-free) flux itself
            // to float32 -- this is what direct storage would do
            {
                scalarField phiQ(phiFit.size());
                forAll(phiFit, i) phiQ[i] = scalar(float(phiFit[i]));
                evalArm("phi-f32", phiQ, -1);
            }
            Info<< endl;
            continue;
        }

        // ---- encode / roundtrip / reconstruct
        Quantized Q;
        if (doFit)
        {
            Q.quantize(A, mant);
        }
        else
        {
            readSidecar
            (
                frameDir/sidecarName,
                bc.nEdges(), bc.nFaces(), bc.nCells(),
                Q
            );
        }

        if (doWriteSidecar)
        {
            writeSidecar
            (
                frameDir/sidecarName,
                Q,
                bc.nEdges(), bc.nFaces(), bc.nCells()
            );
        }

        // decoded potential (bitwise identical whether it came from the
        // in-memory quantization or the sidecar: q and scales are exact)
        scalarField Aq;
        Q.dequantize(Aq);
        scalarField phiQ;
        bc.curl(Aq, phiQ);

        scalarField dv;
        bc.div(phiQ, dv);
        const scalar divRel = maxAbs(dv)/phiMed;
        if (divRel > worstDiv) worstDiv = divRel;

        scalar relres = 0;
        if (doFit)
        {
            scalarField phiFit;
            bc.curl(A, phiFit);
            scalarField r(phiFit - phiT);
            relres = norm2(r)/phiNorm;
            if (relres > worstResid) worstResid = relres;
        }

        if (doWritePhi)
        {
            scalarField phiIface(bc.ifaceLocal.size());
            forAll(bc.ifaceLocal, i) phiIface[i] = phiQ[bc.ifaceLocal[i]];
            dumpF64(phiDir/("phi_" + t + ".bin"), phiIface);
            framesTxt << t << '\n';
            framesTxt.flush();
        }

        scalar uerr = -1;
        if (doWriteU)
        {
            List<vector> Urec;
            bc.reconstruct(phiQ, Urec);
            scalar es = 0;
            forAll(Urec, c)
            {
                const vector d = Urec[c] - Ustore[c];
                es += d.x()*d.x() + d.y()*d.y() + d.z()*d.z();
            }
            uerr = std::sqrt(es)/normF3(Ustore);
            meanUerr += uerr;
            ++nUerr;
            fu.splice(uPath, Urec);
        }

        Info<< "frame " << t << ": ";
        if (doFit) Info<< "lsqr its " << its << ", relres " << relres << ", ";
        Info<< "div " << divRel;
        if (uerr >= 0) Info<< ", U-err " << uerr;
        Info<< nl;
    }

    Info<< nl << "Summary (" << frames.size() << " frames):" << nl;
    if (doFit && !modeReport)
    {
        Info<< "    worst ||d1A-phi*||/||phi*||  " << worstResid << nl;
    }
    if (modeReport)
    {
        Info<< "    worst ||d1A-phi*||/||phi*||  " << worstResid << nl;
        forAll(armNames, a)
        {
            Info<< "    " << armNames[a];
            for (label s = armNames[a].size(); s < 11; ++s) Info<< " ";
            Info<< "worst div/med " << setw(12) << armDivMax[a]
                << "   div/max " << setw(12) << armDivMaxN[a]
                << "   mean U-err " << armUerrSum[a]/frames.size() << nl;
        }
    }
    else
    {
        Info<< "    worst div(d2 phi)/med|phi*|  " << worstDiv << nl;
        if (nUerr > 0)
        {
            Info<< "    mean U-err (rel)             " << meanUerr/nUerr
                << nl;
        }
        if (doWriteSidecar)
        {
            Info<< "    sidecar bytes/frame          "
                << sidecarBytes(bc.nEdges(), mant)
                << "  (band U f64: " << 24*bc.nCells() << ")" << nl;
        }
    }

    Info<< nl << "End\n" << endl;

    return 0;
}


// ************************************************************************* //
