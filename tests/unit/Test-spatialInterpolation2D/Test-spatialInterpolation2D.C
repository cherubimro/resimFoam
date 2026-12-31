/*---------------------------------------------------------------------------*\
  resimFoam unit test: spatialInterpolation2D -- the store's face values onto
  finer (barycentric) or coarser (area-weighted) faces of a box window.
  No mesh: point lists on the faces of a box.  Properties:
    same points (in another order)  mode NONE or an exact map: the values
                                    come back unchanged
    finer faces                     BARYCENTRIC; weights >= 0 summing to 1;
                                    a linear field reproduced exactly
    coarser faces                   AREA_WEIGHTED; weights summing to 1; a
                                    constant field exact; every value within
                                    the range of the source
    two box faces                   a target point takes sources of its own
                                    box face only
\*---------------------------------------------------------------------------*/

#include "argList.H"
#include "spatialInterpolation2D.H"
#include "boundBox.H"
#include "unitCheck.H"

using namespace Foam;
using namespace resimUnit;

// the centres of an n x n lattice of faces on the box face z = z0 (x, y in [-0.05, 0.05])
static vectorField lattice(const label n, const scalar z0, const scalar shift = 0)
{
    vectorField p(n*n);
    const scalar h = 0.1/n;
    for (label j = 0; j < n; ++j)
        for (label i = 0; i < n; ++i)
            p[i + n*j] = vector(-0.05 + (i + 0.5)*h + shift, -0.05 + (j + 0.5)*h, z0);
    return p;
}

static scalar lin(const vector& p) { return 1.5 + 2.0*p.x() - 3.0*p.y() + 0.5*p.z(); }

int main(int argc, char *argv[])
{
    argList::noParallel();
    argList::noCheckProcessorDirectories();
    #include "setRootCase.H"

    const boundBox bb(point(-0.05, -0.05, 0), point(0.05, 0.05, 0.1));

    Info<< "### the same points, in reverse order" << endl;
    {
        const vectorField src(lattice(8, 0));
        vectorField tgt(src.size());
        forAll(src, i) tgt[i] = src[src.size() - 1 - i];
        spatialInterpolation2D I(src, tgt, bb);
        scalarField f(src.size()); forAll(src, i) f[i] = lin(src[i]) + 0.001*i;   // not linear: an exact map is needed
        const scalarField g(I.interpolate(f));
        scalar d = 0; forAll(g, i) d = max(d, mag(g[i] - f[src.size() - 1 - i]));
        check(d == 0, "every value returned exactly (mode " + std::to_string(int(I.mode())) + "; max diff " + num(d) + ")");
    }

    Info<< "### refinement: 6 x 6 faces onto 12 x 12" << endl;
    {
        const vectorField src(lattice(6, 0)), tgt(lattice(12, 0));
        spatialInterpolation2D I(src, tgt, bb);
        check(I.isRefinement() && I.nSrcPoints() == 36 && I.nTgtPoints() == 144, "mode BARYCENTRIC, 36 sources, 144 targets");
        scalar wsum = 0, wneg = 0; bool idx = true;
        forAll(I.weights(), t)
        {
            scalar s = 0;
            forAll(I.weights()[t], k) { s += I.weights()[t][k]; wneg = min(wneg, I.weights()[t][k]); }
            wsum = max(wsum, mag(s - 1));
            for (const label j : I.sourceIndices()[t]) idx = idx && j >= 0 && j < src.size();
        }
        check(wsum < 1e-12 && idx, "weights sum to 1 (worst " + num(wsum) + "), every source index valid");
        // targets inside the hull of the sources: barycentric weights >= 0
        scalar wnegIn = 0;
        forAll(tgt, t)
        {
            const bool inside = mag(tgt[t].x()) < 0.05 - 0.1/12 && mag(tgt[t].y()) < 0.05 - 0.1/12;
            if (inside) forAll(I.weights()[t], k) wnegIn = min(wnegIn, I.weights()[t][k]);
        }
        check(wnegIn > -1e-12, "inside the hull of the sources the weights are >= 0 (lowest " + num(wnegIn) + ")");
        scalarField f(src.size()); forAll(src, i) f[i] = lin(src[i]);
        const scalarField g(I.interpolate(f));
        scalar dIn = 0, dAll = 0;
        forAll(tgt, t)
        {
            const scalar d = mag(g[t] - lin(tgt[t]));
            dAll = max(dAll, d);
            if (mag(tgt[t].x()) < 0.05 - 0.1/12 && mag(tgt[t].y()) < 0.05 - 0.1/12) dIn = max(dIn, d);
        }
        check(dIn < 1e-12, "a linear field reproduced exactly inside the hull (max error " + num(dIn) + ")");
        Info<< "    outside the hull (the outer half-cell ring), linear field: max error " << dAll << endl;
        vectorField fv(src.size()); forAll(src, i) fv[i] = vector(lin(src[i]), -lin(src[i]), 2*lin(src[i]));
        const vectorField gv(I.interpolate(fv));
        scalar dv = 0; forAll(tgt, t) if (mag(tgt[t].x()) < 0.05 - 0.1/12 && mag(tgt[t].y()) < 0.05 - 0.1/12) dv = max(dv, mag(gv[t] - vector(lin(tgt[t]), -lin(tgt[t]), 2*lin(tgt[t]))));
        check(dv < 1e-12, "the vector version agrees (max error " + num(dv) + ")");
    }

    Info<< "### coarsening: 12 x 12 faces onto 6 x 6" << endl;
    {
        const vectorField src(lattice(12, 0)), tgt(lattice(6, 0));
        spatialInterpolation2D I(src, tgt, bb);
        check(I.isCoarsening(), "mode AREA_WEIGHTED");
        scalar wsum = 0; bool nonEmpty = true;
        forAll(I.weights(), t)
        {
            scalar s = 0; forAll(I.weights()[t], k) s += I.weights()[t][k];
            wsum = max(wsum, mag(s - 1)); nonEmpty = nonEmpty && I.weights()[t].size() > 0;
        }
        check(wsum < 1e-12 && nonEmpty, "every target has sources, weights sum to 1 (worst " + num(wsum) + ")");
        const scalarField c(src.size(), 3.25);
        const scalarField gc(I.interpolate(c));
        check(gMax(mag(gc - 3.25)) < 1e-14, "a constant field stays exact");
        scalarField f(src.size()); forAll(src, i) f[i] = std::sin(37.0*src[i].x())*std::cos(23.0*src[i].y());
        const scalarField g(I.interpolate(f));
        check(gMin(g) >= gMin(f) - 1e-14 && gMax(g) <= gMax(f) + 1e-14, "every value within the range of the source (no overshoot)");
        scalarField fl(src.size()); forAll(src, i) fl[i] = lin(src[i]);
        const scalarField gl(I.interpolate(fl));
        scalar d = 0, dIn = 0;
        forAll(tgt, t)
        {
            const scalar e = mag(gl[t] - lin(tgt[t])); d = max(d, e);
            if (mag(tgt[t].x()) < 0.05 - 0.1/6 && mag(tgt[t].y()) < 0.05 - 0.1/6) dIn = max(dIn, e);
        }
        Info<< "    a linear field on the coarser faces: max error " << d << " over all, " << dIn
            << " on the faces away from the edge (a one-sided stencil at the edge is not exact for a linear field)" << endl;
        check(dIn < 1e-12, "a linear field reproduced on the faces away from the edge (max error " + num(dIn) + ")");
    }

    Info<< "### two box faces: the bottom z = 0 and the top z = 0.1" << endl;
    {
        vectorField src(lattice(6, 0)); src.append(lattice(6, 0.1));
        vectorField tgt(lattice(12, 0)); tgt.append(lattice(12, 0.1));
        spatialInterpolation2D I(src, tgt, bb);
        bool own = true;
        forAll(tgt, t) for (const label j : I.sourceIndices()[t]) own = own && (mag(src[j].z() - tgt[t].z()) < 1e-12);
        check(I.isRefinement() && own, "every target uses sources of its own box face only");
        scalarField f(src.size()); forAll(src, i) f[i] = (src[i].z() > 0.05 ? 100.0 : 0.0) + lin(src[i]);
        const scalarField g(I.interpolate(f));
        scalar d = 0;
        forAll(tgt, t) if (mag(tgt[t].x()) < 0.05 - 0.1/12 && mag(tgt[t].y()) < 0.05 - 0.1/12) d = max(d, mag(g[t] - ((tgt[t].z() > 0.05 ? 100.0 : 0.0) + lin(tgt[t]))));
        check(d < 1e-11, "a field with a jump between the two faces: no mixing (max error " + num(d) + ")");
    }

    return unitSummary("spatialInterpolation2D");
}
