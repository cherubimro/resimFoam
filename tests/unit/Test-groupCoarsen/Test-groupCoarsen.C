/*---------------------------------------------------------------------------*\
  resimFoam unit test: resimGroupCoarsen -- one level of coarsening by groups
  of eight hexahedra (resimInit -coarsenLevel, resimCoarsenMesh).  On the case
  given by -case (a block of NX x NY x NZ cells, uniform or graded); the
  expected number of groups by -groups.  Properties:
    the number of groups, of cells and of boundary faces after
    the volume conserved; the mesh passes checkMesh
    the integral of every field conserved (the volume-weighted mean)
    a constant stays constant; a linear field equals its value at the
    centroid of every coarse cell (exact for any cell shape)
\*---------------------------------------------------------------------------*/

#include "fvCFD.H"
#include "resimGroupCoarsen.H"
#include "unitCheck.H"

using namespace resimUnit;

static scalar lin(const vector& p) { return 1.0 + 2.0*p.x() - 3.0*p.y() + 4.0*p.z(); }
static vector linV(const vector& p) { return vector(lin(p), -2*lin(p) + p.x(), 0.5*p.z()); }

int main(int argc, char *argv[])
{
    argList::addOption("groups", "n", "the expected number of groups");
    argList::addOption("boundaryFaces", "n", "the expected number of boundary faces after (-1: not checked)");
    argList::noParallel();
    #include "setRootCase.H"
    #include "createTime.H"
    #include "createMesh.H"
    const label nExp = args.get<label>("groups");
    const label nBExp = args.getOrDefault<label>("boundaryFaces", -1);

    const label nC0 = mesh.nCells();
    const scalar V0 = gSum(mesh.V().field());
    const vectorField C0(mesh.C().primitiveField());
    const scalarField Vc0(mesh.V().field());

    HashTable<scalarField> sf;
    HashTable<vectorField> vf;
    { scalarField c(nC0, 2.5); sf.insert("const", c); }
    { scalarField l(nC0); forAll(l, i) l[i] = lin(C0[i]); sf.insert("lin", l); }
    { scalarField w(nC0); forAll(w, i) w[i] = std::sin(40*C0[i].x())*std::cos(17*C0[i].y()) + C0[i].z(); sf.insert("wave", w); }
    { vectorField v(nC0); forAll(v, i) v[i] = linV(C0[i]); vf.insert("linV", v); }
    scalar I0 = 0; forAll(Vc0, i) I0 += Vc0[i]*sf["wave"][i];
    vector IV0 = Zero; forAll(Vc0, i) IV0 += Vc0[i]*vf["linV"][i];

    Info<< "### " << args.globalCaseName() << ": " << nC0 << " cells, coarsening" << endl;
    const label nG = resimGroupCoarsen(mesh, sf, vf, 0.9999, Info);
    const label nC1 = mesh.nCells();
    check(nG == nExp && nC1 == nC0 - 7*nG, std::to_string(nG) + " groups (expected " + std::to_string(nExp) + "), cells " + std::to_string(nC0) + " -> " + std::to_string(nC1));
    if (nBExp >= 0)
    {
        const label nB = mesh.nBoundaryFaces();
        check(nB == nBExp, "boundary faces after: " + std::to_string(nB) + " (expected " + std::to_string(nBExp) + "; flat walls merge)");
    }
    const scalar V1 = gSum(mesh.V().field());
    check(mag(V1 - V0) <= 1e-12*V0, "volume conserved: " + num(V0) + " -> " + num(V1));
    check(!mesh.checkMesh(false), "the coarse mesh passes checkMesh");
    bool sizes = true; forAllConstIters(sf, it) sizes = sizes && it.val().size() == nC1; forAllConstIters(vf, it) sizes = sizes && it.val().size() == nC1;
    check(sizes, "every field has the new number of cells");

    const scalarField& Vc1 = mesh.V().field();
    const vectorField& C1 = mesh.C().primitiveField();
    check(gMax(mag(sf["const"] - 2.5)) < 1e-14, "a constant stays constant");
    scalar dl = 0; forAll(C1, i) dl = max(dl, mag(sf["lin"][i] - lin(C1[i])));
    check(dl < 1e-12, "a linear field equals its value at the coarse centroids (max error " + num(dl) + ")");
    scalar dv = 0; forAll(C1, i) dv = max(dv, mag(vf["linV"][i] - linV(C1[i])));
    check(dv < 1e-12, "a linear vector field too (max error " + num(dv) + ")");
    scalar I1 = 0; forAll(Vc1, i) I1 += Vc1[i]*sf["wave"][i];
    vector IV1 = Zero; forAll(Vc1, i) IV1 += Vc1[i]*vf["linV"][i];
    check(mag(I1 - I0) <= 1e-12*max(mag(I0), V0) && mag(IV1 - IV0) <= 1e-12*max(1.0, mag(IV0)), "the integrals conserved: " + num(I0) + " -> " + num(I1));

    Info<< "### a second level" << endl;
    const label nG2 = resimGroupCoarsen(mesh, sf, vf, 0.9999, Info);
    Info<< "    " << nG2 << " groups, cells " << nC1 << " -> " << mesh.nCells() << endl;
    check(mag(gSum(mesh.V().field()) - V0) <= 1e-12*V0 && !mesh.checkMesh(false), "volume conserved and checkMesh passes after the second level");

    return unitSummary("groupCoarsen");
}
