/*---------------------------------------------------------------------------*\
  resimFoam -- resimCoarsenMesh: the group coarsening of resimInit
  (-coarsenLevel on a window that is not a box; resimGroupCoarsen.H) applied
  to the mesh of a case, for tests of the method on any mesh (2026-11-18).

      resimCoarsenMesh [-levels N] [-minCos c]

  The mesh in constant/polyMesh is replaced by the coarsened one.  Printed:
  the groups of every level, the volume before and after, and two checks with
  a linear field f = (1 2 3) & x carried as cell values through the
  volume-weighted means: the integral of f (kept exactly) and the largest
  difference between the mean of a group and f at the centre of the coarse
  cell (zero when the centre of the merged cell is the volume-weighted mean
  of the eight centres).  Mesh quality: run checkMesh before and after.
\*---------------------------------------------------------------------------*/

#include "fvCFD.H"
#include "resimGroupCoarsen.H"

int main(int argc, char *argv[])
{
    argList::addNote("Coarsen the mesh by groups of eight hexahedra around interior points (resimGroupCoarsen)");
    argList::addOption("levels", "N", "number of coarsening levels (1)");
    argList::addOption("minCos", "c", "boundary faces of one patch merge when their normals agree to this cosine (0.9999)");
    #include "setRootCase.H"
    #include "createTime.H"
    #include "createMesh.H"

    const label levels = args.getOrDefault<label>("levels", 1);
    const scalar minCos = args.getOrDefault<scalar>("minCos", 0.9999);
    const vector g(1, 2, 3);
    HashTable<scalarField> sF;
    HashTable<vectorField> vF;
    sF.insert("lin", scalarField(mesh.C().primitiveField() & g));
    vF.insert("C", vectorField(mesh.C().primitiveField()));
    const scalar V0 = gSum(mesh.V().field());
    const scalar I0 = gSum(scalarField(mesh.V().field()*sF["lin"]));
    const scalar fRange = gMax(sF["lin"]) - gMin(sF["lin"]);
    const word oldInstance = mesh.pointsInstance();
    Info<< "resimCoarsenMesh: " << mesh.nCells() << " cells, " << mesh.nFaces() << " faces, " << mesh.nPoints()
        << " points; volume " << V0 << endl;
    label done = 0;
    for (label level = 1; level <= levels; ++level)
    {
        Info<< "  level " << level << endl;
        if (resimGroupCoarsen(mesh, sF, vF, minCos, Info) == 0) break;
        ++done;
        const scalar V1 = gSum(mesh.V().field());
        const scalar I1 = gSum(scalarField(mesh.V().field()*sF["lin"]));
        const scalarField exact(mesh.C().primitiveField() & g);
        const scalar eLin = gMax(mag(sF["lin"] - exact));
        const scalarField h(pow(mesh.V().field(), 1.0/3.0));
        const scalar eC = gMax(scalarField(mag(vF["C"] - mesh.C().primitiveField())/h));
        Info<< "    volume " << V1 << " (relative change " << (V1 - V0)/V0 << "); integral of the linear field " << I1
            << " (relative change " << (I1 - I0)/max(mag(I0), VSMALL) << ")" << nl
            << "    mean of the group against the linear field at the coarse cell centre: largest difference " << eLin
            << " (" << eLin/max(fRange, VSMALL) << " of the field's range); largest shift of the centre against the"
            << " volume-weighted mean of the fine centres: " << eC << " cell sizes" << endl;
    }
    if (done > 0)
    {
        mesh.setInstance(oldInstance);
        mesh.write();
        Info<< "resimCoarsenMesh: " << done << " level(s); mesh written to " << oldInstance << ": " << mesh.nCells()
            << " cells, " << mesh.nFaces() << " faces, " << mesh.nPoints() << " points" << endl;
    }
    Info<< "End\n" << endl;
    return 0;
}
