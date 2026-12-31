/*---------------------------------------------------------------------------*\
  resimFoam -- resimGroupCoarsen: one level of coarsening of a mesh of ANY
  shape by groups of eight hexahedra (2026-11-18; resimInit -coarsenLevel for
  windows that are not boxes, resimCoarsenMesh).

  1. Groups.  A group is the eight cells around an interior point: the point
     is used by exactly eight cells, all hexahedra (6 faces, 8 points), that
     together form a 2 x 2 x 2 block (27 points: 1 used by eight cells, 6 by
     four, 12 by two, 8 by one; 12 faces between them).  Points are tried in
     index order; from every accepted group the search goes on through its six
     face-centre points to the centre points of the face-neighbour blocks, so
     the groups of a structured region line up (every second node in every
     direction).  A cell that enters no complete group stays as it is.
  2. Mesh.  The faces between the cells of a group are removed (OpenFOAM's
     removeFaces): the eight cells become one, the four faces between two
     groups become one face, edges and points left without use disappear.
     Boundary faces merge only inside one patch and only when their normals
     agree to minCos (flat pieces of the rim and of the walls); elsewhere they
     stay as they are.  A group beside cells that stay fine keeps the fine
     faces on that side.
  3. Fields (cell values): the volume-weighted mean of the group.

  Returns the number of groups (0: nothing done, the mesh is untouched).
\*---------------------------------------------------------------------------*/

#ifndef resimGroupCoarsen_H
#define resimGroupCoarsen_H

#include "fvMesh.H"
#include "removeFaces.H"
#include "polyTopoChange.H"
#include "mapPolyMesh.H"
#include "HashTable.H"
#include "Map.H"
#include "bitSet.H"
#include "DynamicList.H"

namespace Foam
{

inline label resimGroupCoarsen
(
    fvMesh& mesh,
    HashTable<scalarField>& scalarFields,
    HashTable<vectorField>& vectorFields,
    const scalar minCos,
    Ostream& os
)
{
    const label nC = mesh.nCells();
    const label nIF = mesh.nInternalFaces();
    label nGroups = 0;
    labelList group(nC, -1);
    DynamicList<label> pierce;
    {
        const labelListList& pCells = mesh.pointCells();
        const labelListList& cPoints = mesh.cellPoints();
        const labelListList& pPoints = mesh.pointPoints();
        const cellList& cells = mesh.cells();
        const labelList& own = mesh.faceOwner();
        const labelList& nei = mesh.faceNeighbour();
        bitSet bPoint(mesh.nPoints());
        for (label f = nIF; f < mesh.nFaces(); ++f)
        {
            for (const label q : mesh.faces()[f]) bPoint.set(q);
        }

        // tryPoint: the group around point p, when it is a complete free block; next: the candidate centres beyond its faces
        auto tryPoint = [&](const label p, DynamicList<label>& next) -> bool
        {
            if (bPoint.test(p)) return false;
            const labelList& pc = pCells[p];
            if (pc.size() != 8) return false;
            for (const label c : pc)
            {
                if (group[c] != -1 || cells[c].size() != 6 || cPoints[c].size() != 8) return false;
            }
            Map<label> use(64);
            for (const label c : pc)
            {
                for (const label q : cPoints[c]) ++use(q, 0);
            }
            if (use.size() != 27) return false;
            label n8 = 0, n4 = 0, n2 = 0, n1 = 0;
            forAllConstIters(use, it)
            {
                const label n = it.val();
                if (n == 8) ++n8; else if (n == 4) ++n4; else if (n == 2) ++n2; else if (n == 1) ++n1;
            }
            if (!(n8 == 1 && n4 == 6 && n2 == 12 && n1 == 8)) return false;
            labelHashSet in(pc);
            DynamicList<label> ff(12);
            for (const label c : pc)
            {
                for (const label f : cells[c])
                {
                    if (f < nIF && own[f] == c && in.found(nei[f])) ff.push_back(f);
                }
            }
            if (ff.size() != 12) return false;
            for (const label c : pc) group[c] = nGroups;
            ++nGroups;
            pierce.push_back(ff);
            forAllConstIters(use, it)
            {
                if (it.val() != 4) continue;
                for (const label r : pPoints[it.key()])
                {
                    if (!use.found(r)) next.push_back(r);
                }
            }
            return true;
        };

        DynamicList<label> queue, next;
        for (label p0 = 0; p0 < mesh.nPoints(); ++p0)
        {
            next.clear();
            if (!tryPoint(p0, next)) continue;
            queue.clear();
            queue.push_back(next);
            for (label qi = 0; qi < queue.size(); ++qi)
            {
                next.clear();
                if (tryPoint(queue[qi], next)) queue.push_back(next);
            }
        }
    }
    if (nGroups == 0)
    {
        os  << "    resimGroupCoarsen: no complete group of eight hexahedra in " << nC << " cells: nothing done" << endl;
        return 0;
    }

    // the volume-weighted means of the groups
    scalarField gV(nGroups, Zero);
    {
        const scalarField& V = mesh.V();
        forAll(group, c) if (group[c] >= 0) gV[group[c]] += V[c];
    }
    HashTable<scalarField> gS;
    HashTable<vectorField> gW;
    {
        const scalarField& V = mesh.V();
        forAllConstIters(scalarFields, it)
        {
            scalarField s(nGroups, Zero);
            const scalarField& f = it.val();
            forAll(group, c) if (group[c] >= 0) s[group[c]] += V[c]*f[c];
            gS.insert(it.key(), scalarField(s/gV));
        }
        forAllConstIters(vectorFields, it)
        {
            vectorField s(nGroups, Zero);
            const vectorField& f = it.val();
            forAll(group, c) if (group[c] >= 0) s[group[c]] += V[c]*f[c];
            gW.insert(it.key(), vectorField(s/gV));
        }
    }

    removeFaces faceRemover(mesh, minCos);
    labelList cellRegion, cellRegionMaster, facesToRemove;
    faceRemover.compatibleRemoves(labelList(pierce), cellRegion, cellRegionMaster, facesToRemove);
    polyTopoChange meshMod(mesh);
    faceRemover.setRefinement(facesToRemove, cellRegion, cellRegionMaster, meshMod);
    const label nF0 = mesh.nFaces(), nP0 = mesh.nPoints();
    autoPtr<mapPolyMesh> map = meshMod.changeMesh(mesh, false);
    mesh.updateMesh(map());
    if (map().hasMotionPoints()) mesh.movePoints(map().preMotionPoints());

    const labelList& cellMap = map().cellMap();
    label nKept = 0;
    forAll(cellMap, c) if (group[cellMap[c]] < 0) ++nKept;
    forAllIters(scalarFields, it)
    {
        const scalarField old(it.val());
        const scalarField& g = gS[it.key()];
        scalarField f(cellMap.size());
        forAll(f, c) { const label o = cellMap[c]; f[c] = (group[o] >= 0) ? g[group[o]] : old[o]; }
        it.val() = f;
    }
    forAllIters(vectorFields, it)
    {
        const vectorField old(it.val());
        const vectorField& g = gW[it.key()];
        vectorField f(cellMap.size());
        forAll(f, c) { const label o = cellMap[c]; f[c] = (group[o] >= 0) ? g[group[o]] : old[o]; }
        it.val() = f;
    }
    label nHex = 0;
    {
        const cellList& cells = mesh.cells();
        const labelListList& cPoints = mesh.cellPoints();
        forAll(cells, c) if (cells[c].size() == 6 && cPoints[c].size() == 8) ++nHex;
    }
    os  << "    resimGroupCoarsen: " << nGroups << " groups of eight cells; cells " << nC << " -> " << mesh.nCells()
        << " (" << nKept << " left as they were, " << nC - 8*nGroups << " expected), faces " << nF0 << " -> " << mesh.nFaces()
        << ", points " << nP0 << " -> " << mesh.nPoints() << "; hexahedra with 6 faces after: " << nHex << " of "
        << mesh.nCells() << endl;
    return nGroups;
}

} // End namespace Foam

#endif
