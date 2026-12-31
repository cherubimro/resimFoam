/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | resimFoam: 4D simulation-window reconstruction
   \\    /   O peration     | built on OpenFOAM
    \\  /    A nd           |
     \\/     M anipulation  |
-------------------------------------------------------------------------------
License
    This file is part of resimFoam, which builds on OpenFOAM (GPL v3+).

Application
    resimOuterMap

Description
    resimFoam v1.2: the map of the OUTER faces of a mode-2 window
    (the patch oldInternalFaces of the window with its ghost band) onto the
    store's list of outer faces, so that pimpleFoamPrecise can impose the
    source's flux there (resimOuterFlux.H).  The C++ form of the script
    mkouter.py of the development line.

    Run in the mode-2 window case (built by resimInit -ghostCells from a
    store extracted with extractOuterFlux true):

        resimOuterMap [-store <store case>]

    Reads   constant/boundaryData/ghostCells/sourceCellMap   (window cell ->
            source cell; written by resimInit) of the window case, and of the
            store (default: the window case itself)
            constant/boundaryData/ghostCells/{sourceGhostCells, outerFaces,
            outerOwner, outerSf, outerCentres}.
    Writes  constant/boundaryData/ghostOuterMap (labelList: patch face ->
            index in the store's outer-face list; -1: no store face, the
            replay keeps its own flux there).

    Matching, as the script:
      1. by position: the nearest store face centre, accepted when it is
         within 0.3 sqrt(area) and the areas agree within 2 % (a window that
         stands where the store's faces were written);
      2. when fewer than 90 % of the faces match by position (a rotating
         window: the store's faces are at the angle of the first frame, the
         case at another one): by the owner band cell -- window owner cell
         -> source cell -> the store's band index -> the store's outer faces
         of that cell; several candidates: the one nearest in quantities
         that do not change under a rotation about -axis (default z): the
         axial component of the unit normal, the sizes of its radial and
         tangential components, the area.

    The map is used by pimpleFoamPrecise only when the file exists: without
    it the band replay is unchanged.

\*---------------------------------------------------------------------------*/

#include "argList.H"
#include "Time.H"
#include "polyMesh.H"
#include "IFstream.H"
#include "OFstream.H"
#include "labelIOList.H"
#include "vectorField.H"
#include "indexedOctree.H"
#include "treeDataPoint.H"
#include "treeBoundBox.H"
#include "HashTable.H"
#include "DynamicList.H"

using namespace Foam;

//- A list of the store with or without a FoamFile header, ascii or binary
template<class ListType>
static ListType readStoreList(const fileName& f)
{
    IFstream is(f);
    if (!is.good())
    {
        FatalErrorInFunction << "cannot read " << f << exit(FatalError);
    }
    token t(is);
    if (t.isWord() && t.wordToken() == "FoamFile")
    {
        const dictionary hdr(is);
        if (hdr.getOrDefault<word>("format", "ascii") == "binary")
        {
            is.format(IOstreamOption::BINARY);
        }
    }
    else
    {
        is.putBack(t);
    }
    return ListType(is);
}


int main(int argc, char *argv[])
{
    argList::addNote
    (
        "The map of a mode-2 window's outer faces (patch oldInternalFaces) onto the\n"
        "store's outer-face list (resimExtract extractOuterFlux true):\n"
        "constant/boundaryData/ghostOuterMap, read by pimpleFoamPrecise."
    );
    argList::addOption("store", "dir", "The store case (default: this case)");
    argList::addOption("axis", "vector", "The rotation axis of the owner matching (default (0 0 1))");
    argList::addOption("origin", "point", "A point of that axis (default (0 0 0))");
    argList::noParallel();
    argList::noFunctionObjects();

    #include "setRootCase.H"
    #include "createTime.H"
    #include "createPolyMesh.H"

    const fileName B(runTime.path()/"constant"/"boundaryData");
    fileName ST(args.getOrDefault<fileName>("store", runTime.path()));
    ST.toAbsolute();
    const fileName BS(ST/"constant"/"boundaryData"/"ghostCells");
    const vector axis(normalised(args.getOrDefault<vector>("axis", vector(0, 0, 1))));
    const point origin(args.getOrDefault<point>("origin", point(Zero)));

    const label patchi = mesh.boundaryMesh().findPatchID("oldInternalFaces");
    if (patchi < 0)
    {
        FatalErrorInFunction << "the case has no patch oldInternalFaces" << exit(FatalError);
    }
    const polyPatch& pp = mesh.boundaryMesh()[patchi];
    Info<< "resimOuterMap: case " << runTime.path() << ", patch oldInternalFaces " << pp.size() << " faces" << endl;
    const label nF = pp.size();
    // (copies: polyPatch::faceCentres() / faceAreas() return a sub-field by value;
    // a reference to it dangles -- the first run of the tool stopped with SIGSEGV)
    const vectorField Cfw(pp.faceCentres());
    const vectorField Sfw(pp.faceAreas());
    const labelUList& fc = pp.faceCells();

    for (const word& fn : {word("outerFaces"), word("outerOwner"), word("outerSf"), word("outerCentres")})
    {
        if (!isFile(BS/fn))
        {
            FatalErrorInFunction << "the store has no " << BS/fn
                << " (extract with resimExtract extractOuterFlux true)" << exit(FatalError);
        }
    }
    const labelList oo(readStoreList<labelList>(BS/"outerOwner"));
    const vectorField osf(readStoreList<vectorField>(BS/"outerSf"));
    const vectorField occ(readStoreList<vectorField>(BS/"outerCentres"));
    const label nO = oo.size();
    Info<< "resimOuterMap: store " << BS << ": " << nO << " outer faces (outerSf " << osf.size()
        << ", outerCentres " << occ.size() << "); window patch oldInternalFaces: " << nF << " faces" << endl;
    if (osf.size() != nO || occ.size() != nO)
    {
        FatalErrorInFunction << "the store's outer-face lists have different lengths: outerOwner " << nO
            << ", outerSf " << osf.size() << ", outerCentres " << occ.size() << exit(FatalError);
    }
    if (nO != nF)
    {
        Info<< "resimOuterMap: NOTE: the store has " << nO << " outer faces, the window patch " << nF << endl;
    }
    if (nO == 0 || nF == 0)
    {
        FatalErrorInFunction << "no outer faces (store " << nO << ", window patch " << nF << ")" << exit(FatalError);
    }

    labelList map(nF, label(-1));
    boolList used(nO, false);

    // ---- 1. by position
    label nGeo = 0;
    scalar dMax = 0;
    {
        treeBoundBox bb(occ);
        bb.grow(1e-3*bb.mag() + SMALL);
        const indexedOctree<treeDataPoint> tree(treeDataPoint(occ), bb, 8, 10, 3.0);
        forAll(Cfw, i)
        {
            const pointIndexHit hit = tree.findNearest(Cfw[i], GREAT);
            if (!hit.hit()) continue;
            const label k = hit.index();
            const scalar d = mag(occ[k] - Cfw[i]);
            dMax = max(dMax, d);
            const scalar Aw = mag(Sfw[i]), As = mag(osf[k]);
            if (d < 0.3*Foam::sqrt(Aw) && mag(Aw - As) < 0.02*As && !used[k])
            {
                map[i] = k;
                used[k] = true;
                ++nGeo;
            }
        }
    }
    Info<< "resimOuterMap: " << nGeo << " of " << nF << " outer faces matched by position (centre within 0.3 sqrt(area),"
        << " area within 2 %; largest nearest-centre distance " << dMax << " m)" << endl;

    // ---- 2. by the owner band cell (a window at another angle than the store's faces)
    label nAmb = 0, nBad = 0;
    scalar featMax = 0;
    const bool geometric = (nGeo >= 0.9*nF);
    if (!geometric)
    {
        const labelIOList scm
        (
            IOobject("sourceCellMap", "constant", "boundaryData/ghostCells", mesh,
                IOobject::MUST_READ, IOobject::NO_WRITE, IOobject::NO_REGISTER)
        );
        if (scm.size() != mesh.nCells())
        {
            FatalErrorInFunction << "sourceCellMap has " << scm.size() << " entries, the window " << mesh.nCells()
                << " cells" << exit(FatalError);
        }
        const labelList sgc(readStoreList<labelList>(BS/"sourceGhostCells"));
        HashTable<label, label, Hash<label>> gpos(2*sgc.size());
        forAll(sgc, i) gpos.insert(sgc[i], i);
        // the store's outer faces of every band cell
        HashTable<DynamicList<label>, label, Hash<label>> byOwner(2*nO);
        forAll(oo, k) byOwner(oo[k]).append(k);

        // quantities that a rotation about the axis leaves unchanged
        auto feat = [&](const vector& Sf, const point& C, scalar f[4])
        {
            const scalar A = mag(Sf);
            const vector n(Sf/max(A, VSMALL));
            vector r(C - origin);
            r -= (r & axis)*axis;
            const scalar rn = mag(r);
            vector er(r/max(rn, VSMALL));
            if (rn <= VSMALL)
            {
                // a point on the axis: any direction normal to the axis
                er = (mag(axis.x()) < 0.9 ? vector(1, 0, 0) : vector(0, 1, 0));
                er -= (er & axis)*axis;
            }
            er /= max(mag(er), VSMALL);
            const vector et(axis ^ er);
            f[0] = n & axis; f[1] = mag(n & er); f[2] = mag(n & et); f[3] = A;
        };

        Info<< "resimOuterMap: fewer than 90 % by position: the rest by the owner band cell (rotation axis " << axis
            << " through " << origin << ")" << endl;
        forAll(map, i)
        {
            if (map[i] >= 0) continue;
            const label s = scm[fc[i]];
            const auto gi = gpos.cfind(s);
            if (!gi.good()) { ++nBad; continue; }
            const auto ci = byOwner.cfind(gi.val());
            if (!ci.good() || ci.val().empty()) { ++nBad; continue; }
            const DynamicList<label>& cand = ci.val();
            label k = cand[0];
            if (cand.size() > 1)
            {
                scalar fw[4];
                feat(Sfw[i], Cfw[i], fw);
                scalar best = GREAT;
                for (const label j : cand)
                {
                    scalar fs[4];
                    feat(osf[j], occ[j], fs);
                    const scalar d = Foam::sqrt
                    (
                        sqr(fs[0] - fw[0]) + sqr(fs[1] - fw[1]) + sqr(fs[2] - fw[2])
                      + sqr((fs[3] - fw[3])/max(fw[3], VSMALL))
                    );
                    if (d < best) { best = d; k = j; }
                }
                ++nAmb;
                featMax = max(featMax, best);
            }
            if (used[k]) { ++nBad; continue; }
            used[k] = true;
            map[i] = k;
        }
    }
    else
    {
        forAll(map, i) if (map[i] < 0) ++nBad;
    }
    if (nBad > 0)
    {
        Info<< "resimOuterMap: WARNING: " << nBad << " of " << nF
            << " outer faces without a store face (map -1: the replay keeps its own flux there)" << endl;
    }

    {
        OFstream os(B/"ghostOuterMap");
        os  << "FoamFile" << nl << "{" << nl << "    version     2.0;" << nl << "    format      ascii;" << nl
            << "    class       labelList;" << nl << "    object      ghostOuterMap;" << nl << "}" << nl << nl;
        // (one label per line: the reader of pimpleFoamPrecise takes the plain list form)
        os  << nF << nl << "(" << nl;
        forAll(map, i) os << map[i] << nl;
        os  << ")" << nl;
    }

    label nMapped = 0, nUnused = 0;
    scalar relMax = 0;
    forAll(map, i)
    {
        if (map[i] < 0) continue;
        ++nMapped;
        relMax = max(relMax, mag(mag(Sfw[i]) - mag(osf[map[i]]))/max(mag(osf[map[i]]), VSMALL));
    }
    forAll(used, k) if (!used[k]) ++nUnused;
    Info<< "resimOuterMap: " << nMapped << " of " << nF << " outer faces mapped (store " << nO << " outer faces, "
        << nUnused << " unused); " << nAmb << " band cells with several outer faces (largest feature distance "
        << featMax << "); area mismatch max " << relMax << "; written " << B/"ghostOuterMap" << nl
        << "OUTERMAP_OK" << nl << endl;

    return 0;
}


// ************************************************************************* //
