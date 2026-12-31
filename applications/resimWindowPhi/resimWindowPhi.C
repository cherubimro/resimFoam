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
    This file is part of resimFoam, which builds on OpenFOAM (GPL v3+).

Application
    resimWindowPhi

Description
    Stage 36 (R1): the face flux phi of a window case (built by resimInit from
    a store) taken from the source case at the start time, so that the replay
    starts warm with the source's corrected flux instead of flux(U).

    Run in the window case (start time = the controlDict startTime):
        resimWindowPhi -sourceCase <dir> [-sourceTime <t>]

    Mapping: constant/boundaryData/ghostCells/sourceCellMap (window cell ->
    source cell).  An internal window face is the source face between the two
    mapped cells (the sign from the source owner); a boundary window face is
    the face of the mapped source cell with the same face centre (the sign
    from the source owner: a source boundary face, or an internal face whose
    other cell is outside the window).  The flux is written as
    <startTime>/phi (oriented).  Reported: the matched faces, the largest
    face-centre distance, the sign check (Sf of the window face against the
    source Sf) and the continuity of the mapped flux on the window cells.
\*---------------------------------------------------------------------------*/

#include "fvCFD.H"
#include "labelIOList.H"
#include "directFvPatchFieldMapper.H"
#include "wallPolyPatch.H"

using namespace Foam;

// stage 36 (R1 runner window): the window's wall patches of a field take the
// source's patch field (type, parameters, values of the matched faces) by the
// mapping constructor; the other patches stay as resimInit wrote them
template<class Type>
label wallBCs
(
    const word& name, const fvMesh& mesh, const fvMesh& srcMesh, const Time& srcTime, const labelList& bHit
)
{
    typedef GeometricField<Type, fvPatchField, volMesh> fieldType;
    IOobject wio(name, mesh.time().timeName(), mesh, IOobject::MUST_READ, IOobject::NO_WRITE, IOobject::NO_REGISTER);
    IOobject sio(name, srcTime.timeName(), srcMesh, IOobject::MUST_READ, IOobject::NO_WRITE, IOobject::NO_REGISTER);
    if (!wio.typeHeaderOk<fieldType>(true) || !sio.typeHeaderOk<fieldType>(true)) return -1;
    fieldType w(wio, mesh);
    const fieldType sf(sio, srcMesh);
    const polyBoundaryMesh& sPbm = srcMesh.boundaryMesh();
    label n = 0;
    wordList types;
    forAll(mesh.boundary(), pi)
    {
        const polyPatch& pp = mesh.boundaryMesh()[pi];
        if (!isA<wallPolyPatch>(pp) || pp.empty()) continue;
        const label spi = sPbm.findPatchID(pp.name());
        if (spi < 0) FatalErrorInFunction << "no source patch " << pp.name() << exit(FatalError);
        labelList addr(pp.size());
        forAll(pp, i)
        {
            const label fs = bHit[pp.start() + i - mesh.nInternalFaces()];
            if (fs < 0 || sPbm.whichPatch(fs) != spi)
            {
                FatalErrorInFunction << "window face " << pp.start() + i << " of " << pp.name()
                    << " is not a face of the source patch" << exit(FatalError);
            }
            addr[i] = fs - sPbm[spi].start();
        }
        const directFvPatchFieldMapper mapper(addr);
        w.boundaryFieldRef().set
        (
            pi,
            fvPatchField<Type>::New(sf.boundaryField()[spi], mesh.boundary()[pi], w.internalField(), mapper)
        );
        n += pp.size();
        types.append(pp.name() + ":" + w.boundaryField()[pi].type());
    }
    w.write();
    Info<< "resimWindowPhi -wallBCs: " << name << ": " << n << " wall faces with the source's patch fields (" << types << ")" << endl;
    return n;
}

int main(int argc, char *argv[])
{
    argList::addOption("sourceCase", "dir", "the source case (its time directory holds phi)");
    argList::addOption("sourceTime", "time", "the source time (default: the window start time)");
    argList::addOption("wallBCs", "wordList", "for a window on a moving source: these fields' wall patches take the source's patch fields (type, parameters, the values of the matched faces)");
    argList::addBoolOption("points0", "also the points of a rigidly moving window: <startTime>/polyMesh/points = the source points of the start time, constant/polyMesh/points = the source constant points (points0 of the solid-body motion) of the same points");
    argList::noParallel();
    argList::noFunctionObjects();

    #include "setRootCase.H"
    #include "createTime.H"
    #include "createMesh.H"

    const fileName srcCase(args.get<fileName>("sourceCase").expand());
    const scalar t0 = args.getOrDefault<scalar>("sourceTime", runTime.value());
    Time srcTime(Time::controlDictName, srcCase.path(), srcCase.name());
    srcTime.setTime(t0, 0);
    Info<< "source " << srcCase << " at " << srcTime.timeName() << ", window at " << runTime.timeName() << endl;
    fvMesh srcMesh
    (
        IOobject(polyMesh::defaultRegion, srcTime.timeName(), srcTime, IOobject::MUST_READ)
    );
    const surfaceScalarField phiS
    (
        IOobject("phi", srcTime.timeName(), srcMesh, IOobject::MUST_READ, IOobject::NO_WRITE),
        srcMesh
    );

    const labelIOList map
    (
        IOobject("sourceCellMap", "constant", "boundaryData/ghostCells", mesh,
            IOobject::MUST_READ, IOobject::NO_WRITE, IOobject::NO_REGISTER)
    );
    if (map.size() != mesh.nCells())
    {
        FatalErrorInFunction << "sourceCellMap has " << map.size() << " entries, the window "
            << mesh.nCells() << " cells" << exit(FatalError);
    }

    const labelUList& sOwn = srcMesh.faceOwner();
    const labelUList& sNei = srcMesh.faceNeighbour();
    const label sNInt = srcMesh.nInternalFaces();
    const cellList& sCells = srcMesh.cells();
    const polyBoundaryMesh& sPbm = srcMesh.boundaryMesh();

    // the source value of face fs seen from source cell sc (outward of sc)
    auto value = [&](const label fs, const label sc) -> scalar
    {
        scalar v;
        if (fs < sNInt) v = phiS.primitiveField()[fs];
        else
        {
            const label pi = sPbm.whichPatch(fs);
            v = phiS.boundaryField()[pi][fs - sPbm[pi].start()];
        }
        return (sOwn[fs] == sc) ? v : -v;
    };

    surfaceScalarField phiW
    (
        IOobject("phi", runTime.timeName(), mesh, IOobject::NO_READ, IOobject::AUTO_WRITE),
        mesh,
        dimensionedScalar(phiS.dimensions(), Zero)
    );
    phiW.setOriented(true);

    // the window points onto the source points (a window of a moving source may be
    // written at the source's start positions or at its points0: both are tried)
    const pointIOField srcP0
    (
        IOobject("points", "constant", polyMesh::meshSubDir, srcMesh, IOobject::MUST_READ, IOobject::NO_WRITE, IOobject::NO_REGISTER)
    );
    const pointField& srcCur = srcMesh.points();
    labelList toSrc(mesh.nPoints(), -1);
    label nCur = 0, nZero = 0, nPMiss = 0;
    scalar maxD = 0;
    {
        const pointField& wp = mesh.points();
        const labelListList& wcp = mesh.cellPoints();
        labelHashSet set;
        DynamicList<label> storage;
        forAll(wcp, c)
        {
            const labelList& sp = srcMesh.cellPoints(map[c], set, storage);
            for (const label p : wcp[c])
            {
                if (toSrc[p] >= 0) continue;
                label best = -1; scalar bd = GREAT; bool zero = false;
                for (const label q : sp)
                {
                    const scalar d = mag(srcCur[q] - wp[p]);
                    if (d < bd) { bd = d; best = q; zero = false; }
                    const scalar d0 = mag(srcP0[q] - wp[p]);
                    if (d0 < bd) { bd = d0; best = q; zero = true; }
                }
                if (best < 0 || bd > 1e-12*(1 + mag(wp[p]))) { ++nPMiss; continue; }
                toSrc[p] = best;
                if (zero) ++nZero; else ++nCur;
                maxD = max(maxD, bd);
            }
        }
    }
    Info<< "resimWindowPhi: " << mesh.nPoints() << " window points: " << nCur << " matched at the source start positions, "
        << nZero << " at the source points0, " << nPMiss << " missed (max distance " << maxD << ")" << endl;
    if (nPMiss) FatalErrorInFunction << "window points without a source point" << exit(FatalError);
    // orientation of window face f against source face fs through the point map:
    // +1 the same cyclic order, -1 reversed, 0 not the same face
    const faceList& wFaces = mesh.faces();
    const faceList& sFaces = srcMesh.faces();
    auto orient = [&](const label f, const label fs) -> int
    {
        const face& a = wFaces[f]; const face& b = sFaces[fs];
        if (a.size() != b.size()) return 0;
        const label n = a.size();
        label k = -1;
        forAll(b, j) if (b[j] == toSrc[a[0]]) { k = j; break; }
        if (k < 0) return 0;
        bool fwd = true, bwd = true;
        for (label i = 0; i < n; ++i)
        {
            if (toSrc[a[i]] != b[(k + i) % n]) fwd = false;
            if (toSrc[a[i]] != b[(k - i + n) % n]) bwd = false;
        }
        return fwd ? 1 : (bwd ? -1 : 0);
    };

    label nInt = 0, nIntMiss = 0, nBnd = 0, nBndMiss = 0, nSign = 0;
    labelList bHit(mesh.nBoundaryFaces(), -1);
    const labelUList& own = mesh.faceOwner();
    const labelUList& nei = mesh.faceNeighbour();
    forAll(nei, f)
    {
        const label so = map[own[f]], sn = map[nei[f]];
        label hit = -1;
        for (const label fs : sCells[so])
        {
            if (fs >= sNInt) continue;
            const label other = (sOwn[fs] == so) ? sNei[fs] : sOwn[fs];
            if (other == sn) { hit = fs; break; }
        }
        if (hit < 0) { ++nIntMiss; continue; }
        phiW.primitiveFieldRef()[f] = value(hit, so);
        if (orient(f, hit) != ((sOwn[hit] == so) ? 1 : -1)) ++nSign;
        ++nInt;
    }
    forAll(mesh.boundaryMesh(), pi)
    {
        const polyPatch& pp = mesh.boundaryMesh()[pi];
        scalarField& pb = phiW.boundaryFieldRef()[pi];
        forAll(pp, i)
        {
            const label f = pp.start() + i;
            const label sc = map[own[f]];
            label hit = -1; int o = 0;
            for (const label fs : sCells[sc])
            {
                o = orient(f, fs);
                if (o != 0) { hit = fs; break; }
            }
            if (hit < 0) { ++nBndMiss; continue; }
            pb[i] = value(hit, sc);
            bHit[f - mesh.nInternalFaces()] = hit;
            if (o != ((sOwn[hit] == sc) ? 1 : -1)) ++nSign;
            ++nBnd;
        }
    }
    Info<< "resimWindowPhi: internal faces " << nInt << " matched, " << nIntMiss << " missed; boundary faces "
        << nBnd << " matched, " << nBndMiss << " missed; orientation disagreements " << nSign << " (faces matched by their points)" << endl;
    if (nIntMiss || nBndMiss || nSign)
    {
        FatalErrorInFunction << "the window faces could not all be mapped onto the source" << exit(FatalError);
    }

    // continuity of the mapped flux on the window cells (and of the source on the same cells)
    {
        scalarField divW(mesh.nCells(), Zero);
        forAll(nei, f) { divW[own[f]] += phiW.primitiveField()[f]; divW[nei[f]] -= phiW.primitiveField()[f]; }
        forAll(mesh.boundaryMesh(), pi)
        {
            const polyPatch& pp = mesh.boundaryMesh()[pi];
            forAll(pp, i) divW[own[pp.start() + i]] += phiW.boundaryField()[pi][i];
        }
        scalar mx = 0, sm = 0;
        forAll(divW, c) { mx = max(mx, mag(divW[c])); sm += mag(divW[c]); }
        scalar mxS = 0;
        forAll(map, c)
        {
            const label sc = map[c];
            scalar d = 0;
            for (const label fs : sCells[sc]) d += value(fs, sc);
            mxS = max(mxS, mag(d));
        }
        Info<< "resimWindowPhi: |sum phi| per window cell max " << mx << " (mean " << sm/max(label(1), divW.size())
            << "); the source on the same cells max " << mxS << endl;
    }
    phiW.write();

    if (args.found("wallBCs"))
    {
        for (const word& fn : args.getList<word>("wallBCs"))
        {
            if (wallBCs<scalar>(fn, mesh, srcMesh, srcTime, bHit) < 0 && wallBCs<vector>(fn, mesh, srcMesh, srcTime, bHit) < 0)
            {
                Info<< "resimWindowPhi -wallBCs: " << fn << " not found (window or source)" << endl;
            }
        }
    }

    if (args.found("points0"))
    {
        const pointField& wp = mesh.points();
        pointField p0(wp.size()), pc(wp.size());
        forAll(wp, p) { p0[p] = srcP0[toSrc[p]]; pc[p] = srcCur[toSrc[p]]; }
        // the rotation of the window at the start (about z): the median angle of the far points
        List<scalar> ang;
        forAll(p0, p)
        {
            const scalar r0 = Foam::sqrt(sqr(p0[p].x()) + sqr(p0[p].y()));
            if (r0 < 0.05) continue;
            scalar a = std::atan2(pc[p].y(), pc[p].x()) - std::atan2(p0[p].y(), p0[p].x());
            while (a > constant::mathematical::pi) a -= constant::mathematical::twoPi;
            while (a <= -constant::mathematical::pi) a += constant::mathematical::twoPi;
            ang.append(a);
        }
        Foam::sort(ang);
        Info<< "resimWindowPhi -points0: " << wp.size() << " window points; window rotation at the start "
            << (ang.size() ? ang[ang.size()/2] : 0) << " rad (spread " << (ang.size() ? ang.last() - ang.first() : 0) << ")" << endl;
        pointIOField
        (
            IOobject("points", runTime.timeName(), polyMesh::meshSubDir, mesh, IOobject::NO_READ, IOobject::NO_WRITE, IOobject::NO_REGISTER),
            pc
        ).write();
        pointIOField
        (
            IOobject("points", "constant", polyMesh::meshSubDir, mesh, IOobject::NO_READ, IOobject::NO_WRITE, IOobject::NO_REGISTER),
            p0
        ).write();
        Info<< "resimWindowPhi: written " << runTime.timeName()/polyMesh::meshSubDir/"points" << " and constant/polyMesh/points (points0)" << endl;
    }
    Info<< "resimWindowPhi: written " << runTime.timeName()/"phi" << nl << "End" << endl;
    return 0;
}
