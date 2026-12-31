/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | resimFoam: 4D simulation-window reconstruction
   \\    /   O peration     | built on OpenFOAM
    \\  /    A nd           | https://github.com/cherubimro/resimFoam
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

\*---------------------------------------------------------------------------*/

#include "resimExtract.H"
#include "addToRunTimeSelectionTable.H"
#include "fvMeshSubset.H"
#include "fvSolution.H"
#include "OFstream.H"
#include "Time.H"
#include "surfaceFields.H"
#include "fvcGrad.H"
#include "gaussGrad.H"
#include "resimRimScheme.H"
#include "resimLegacy.H"
#include "fvcSnGrad.H"
#include <unistd.h>  // gethostname
#include "Pstream.H"
#include "PstreamBuffers.H"
#include "foamVersion.H"
#include "argList.H"
#include "boundBox.H"
#include "polyPatch.H"
#include "processorPolyPatch.H"
#include "processorCyclicPolyPatch.H"
#include "wallPolyPatch.H"
#include "wallDist.H"
#include "IFstream.H"
#include "Tuple2.H"
#include "globalIndex.H"
#include "ListOps.H"
#include "sodiumCrypto.H"
#include "bitSet.H"
#include "OStringStream.H"
#include "wordRe.H"
#include "cellZoneMesh.H"
#include "syncTools.H"
#include "PstreamReduceOps.H"
#include <fstream>
#include <functional>
#include <vector>
#include <string>
#include <cstdio>
#include <type_traits>
#include <cstring>

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //


// resimFoam fix 2026-07-05: treat ONLY plain processor patches in window
// exchanges. processorCyclic (decomposed cyclic/AMI) pairs have mismatched
// local sizes; including them corrupts the PstreamBuffers message stream and
// poisons subsequent AMI lazy-map collectives (unallocated mapDistribute
// crashes in whichever FO evaluates an AMI boundary next). Window faces
// never lie on cyclic/AMI patches, so excluding them is exact.
static bool isA_procNonCyclic(const Foam::polyPatch& pp)
{
    return
        Foam::isA<Foam::processorPolyPatch>(pp)
     && !Foam::isA<Foam::processorCyclicPolyPatch>(pp);
}

// Reorder a master-side gathered field from rank-concatenation order into
// canonical store order (entry i of the result is gathered[perm[i]]).
// perm is a sort permutation over source-mesh indices, so the result is
// decomposition-invariant and equals the serial write order.
template<class Type>
static Foam::tmp<Foam::Field<Type>> reorderByPermutation
(
    const Foam::Field<Type>& gathered,
    const Foam::labelList& perm
)
{
    auto tsorted = Foam::tmp<Foam::Field<Type>>::New(gathered.size());
    Foam::Field<Type>& sorted = tsorted.ref();
    forAll(perm, i)
    {
        sorted[i] = gathered[perm[i]];
    }
    return tsorted;
}

namespace Foam
{
namespace functionObjects
{
    defineTypeNameAndDebug(resimExtract, 0);
    addToRunTimeSelectionTable
    (
        functionObject,
        resimExtract,
        dictionary
    );
}
}


// * * * * * * * * * * * * * Private Member Functions  * * * * * * * * * * * //

void Foam::functionObjects::resimExtract::writeFoamFileHeader
(
    Ostream& os,
    const word& className,
    const word& objectName,
    IOstreamOption::streamFormat fmt
) const
{
    const word formatStr =
        (fmt == IOstreamOption::BINARY) ? "binary" : "ascii";

    os  << "FoamFile" << nl
        << "{" << nl
        << "    version     2.0;" << nl
        << "    format      " << formatStr << ";" << nl
        << "    class       " << className << ";" << nl
        << "    object      " << objectName << ";" << nl
        << "}" << nl << nl;
}


// * * * * * * * * * * * * Protected Member Functions  * * * * * * * * * * * //

bool Foam::functionObjects::resimExtract::readConstantOmega
(
    const dictionary& rmc,
    scalar& omega
)
{
    // omega must be a plain scalar (optionally 'constant <val>') to be
    // recordable; mirror the tolerant parse used by makeRotorFrameStore.py
    // and resimRotorFrame.  Any other Function1 (table, sine, ...) has no
    // single omega.
    const entry* ePtr = rmc.findEntry("omega", keyType::LITERAL);
    if (!ePtr || !ePtr->isStream())
    {
        return false;
    }

    ITstream& is = ePtr->stream();
    is.rewind();
    token t1(is);
    if (t1.isNumber())
    {
        omega = t1.number();
        return true;
    }
    if (t1.isWord() && t1.wordToken() == "constant")
    {
        token t2(is);
        if (t2.isNumber())
        {
            omega = t2.number();
            return true;
        }
    }
    return false;
}


void Foam::functionObjects::resimExtract::readMotionEntry
(
    const word& name,
    const dictionary& solverDict,
    const wordRe& cellZone,
    motionZoneEntry& e
) const
{
    e.name = name;
    e.cellZone = cellZone;
    e.rotating = false;

    // motionSolver::New accepts 'motionSolver' (new) or 'solver' (old)
    if (!solverDict.readIfPresent("motionSolver", e.solver))
    {
        solverDict.readIfPresent("solver", e.solver);
    }

    // Same zone resolution as dynamicMultiMotionSolverFvMesh / zoneMotion:
    // name, regex or group (cellZones().indices handles all three)
    if (!e.cellZone.empty())
    {
        e.zoneIDs = mesh_.cellZones().indices(e.cellZone);
    }

    if (e.solver == "solidBody")
    {
        // motionSolver::coeffDict() = optionalSubDict(<solver>Coeffs)
        readRotatingMotion(solverDict.optionalSubDict("solidBodyCoeffs"), e);
    }
}


void Foam::functionObjects::resimExtract::readRotatingMotion
(
    const dictionary& sb,
    motionZoneEntry& e
)
{
    // sb = the dictionary solidBodyMotionFunction::New reads:
    // solidBodyCoeffs of a solidBody solver, or a multiSolidBody zone
    // sub-dict.  Only rotatingMotion with a constant omega is a frame.
    sb.readIfPresent("solidBodyMotionFunction", e.function);
    if (e.function == "rotatingMotion")
    {
        const dictionary& rmc = sb.optionalSubDict("rotatingMotionCoeffs");
        if (readConstantOmega(rmc, e.omega))
        {
            e.origin = rmc.get<vector>("origin");
            e.axis = rmc.get<vector>("axis");
            e.rotating = true;
        }
    }
}


bool Foam::functionObjects::resimExtract::collectMotionEntries
(
    const dictionary& dmd
)
{
    motionEntries_.clear();

    const word dynType = dmd.getOrDefault<word>("dynamicFvMesh", word::null);

    // Layout A: dynamicMultiMotionSolverFvMesh — one sub-dict per moving
    // zone inside <type>Coeffs; the zone selector 'cellZone' sits at the
    // entry level (NOT inside solidBodyCoeffs), exactly as
    // dynamicMultiMotionSolverFvMesh::init() reads it.
    const word multiType("dynamicMultiMotionSolverFvMesh");
    const dictionary* coeffsPtr =
        (dynType == multiType) ? dmd.findDict(multiType + "Coeffs") : nullptr;

    // Layout B: a top-level multiSolidBody motion solver — one sub-dict
    // per zone inside multiSolidBodyCoeffs, keyed BY the zone selector.
    word topSolver;
    if (!dmd.readIfPresent("motionSolver", topSolver))
    {
        dmd.readIfPresent("solver", topSolver);
    }

    DynamicList<motionZoneEntry> entries;

    if (coeffsPtr)
    {
        for (const entry& dEntry : *coeffsPtr)
        {
            if (!dEntry.isDict()) continue;
            const dictionary& sub = dEntry.dict();

            wordRe zoneSel;
            sub.readIfPresent("cellZone", zoneSel);

            word solver;
            if (!sub.readIfPresent("motionSolver", solver))
            {
                sub.readIfPresent("solver", solver);
            }

            if (solver == "multiSolidBody")
            {
                // Nested multiSolidBody inside a multi-motion entry: its
                // own per-zone sub-dicts, intersected with the entry zone
                const dictionary& msb =
                    sub.optionalSubDict("multiSolidBodyCoeffs");
                for (const entry& zEntry : msb)
                {
                    if (!zEntry.isDict()) continue;
                    motionZoneEntry e;
                    e.name = dEntry.keyword() + "/" + zEntry.keyword();
                    e.solver = "multiSolidBody";
                    e.cellZone = wordRe(zEntry.keyword());
                    e.zoneIDs = mesh_.cellZones().indices(e.cellZone);
                    readRotatingMotion(zEntry.dict(), e);
                    entries.append(e);
                }
            }
            else
            {
                motionZoneEntry e;
                readMotionEntry(dEntry.keyword(), sub, zoneSel, e);
                entries.append(e);
            }
        }
    }
    else if (topSolver == "multiSolidBody")
    {
        const dictionary& msb = dmd.optionalSubDict("multiSolidBodyCoeffs");
        for (const entry& zEntry : msb)
        {
            if (!zEntry.isDict()) continue;
            motionZoneEntry e;
            e.name = zEntry.keyword();
            e.solver = "multiSolidBody";
            e.cellZone = wordRe(zEntry.keyword());
            e.zoneIDs = mesh_.cellZones().indices(e.cellZone);
            readRotatingMotion(zEntry.dict(), e);
            entries.append(e);
        }
    }
    else
    {
        return false;
    }

    motionEntries_.transfer(entries);

    // Report once, on every rank's Info (master prints)
    Info<< type() << " " << name()
        << ": multi-zone motion layout detected in dynamicMeshDict ("
        << (coeffsPtr ? multiType : word("multiSolidBody")) << "), "
        << motionEntries_.size() << " motion entries:" << nl;
    for (const motionZoneEntry& e : motionEntries_)
    {
        Info<< "        " << e.name << ": solver " << e.solver;
        if (!e.function.empty())
        {
            Info<< " (" << e.function << ")";
        }
        Info<< ", cellZone " << e.cellZone
            << " -> " << e.zoneIDs.size() << " zone(s)";
        if (e.rotating)
        {
            Info<< ", rigid rotation omega = " << e.omega
                << " axis " << e.axis << " origin " << e.origin;
        }
        if (e.zoneIDs.empty())
        {
            Info<< "  [no matching cellZone in the mesh]";
        }
        Info<< nl;
    }
    Info<< "    frame decision deferred to the window selection"
        << " (governing entry = the one containing ALL window cells)"
        << endl;

    return true;
}


// v1.2: a window that holds a WHOLE moving zone (a slab between two
// planes in the stationary parts, the rotor and both sides of its sliding
// interface inside).  True when every cell of the zone is a window cell and
// no cut face (a face between a window cell and a cell outside) touches a
// cell of the zone: the cut faces then lie on stationary cells only, the
// window is a fixed window whose inside moves, as the source's.
namespace Foam
{
static const char* const resimCutMovingAdvice =
    "    NOT SUPPORTED: the cut (a plane, a face of the box, the edge of the zone) goes through a moving zone or\n"
    "    across its sliding interface.  The cut faces would lie partly on moving cells: blades would cross the\n"
    "    edge of the window and the set of cut faces would change at every step.  Use one of:\n"
    "      - cuts in the stationary parts only, the whole moving zone (both sides of its sliding interface)\n"
    "        inside the window;\n"
    "      - a stationary window that ends at the sliding interface (the interface patch stored as a cut\n"
    "        boundary: cutPatches);\n"
    "      - a window entirely inside the moving zone (a rotating window, or its co-rotating twin made by\n"
    "        resimCorotCase), which follows the blade.";

static bool resimZoneEnclosed
(
    const fvMesh& mesh,
    const bitSet& inZone,
    const labelList& windowCells
)
{
    boolList win(mesh.nCells(), false);
    for (const label celli : windowCells) win[celli] = true;
    label nZone = 0, nZoneWin = 0, nCutMoving = 0;
    forAll(win, celli)
    {
        if (inZone.test(celli)) { ++nZone; if (win[celli]) ++nZoneWin; }
    }
    const labelList& own = mesh.faceOwner();
    const labelList& nei = mesh.faceNeighbour();
    for (label facei = 0; facei < mesh.nInternalFaces(); ++facei)
    {
        if
        (
            win[own[facei]] != win[nei[facei]]
         && (inZone.test(own[facei]) || inZone.test(nei[facei]))
        )
        {
            ++nCutMoving;
        }
    }
    // faces between processes: each side looks at its own cell
    boolList nbrWin;
    syncTools::swapBoundaryCellList(mesh, win, nbrWin);
    for (const polyPatch& pp : mesh.boundaryMesh())
    {
        if (!isA<processorPolyPatch>(pp)) continue;
        forAll(pp, i)
        {
            const label celli = pp.faceCells()[i];
            if
            (
                win[celli] != nbrWin[pp.start() + i - mesh.nInternalFaces()]
             && inZone.test(celli)
            )
            {
                ++nCutMoving;
            }
        }
    }
    reduce(nZone, sumOp<label>());
    reduce(nZoneWin, sumOp<label>());
    reduce(nCutMoving, sumOp<label>());
    return nZone > 0 && nZoneWin == nZone && nCutMoving == 0;
}
}


void Foam::functionObjects::resimExtract::resolveMotionFrame
(
    const labelList& windowCells,
    const labelList& bandCells
)
{
    if (!multiMotionLayout_)
    {
        // v1.2: the classic single-solver layout (a top-level solidBody
        // rotatingMotion with a cellZone, the TSG source).  read() only knows
        // that the SOURCE rotates; whether the WINDOW rotates is decided here
        // from its cells, as in the multi-zone layout.  Until v1.2 every
        // window of such a source got the frame block, also a fixed window
        // outside the moving zone (the cylinder window below the runner of
        // tutorials/swirlBandAMI), and resimInit then built co-rotating
        // initial conditions for it.  A solidBody without a cellZone moves
        // the whole mesh: nothing to decide.
        if (!frameRotating_ || frameCellZone_.empty() || singleFrameResolved_)
        {
            return;
        }
        singleFrameResolved_ = true;

        bitSet inZone(mesh_.nCells());
        for (const label zoneID : mesh_.cellZones().indices(wordRe(frameCellZone_)))
        {
            inZone.set(mesh_.cellZones()[zoneID]);
        }
        label nWinIn = 0, nBandIn = 0;
        for (const label celli : windowCells) { if (inZone.test(celli)) ++nWinIn; }
        for (const label celli : bandCells) { if (inZone.test(celli)) ++nBandIn; }
        label nWinTotal = windowCells.size();
        label nBandTotal = bandCells.size();
        reduce(nWinIn, sumOp<label>());
        reduce(nBandIn, sumOp<label>());
        reduce(nWinTotal, sumOp<label>());
        reduce(nBandTotal, sumOp<label>());

        if (nWinIn == 0)
        {
            frameRotating_ = false;
            singleFrameStatic_ = true;
            Info<< type() << " " << name()
                << ": window (" << nWinTotal << " cells) lies outside the"
                << " moving zone " << frameCellZone_ << " of dynamicMeshDict"
                << " -> static window, no frame block" << endl;
            if (nBandIn > 0)
            {
                WarningInFunction
                    << nBandIn << " of the " << nBandTotal
                    << " ghost-band cells of the static window " << name()
                    << " lie inside the moving zone " << frameCellZone_
                    << ": the band reaches across the rotor / stator"
                    << " interface (stored as it is; move the window away"
                    << " or reduce nGhostLayers)" << endl;
            }
        }
        else if (nWinIn != nWinTotal && resimZoneEnclosed(mesh_, inZone, windowCells))
        {
            // v1.2: the whole moving zone inside, the cut in the
            // stationary part
            frameRotating_ = false;
            singleFrameStatic_ = true;
            Info<< type() << " " << name()
                << ": window (" << nWinTotal << " cells) holds the WHOLE"
                << " moving zone " << frameCellZone_ << " (" << nWinIn
                << " cells) and its cut faces lie on stationary cells only"
                << " -> static window with a moving inside, no frame block"
                << endl;
        }
        else if (nWinIn != nWinTotal)
        {
            FatalErrorInFunction
                << "Extraction window of " << name()
                << " lies only PARTLY inside the moving zone "
                << frameCellZone_ << " of dynamicMeshDict (" << nWinIn
                << " of " << nWinTotal << " window cells); the window must"
                << " not straddle a moving-zone boundary." << nl
                << resimCutMovingAdvice
                << exit(FatalError);
        }
        else if (nBandIn != nBandTotal)
        {
            FatalErrorInFunction
                << "Ghost band of " << name() << " (" << nGhostLayers_
                << " layers) leaves the moving zone " << frameCellZone_
                << " (" << nBandIn << " of " << nBandTotal
                << " band cells inside); the band is part of the co-moving"
                << " store -- move the window inward or reduce nGhostLayers."
                << exit(FatalError);
        }
        else
        {
            Info<< type() << " " << name()
                << ": window (" << nWinTotal << " cells";
            if (nBandTotal) Info<< " + " << nBandTotal << " band cells";
            Info<< ") lies entirely inside the moving zone "
                << frameCellZone_ << ": rotating window, frame block kept"
                << endl;
        }
        return;
    }
    if (motionFrameResolved_)
    {
        return;
    }
    motionFrameResolved_ = true;

    const label nEntries = motionEntries_.size();

    // Per-entry zone membership mask (local cells; zones are global
    // objects with the same ids on every rank, cell lists are local)
    List<bitSet> inZone(nEntries);
    forAll(motionEntries_, i)
    {
        inZone[i].resize(mesh_.nCells());
        for (const label zoneID : motionEntries_[i].zoneIDs)
        {
            inZone[i].set(mesh_.cellZones()[zoneID]);
        }
    }

    // Global counts: window cells per entry, window cells in no entry,
    // same for the ghost band (empty list when no band is extracted)
    labelList nWin(nEntries, Zero), nBand(nEntries, Zero);
    label nWinNone = 0, nBandNone = 0;

    for (const label celli : windowCells)
    {
        bool any = false;
        forAll(motionEntries_, i)
        {
            if (inZone[i].test(celli)) { ++nWin[i]; any = true; }
        }
        if (!any) ++nWinNone;
    }
    for (const label celli : bandCells)
    {
        bool any = false;
        forAll(motionEntries_, i)
        {
            if (inZone[i].test(celli)) { ++nBand[i]; any = true; }
        }
        if (!any) ++nBandNone;
    }

    label nWinTotal = windowCells.size();
    label nBandTotal = bandCells.size();
    reduce(nWinTotal, sumOp<label>());
    reduce(nBandTotal, sumOp<label>());
    reduce(nWinNone, sumOp<label>());
    reduce(nBandNone, sumOp<label>());
    forAll(motionEntries_, i)
    {
        reduce(nWin[i], sumOp<label>());
        reduce(nBand[i], sumOp<label>());
    }

    // Human-readable census for every message below
    string census;
    {
        OStringStream os;
        os  << "    window cells: " << nWinTotal
            << " (" << nWinNone << " in no moving zone)";
        if (nBandTotal)
        {
            os  << "; ghost-band cells: " << nBandTotal
                << " (" << nBandNone << " in no moving zone)";
        }
        os  << nl;
        forAll(motionEntries_, i)
        {
            const motionZoneEntry& e = motionEntries_[i];
            os  << "    entry " << e.name << " (solver " << e.solver;
            if (!e.function.empty()) os << " " << e.function;
            os  << ", cellZone " << e.cellZone << "): "
                << nWin[i] << " window cells";
            if (nBandTotal) os << ", " << nBand[i] << " band cells";
            os  << nl;
        }
        census = os.str();
    }

    DynamicList<label> touching;
    forAll(motionEntries_, i)
    {
        if (nWin[i] > 0 || nBand[i] > 0) touching.append(i);
    }

    frameRotating_ = false;

    bool allEnclosed = !touching.empty();
    label nBandTouch = 0;
    for (const label i : touching)
    {
        nBandTouch += nBand[i];
        if (nWin[i] == 0 || !resimZoneEnclosed(mesh_, inZone[i], windowCells))
        {
            allEnclosed = false;
        }
    }

    if (touching.empty())
    {
        // Window (and band) entirely outside every moving zone: static
        Info<< type() << " " << name()
            << ": window lies outside every moving zone of"
            << " dynamicMeshDict -> static window, no frame block" << nl;
        Info<< census.c_str();
        Info<< endl;
    }
    else if (nWinNone > 0 && nBandTouch == 0 && allEnclosed)
    {
        // v1.2: every moving zone the window touches is wholly
        // inside it and the cut faces lie on stationary cells only
        Info<< type() << " " << name()
            << ": window holds the WHOLE of every moving zone it touches"
            << " and its cut faces lie on stationary cells only -> static"
            << " window with a moving inside, no frame block" << nl;
        Info<< census.c_str();
        Info<< endl;
    }
    else if (touching.size() > 1)
    {
        FatalErrorInFunction
            << "Extraction window of " << name()
            << " spans several motion entries of dynamicMeshDict"
            << " (zones with different motions);"
            << " a window must lie entirely inside ONE moving zone"
            << " or entirely outside all of them." << nl;
        FatalError << census.c_str() << exit(FatalError);
    }
    else
    {
        const label gi = touching[0];
        const motionZoneEntry& e = motionEntries_[gi];

        if (nWin[gi] != nWinTotal)
        {
            FatalErrorInFunction
                << "Extraction window of " << name()
                << " lies only PARTLY inside the moving zone "
                << e.cellZone << " of motion entry " << e.name
                << " (" << nWin[gi] << " of " << nWinTotal
                << " window cells); the window must not straddle"
                << " a moving-zone boundary." << nl
                << resimCutMovingAdvice << nl;
            FatalError << census.c_str() << exit(FatalError);
        }
        if (nBand[gi] != nBandTotal)
        {
            FatalErrorInFunction
                << "Ghost band of " << name()
                << " (" << nGhostLayers_ << " layers) leaves the moving"
                << " zone " << e.cellZone << " of motion entry " << e.name
                << " (" << nBand[gi] << " of " << nBandTotal
                << " band cells inside); the band is part of the"
                << " co-moving store — move the window inward or reduce"
                << " nGhostLayers." << nl;
            FatalError << census.c_str() << exit(FatalError);
        }

        if (e.rotating)
        {
            frameRotating_ = true;
            frameOrigin_ = e.origin;
            frameAxis_ = e.axis;
            frameOmega_ = e.omega;
            frameCellZone_ = word(e.cellZone);
            if (frameCellZone_ == "none") frameCellZone_.clear();

            Info<< type() << " " << name()
                << ": rotating source detected (dynamicMeshDict, entry "
                << e.name << "): omega = " << frameOmega_
                << ", axis = " << frameAxis_
                << ", origin = " << frameOrigin_
                << ", cellZone = " << frameCellZone_ << nl
                << "    window (" << nWinTotal << " cells";
            if (nBandTotal) Info<< " + " << nBandTotal << " band cells";
            Info<< ") lies entirely inside the zone;"
                << " frame block will be written into"
                << " extractionMetadata" << endl;
        }
        else
        {
            WarningInFunction
                << "Extraction window of " << name()
                << " lies inside the moving zone " << e.cellZone
                << " of motion entry " << e.name
                << " (solver " << e.solver
                << (e.function.empty() ? "" : ", " + e.function)
                << "), which is not a constant-omega rigid rotation:"
                << " frame block NOT written (no single frame to"
                << " record)" << endl;
        }
    }

    validateUserFrame();
}


void Foam::functionObjects::resimExtract::validateUserFrame() const
{
    if (userFrameDict_.empty())
    {
        return;
    }

    if (!frameRotating_)
    {
        FatalIOErrorInFunction(userFrameDict_)
            << "'frame' given explicitly but no solidBody"
            << " rotatingMotion with constant omega governs the"
            << " extraction window (see the dynamicMeshDict motion"
            << " census above)" << nl
            << "The single source of truth for the frame is the"
            << " source case's dynamicMeshDict (spec 5b)." << nl
            << exit(FatalIOError);
    }

    const vector uOrigin = userFrameDict_.get<vector>("origin");
    const vector uAxis = userFrameDict_.get<vector>("axis");
    const scalar uOmega = userFrameDict_.get<scalar>("omega");

    if
    (
        uOrigin != frameOrigin_
     || uAxis != frameAxis_
     || uOmega != frameOmega_
    )
    {
        FatalIOErrorInFunction(userFrameDict_)
            << "Explicit 'frame' disagrees with dynamicMeshDict"
            << " (bit-exact comparison, spec 5b):" << nl
            << "    frame:           origin " << uOrigin
            << " axis " << uAxis << " omega " << uOmega << nl
            << "    dynamicMeshDict: origin " << frameOrigin_
            << " axis " << frameAxis_
            << " omega " << frameOmega_ << nl
            << "Fix or remove the 'frame' block; omega is never"
            << " retyped by hand." << nl
            << exit(FatalIOError);
    }

    Info<< type() << " " << name()
        << ": explicit 'frame' block validated against"
        << " dynamicMeshDict (bit-exact)" << endl;
}


void Foam::functionObjects::resimExtract::addZoneFromFile
(
    const word& zoneName,
    const fileName& zoneFileIn
)
{
    if (mesh_.cellZones().findZoneID(zoneName) >= 0)
    {
        Info<< type() << " " << name() << ": the mesh has the cellZone "
            << zoneName << "; zoneFile " << zoneFileIn << " is not read" << endl;
        return;
    }
    fileName zf(zoneFileIn);
    zf.expand();
    if (!zf.isAbsolute())
    {
        zf = mesh_.time().globalPath()/zf;
    }
    zoneFilePath_ = zf;

    // the labels of the undecomposed mesh, one per line (read once)
    labelList labels;
    if (Pstream::master())
    {
        std::ifstream is(zf.c_str());
        if (!is.good())
        {
            FatalErrorInFunction
                << "cannot read the zone file " << zf << exit(FatalError);
        }
        DynamicList<label> dl;
        std::string line;
        while (std::getline(is, line))
        {
            const auto q = line.find_first_not_of(" \t\r");
            if (q == std::string::npos || line[q] == '#') continue;
            dl.append(label(std::stol(line.substr(q))));
        }
        labels.transfer(dl);
    }
    Pstream::broadcast(labels);

    labelList local;
    if (Pstream::parRun())
    {
        // local cell -> cell of the undecomposed mesh
        labelIOList cellProcAddr
        (
            IOobject
            (
                "cellProcAddressing",
                mesh_.facesInstance(),
                polyMesh::meshSubDir,
                mesh_,
                IOobject::MUST_READ,
                IOobject::NO_WRITE
            )
        );
        const labelHashSet want(labels);
        DynamicList<label> dl;
        forAll(cellProcAddr, celli)
        {
            if (want.found(cellProcAddr[celli])) dl.append(celli);
        }
        local.transfer(dl);
    }
    else
    {
        for (const label celli : labels)
        {
            if (celli < 0 || celli >= mesh_.nCells())
            {
                FatalErrorInFunction
                    << "zone file " << zf << ": cell label " << celli
                    << " outside the mesh (" << mesh_.nCells() << " cells)"
                    << exit(FatalError);
            }
        }
        local = labels;
    }
    label nFound = local.size();
    reduce(nFound, sumOp<label>());
    if (nFound != labels.size())
    {
        FatalErrorInFunction
            << "zone file " << zf << ": " << labels.size() << " labels, "
            << nFound << " cells found in the mesh (repeated labels, or"
            << " labels outside the mesh)" << exit(FatalError);
    }

    cellZoneMesh& cz = const_cast<cellZoneMesh&>(mesh_.cellZones());
    const label zi = cz.size();
    cz.resize(zi + 1);
    cz.set(zi, new cellZone(zoneName, std::move(local), zi, cz));
    cz.clearAddressing();
    Info<< type() << " " << name() << ": cellZone " << zoneName
        << " added from " << zf << " (" << nFound << " cells)" << endl;
}


void Foam::functionObjects::resimExtract::writeRimScalars
(
    const fileName& dir,
    const word& tableName,
    const scalarField& local
) const
{
    if (Pstream::parRun())
    {
        tmp<scalarField> tg = gatherFieldToMaster(local);
        if (Pstream::master())
        {
            writeField
            (
                dir, tableName,
                reorderByPermutation(tg(), oldFaceSortPermutation_)()
            );
        }
    }
    else
    {
        writeField(dir, tableName, local);
    }
}


void Foam::functionObjects::resimExtract::initCutPatches
(
    const labelList& windowCells
)
{
    cutGroups_.clear();
    const bool legacy = resimLegacy::on(mesh_.time());
    if (cutPatchNames_.empty() && (legacy || !mesh_.boundaryMesh().size()))
    {
        return;
    }
    const polyBoundaryMesh& bm = mesh_.boundaryMesh();
    const label nInt = mesh_.nInternalFaces();
    labelList in[2];
    in[0].setSize(mesh_.nCells(), Zero);
    for (const label celli : windowCells) in[0][celli] = 1;
    in[1] = in[0];
    if (extractGhostCells_)
    {
        for (const label celli : uniqueGhostCells_) in[1][celli] = 1;
    }

    autoPtr<labelIOList> faceProcAddrPtr;
    if (Pstream::parRun())
    {
        faceProcAddrPtr.reset
        (
            new labelIOList
            (
                IOobject
                (
                    "faceProcAddressing",
                    mesh_.facesInstance(),
                    polyMesh::meshSubDir,
                    mesh_,
                    IOobject::MUST_READ,
                    IOobject::NO_WRITE
                )
            )
        );
    }

    // the store order of a group's faces: ascending face label of the undecomposed mesh
    auto finish = [&](cutGroup& g, const int set, const DynamicList<label>& faces) -> label
    {
        g.patch[set].setSize(faces.size());
        g.local[set].setSize(faces.size());
        forAll(faces, a)
        {
            const label patchi = bm.whichPatch(faces[a]);
            g.patch[set][a] = patchi;
            g.local[set][a] = faces[a] - bm[patchi].start();
        }
        if (Pstream::parRun())
        {
            List<labelList> gl(Pstream::nProcs());
            labelList& mine = gl[Pstream::myProcNo()];
            mine.setSize(faces.size());
            forAll(faces, a) mine[a] = mag(faceProcAddrPtr()[faces[a]]) - 1;
            Pstream::gatherList(gl);
            if (Pstream::master())
            {
                label total = 0;
                forAll(gl, proci) total += gl[proci].size();
                labelList all(total);
                label off = 0;
                forAll(gl, proci) forAll(gl[proci], a) all[off++] = gl[proci][a];
                g.sort[set] = sortedOrder(all);
            }
        }
        label n = faces.size();
        reduce(n, sumOp<label>());
        return n;
    };

    DynamicList<cutGroup> groups;

    // ---- the physical patches asked for
    forAll(cutPatchNames_, k)
    {
        const label patchi = bm.findPatchID(cutPatchNames_[k]);
        if (patchi < 0)
        {
            FatalErrorInFunction
                << "cutPatches: no patch " << cutPatchNames_[k] << " in the mesh ("
                << bm.names() << ")" << exit(FatalError);
        }
        const polyPatch& pp = bm[patchi];
        if (pp.coupled())
        {
            FatalErrorInFunction
                << "cutPatches: " << pp.name() << " is a coupled patch (" << pp.type()
                << "): its faces without a pair in the window are stored by"
                << " themselves (cutCoupledFaces); do not list it." << exit(FatalError);
        }
        cutGroup g;
        g.name = pp.name();
        for (int set = 0; set < 2; ++set)
        {
            DynamicList<label> fl;
            forAll(pp, i)
            {
                if (in[set][pp.faceCells()[i]]) fl.append(pp.start() + i);
            }
            const label n = finish(g, set, fl);
            if (set == 0 || extractGhostCells_)
            {
                Info<< "    cutPatches: " << pp.name() << " (" << pp.type() << "): " << n
                    << " faces beside " << (set ? "window and band cells" : "window cells")
                    << " stored as a cut boundary" << endl;
            }
        }
        groups.append(g);
    }

    // ---- conforming coupled patches cut on one side (review analysis,
    // point 5: resimFoam v1.1 had no guard and no data): the faces whose cell
    // is in the window and whose pair is not
    if (!legacy)
    {
        cutGroup g;
        g.name = "cutCoupledFaces";
        label nAny = 0;
        DynamicList<word> cutNames;
        for (int set = 0; set < 2; ++set)
        {
            labelList nbrIn;
            syncTools::swapBoundaryCellList(mesh_, in[set], nbrIn);
            DynamicList<label> fl;
            // v1.2: counted per GLOBAL patch (the faces of a
            // processorCyclic patch under the cyclic patch they belong to)
            // and reduced after the loop.  Before, one reduce per coupled
            // patch of the rank: ranks with processorCyclic patches made
            // more reduce calls than the others and the run hung (found on
            // the 2.57 M square-cylinder source, 8 ranks, cyclic span).
            labelList nPer(bm.nNonProcessor(), Zero);
            forAll(bm, patchi)
            {
                const polyPatch& pp = bm[patchi];
                if (!pp.coupled() || isA_procNonCyclic(pp)) continue;
                label gi = patchi;
                if (isA<processorCyclicPolyPatch>(pp))
                {
                    gi = refCast<const processorCyclicPolyPatch>(pp).referPatchID();
                }
                forAll(pp, i)
                {
                    const label facei = pp.start() + i;
                    if (in[set][pp.faceCells()[i]] && !nbrIn[facei - nInt])
                    {
                        fl.append(facei);
                        if (gi >= 0 && gi < nPer.size()) ++nPer[gi];
                    }
                }
            }
            forAll(nPer, gi)
            {
                reduce(nPer[gi], sumOp<label>());
                if (nPer[gi] > 0 && set == 0) cutNames.append(bm[gi].name());
            }
            const label n = finish(g, set, fl);
            if (set == 0 || extractGhostCells_) nAny += n;
            if (n > 0 && (set == 0 || extractGhostCells_))
            {
                Info<< "    cutCoupledFaces: " << n << " faces of coupled patches " << cutNames
                    << " have their cell in the window" << (set ? " or its band" : "")
                    << " and their pair outside" << endl;
            }
        }
        if (nAny > 0)
        {
            if (!storeCutCoupledFaces_)
            {
                FatalErrorInFunction
                    << "The window of " << name() << " cuts coupled patches on one side ("
                    << nAny << " faces without their pair) and storeCutCoupledFaces is false." << nl
                    << "Take the window with both halves of the patch, or away from it, or"
                    << " let these faces be stored as a cut boundary (the default)."
                    << exit(FatalError);
            }
            Info<< "    These faces are stored per frame as a cut boundary"
                << " (constant/boundaryData/cutCoupledFaces): the source's face values,"
                << " formed with the transformed pair cell" << endl;
            groups.append(g);
        }
    }
    cutGroups_.transfer(groups);
}


void Foam::functionObjects::resimExtract::writeCutPatchData()
{
    if (cutGroups_.empty())
    {
        return;
    }
    const word timeName = mesh_.time().timeName();
    const fileName bd = outputDir_/"constant"/"boundaryData";
    const bool firstTime = !cutStaticWritten_;
    cutStaticWritten_ = true;

    forAll(cutGroups_, k)
    {
        const cutGroup& g = cutGroups_[k];
        for (int set = 0; set < 2; ++set)
        {
            if (set == 1 && !extractGhostCells_) continue;
            const labelList& gp = g.patch[set];
            const labelList& gl = g.local[set];
            const labelList& perm = g.sort[set];
            const fileName pd = (set ? bd/"cutBand" : bd)/g.name;
            const fileName td = pd/timeName;
            if (Pstream::master())
            {
                mkDir(td);
            }
            if (Pstream::parRun())
            {
                UPstream::barrier(UPstream::worldComm);
            }

            // a table of the group's faces (local order) gathered and written in the store's order
            auto putS = [&](const fileName& dir, const word& tableName, const scalarField& local)
            {
                if (Pstream::parRun())
                {
                    tmp<scalarField> tg = gatherFieldToMaster(local);
                    if (Pstream::master()) writeField(dir, tableName, reorderByPermutation(tg(), perm)());
                }
                else writeField(dir, tableName, local);
            };
            auto putV = [&](const fileName& dir, const word& tableName, const vectorField& local)
            {
                if (Pstream::parRun())
                {
                    tmp<vectorField> tg = gatherFieldToMaster(local);
                    if (Pstream::master()) writeField(dir, tableName, reorderByPermutation(tg(), perm)());
                }
                else writeField(dir, tableName, local);
            };

            if (firstTime)
            {
                vectorField cf(gp.size());
                forAll(gp, a) cf[a] = mesh_.boundaryMesh()[gp[a]].faceCentres()[gl[a]];
                putV(pd, "points", cf);
                if (Pstream::master())
                {
                    {
                        OFstream os(pd/"pointsTime");
                        os.precision(17);
                        os  << "FoamFile { version 2.0; format ascii; class dictionary; object pointsTime; }" << nl
                            << "pointsTime " << mesh_.time().value() << ";" << nl;
                    }
                    {
                        OFstream os(pd/"extractionMetadata");
                        writeFoamFileHeader(os, "dictionary", "extractionMetadata");
                        os  << "// boundary faces of the source stored as a cut boundary of the window:" << nl
                            << "// the source's boundary values and their normal gradients (outward) per frame" << nl;
                        os.writeEntry("cutGroup", g.name);
                        os.writeEntry("normalGradientOrientation", word("outward"));
                        os.writeEntry("deltaT", mesh_.time().deltaTValue());
                    }
                }
            }

            for (const word& fieldName : fieldNames_)
            {
                if (const auto* sfPtr = mesh_.findObject<volScalarField>(fieldName))
                {
                    const bool grad = extractGradients_ && gradientFieldNames_.found(fieldName);
                    scalarField v(gp.size()), dv(gp.size());
                    label lastPatch = -1;
                    scalarField fv, sn;
                    forAll(gp, a)
                    {
                        const fvPatchScalarField& pf = sfPtr->boundaryField()[gp[a]];
                        if (gp[a] != lastPatch)
                        {
                            lastPatch = gp[a];
                            // the face value the source used: on a coupled patch the interpolant of the cell and
                            // its (transformed) pair cell -- formed here, since a processor patch field holds the
                            // pair cell's value, not the interpolant
                            if (pf.coupled())
                            {
                                const scalarField& w = mesh_.boundary()[gp[a]].weights();
                                fv = w*pf.patchInternalField() + (1.0 - w)*pf.patchNeighbourField();
                            }
                            else
                            {
                                fv = pf;
                            }
                            // v1.2: a coupled patch field has no snGrad() without the delta coefficients
                            // ("Not implemented"): the slope of the pair across the face, by hand
                            if (grad)
                            {
                                if (pf.coupled())
                                {
                                    sn = mesh_.boundary()[gp[a]].deltaCoeffs()
                                        *(pf.patchNeighbourField() - pf.patchInternalField());
                                }
                                else
                                {
                                    sn = pf.snGrad();
                                }
                            }
                        }
                        v[a] = fv[gl[a]];
                        if (grad) dv[a] = sn[gl[a]];
                    }
                    putS(td, fieldName, v);
                    if (grad) putS(td, "grad" + fieldName, dv);
                }
                else if (const auto* vfPtr = mesh_.findObject<volVectorField>(fieldName))
                {
                    const bool grad = extractVectorGradients_ && vectorGradientFieldNames_.found(fieldName);
                    vectorField v(gp.size()), dv(gp.size());
                    label lastPatch = -1;
                    vectorField fv, sn;
                    forAll(gp, a)
                    {
                        const fvPatchVectorField& pf = vfPtr->boundaryField()[gp[a]];
                        if (gp[a] != lastPatch)
                        {
                            lastPatch = gp[a];
                            if (pf.coupled())
                            {
                                const scalarField& w = mesh_.boundary()[gp[a]].weights();
                                fv = w*pf.patchInternalField() + (1.0 - w)*pf.patchNeighbourField();
                            }
                            else
                            {
                                fv = pf;
                            }
                            // v1.2: a coupled patch field has no snGrad() without the delta coefficients
                            // ("Not implemented"): the slope of the pair across the face, by hand
                            if (grad)
                            {
                                if (pf.coupled())
                                {
                                    sn = mesh_.boundary()[gp[a]].deltaCoeffs()
                                        *(pf.patchNeighbourField() - pf.patchInternalField());
                                }
                                else
                                {
                                    sn = pf.snGrad();
                                }
                            }
                        }
                        v[a] = fv[gl[a]];
                        if (grad) dv[a] = sn[gl[a]];
                    }
                    putV(td, fieldName, v);
                    if (grad) putV(td, "grad" + fieldName, dv);
                }
            }
        }
    }
}


void Foam::functionObjects::resimExtract::writeFrameAngles()
{
    if (!frameAnglesWanted_ || frameAnglesState_ == 2)
    {
        return;
    }
    const fileName base = outputDir_/"constant"/"boundaryData";
    const scalar t = mesh_.time().value();

    if (frameAnglesState_ == 0)
    {
        frameAnglesState_ = 2;

        // the rotatingMotion entry of constant/dynamicMeshDict whose
        // cellZone holds every cell beside the window faces (no cellZone:
        // the whole mesh); any omega Function1
        const fileName f = mesh_.time().globalPath()/"constant"/"dynamicMeshDict";
        if (!isFile(f))
        {
            Info<< type() << " " << name() << ": frameAngles -- no "
                << "constant/dynamicMeshDict (a static source): nothing written" << endl;
            return;
        }
        IFstream is(f);
        const dictionary dmd(is);
        struct rotEntry { dictionary coeffs; word zone; };
        std::vector<rotEntry> found;
        std::function<void(const dictionary&, const word&, const bool)> scan =
        [&](const dictionary& d, const word& zoneIn, const bool multiSB)
        {
            word zone(zoneIn);
            if (d.found("cellZone"))
            {
                ITstream& zs = d.lookup("cellZone");
                if (zs.size() == 1 && zs[0].isWord()) zone = zs[0].wordToken();
            }
            if
            (
                d.found("solidBodyMotionFunction")
             && d.get<word>("solidBodyMotionFunction") == "rotatingMotion"
            )
            {
                rotEntry e;
                e.coeffs = d.optionalSubDict("rotatingMotionCoeffs");
                e.zone = (zone == "none") ? word::null : zone;
                found.push_back(e);
                return;
            }
            for (const entry& e : d)
            {
                if (!e.isDict()) continue;
                const bool multi = e.keyword().starts_with("multiSolidBody");
                scan(e.dict(), multiSB ? word(e.keyword()) : zone, multi);
            }
        };
        scan(dmd, word::null, false);

        label nAll = faceCellsInside_.size();
        reduce(nAll, sumOp<label>());
        label chosen = -1;
        forAll(found, k)
        {
            const rotEntry& e = found[k];
            if (e.zone.empty()) { chosen = k; break; }
            const label zi = mesh_.cellZones().findZoneID(e.zone);
            if (zi < 0) continue;
            bitSet in(mesh_.nCells());
            in.set(mesh_.cellZones()[zi]);
            label nIn = 0;
            for (const label celli : faceCellsInside_)
            {
                if (in.test(celli)) ++nIn;
            }
            reduce(nIn, sumOp<label>());
            if (nIn == nAll && nAll > 0) { chosen = k; break; }
        }
        if (chosen < 0)
        {
            Info<< type() << " " << name() << ": frameAngles -- no solidBody"
                << " rotatingMotion of dynamicMeshDict moves the window ("
                << label(found.size()) << " rotatingMotion entries): nothing written" << endl;
            return;
        }
        frameMotion_ = found[chosen].coeffs;
        frameOmegaFn_ = Function1<scalar>::New("omega", frameMotion_, &mesh_.time());
        frameAnglesState_ = 1;

        if (Pstream::master())
        {
            mkDir(base);
            {
                OFstream os(base/"frameRotating");
                writeFoamFileHeader(os, "dictionary", "frameRotating");
                os.precision(17);
                os.writeEntry("type", word("rotatingTable"));
                os.writeEntry("theta0", frameOmegaFn_->integrate(0, t));
                os.writeEntry("selectionTime", t);
                frameMotion_.writeEntry("motion", os);
            }
            if (!isFile(base/"frameAngles"))
            {
                std::ofstream fa((base/"frameAngles").c_str(), std::ios::trunc);
                fa  << "# t thetaTable thetaApplied omega (rad, rad, rad/s):"
                       " theta = integral 0..t of omega about the motion axis\n";
            }
        }
        Info<< type() << " " << name() << ": frameAngles -- the rotating"
            << " motion of the window (cellZone "
            << (found[chosen].zone.empty() ? word("(whole mesh)") : found[chosen].zone)
            << ") written to " << base/"frameRotating"
            << "; one line per frame in frameAngles" << endl;
    }

    if (Pstream::master())
    {
        // the solid-body motion applies exactly this integral: the table
        // angle and the applied angle are the same number on the CPU
        const scalar th = frameOmegaFn_->integrate(0, t);
        char line[256];
        std::snprintf
        (
            line, sizeof line, "%s %.17g %.17g %.17g\n",
            mesh_.time().timeName().c_str(), double(th), double(th),
            double(frameOmegaFn_->value(t))
        );
        std::ofstream fa((base/"frameAngles").c_str(), std::ios::app);
        fa << line;
    }
}


void Foam::functionObjects::resimExtract::initializeSubset()
{
    if (subsetInitialized_)
    {
        return; // Already initialized
    }

    Info<< type() << " " << name() << ": Initializing mesh subset" << endl;

    Info<< "    Extraction region: " << region_.typeName();
    if (region_.type == extractionRegion::BOX)
    {
        Info<< " " << region_.p1 << " to " << region_.p2;
    }
    else if (region_.type == extractionRegion::CYLINDER)
    {
        Info<< " axis " << region_.p1 << " to " << region_.p2
            << " R=" << region_.radius;
    }
    else
    {
        Info<< " '" << region_.zoneName << "'";
    }
    Info<< endl;

    // Find cells where ALL vertices are inside the box (local to this processor)
    // This ensures fvMeshSubset produces topologically valid cells
    // (no partial cells at boundaries that cause checkMesh failures)
    const pointField& points = mesh_.points();
    const cellList& cells = mesh_.cells();
    const faceList& faces = mesh_.faces();
    const vectorField& cellCentres = mesh_.cellCentres();
    labelList cellsInBox;

    if (region_.type == extractionRegion::CELLZONE)
    {
        // Selection by zone membership: the zone IS the region (exact,
        // no vertex test — topoSet already produced whole cells)
        const label zoneId = mesh_.cellZones().findZoneID(region_.zoneName);
        if (zoneId < 0)
        {
            FatalErrorInFunction
                << "cellZone '" << region_.zoneName
                << "' not found in the mesh. Available cellZones: "
                << mesh_.cellZones().names()
                << exit(FatalError);
        }
        cellsInBox = mesh_.cellZones()[zoneId];
    }
    else
    {
        forAll(cells, celli)
        {
            const cell& c = cells[celli];
            bool allVerticesInside = true;

            // Check all vertices of all faces of this cell
            for (const label facei : c)
            {
                const face& f = faces[facei];
                for (const label pointi : f)
                {
                    if (!region_.contains(points[pointi]))
                    {
                        allVerticesInside = false;
                        break;
                    }
                }
                if (!allVerticesInside) break;
            }

            if (allVerticesInside)
            {
                cellsInBox.append(celli);
            }
        }
    }

    // In parallel, check total cells across all processors
    label localCells = cellsInBox.size();
    label totalCells = localCells;
    reduce(totalCells, sumOp<label>());

    Info<< "    Found " << localCells << " cells inside region on this processor"
        << " (" << totalCells << " total)" << endl;


    if (totalCells == 0)
    {
        FatalErrorInFunction
            << "No cells found inside extraction region" << nl
            << "Check that the region is inside the mesh domain" << nl
            << exit(FatalError);
    }

    // Build set of cells inside box for fast lookup
    labelHashSet cellsInBoxSet(cellsInBox);

    // Multi-zone motion layout, no band: decide the frame from the
    // window cells alone (with a band, the call sits after the band is
    // grown so the band is checked too)
    if (!extractGhostCells_)
    {
        resolveMotionFrame(cellsInBox, labelList());
    }

    // Ghost cell identification: nGhostLayers_ layers outside the extraction box
    if (extractGhostCells_)
    {
        // Start with cells inside box; iteratively grow outward
        labelHashSet allCells(cellsInBoxSet);
        labelHashSet ghostSet;

        for (label layer = 0; layer < nGhostLayers_; ++layer)
        {
            labelHashSet layerCells;

            for (label facei = 0; facei < mesh_.nInternalFaces(); ++facei)
            {
                label owner = mesh_.faceOwner()[facei];
                label neighbour = mesh_.faceNeighbour()[facei];
                bool ownerIn = allCells.found(owner);
                bool neighbourIn = allCells.found(neighbour);

                if (ownerIn && !neighbourIn)
                {
                    layerCells.insert(neighbour);
                }
                else if (neighbourIn && !ownerIn)
                {
                    layerCells.insert(owner);
                }
            }

            // Also traverse processor boundary faces (parallel only).
            // A cell on this processor may be adjacent (via processor patch)
            // to a cell on another processor that is in allCells.
            if (Pstream::parRun())
            {
                PstreamBuffers pBufs(Pstream::commsTypes::nonBlocking);
                const polyBoundaryMesh& bm = mesh_.boundaryMesh();

                // Send allCells membership for local boundary cells
                forAll(bm, patchi)
                {
                    const polyPatch& pp = bm[patchi];
                    if (isA_procNonCyclic(pp))
                    {
                        const processorPolyPatch& procPatch =
                            refCast<const processorPolyPatch>(pp);
                        UOPstream toNbr(procPatch.neighbProcNo(), pBufs);
                        labelList status(pp.size());
                        forAll(pp, i)
                        {
                            status[i] =
                                allCells.found(pp.faceCells()[i]) ? 1 : 0;
                        }
                        toNbr << status;
                    }
                }

                pBufs.finishedSends();

                // Receive remote status and identify ghost cells
                forAll(bm, patchi)
                {
                    const polyPatch& pp = bm[patchi];
                    if (isA_procNonCyclic(pp))
                    {
                        const processorPolyPatch& procPatch =
                            refCast<const processorPolyPatch>(pp);
                        UIPstream fromNbr(procPatch.neighbProcNo(), pBufs);
                        labelList nbrStatus;
                        fromNbr >> nbrStatus;

                        forAll(pp, i)
                        {
                            if (
                                nbrStatus[i]
                             && !allCells.found(pp.faceCells()[i])
                            )
                            {
                                layerCells.insert(pp.faceCells()[i]);
                            }
                        }
                    }
                }
            }

            label layerSize = layerCells.size();
            reduce(layerSize, sumOp<label>());
            Info<< "    Ghost layer " << layer + 1 << ": "
                << layerCells.size() << " local, "
                << layerSize << " total" << endl;

            ghostSet += layerCells;
            allCells += layerCells;
        }

        uniqueGhostCells_ = ghostSet.sortedToc();

        // Multi-zone motion layout: window AND band must sit in one zone
        resolveMotionFrame(cellsInBox, uniqueGhostCells_);

        label localGhosts = uniqueGhostCells_.size();
        label totalGhosts = localGhosts;
        reduce(totalGhosts, sumOp<label>());

        Info<< "    Ghost cells total: " << localGhosts << " local, "
            << totalGhosts << " total" << endl;

        // Verify ghost cells are fully internal to the fluid domain.
        // Ghost cells must not touch any boundary patch (walls, inlet,
        // outlet, etc.) — only internal faces are allowed.
        {
            const polyBoundaryMesh& bm = mesh_.boundaryMesh();
            label nBadCells = 0;
            for (label gc : uniqueGhostCells_)
            {
                const cell& c = cells[gc];
                for (label fi : c)
                {
                    if (fi >= mesh_.nInternalFaces())
                    {
                        label patchi = bm.whichPatch(fi);
                        // Skip processor patches (parallel only)
                        if (isA_procNonCyclic(bm[patchi]))
                            continue;
                        if (nBadCells < 5)
                        {
                            WarningInFunction
                                << "Ghost cell " << gc
                                << " touches boundary patch '"
                                << bm[patchi].name() << "'" << endl;
                        }
                        ++nBadCells;
                        break;
                    }
                }
            }

            label totalBad = nBadCells;
            reduce(totalBad, sumOp<label>());

            if (totalBad > 0)
            {
                // Relaxed 2026-05-04 from FatalError to Warning for
                // compression-improvement experiment (allowing box to
                // touch real boundary patches).
                WarningInFunction
                    << totalBad << " ghost cell(s) touch boundary"
                    << " patches (relaxed to warning)." << nl;
            }
        }

        // In parallel, gatherFieldToMaster() concatenates data in processor
        // order: [proc0_local_sorted, proc1_local_sorted, ...].  But
        // resimInit expects data sorted by ORIGINAL (serial)
        // cell index.  Use cellProcAddressing to convert local processor
        // cell indices back to original serial mesh indices.
        if (Pstream::parRun())
        {
            // Read cellProcAddressing: local cell -> original serial cell
            labelIOList cellProcAddr
            (
                IOobject
                (
                    "cellProcAddressing",
                    mesh_.facesInstance(),
                    polyMesh::meshSubDir,
                    mesh_,
                    IOobject::MUST_READ,
                    IOobject::NO_WRITE
                )
            );

            // Convert local ghost cell indices to original serial indices
            labelList localOrigIndices(uniqueGhostCells_.size());
            forAll(uniqueGhostCells_, i)
            {
                localOrigIndices[i] =
                    cellProcAddr[uniqueGhostCells_[i]];
            }

            // Gather original indices to master
            List<labelList> gatheredIndices(Pstream::nProcs());
            gatheredIndices[Pstream::myProcNo()] = localOrigIndices;
            Pstream::gatherList(gatheredIndices);

            if (Pstream::master())
            {
                // Flatten gathered indices
                label totalSize = 0;
                forAll(gatheredIndices, proci)
                {
                    totalSize += gatheredIndices[proci].size();
                }

                labelList allOrigIndices(totalSize);
                label off = 0;
                forAll(gatheredIndices, proci)
                {
                    forAll(gatheredIndices[proci], i)
                    {
                        allOrigIndices[off++] =
                            gatheredIndices[proci][i];
                    }
                }

                // sortedOrder: allOrigIndices[perm[i]] is i-th smallest
                ghostSortPermutation_ = sortedOrder(allOrigIndices);

                // Source-mesh ghost cell indices in canonical (frame) order:
                // the SAME gathered index list and the SAME permutation that
                // order every gathered ghost frame, so the sourceGhostCells
                // file order equals the frame order by construction.
                sortedSourceGhostCells_.setSize(totalSize);
                forAll(ghostSortPermutation_, i)
                {
                    sortedSourceGhostCells_[i] =
                        allOrigIndices[ghostSortPermutation_[i]];
                }

                Info<< "    Ghost sort permutation computed ("
                    << ghostSortPermutation_.size() << " entries)" << endl;
            }
        }

        // Identify ghost-interior faces: internal faces where one cell is
        // a ghost cell and the other is an interior (non-ghost) cell inside
        // the extraction box.  These faces carry phi values needed by the
        // subset solver for correct convection coefficients.
        {
            DynamicList<label> giFaces;
            for (label facei = 0; facei < mesh_.nInternalFaces(); ++facei)
            {
                label own = mesh_.faceOwner()[facei];
                label nei = mesh_.faceNeighbour()[facei];
                bool ownGhost = ghostSet.found(own);
                bool neiGhost = ghostSet.found(nei);
                bool ownInterior = cellsInBoxSet.found(own) && !ownGhost;
                bool neiInterior = cellsInBoxSet.found(nei) && !neiGhost;

                if ((ownGhost && neiInterior) || (neiGhost && ownInterior))
                {
                    giFaces.append(facei);
                }
            }
            ghostInteriorFaceIndices_ = giFaces;

            label localGIFaces = ghostInteriorFaceIndices_.size();
            label totalGIFaces = localGIFaces;
            reduce(totalGIFaces, sumOp<label>());

            Info<< "    Ghost-interior faces: " << localGIFaces
                << " local, " << totalGIFaces << " total" << endl;
        }

        // Canonical (decomposition-invariant) ghost-interior face data.
        // Two defects of the plain parallel gather are repaired here:
        //
        // 1. CONTENT: an interface face that lies exactly on a processor
        //    boundary (ghost cell on one rank, interior cell on the other)
        //    is a processorPolyPatch face on both ranks, so the
        //    internal-face scan above misses it on BOTH — while a serial
        //    extraction writes it.  Recover such faces by exchanging the
        //    ghost/interior status of the local faceCells across each
        //    processor patch; exactly ONE side contributes the face — the
        //    side whose faceProcAddressing entry is positive, i.e. where
        //    the face kept its source orientation, so faceCentres, Sf and
        //    phi are written with the serial values and signs.
        //
        // 2. ORDER: gatherFieldToMaster() concatenates per-processor data
        //    in rank order, which depends on the decomposition (a 2-rank
        //    and a 3-rank extraction would write the same faces in
        //    different file order).  Mirror the ghost-cell fix above:
        //    translate local face indices to ORIGINAL (serial) mesh face
        //    indices via faceProcAddressing and store the master-side sort
        //    permutation.  The sort key is the integer source face index —
        //    globally unique (each source face is contributed by exactly
        //    one rank) and free of floating-point comparisons.  Sorting by
        //    it reproduces the serial extraction order, which enumerates
        //    faces ascending.
        if (Pstream::parRun())
        {
            // Read faceProcAddressing: local face -> original serial face.
            // Entries encode the original face as +/-(orig + 1); the
            // magnitude identifies the face, the sign its orientation.
            // Faces internal to a processor mesh keep the source
            // orientation; flips occur only on processor patches, where
            // the sign is positive on exactly one of the two sides.
            labelIOList faceProcAddr
            (
                IOobject
                (
                    "faceProcAddressing",
                    mesh_.facesInstance(),
                    polyMesh::meshSubDir,
                    mesh_,
                    IOobject::MUST_READ,
                    IOobject::NO_WRITE
                )
            );

            // --- 1. recover interface faces split by the decomposition ---
            {
                PstreamBuffers pBufs(Pstream::commsTypes::nonBlocking);
                const polyBoundaryMesh& bm = mesh_.boundaryMesh();

                // Send ghost/interior status of local boundary cells:
                // 1 = ghost, 2 = interior (in box, not ghost), 0 = neither
                forAll(bm, patchi)
                {
                    const polyPatch& pp = bm[patchi];
                    if (isA_procNonCyclic(pp))
                    {
                        const processorPolyPatch& procPatch =
                            refCast<const processorPolyPatch>(pp);
                        UOPstream toNbr(procPatch.neighbProcNo(), pBufs);
                        labelList status(pp.size());
                        forAll(pp, i)
                        {
                            const label ci = pp.faceCells()[i];
                            status[i] =
                                ghostSet.found(ci) ? 1
                              : cellsInBoxSet.found(ci) ? 2
                              : 0;
                        }
                        toNbr << status;
                    }
                }

                pBufs.finishedSends();

                DynamicList<label> procGIFaces;
                forAll(bm, patchi)
                {
                    const polyPatch& pp = bm[patchi];
                    if (isA_procNonCyclic(pp))
                    {
                        const processorPolyPatch& procPatch =
                            refCast<const processorPolyPatch>(pp);
                        UIPstream fromNbr(procPatch.neighbProcNo(), pBufs);
                        labelList nbrStatus;
                        fromNbr >> nbrStatus;

                        forAll(pp, i)
                        {
                            const label ci = pp.faceCells()[i];
                            const label myStatus =
                                ghostSet.found(ci) ? 1
                              : cellsInBoxSet.found(ci) ? 2
                              : 0;
                            const label facei = pp.start() + i;

                            if
                            (
                                (
                                    (myStatus == 1 && nbrStatus[i] == 2)
                                 || (myStatus == 2 && nbrStatus[i] == 1)
                                )
                             && faceProcAddr[facei] > 0
                            )
                            {
                                procGIFaces.append(facei);
                            }
                        }
                    }
                }

                label nRecovered = procGIFaces.size();
                reduce(nRecovered, sumOp<label>());

                if (nRecovered > 0)
                {
                    labelList merged
                    (
                        ghostInteriorFaceIndices_.size() + procGIFaces.size()
                    );
                    label mi = 0;
                    forAll(ghostInteriorFaceIndices_, i)
                    {
                        merged[mi++] = ghostInteriorFaceIndices_[i];
                    }
                    forAll(procGIFaces, i)
                    {
                        merged[mi++] = procGIFaces[i];
                    }
                    ghostInteriorFaceIndices_.transfer(merged);

                    Info<< "    Ghost-interior faces on processor"
                        << " boundaries recovered: " << nRecovered
                        << " total" << endl;
                }
            }

            // --- 2. canonical sort permutation for the gathered data ---
            labelList localOrigFaces(ghostInteriorFaceIndices_.size());
            forAll(ghostInteriorFaceIndices_, i)
            {
                localOrigFaces[i] =
                    mag(faceProcAddr[ghostInteriorFaceIndices_[i]]) - 1;
            }

            // Gather original face indices to master
            List<labelList> gatheredFaces(Pstream::nProcs());
            gatheredFaces[Pstream::myProcNo()] = localOrigFaces;
            Pstream::gatherList(gatheredFaces);

            if (Pstream::master())
            {
                // Flatten in the same rank order gatherFieldToMaster() uses
                label totalSize = 0;
                forAll(gatheredFaces, proci)
                {
                    totalSize += gatheredFaces[proci].size();
                }

                labelList allOrigFaces(totalSize);
                label off = 0;
                forAll(gatheredFaces, proci)
                {
                    forAll(gatheredFaces[proci], i)
                    {
                        allOrigFaces[off++] = gatheredFaces[proci][i];
                    }
                }

                // sortedOrder: allOrigFaces[perm[i]] is i-th smallest
                ghostFaceSortPermutation_ = sortedOrder(allOrigFaces);

                Info<< "    Ghost-interior face sort permutation computed ("
                    << ghostFaceSortPermutation_.size() << " entries)"
                    << endl;
            }
        }

        // v1.2 (extractOuterFlux; development stage 54): the OUTER faces of the band -- the source's
        // internal faces between a band cell and a cell that is neither in
        // the window nor in the band (= the oldInternalFaces patch of the
        // mode-2 window).  A face on a processor boundary is contributed by
        // the rank that holds its band cell.  Sign: outward from the band.
        if (extractOuterFlux_)
        {
            DynamicList<label> oFaces, oCells;
            DynamicList<scalar> oSign;
            const labelList& fOwn = mesh_.faceOwner();
            const labelList& fNei = mesh_.faceNeighbour();
            for (label facei = 0; facei < mesh_.nInternalFaces(); ++facei)
            {
                const label o = fOwn[facei], n = fNei[facei];
                if (ghostSet.found(o) && !allCells.found(n))
                {
                    oFaces.append(facei); oCells.append(o); oSign.append(scalar(1));
                }
                else if (ghostSet.found(n) && !allCells.found(o))
                {
                    oFaces.append(facei); oCells.append(n); oSign.append(scalar(-1));
                }
            }
            if (Pstream::parRun())
            {
                PstreamBuffers pBufs(Pstream::commsTypes::nonBlocking);
                const polyBoundaryMesh& bm = mesh_.boundaryMesh();
                forAll(bm, patchi)
                {
                    const polyPatch& pp = bm[patchi];
                    if (isA_procNonCyclic(pp))
                    {
                        const processorPolyPatch& procPatch =
                            refCast<const processorPolyPatch>(pp);
                        UOPstream toNbr(procPatch.neighbProcNo(), pBufs);
                        labelList status(pp.size());
                        forAll(pp, i)
                        {
                            status[i] = allCells.found(pp.faceCells()[i]) ? 1 : 0;
                        }
                        toNbr << status;
                    }
                }
                pBufs.finishedSends();
                forAll(bm, patchi)
                {
                    const polyPatch& pp = bm[patchi];
                    if (isA_procNonCyclic(pp))
                    {
                        const processorPolyPatch& procPatch =
                            refCast<const processorPolyPatch>(pp);
                        UIPstream fromNbr(procPatch.neighbProcNo(), pBufs);
                        labelList nbrStatus;
                        fromNbr >> nbrStatus;
                        forAll(pp, i)
                        {
                            const label ci = pp.faceCells()[i];
                            if (ghostSet.found(ci) && !nbrStatus[i])
                            {
                                // (the flux of a processor face is outward from the local cell)
                                oFaces.append(pp.start() + i); oCells.append(ci); oSign.append(scalar(1));
                            }
                        }
                    }
                }
            }
            const labelList outerCells(oCells);
            outerFaceIndices_ = labelList(oFaces);
            outerSign_ = scalarField(oSign);

            if (Pstream::parRun())
            {
                labelIOList faceProcAddrO
                (
                    IOobject
                    (
                        "faceProcAddressing",
                        mesh_.facesInstance(),
                        polyMesh::meshSubDir,
                        mesh_,
                        IOobject::MUST_READ,
                        IOobject::NO_WRITE
                    )
                );
                labelIOList cellProcAddrO
                (
                    IOobject
                    (
                        "cellProcAddressing",
                        mesh_.facesInstance(),
                        polyMesh::meshSubDir,
                        mesh_,
                        IOobject::MUST_READ,
                        IOobject::NO_WRITE
                    )
                );
                List<labelList> gF(Pstream::nProcs()), gC(Pstream::nProcs());
                labelList& lF = gF[Pstream::myProcNo()];
                labelList& lC = gC[Pstream::myProcNo()];
                lF.setSize(outerFaceIndices_.size());
                lC.setSize(outerFaceIndices_.size());
                forAll(outerFaceIndices_, i)
                {
                    lF[i] = mag(faceProcAddrO[outerFaceIndices_[i]]) - 1;
                    lC[i] = cellProcAddrO[outerCells[i]];
                }
                Pstream::gatherList(gF);
                Pstream::gatherList(gC);
                if (Pstream::master())
                {
                    label total = 0;
                    forAll(gF, proci) total += gF[proci].size();
                    labelList allF(total), allC(total);
                    label off = 0;
                    forAll(gF, proci)
                    {
                        forAll(gF[proci], i)
                        {
                            allF[off] = gF[proci][i];
                            allC[off] = gC[proci][i];
                            ++off;
                        }
                    }
                    outerSortPermutation_ = sortedOrder(allF);
                    outerStoreFaces_.setSize(total);
                    outerStoreOwner_.setSize(total);
                    forAll(outerSortPermutation_, i)
                    {
                        const label a = outerSortPermutation_[i];
                        outerStoreFaces_[i] = allF[a];
                        outerStoreOwner_[i] =
                            findSortedIndex(sortedSourceGhostCells_, allC[a]);
                    }
                }
            }
            else
            {
                outerStoreFaces_ = outerFaceIndices_;
                outerStoreOwner_.setSize(outerFaceIndices_.size());
                forAll(outerCells, i)
                {
                    outerStoreOwner_[i] =
                        findSortedIndex(uniqueGhostCells_, outerCells[i]);
                }
            }
            label nOuter = outerFaceIndices_.size();
            reduce(nOuter, sumOp<label>());
            Info<< "    Outer faces of the band (extractOuterFlux): "
                << nOuter << " total" << endl;
        }
    }

    // Check if extraction region touches wall patches (informational).
    // Walls inside the extraction box (e.g. obstacles) are valid — they are
    // preserved as wall patches in the subset with proper BCs.
    {
        // Build complete cell set (interior + ghost)
        labelHashSet extractionCells(cellsInBoxSet);
        if (extractGhostCells_)
        {
            for (label celli : uniqueGhostCells_)
            {
                extractionCells.insert(celli);
            }
        }

        const polyBoundaryMesh& bm = mesh_.boundaryMesh();
        label localWallFaces = 0;
        wordList wallPatchNames;

        forAll(bm, patchi)
        {
            const polyPatch& pp = bm[patchi];
            if (pp.type() == "wall" || isA<wallPolyPatch>(pp))
            {
                bool patchTouched = false;
                forAll(pp, i)
                {
                    if (extractionCells.found(pp.faceCells()[i]))
                    {
                        ++localWallFaces;
                        patchTouched = true;
                    }
                }
                if (patchTouched)
                {
                    wallPatchNames.append(pp.name());
                }
            }
        }

        label totalWallFaces = localWallFaces;
        reduce(totalWallFaces, sumOp<label>());

        if (totalWallFaces > 0)
        {
            Info<< "    Extraction region includes "
                << totalWallFaces << " wall boundary faces" << nl
                << "    Wall patches: " << wallPatchNames << nl
                << "    These will be preserved in the subset mesh."
                << endl;
        }
    }

    // v1.2: the physical patches stored as a cut boundary
    initCutPatches(cellsInBox);

    // Identify boundary faces of the extraction region:
    // 1. Internal faces where one cell is inside, one is outside
    // 2. Processor boundary faces where local cell is inside, remote is outside
    //    (or local is outside, remote is inside - need both for proper coverage)

    DynamicList<label> boundaryFaceIndices;
    DynamicList<label> boundaryCellInside;
    DynamicList<label> boundaryCellOutside;
    DynamicList<vector> boundaryFaceCentres;
    DynamicList<scalar> boundaryWeights;

    // Also track faces where outside cell is on another processor
    DynamicList<label> procBoundaryLocalFaceIdx;  // index in our boundary list
    DynamicList<label> procBoundaryRemoteCell;    // remote cell index
    DynamicList<label> procBoundaryRemoteProc;    // which processor

    const vectorField& faceCentresAll = mesh_.faceCentres();

    // 1. Check internal faces
    for (label facei = 0; facei < mesh_.nInternalFaces(); ++facei)
    {
        label owner = mesh_.faceOwner()[facei];
        label neighbour = mesh_.faceNeighbour()[facei];

        bool ownerInside = cellsInBoxSet.found(owner);
        bool neighbourInside = cellsInBoxSet.found(neighbour);

        if (ownerInside != neighbourInside)
        {
            // This is a boundary face of the extraction region
            label cellInside = ownerInside ? owner : neighbour;
            label cellOutside = ownerInside ? neighbour : owner;

            boundaryFaceIndices.append(facei);
            boundaryCellInside.append(cellInside);
            boundaryCellOutside.append(cellOutside);
            boundaryFaceCentres.append(faceCentresAll[facei]);

            // Compute weight
            const point& Cf = faceCentresAll[facei];
            const point& Ci = cellCentres[cellInside];
            const point& Co = cellCentres[cellOutside];

            scalar d_inside = mag(Cf - Ci);
            scalar d_outside = mag(Cf - Co);
            scalar d_total = d_inside + d_outside;

            boundaryWeights.append(d_outside / (d_total + SMALL));
        }
    }

    // 2. Check processor boundary faces
    const polyBoundaryMesh& pbm = mesh_.boundaryMesh();

    forAll(pbm, patchi)
    {
        const polyPatch& pp = pbm[patchi];

        if (isA_procNonCyclic(pp))
        {
            const processorPolyPatch& procPatch =
                refCast<const processorPolyPatch>(pp);

            label nbrProc = procPatch.neighbProcNo();

            forAll(pp, i)
            {
                label facei = pp.start() + i;
                label owner = mesh_.faceOwner()[facei];

                bool ownerInside = cellsInBoxSet.found(owner);

                // For processor patches, we need to know if the remote cell
                // is inside or outside. We'll exchange this info.
                // For now, mark faces where local cell is inside
                // (the remote cell data will be fetched during interpolation)

                if (ownerInside)
                {
                    // Local cell is inside, remote might be outside
                    // We'll store this and verify during comm exchange
                    boundaryFaceIndices.append(facei);
                    boundaryCellInside.append(owner);
                    boundaryCellOutside.append(-1);  // Mark as remote
                    boundaryFaceCentres.append(faceCentresAll[facei]);

                    // Weight will be computed after getting remote cell centre
                    boundaryWeights.append(-1.0);  // Placeholder

                    // Track for parallel communication
                    procBoundaryLocalFaceIdx.append(boundaryFaceIndices.size() - 1);
                    procBoundaryRemoteCell.append(i);  // Index in processor patch
                    procBoundaryRemoteProc.append(nbrProc);
                }
            }
        }
    }

    // Exchange information about which cells are inside the box
    // across processor boundaries to identify true boundary faces
    if (Pstream::parRun())
    {
        initializeParallelComm();
        identifyProcessorBoundaryFaces(cellsInBox);
    }

    // Transfer to member variables
    oldInternalFaceIndices_.transfer(boundaryFaceIndices);
    faceCellsInside_.transfer(boundaryCellInside);
    faceCellsOutside_.transfer(boundaryCellOutside);
    faceCentres_.transfer(boundaryFaceCentres);
    faceWeights_.transfer(boundaryWeights);

    remoteFaceIndices_.transfer(procBoundaryLocalFaceIdx);
    remoteCellIndices_.transfer(procBoundaryRemoteCell);
    remoteCellProcs_.transfer(procBoundaryRemoteProc);

    hasProcessorBoundaryFaces_ = !remoteFaceIndices_.empty();
    reduce(hasProcessorBoundaryFaces_, orOp<bool>());

    // Create global index for face numbering
    globalFaceIndexPtr_.reset(new globalIndex(oldInternalFaceIndices_.size()));
    nGlobalFaces_ = globalFaceIndexPtr_->totalSize();

    // Now we need to actually determine which processor boundary faces
    // are true extraction boundaries (remote cell is outside box)
    if (Pstream::parRun() && hasProcessorBoundaryFaces_)
    {
        // Exchange cell-in-box status across processor boundaries
        PstreamBuffers pBufs(Pstream::commsTypes::nonBlocking);

        // For each processor patch, send status of our boundary cells
        forAll(pbm, patchi)
        {
            const polyPatch& pp = pbm[patchi];

            if (isA_procNonCyclic(pp))
            {
                const processorPolyPatch& procPatch =
                    refCast<const processorPolyPatch>(pp);

                // Send: for each face, is our cell inside the box?
                boolList localInside(pp.size());
                forAll(pp, i)
                {
                    label owner = mesh_.faceOwner()[pp.start() + i];
                    localInside[i] = cellsInBoxSet.found(owner);
                }

                UOPstream toNbr(procPatch.neighbProcNo(), pBufs);
                toNbr << localInside;
            }
        }

        pBufs.finishedSends();

        // Receive and process - store results for later filtering
        Map<bool> procFaceIsBoundary;  // Store boundary status for filtering
        forAll(pbm, patchi)
        {
            const polyPatch& pp = pbm[patchi];

            if (isA_procNonCyclic(pp))
            {
                const processorPolyPatch& procPatch =
                    refCast<const processorPolyPatch>(pp);

                boolList remoteInside(pp.size());
                UIPstream fromNbr(procPatch.neighbProcNo(), pBufs);
                fromNbr >> remoteInside;

                // Store boundary status for each processor face
                forAll(pp, i)
                {
                    label facei = pp.start() + i;
                    label owner = mesh_.faceOwner()[facei];
                    bool localIn = cellsInBoxSet.found(owner);
                    bool remoteIn = remoteInside[i];

                    // True boundary if exactly one is inside
                    procFaceIsBoundary.insert(facei, localIn != remoteIn);
                }
            }
        }

        // Exchange cell centres for weight computation
        PstreamBuffers pBufs2(Pstream::commsTypes::nonBlocking);

        forAll(pbm, patchi)
        {
            const polyPatch& pp = pbm[patchi];

            if (isA_procNonCyclic(pp))
            {
                const processorPolyPatch& procPatch =
                    refCast<const processorPolyPatch>(pp);

                // Send cell centres for our boundary cells
                vectorField localCentres(pp.size());
                forAll(pp, i)
                {
                    label owner = mesh_.faceOwner()[pp.start() + i];
                    localCentres[i] = cellCentres[owner];
                }

                UOPstream toNbr(procPatch.neighbProcNo(), pBufs2);
                toNbr << localCentres;
            }
        }

        pBufs2.finishedSends();

        // Receive remote cell centres and compute weights
        forAll(pbm, patchi)
        {
            const polyPatch& pp = pbm[patchi];

            if (isA_procNonCyclic(pp))
            {
                const processorPolyPatch& procPatch =
                    refCast<const processorPolyPatch>(pp);

                vectorField remoteCentres(pp.size());
                UIPstream fromNbr(procPatch.neighbProcNo(), pBufs2);
                fromNbr >> remoteCentres;

                // Store remote centres for faces we own
                forAll(remoteFaceIndices_, idx)
                {
                    if (remoteCellProcs_[idx] == procPatch.neighbProcNo())
                    {
                        label localFaceIdx = remoteFaceIndices_[idx];
                        label patchFaceIdx = remoteCellIndices_[idx];

                        // Compute weight using remote cell centre
                        const point& Cf = faceCentres_[localFaceIdx];
                        const point& Ci = cellCentres[faceCellsInside_[localFaceIdx]];
                        const point& Co = remoteCentres[patchFaceIdx];

                        scalar d_inside = mag(Cf - Ci);
                        scalar d_outside = mag(Cf - Co);
                        scalar d_total = d_inside + d_outside;

                        faceWeights_[localFaceIdx] = d_outside / (d_total + SMALL);

                        // Store remote cell index (local index on remote proc)
                        // This will be used for field value exchange
                        faceCellsOutside_[localFaceIdx] = patchFaceIdx;
                    }
                }
            }
        }


        // Filter out faces that are not true boundaries
        // (where both cells ended up being inside the box)
        // Use procFaceIsBoundary Map computed during pBufs exchange
        DynamicList<label> validFaceIndices;
        DynamicList<label> validCellInside;
        DynamicList<label> validCellOutside;
        DynamicList<vector> validFaceCentres;
        DynamicList<scalar> validWeights;
        DynamicList<label> validRemoteFaceIdx;
        DynamicList<label> validRemoteCellIdx;
        DynamicList<label> validRemoteProc;


        // Filter face lists
        forAll(oldInternalFaceIndices_, i)
        {
            label facei = oldInternalFaceIndices_[i];

            bool keep = true;
            if (facei >= mesh_.nInternalFaces())
            {
                // Processor boundary face - check if true boundary
                auto iter = procFaceIsBoundary.find(facei);
                if (iter.good())
                {
                    keep = iter.val();
                    // Only keep if local cell is inside (we own this face)
                    if (keep)
                    {
                        label owner = mesh_.faceOwner()[facei];
                        keep = cellsInBoxSet.found(owner);
                    }
                }
            }

            if (keep)
            {
                validFaceIndices.append(oldInternalFaceIndices_[i]);
                validCellInside.append(faceCellsInside_[i]);
                validCellOutside.append(faceCellsOutside_[i]);
                validFaceCentres.append(faceCentres_[i]);
                validWeights.append(faceWeights_[i]);
            }
        }

        // Update remote face tracking
        forAll(remoteFaceIndices_, i)
        {
            label oldIdx = remoteFaceIndices_[i];
            label facei = oldInternalFaceIndices_[oldIdx];

            auto iter = procFaceIsBoundary.find(facei);
            if (iter.good() && iter.val())
            {
                label owner = mesh_.faceOwner()[facei];
                if (cellsInBoxSet.found(owner))
                {
                    // Find new index
                    label newIdx = -1;
                    forAll(validFaceIndices, j)
                    {
                        if (validFaceIndices[j] == facei)
                        {
                            newIdx = j;
                            break;
                        }
                    }

                    if (newIdx >= 0)
                    {
                        validRemoteFaceIdx.append(newIdx);
                        validRemoteCellIdx.append(remoteCellIndices_[i]);
                        validRemoteProc.append(remoteCellProcs_[i]);
                    }
                }
            }
        }

        oldInternalFaceIndices_.transfer(validFaceIndices);
        faceCellsInside_.transfer(validCellInside);
        faceCellsOutside_.transfer(validCellOutside);
        faceCentres_.transfer(validFaceCentres);
        faceWeights_.transfer(validWeights);
        remoteFaceIndices_.transfer(validRemoteFaceIdx);
        remoteCellIndices_.transfer(validRemoteCellIdx);
        remoteCellProcs_.transfer(validRemoteProc);

        // Recreate global index with filtered count
        globalFaceIndexPtr_.reset(new globalIndex(oldInternalFaceIndices_.size()));
        nGlobalFaces_ = globalFaceIndexPtr_->totalSize();
    }

    // Canonical ordering for the gathered oldInternalFaces data (points
    // file and every per-frame field).  gatherFieldToMaster() and
    // gatherFaceDataToMaster() concatenate per-processor data in rank
    // order, which depends on the decomposition.  Mirror the
    // ghost-interior face fix: translate the (final, filtered) local face
    // indices to ORIGINAL (serial) mesh face indices via
    // faceProcAddressing and store the master-side sort permutation.  The
    // sort key is the integer source face index — globally unique (each
    // surface face is contributed by exactly one rank: internal faces by
    // their owner rank, processor-straddling faces only by the rank whose
    // cell is inside the box, see the filter above) and free of
    // floating-point comparisons.  Sorting by it reproduces the serial
    // extraction order, which enumerates internal faces ascending.
    if (Pstream::parRun())
    {
        labelIOList faceProcAddr
        (
            IOobject
            (
                "faceProcAddressing",
                mesh_.facesInstance(),
                polyMesh::meshSubDir,
                mesh_,
                IOobject::MUST_READ,
                IOobject::NO_WRITE
            )
        );

        labelList localOrigFaces(oldInternalFaceIndices_.size());
        forAll(oldInternalFaceIndices_, i)
        {
            localOrigFaces[i] =
                mag(faceProcAddr[oldInternalFaceIndices_[i]]) - 1;
        }

        List<labelList> gatheredFaces(Pstream::nProcs());
        gatheredFaces[Pstream::myProcNo()] = localOrigFaces;
        Pstream::gatherList(gatheredFaces);

        if (Pstream::master())
        {
            // Flatten in the same rank order the data gathers use
            label totalSize = 0;
            forAll(gatheredFaces, proci)
            {
                totalSize += gatheredFaces[proci].size();
            }

            labelList allOrigFaces(totalSize);
            label off = 0;
            forAll(gatheredFaces, proci)
            {
                forAll(gatheredFaces[proci], i)
                {
                    allOrigFaces[off++] = gatheredFaces[proci][i];
                }
            }

            // sortedOrder: allOrigFaces[perm[i]] is i-th smallest
            oldFaceSortPermutation_ = sortedOrder(allOrigFaces);

            Info<< "    oldInternalFaces sort permutation computed ("
                << oldFaceSortPermutation_.size() << " entries)" << endl;
        }
    }

    // Create mesh subset for initial field output (only needs local cells).
    // NOTE: setCellSubset is collective in parallel - all procs must call it.
    // resimFoam fix 2026-07-05: skip construction entirely when it has no
    // consumer (parallel run with empty initialFields). On AMI-bearing
    // meshes the subset construction itself disturbs the parent mesh
    // cyclicAMI lazy state (communicator/map caching); every later AMI
    // boundary evaluate from FO context (ours or e.g. the stock forces FO)
    // then dereferences an unallocated mapDistribute. All consumers of
    // meshSubsetPtr_ are null-guarded.
    if (!Pstream::parRun() || !initialFieldNames_.empty())
    {
        meshSubsetPtr_.reset(new fvMeshSubset(mesh_));
        if (!cellsInBox.empty())
        {
            meshSubsetPtr_->setCellSubset(cellsInBox);
        }
        else if (Pstream::parRun())
        {
            // For processors with no cells in box, create empty subset
            labelList emptyList;
            meshSubsetPtr_->setCellSubset(emptyList);
        }
    }

    label localFaces = oldInternalFaceIndices_.size();
    reduce(localFaces, sumOp<label>());

    Info<< "    Extraction region boundary has " << localFaces
        << " faces globally" << endl;

    if (Pstream::parRun())
    {
        Info<< "    This processor has "
            << oldInternalFaceIndices_.size() << " boundary faces" << endl;

        if (hasProcessorBoundaryFaces_)
        {
            label nProcFaces = remoteFaceIndices_.size();
            reduce(nProcFaces, sumOp<label>());
            Info<< "    " << nProcFaces
                << " faces cross processor boundaries" << endl;
        }
    }

    subsetInitialized_ = true;
}


void Foam::functionObjects::resimExtract::initializeParallelComm()
{
    // Initialize parallel communication structures
    // This is called once during setup
}


void Foam::functionObjects::resimExtract::identifyProcessorBoundaryFaces
(
    const labelList& cellsInBox
)
{
    // Additional processor boundary handling done in initializeSubset
    // This function reserved for more complex processing if needed
}


void Foam::functionObjects::resimExtract::gatherFaceDataToMaster
(
    vectorField& allFaceCentres,
    scalarField& allFaceWeights,
    labelList& allFaceCellsInside,
    labelList& allFaceCellsOutside
) const
{
    if (!Pstream::parRun())
    {
        // Serial - just copy
        allFaceCentres = faceCentres_;
        allFaceWeights = faceWeights_;
        allFaceCellsInside = faceCellsInside_;
        allFaceCellsOutside = faceCellsOutside_;
        return;
    }

    // Gather all face centres to master
    List<vectorField> gatheredCentres(Pstream::nProcs());
    gatheredCentres[Pstream::myProcNo()] = faceCentres_;
    Pstream::gatherList(gatheredCentres);

    List<scalarField> gatheredWeights(Pstream::nProcs());
    gatheredWeights[Pstream::myProcNo()] = faceWeights_;
    Pstream::gatherList(gatheredWeights);

    List<labelList> gatheredCellsInside(Pstream::nProcs());
    gatheredCellsInside[Pstream::myProcNo()] = faceCellsInside_;
    Pstream::gatherList(gatheredCellsInside);

    List<labelList> gatheredCellsOutside(Pstream::nProcs());
    gatheredCellsOutside[Pstream::myProcNo()] = faceCellsOutside_;
    Pstream::gatherList(gatheredCellsOutside);

    if (Pstream::master())
    {
        // Combine all data
        label totalSize = 0;
        forAll(gatheredCentres, proci)
        {
            totalSize += gatheredCentres[proci].size();
        }

        allFaceCentres.setSize(totalSize);
        allFaceWeights.setSize(totalSize);
        allFaceCellsInside.setSize(totalSize);
        allFaceCellsOutside.setSize(totalSize);

        label offset = 0;
        forAll(gatheredCentres, proci)
        {
            forAll(gatheredCentres[proci], i)
            {
                allFaceCentres[offset + i] = gatheredCentres[proci][i];
                allFaceWeights[offset + i] = gatheredWeights[proci][i];
                allFaceCellsInside[offset + i] = gatheredCellsInside[proci][i];
                allFaceCellsOutside[offset + i] = gatheredCellsOutside[proci][i];
            }
            offset += gatheredCentres[proci].size();
        }
    }
}


void Foam::functionObjects::resimExtract::gatherAndWriteSubsetMesh()
{
    // In parallel mode, we don't write the mesh directly because combining
    // distributed meshes with processor boundaries is complex (requires
    // proper point merging at processor interfaces).
    //
    // Instead, we write the extraction box parameters and let
    // resimInit create the subset mesh from the source case.
    //
    // The initial fields are still gathered and written by the extractor.

    if (!Pstream::parRun())
    {
        // Serial - mesh is written directly in writeSubsetMesh()
        return;
    }

    // Only master writes the extraction parameters
    if (Pstream::master())
    {
        fileName meshDir = outputDir_ / "constant" / "polyMesh";
        mkDir(meshDir);

        // Write extraction box parameters for resimInit
        {
            OFstream os(meshDir / "extractionBox");
            writeFoamFileHeader(os, "dictionary", "extractionBox");

            os << "// Extraction region for mesh creation" << nl;
            os << "// resimInit will create subset mesh from source case" << nl << nl;

            os.writeEntry("regionType", region_.typeName());
            if (region_.type == extractionRegion::BOX)
            {
                os.writeEntry("boxMin", region_.p1);
                os.writeEntry("boxMax", region_.p2);
            }
            else if (region_.type == extractionRegion::CYLINDER)
            {
                os.writeEntry("cylinderPoint1", region_.p1);
                os.writeEntry("cylinderPoint2", region_.p2);
                os.writeEntry("cylinderRadius", region_.radius);
            }
            else if (region_.type == extractionRegion::PLANES)
            {
                os.writeEntry("planePoints", region_.planePoints);
                os.writeEntry("planeNormals", region_.planeNormals);
            }
            else
            {
                os.writeEntry("cellZoneName", region_.zoneName);
                if (!zoneFilePath_.empty())
                {
                    // (v1.2: resimInit reads the same list when the
                    // source mesh has no such zone)
                    os.writeEntry("zoneFile", zoneFilePath_);
                }
            }
            os.writeEntry("nGlobalFaces", nGlobalFaces_);
        }

        Info<< "    Written extraction parameters for parallel case" << nl
            << "    resimInit will create mesh from source case" << endl;
    }
}


void Foam::functionObjects::resimExtract::gatherAndWriteInitialFields()
{
    // Gather subset field values from all processors and write combined fields
    // Uses exact cell values from fvMeshSubset (no interpolation)

    if (!Pstream::parRun())
    {
        return;  // Serial case handled elsewhere
    }

    const word timeName = mesh_.time().timeName();

    // Gather cell counts for field assembly
    label localNCells = 0;
    label localNBoundaryFaces = 0;

    if (meshSubsetPtr_)
    {
        const fvMesh& subMesh = meshSubsetPtr_->subMesh();
        localNCells = subMesh.nCells();

        const polyBoundaryMesh& bm = subMesh.boundaryMesh();
        forAll(bm, patchi)
        {
            if (bm[patchi].name() == "oldInternalFaces")
            {
                localNBoundaryFaces = bm[patchi].size();
                break;
            }
        }
    }

    labelList gatheredNCells(Pstream::nProcs());
    gatheredNCells[Pstream::myProcNo()] = localNCells;
    Pstream::gatherList(gatheredNCells);

    labelList gatheredNBoundaryFaces(Pstream::nProcs());
    gatheredNBoundaryFaces[Pstream::myProcNo()] = localNBoundaryFaces;
    Pstream::gatherList(gatheredNBoundaryFaces);

    // Calculate totals on master
    label totalCells = 0;
    label totalBoundaryFaces = 0;
    if (Pstream::master())
    {
        forAll(gatheredNCells, proci)
        {
            totalCells += gatheredNCells[proci];
            totalBoundaryFaces += gatheredNBoundaryFaces[proci];
        }
    }

    // Create output directory on master
    fileName timeDir = outputDir_ / timeName;
    if (Pstream::master())
    {
        mkDir(timeDir);
    }
    UPstream::barrier(UPstream::worldComm);

    Info<< type() << " " << name() << ": Writing initial fields to "
        << timeDir << " (gathered from " << Pstream::nProcs() << " processors)" << nl
        << "    Initial fields: " << initialFieldNames_ << endl;

    for (const word& fieldName : initialFieldNames_)
    {
        // Try scalar field
        const auto* sfPtr = mesh_.findObject<volScalarField>(fieldName);
        if (sfPtr)
        {
            // Get local subset field values (exact, no interpolation)
            scalarField localInternal;
            scalarField localBoundary;

            if (meshSubsetPtr_)
            {
                tmp<volScalarField> tsubField = meshSubsetPtr_->interpolate(*sfPtr);
                const volScalarField& subField = tsubField();
                localInternal = subField.primitiveField();

                // Get boundary values for oldInternalFaces
                const fvMesh& subMesh = meshSubsetPtr_->subMesh();
                forAll(subMesh.boundary(), patchi)
                {
                    if (subMesh.boundary()[patchi].name() == "oldInternalFaces")
                    {
                        localBoundary = subField.boundaryField()[patchi];
                        break;
                    }
                }
            }

            // Gather to master
            List<scalarField> gatheredInternal(Pstream::nProcs());
            gatheredInternal[Pstream::myProcNo()] = localInternal;
            Pstream::gatherList(gatheredInternal);

            List<scalarField> gatheredBoundary(Pstream::nProcs());
            gatheredBoundary[Pstream::myProcNo()] = localBoundary;
            Pstream::gatherList(gatheredBoundary);

            if (Pstream::master())
            {
                // Combine fields
                scalarField allInternal(totalCells);
                scalarField allBoundary(totalBoundaryFaces);

                label cellOffset = 0;
                label bfaceOffset = 0;
                forAll(gatheredInternal, proci)
                {
                    forAll(gatheredInternal[proci], i)
                    {
                        allInternal[cellOffset + i] = gatheredInternal[proci][i];
                    }
                    cellOffset += gatheredInternal[proci].size();

                    forAll(gatheredBoundary[proci], i)
                    {
                        allBoundary[bfaceOffset + i] = gatheredBoundary[proci][i];
                    }
                    bfaceOffset += gatheredBoundary[proci].size();
                }

                // Write field (respects writeFormat_ for binary support)
                OFstream os
                (
                    timeDir / fieldName,
                    IOstreamOption(writeFormat_, IOstreamOption::currentVersion)
                );
                writeFoamFileHeader(os, "volScalarField", fieldName, writeFormat_);

                os << "dimensions      " << sfPtr->dimensions() << ";" << nl << nl;

                allInternal.writeEntry("internalField", os);
                os << nl;

                os << "boundaryField" << nl << '{' << nl;
                os << "    oldInternalFaces" << nl
                   << "    {" << nl
                   << "        type            calculated;" << nl;
                os << "        ";
                allBoundary.writeEntry("value", os);
                os << "    }" << nl;
                os << '}' << nl;
            }
            continue;
        }

        // Try vector field
        const auto* vfPtr = mesh_.findObject<volVectorField>(fieldName);
        if (vfPtr)
        {
            vectorField localInternal;
            vectorField localBoundary;

            if (meshSubsetPtr_)
            {
                tmp<volVectorField> tsubField = meshSubsetPtr_->interpolate(*vfPtr);
                const volVectorField& subField = tsubField();
                localInternal = subField.primitiveField();

                const fvMesh& subMesh = meshSubsetPtr_->subMesh();
                forAll(subMesh.boundary(), patchi)
                {
                    if (subMesh.boundary()[patchi].name() == "oldInternalFaces")
                    {
                        localBoundary = subField.boundaryField()[patchi];
                        break;
                    }
                }
            }

            List<vectorField> gatheredInternal(Pstream::nProcs());
            gatheredInternal[Pstream::myProcNo()] = localInternal;
            Pstream::gatherList(gatheredInternal);

            List<vectorField> gatheredBoundary(Pstream::nProcs());
            gatheredBoundary[Pstream::myProcNo()] = localBoundary;
            Pstream::gatherList(gatheredBoundary);

            if (Pstream::master())
            {
                vectorField allInternal(totalCells);
                vectorField allBoundary(totalBoundaryFaces);

                label cellOffset = 0;
                label bfaceOffset = 0;
                forAll(gatheredInternal, proci)
                {
                    forAll(gatheredInternal[proci], i)
                    {
                        allInternal[cellOffset + i] = gatheredInternal[proci][i];
                    }
                    cellOffset += gatheredInternal[proci].size();

                    forAll(gatheredBoundary[proci], i)
                    {
                        allBoundary[bfaceOffset + i] = gatheredBoundary[proci][i];
                    }
                    bfaceOffset += gatheredBoundary[proci].size();
                }

                OFstream os
                (
                    timeDir / fieldName,
                    IOstreamOption(writeFormat_, IOstreamOption::currentVersion)
                );
                writeFoamFileHeader(os, "volVectorField", fieldName, writeFormat_);

                os << "dimensions      " << vfPtr->dimensions() << ";" << nl << nl;

                allInternal.writeEntry("internalField", os);
                os << nl;

                os << "boundaryField" << nl << '{' << nl;
                os << "    oldInternalFaces" << nl
                   << "    {" << nl
                   << "        type            calculated;" << nl;
                os << "        ";
                allBoundary.writeEntry("value", os);
                os << "    }" << nl;
                os << '}' << nl;
            }
        }
    }
}


void Foam::functionObjects::resimExtract::writeSubsetMesh()
{
    if (meshWritten_)
    {
        return;
    }

    // Gather face centres to master for boundaryData output
    vectorField allFaceCentres;
    scalarField allFaceWeights;
    labelList allFaceCellsInside;
    labelList allFaceCellsOutside;

    gatherFaceDataToMaster
    (
        allFaceCentres,
        allFaceWeights,
        allFaceCellsInside,
        allFaceCellsOutside
    );

    // In parallel, gather and write combined subset mesh
    if (Pstream::parRun())
    {
        gatherAndWriteSubsetMesh();
    }

    // Compute total ghost cells across all processors (collective operation,
    // must be called by ALL processes before the master-only block)
    label totalGhostCells = uniqueGhostCells_.size();
    if (extractGhostCells_)
    {
        reduce(totalGhostCells, sumOp<label>());
    }

    // Only master writes (or serial)
    if (Pstream::master())
    {
        // Create output directory structure
        fileName meshDir = outputDir_ / "constant" / "polyMesh";
        mkDir(meshDir);

        Info<< type() << " " << name() << ": Writing subset mesh data to "
            << outputDir_ << endl;

        if (!Pstream::parRun() && meshSubsetPtr_)
        {
            // Serial case: write full subset mesh
            const fvMesh& subMesh = meshSubsetPtr_->subMesh();
            const polyMesh& pm = subMesh;

            // Points
            {
                OFstream os(meshDir / "points", IOstreamOption(writeFormat_));
                writeFoamFileHeader(os, "vectorField", "points", writeFormat_);
                os << pm.points();
            }

            // Faces
            {
                OFstream os(meshDir / "faces", IOstreamOption(writeFormat_));
                writeFoamFileHeader(os, "faceList", "faces", writeFormat_);
                os << pm.faces();
            }

            // Owner
            {
                OFstream os(meshDir / "owner", IOstreamOption(writeFormat_));
                writeFoamFileHeader(os, "labelList", "owner", writeFormat_);
                os << pm.faceOwner();
            }

            // Neighbour
            {
                OFstream os(meshDir / "neighbour", IOstreamOption(writeFormat_));
                writeFoamFileHeader(os, "labelList", "neighbour", writeFormat_);
                os << pm.faceNeighbour();
            }

            // Boundary - preserve all non-empty source patches.
            // Use polyPatch::write(Ostream&) for polymorphic emit so cyclic
            // patches keep neighbourPatch/transform/separationVector etc.
            // oldInternalFaces is overridden to type "patch" regardless of
            // what fvMeshSubset assigned.
            {
                OFstream os(meshDir / "boundary");
                writeFoamFileHeader(os, "polyBoundaryMesh", "boundary");

                const polyBoundaryMesh& bm = pm.boundaryMesh();

                label nPatches = 0;
                forAll(bm, patchi)
                {
                    if (bm[patchi].size() > 0) ++nPatches;
                }

                os << nPatches << nl << "(" << nl;
                forAll(bm, patchi)
                {
                    const polyPatch& subPp = bm[patchi];
                    if (subPp.size() == 0) continue;

                    os << "    " << subPp.name() << nl
                       << "    {" << nl;

                    if (subPp.name() == "oldInternalFaces")
                    {
                        os.writeEntry("type", word("patch"));
                        os.writeEntry("nFaces", subPp.size());
                        os.writeEntry("startFace", subPp.start());
                    }
                    else
                    {
                        // Polymorphic dispatch: cyclicPolyPatch::write
                        // emits neighbourPatch, transform, etc.
                        subPp.write(os);
                    }

                    os << "    }" << nl;
                }
                os << ")" << nl;
            }

            Info<< "    Written subset mesh with "
                << subMesh.nCells() << " cells" << endl;

            // Write sourceCellMap for the serial store mesh (subset cell ->
            // source cell, fvMeshSubset order). resimInit rewrites this map
            // when it recreates the mesh (ghost mode); for cases that REUSE
            // the stored mesh as written (mode 3: resimInit -mode3BC on a
            // serial store) this is the only map, and resimCompare needs it
            // to compare window fields against the source.
            {
                fileName ghostDir =
                    outputDir_ / "constant" / "boundaryData" / "ghostCells";
                mkDir(ghostDir);

                OFstream os
                (
                    ghostDir / "sourceCellMap",
                    IOstreamOption(writeFormat_)
                );
                writeFoamFileHeader
                (
                    os, "labelList", "sourceCellMap", writeFormat_
                );
                os << meshSubsetPtr_->cellMap();

                Info<< "    Written sourceCellMap ("
                    << meshSubsetPtr_->cellMap().size()
                    << " entries) to " << ghostDir << endl;
            }
        }
        // Note: In parallel mode, extractionBox is written by gatherAndWriteSubsetMesh()

        // Write face centres for reference (used by resim BC)
        fileName boundaryDir = outputDir_ / "constant" / "boundaryData" / "oldInternalFaces";
        mkDir(boundaryDir);

        {
            OFstream os(boundaryDir / "points", IOstreamOption(writeFormat_));
            writeFoamFileHeader(os, "vectorField", "points", writeFormat_);
            if (Pstream::parRun())
            {
                // Canonical (serial) order.  The SAME permutation orders
                // every per-frame field write below, preserving the
                // points<->values pairing the resim BCs rely on.
                os << reorderByPermutation
                (
                    allFaceCentres, oldFaceSortPermutation_
                )();
            }
            else
            {
                os << allFaceCentres;
            }
        }

        {
            // the time at which these points were written: the replay of a rotating window turns the store's
            // points from this time to its own start (resimWindowRecipe::rotationFromCase)
            OFstream os(boundaryDir / "pointsTime");
            os.precision(17);
            os  << "FoamFile { version 2.0; format ascii; class dictionary; object pointsTime; }" << nl
                << "pointsTime " << mesh_.time().value() << ";" << nl;
        }

        // Write extraction metadata for validation during reconstruction.
        // Preserve any pre-existing metadata so that resume runs (detected in
        // read()) keep the original extractionStartTime, openfoamVersion, etc.
        // — the read()-time resume check has already gated us in, but we
        // must not overwrite the file the resume detection just keyed on.
        // NOTE: this isFile() is divergence-safe as-is — it executes inside
        // the enclosing if (Pstream::master()) block only (single filesystem
        // observer) and no collectives occur before that block ends.
        if (!isFile(boundaryDir / "extractionMetadata"))
        {
            OFstream os(boundaryDir / "extractionMetadata");
            writeFoamFileHeader(os, "dictionary", "extractionMetadata");

            const Time& runTime = mesh_.time();

            os << "// Extraction metadata for resim reconstruction" << nl
               << "// Reconstruction MUST use identical settings" << nl << nl;

            // OpenFOAM version information
            os.writeEntry("openfoamVersion", word(foamVersion::version));
            os.writeEntry("openfoamApi", foamVersion::api);

            // Solver/application name
            const word solverName = runTime.controlDict().getOrDefault<word>
            (
                "application",
                word("unknown")
            );
            os.writeEntry("solver", solverName);

            os << nl << "// Time settings" << nl;

            os.writeEntry("deltaT", runTime.deltaTValue());
            os.writeEntry("adjustTimeStep", runTime.controlDict().getOrDefault<Switch>("adjustTimeStep", false));

            // Write time precision
            const unsigned int timePrecision = IOstream::defaultPrecision();
            os.writeEntry("timePrecision", timePrecision);

            // stage 44: the normal gradients (grad<field>) are d/dn along the
            // subset's outward normal (older stores: the source face's
            // owner -> neighbour normal for scalar fields; v1.2: also with
            // normalGradientOrientation source or controlDict resimLegacy)
            os.writeEntry
            (
                "normalGradientOrientation",
                word(orientNormalGradients_ ? "outward" : "source")
            );

            // Write startTime for reference
            os.writeEntry("extractionStartTime", runTime.value());

            // Check if using fixed time step
            if (runTime.controlDict().found("deltaT"))
            {
                os.writeEntry("fixedDeltaT", runTime.controlDict().get<scalar>("deltaT"));
            }

            // Write extraction region for reference
            os << nl << "// Extraction region" << nl;
            os.writeEntry("regionType", region_.typeName());
            if (region_.type == extractionRegion::BOX)
            {
                os.writeEntry("boxMin", region_.p1);
                os.writeEntry("boxMax", region_.p2);
            }
            else if (region_.type == extractionRegion::CYLINDER)
            {
                os.writeEntry("cylinderPoint1", region_.p1);
                os.writeEntry("cylinderPoint2", region_.p2);
                os.writeEntry("cylinderRadius", region_.radius);
            }
            else if (region_.type == extractionRegion::PLANES)
            {
                os.writeEntry("planePoints", region_.planePoints);
                os.writeEntry("planeNormals", region_.planeNormals);
            }
            else
            {
                os.writeEntry("cellZoneName", region_.zoneName);
                if (!zoneFilePath_.empty())
                {
                    // (v1.2: resimInit reads the same list when the
                    // source mesh has no such zone)
                    os.writeEntry("zoneFile", zoneFilePath_);
                }
            }

            // Write pRefPoint at center of extraction region
            // This ensures consistent pressure reference between source and reconstruction
            point pRefPoint = regionCentre_;
            os << nl << "// Pressure reference point (center of extraction region)" << nl;
            os.writeEntry("pRefPoint", pRefPoint);

            // Parallel info
            if (Pstream::parRun())
            {
                os << nl << "// Parallel extraction info" << nl;
                os.writeEntry("nProcs", Pstream::nProcs());
                os.writeEntry("nGlobalFaces", nGlobalFaces_);
            }

            // Write format info
            os << nl << "// Boundary data format" << nl;
            os.writeEntry("encrypted", useEncryption_);

            // Output format (mesh and initial fields)
            os << nl << "// Output format" << nl;
            os.writeEntry("writeFormat", (writeFormat_ == IOstreamOption::BINARY) ? "binary" : "ascii");

            // Ghost cell info
            os << nl << "// Ghost cell data" << nl;
            os.writeEntry("extractGhostCells", extractGhostCells_);
            if (extractGhostCells_)
            {
                os.writeEntry("nGhostLayers", nGhostLayers_);
                os.writeEntry("nGhostCells", totalGhostCells);
            }

            // Frozen wall-distance store: yWall is the START-of-extraction
            // wall distance of the SOURCE mesh at all window cells
            // (ROI + band) - exact for static-mesh sources; on a moving
            // mesh it is a snapshot only.  Consumed by the replay member
            // via the pimpleFoamPrecise PIMPLE flag sourceWallDist.
            os.writeEntry("extractWallDist", extractWallDist_);

            // Rotating-frame block (additive): consumed by
            // resimRotorFrame and by the co-rotating replay's hard
            // startup check.  theta0 is the rotation angle of the (already
            // moved) mesh at THIS moment — the subset-selection time — the
            // orientation at which the subset mesh above was written.
            // Written at max_digits10 so the doubles round-trip exactly
            // (the whole point of the single source of truth).
            if (frameRotating_)
            {
                const scalar theta0 = frameOmega_*runTime.value();

                os << nl << "// Rotating-frame metadata (see resimRotorFrame)"
                   << nl;

                const unsigned int oldPrec = os.precision(17);

                os.beginBlock("frame");
                os.writeEntry("type", word("rotating"));
                os.writeEntry("origin", frameOrigin_);
                os.writeEntry("axis", frameAxis_);
                os.writeEntry("omega", frameOmega_);
                os.writeEntry("theta0", theta0);
                os.writeEntry("selectionTime", runTime.value());
                if (!frameCellZone_.empty())
                {
                    os.writeEntry("cellZone", frameCellZone_);
                }
                os.endBlock();

                os.precision(oldPrec);

                Info<< "        frame: omega = " << frameOmega_
                    << ", theta0 = " << theta0
                    << " (at t = " << runTime.value() << ")" << endl;
            }

            Info<< "    Written extraction metadata:" << nl
                << "        openfoamVersion = " << foamVersion::version << nl
                << "        openfoamApi = " << foamVersion::api << nl
                << "        solver = " << solverName << nl
                << "        deltaT = " << runTime.deltaTValue() << nl
                << "        adjustTimeStep = "
                << runTime.controlDict().getOrDefault<Switch>("adjustTimeStep", false) << nl
                << "        timePrecision = " << timePrecision << endl;
        }
        else
        {
            Info<< "    Preserving existing extractionMetadata at "
                << (boundaryDir / "extractionMetadata")
                << " (resume run)" << endl;
        }

        Info<< "    Written boundary with oldInternalFaces ("
            << allFaceCentres.size() << " faces)" << endl;
    }

    // Barrier to ensure master has finished writing before others continue
    if (Pstream::parRun())
    {
        UPstream::barrier(UPstream::worldComm);
    }

    meshWritten_ = true;
}


void Foam::functionObjects::resimExtract::writeInitialFields()
{
    // In parallel mode, we skip writing initial fields here because:
    // 1. The mesh is not written by the extractor (only extractionBox parameters)
    // 2. The cell ordering in the gathered fields won't match the mesh that
    //    resimInit creates from the source case
    //
    // Instead, resimInit extracts initial fields when it creates
    // the mesh, ensuring consistent cell ordering.
    if (Pstream::parRun())
    {
        Info<< type() << " " << name()
            << ": Skipping initial fields in parallel mode" << nl
            << "    resimInit will extract them from source case" << endl;
        return;
    }

    // Serial mode: write initial fields at t_2 (cubic-safe start time)
    // This function is called from execute() ONLY when timestepCount_ == 2.
    // The reconstruction starts at t_2 because cubic interpolation needs
    // t_0 and t_1 as lookback buffer.

    // Serial mode: write initial fields from subset mesh
    if (!meshSubsetPtr_)
    {
        WarningInFunction
            << "No mesh subset available for writing initial fields" << endl;
        return;
    }

    const fvMesh& subMesh = meshSubsetPtr_->subMesh();

    // Create time directory at the cubic-safe start time (t_2)
    const word timeName = mesh_.time().timeName();
    fileName timeDir = outputDir_ / timeName;
    mkDir(timeDir);

    Info<< type() << " " << name() << ": Writing initial fields at t_2 ("
        << timeName << ") for cubic-safe reconstruction start" << nl
        << "    Initial fields: " << initialFieldNames_ << endl;

    for (const word& fieldName : initialFieldNames_)
    {
        // Try scalar field
        const auto* sfPtr = mesh_.findObject<volScalarField>(fieldName);
        if (sfPtr)
        {
            // Interpolate to subset mesh using fvMeshSubset
            tmp<volScalarField> tsubField = meshSubsetPtr_->interpolate(*sfPtr);
            const volScalarField& subField = tsubField();

            // Write subset field (respects writeFormat_ for binary support)
            OFstream os
            (
                timeDir / fieldName,
                IOstreamOption(writeFormat_, IOstreamOption::currentVersion)
            );
            writeFoamFileHeader(os, "volScalarField", fieldName, writeFormat_);

            os  << "dimensions      " << sfPtr->dimensions() << ";" << nl << nl;

            // writeEntry handles binary/ascii automatically
            subField.primitiveField().writeEntry("internalField", os);
            os << nl;

            // Write boundary field
            os << "boundaryField" << nl << '{' << nl;
            forAll(subMesh.boundary(), patchi)
            {
                const fvPatch& patch = subMesh.boundary()[patchi];
                os << "    " << patch.name() << nl
                   << "    {" << nl
                   << "        type            calculated;" << nl;
                os << "        ";
                subField.boundaryField()[patchi].writeEntry("value", os);
                os << "    }" << nl;
            }
            os << '}' << nl;

            continue;
        }

        // Try vector field
        const auto* vfPtr = mesh_.findObject<volVectorField>(fieldName);
        if (vfPtr)
        {
            tmp<volVectorField> tsubField = meshSubsetPtr_->interpolate(*vfPtr);
            const volVectorField& subField = tsubField();

            OFstream os
            (
                timeDir / fieldName,
                IOstreamOption(writeFormat_, IOstreamOption::currentVersion)
            );
            writeFoamFileHeader(os, "volVectorField", fieldName, writeFormat_);

            os  << "dimensions      " << vfPtr->dimensions() << ";" << nl << nl;

            subField.primitiveField().writeEntry("internalField", os);
            os << nl;

            os << "boundaryField" << nl << '{' << nl;
            forAll(subMesh.boundary(), patchi)
            {
                const fvPatch& patch = subMesh.boundary()[patchi];
                os << "    " << patch.name() << nl
                   << "    {" << nl
                   << "        type            calculated;" << nl;
                os << "        ";
                subField.boundaryField()[patchi].writeEntry("value", os);
                os << "    }" << nl;
            }
            os << '}' << nl;
        }
    }
}


Foam::tmp<Foam::scalarField>
Foam::functionObjects::resimExtract::computeNormalGradient
(
    const volScalarField& field
) const
{
    // Compute the gradient of the field using fvc::grad
    volVectorField gradField = fvc::grad(field);

    auto tnormalGrad = tmp<scalarField>::New(faceCellsInside_.size());
    scalarField& normalGrad = tnormalGrad.ref();

    const vectorField& faceAreasAll = mesh_.faceAreas();

    // For parallel runs with processor boundary faces, we need to exchange
    // gradient values for remote cells
    if (Pstream::parRun() && hasProcessorBoundaryFaces_)
    {
        const polyBoundaryMesh& pbm = mesh_.boundaryMesh();
        PstreamBuffers pBufs(Pstream::commsTypes::nonBlocking);

        // Send our cell gradient values to neighbours
        forAll(pbm, patchi)
        {
            const polyPatch& pp = pbm[patchi];

            if (isA_procNonCyclic(pp))
            {
                const processorPolyPatch& procPatch =
                    refCast<const processorPolyPatch>(pp);

                // Send gradient values for cells adjacent to this patch
                vectorField localGrads(pp.size());
                forAll(pp, i)
                {
                    label owner = mesh_.faceOwner()[pp.start() + i];
                    localGrads[i] = gradField[owner];
                }

                UOPstream toNbr(procPatch.neighbProcNo(), pBufs);
                toNbr << localGrads;
            }
        }

        pBufs.finishedSends();

        // Build map of patch face index to received gradient
        Map<vector> patchFaceToGrad;

        forAll(pbm, patchi)
        {
            const polyPatch& pp = pbm[patchi];

            if (isA_procNonCyclic(pp))
            {
                const processorPolyPatch& procPatch =
                    refCast<const processorPolyPatch>(pp);

                vectorField receivedGrads(pp.size());
                UIPstream fromNbr(procPatch.neighbProcNo(), pBufs);
                fromNbr >> receivedGrads;

                forAll(receivedGrads, i)
                {
                    label facei = pp.start() + i;
                    patchFaceToGrad.insert(facei, receivedGrads[i]);
                }
            }
        }

        // Now compute normal gradients at extraction boundary faces
        forAll(normalGrad, i)
        {
            label facei = oldInternalFaceIndices_[i];

            // The source face normal (owner -> neighbour); turned below
            vector Sf = faceAreasAll[facei];
            scalar magSf = mag(Sf);
            vector n = Sf / (magSf + SMALL);

            // Get gradients from inside and outside cells
            vector gradInside = gradField[faceCellsInside_[i]];
            vector gradOutside;

            auto iter = patchFaceToGrad.find(facei);
            if (iter.good())
            {
                gradOutside = iter.val();
            }
            else
            {
                gradOutside = gradField[faceCellsOutside_[i]];
            }

            // Interpolate gradient to face and project onto normal
            scalar w = faceWeights_[i];
            vector gradFace = w * gradInside + (1.0 - w) * gradOutside;

            // Normal gradient = grad(field) . n, n = the subset's OUTWARD normal
            // (stage 44, 2026-10-22): Sf is owner -> neighbour of the source
            // mesh, outward only when the inside cell is the owner; turn it
            // otherwise (as computeNormalGradientVector does), so the written
            // gradp is the refGrad of the replay's mixed condition
            const scalar sgn =
                (!orientNormalGradients_ || faceCellsInside_[i] == mesh_.faceOwner()[facei])
              ? scalar(1) : scalar(-1);
            normalGrad[i] = sgn*(gradFace & n);
        }
    }
    else
    {
        // Serial or no processor boundary faces
        forAll(normalGrad, i)
        {
            label facei = oldInternalFaceIndices_[i];

            // The source face normal (owner -> neighbour); turned below
            vector Sf = faceAreasAll[facei];
            scalar magSf = mag(Sf);
            vector n = Sf / (magSf + SMALL);

            // Interpolate gradient to face
            vector gradInside = gradField[faceCellsInside_[i]];
            vector gradOutside = gradField[faceCellsOutside_[i]];
            scalar w = faceWeights_[i];
            vector gradFace = w * gradInside + (1.0 - w) * gradOutside;

            // Normal gradient = grad(field) . n, n = the subset's OUTWARD normal
            // (stage 44, 2026-10-22): Sf is owner -> neighbour of the source
            // mesh, outward only when the inside cell is the owner; turn it
            // otherwise (as computeNormalGradientVector does), so the written
            // gradp is the refGrad of the replay's mixed condition
            const scalar sgn =
                (!orientNormalGradients_ || faceCellsInside_[i] == mesh_.faceOwner()[facei])
              ? scalar(1) : scalar(-1);
            normalGrad[i] = sgn*(gradFace & n);
        }
    }

    return tnormalGrad;
}


Foam::tmp<Foam::vectorField>
Foam::functionObjects::resimExtract::computeNormalGradientVector
(
    const volVectorField& field
) const
{
    // Option A (mode-3.5): per-component normal gradient at oldInternalFaces.
    // For vector field U = (Ux, Uy, Uz), compute at each extraction face
    // the vector whose i-th component is grad(U_i) . n.
    //
    // Implementation: delegate to three calls of the proven scalar
    // computeNormalGradient(), one per Cartesian component. This reuses
    // the existing parallel-safe PstreamBuffers code path. Three MPI rounds
    // instead of one but each is cheap (scalarField, not tensorField), and
    // the cost is dwarfed by the solver work each timestep.

    // Internal-face FD using OpenFOAM-cached delta coefficients.
    // With the expanded-buffer manual decomposition (cellDecomposition file
    // includes a 15mm buffer outside the original extraction box), all of
    // the extraction-cut surface's oldInternalFaces become INTERNAL faces
    // on the c1 ranks and the exchange below is a no-op.
    auto tnormalGrad = tmp<vectorField>::New(faceCellsInside_.size(), Zero);
    vectorField& normalGrad = tnormalGrad.ref();

    const vectorField& Uinternal = field.primitiveField();
    const labelList& owner = mesh_.faceOwner();
    const labelList& neighbour = mesh_.faceNeighbour();
    const scalarField& deltaCoeffs =
        mesh_.deltaCoeffs().primitiveField();
    const label nInternalFaces = mesh_.nInternalFaces();

    // Remote cell values for extraction faces lying ON a processor
    // boundary (local owner inside the box, outside cell remote; the
    // filter in initializeSubset keeps such faces on the inside rank
    // only).  Without this the loop below silently wrote Zero at such
    // faces — a real data hole whenever the decomposition cuts the
    // extraction surface (measured 0.046 max on the 3-rank tutorial
    // cut; arbitrary decompositions are not buffer-expanded).  Same
    // exchange pattern as interpolateToFaces().
    Map<vector> patchFaceToValue;
    if (Pstream::parRun() && hasProcessorBoundaryFaces_)
    {
        const polyBoundaryMesh& pbm = mesh_.boundaryMesh();
        PstreamBuffers pBufs(Pstream::commsTypes::nonBlocking);

        forAll(pbm, patchi)
        {
            const polyPatch& pp = pbm[patchi];
            if (isA_procNonCyclic(pp))
            {
                const processorPolyPatch& procPatch =
                    refCast<const processorPolyPatch>(pp);
                vectorField localValues(pp.size());
                forAll(pp, i)
                {
                    localValues[i] = Uinternal[owner[pp.start() + i]];
                }
                UOPstream toNbr(procPatch.neighbProcNo(), pBufs);
                toNbr << localValues;
            }
        }

        pBufs.finishedSends();

        forAll(pbm, patchi)
        {
            const polyPatch& pp = pbm[patchi];
            if (isA_procNonCyclic(pp))
            {
                const processorPolyPatch& procPatch =
                    refCast<const processorPolyPatch>(pp);
                vectorField receivedValues(pp.size());
                UIPstream fromNbr(procPatch.neighbProcNo(), pBufs);
                fromNbr >> receivedValues;
                forAll(receivedValues, i)
                {
                    patchFaceToValue.insert
                    (
                        pp.start() + i, receivedValues[i]
                    );
                }
            }
        }
    }

    forAll(normalGrad, i)
    {
        label facei = oldInternalFaceIndices_[i];
        if (facei < nInternalFaces)
        {
            label own = owner[facei];
            label nei = neighbour[facei];
            // Bake OUTWARD-from-subset sign at extraction time (2026-06-19):
            // (U[nei]-U[own])*deltaCoeffs is the owner->neighbour gradient.
            // The BC needs d/dn with n = subset OUTWARD normal (interior->
            // exterior). owner->neighbour is outward iff the inside cell IS
            // the owner; flip when the inside cell is the neighbour. This
            // makes the written gradU BC-ready (no apply_orientation needed).
            const scalar sgn =
                (faceCellsInside_[i] == own) ? scalar(1) : scalar(-1);
            normalGrad[i] =
                sgn * (Uinternal[nei] - Uinternal[own]) * deltaCoeffs[facei];
        }
        else
        {
            // Processor-boundary extraction face: 2-point FD across the
            // processor patch.  The local owner is the inside cell, so
            // remote - local is the inside->outside difference — already
            // the subset OUTWARD direction of the baked sign convention
            // (the serial value is (U_outside - U_inside)*deltaCoeffs in
            // both face orientations).
            auto iter = patchFaceToValue.find(facei);
            if (iter.good())
            {
                const label patchi = mesh_.boundaryMesh().whichPatch(facei);
                const label pfi =
                    facei - mesh_.boundaryMesh()[patchi].start();
                normalGrad[i] =
                    (iter.val() - Uinternal[owner[facei]])
                  * mesh_.deltaCoeffs().boundaryField()[patchi][pfi];
            }
            // else: not a processor face — cannot occur for extraction
            // faces; leave Zero
        }
    }
    return tnormalGrad;
}


Foam::tmp<Foam::tensorField>
Foam::functionObjects::resimExtract::computeFullGradientTensor
(
    const volVectorField& field
) const
{
    // Option A (mode-3.5, far-wake): the FULL velocity-gradient tensor at the
    // extraction faces. Unlike computeNormalGradientVector (a 2-point FD of
    // the NORMAL derivative only), this captures all 9 components incl. the
    // tangential and cross terms the viscous/turbulent stress ν_eff(∇U+∇Uᵀ)
    // needs — the residual the c1 result showed as a mild far-wake u'v'
    // overshoot (project_mode3_information_completeness_theory_2026-06-19).
    //
    // Construction: cell-centred Gauss gradient fvc::grad(U) (a volTensorField)
    // interpolated to the oldInternalFaces with the SAME inside/outside face
    // weights as the U/p face extraction (interpolateToFaces), so the tensor
    // is sampled consistently with the value it accompanies. No outward-sign
    // baking: ∇U is a true tensor; the BC forms d/dn = (fullGradU & n) with its
    // OWN outward normal, so orientation lives at the consumer, not here.
    const volTensorField gradField(fvc::grad(field));
    return interpolateToFaces(gradField);
}


void Foam::functionObjects::resimExtract::writeBoundaryData()
{
    const word timeName = mesh_.time().timeName();

    // Track this timestep (exact string name) - only on master to avoid duplicates
    if (Pstream::master())
    {
        extractedTimesteps_.append(timeName);
    }

    // Create output directory only on master
    fileName boundaryTimeDir =
        outputDir_ / "constant" / "boundaryData" / "oldInternalFaces" / timeName;

    if (Pstream::master())
    {
        mkDir(boundaryTimeDir);
    }

    // Barrier to ensure directory exists before writing
    if (Pstream::parRun())
    {
        UPstream::barrier(UPstream::worldComm);
    }

    DebugInfo
        << type() << " " << name() << ": Writing boundary data to "
        << boundaryTimeDir << endl;

    for (const word& fieldName : fieldNames_)
    {
        // Try scalar field
        const auto* sfPtr = mesh_.findObject<volScalarField>(fieldName);
        if (sfPtr)
        {
            tmp<scalarField> tfaceValues = interpolateToFaces(*sfPtr);

            // Gather to master and write (canonical store order)
            if (Pstream::parRun())
            {
                tmp<scalarField> tgathered = gatherFieldToMaster(tfaceValues());
                if (Pstream::master())
                {
                    writeField
                    (
                        boundaryTimeDir, fieldName,
                        reorderByPermutation
                        (
                            tgathered(), oldFaceSortPermutation_
                        )()
                    );
                }
            }
            else
            {
                writeField(boundaryTimeDir, fieldName, tfaceValues());
            }
            if (extractNeighbours_) writeNeighbourTable(boundaryTimeDir, fieldName, *sfPtr);
            if (extractNeighbours_ && extractNeighbourGradients_) writeNeighbourGradient(boundaryTimeDir, fieldName, *sfPtr);
            continue;
        }

        // Try vector field
        const auto* vfPtr = mesh_.findObject<volVectorField>(fieldName);
        if (vfPtr)
        {
            tmp<vectorField> tfaceValues = interpolateToFaces(*vfPtr);

            // Gather to master and write (canonical store order)
            if (Pstream::parRun())
            {
                tmp<vectorField> tgathered = gatherFieldToMaster(tfaceValues());
                if (Pstream::master())
                {
                    writeField
                    (
                        boundaryTimeDir, fieldName,
                        reorderByPermutation
                        (
                            tgathered(), oldFaceSortPermutation_
                        )()
                    );
                }
            }
            else
            {
                writeField(boundaryTimeDir, fieldName, tfaceValues());
            }
            if (extractNeighbours_) writeNeighbourTable(boundaryTimeDir, fieldName, *vfPtr);
            if (extractNeighbours_ && extractNeighbourGradients_) writeNeighbourGradient(boundaryTimeDir, fieldName, *vfPtr);
        }
    }

    // the internal-face mode-3 statics: the outside cell's normal distance
    // n_out & (C_N - C_f) and its centre, once
    if (extractNeighbours_ && !nbrStaticWritten_)
    {
        writeNeighbourStatics();
        nbrStaticWritten_ = true;
    }

    // Extract gradients if enabled (for pressure-coupled BC)
    if (extractGradients_)
    {
        for (const word& fieldName : gradientFieldNames_)
        {
            // Only scalar fields supported for gradient extraction
            const auto* sfPtr = mesh_.findObject<volScalarField>(fieldName);
            if (sfPtr)
            {
                tmp<scalarField> tnormalGrad = computeNormalGradient(*sfPtr);

                // Write as "grad<fieldName>" (e.g., "gradp" for pressure)
                word gradFieldName = "grad" + fieldName;

                // Gather to master and write (canonical store order)
                if (Pstream::parRun())
                {
                    tmp<scalarField> tgathered = gatherFieldToMaster(tnormalGrad());
                    if (Pstream::master())
                    {
                        writeField
                        (
                            boundaryTimeDir, gradFieldName,
                            reorderByPermutation
                            (
                                tgathered(), oldFaceSortPermutation_
                            )()
                        );
                    }
                }
                else
                {
                    writeField(boundaryTimeDir, gradFieldName, tnormalGrad());
                }
            }
            else
            {
                WarningInFunction
                    << "Field '" << fieldName << "' not found for gradient extraction"
                    << endl;
            }
        }
    }

    // Option A (mode-3.5): vector-field per-component normal gradients.
    //
    // Match gradp 1:1 exactly. Instead of gathering the full vectorField
    // result, do 3 separate scalarField gathers — one per Cartesian
    // component. Each is structurally identical to gradp's gather. On
    // master, assemble into a single vectorField for the final write.
    if (extractVectorGradients_)
    {
        for (const word& fieldName : vectorGradientFieldNames_)
        {
            const auto* vfPtr = mesh_.findObject<volVectorField>(fieldName);
            if (vfPtr)
            {
                tmp<vectorField> tnormalGrad =
                    computeNormalGradientVector(*vfPtr);

                word gradFieldName = "grad" + fieldName;

                // SINGLE-FILE GATHER (2026-06-19): produce ONE global file
                // per timestep in canonical (points-file) order, BC-ready,
                // no per-rank files / no concat post-processing. The earlier
                // per-rank path existed to dodge a vector gatherFieldToMaster
                // hang; we sidestep that by doing THREE proven SCALAR gathers
                // (one per Cartesian component, each identical to gradp's
                // gather) and assembling the vectorField on master.
                if (Pstream::parRun())
                {
                    const vectorField& ng = tnormalGrad();
                    scalarField cx(ng.size()), cy(ng.size()), cz(ng.size());
                    forAll(ng, i)
                    {
                        cx[i] = ng[i].x();
                        cy[i] = ng[i].y();
                        cz[i] = ng[i].z();
                    }
                    tmp<scalarField> tgx = gatherFieldToMaster(cx);
                    tmp<scalarField> tgy = gatherFieldToMaster(cy);
                    tmp<scalarField> tgz = gatherFieldToMaster(cz);
                    if (Pstream::master())
                    {
                        const scalarField& gx = tgx();
                        const scalarField& gy = tgy();
                        const scalarField& gz = tgz();
                        vectorField gathered(gx.size());
                        forAll(gathered, i)
                        {
                            gathered[i] = vector(gx[i], gy[i], gz[i]);
                        }
                        writeField
                        (
                            boundaryTimeDir, gradFieldName,
                            reorderByPermutation
                            (
                                gathered, oldFaceSortPermutation_
                            )()
                        );
                    }
                }
                else
                {
                    writeField(boundaryTimeDir, gradFieldName, tnormalGrad());
                }
            }
            else
            {
                WarningInFunction
                    << "Vector field '" << fieldName
                    << "' not found for vector gradient extraction"
                    << endl;
            }
        }
    }

    // Option A (mode-3.5, far-wake): FULL velocity-gradient tensor.
    //
    // Writes "fullGrad<fieldName>" (tensor, 9 comp) per timestep, in canonical
    // (points-file) order, BC-ready — no per-rank files, no concat. Like the
    // vector path we sidestep any vector/tensor gatherFieldToMaster hang by
    // gathering the 9 tensor COMPONENTS as separate proven SCALAR gathers (each
    // identical to gradp's) and assembling the tensorField on master. Every
    // rank participates in every gather (collective safety) regardless of local
    // face count. Independent of the vector block: both may be enabled.
    if (extractFullGradientTensor_)
    {
        for (const word& fieldName : fullGradientTensorFieldNames_)
        {
            const auto* vfPtr = mesh_.findObject<volVectorField>(fieldName);
            if (vfPtr)
            {
                tmp<tensorField> tgradT = computeFullGradientTensor(*vfPtr);

                word gradFieldName = "fullGrad" + fieldName;

                if (Pstream::parRun())
                {
                    const tensorField& tg = tgradT();

                    // 9 scalar gathers, one per tensor component. Store the
                    // master-side results; non-master returns empty (fine).
                    List<scalarField> gComps(tensor::nComponents);
                    for
                    (
                        direction cmpt = 0;
                        cmpt < tensor::nComponents;
                        ++cmpt
                    )
                    {
                        scalarField c(tg.size());
                        forAll(tg, i)
                        {
                            c[i] = tg[i].component(cmpt);
                        }
                        tmp<scalarField> tgc = gatherFieldToMaster(c);
                        if (Pstream::master())
                        {
                            gComps[cmpt] = tgc();
                        }
                    }

                    if (Pstream::master())
                    {
                        const label n = gComps[0].size();
                        tensorField gathered(n);
                        forAll(gathered, i)
                        {
                            for
                            (
                                direction cmpt = 0;
                                cmpt < tensor::nComponents;
                                ++cmpt
                            )
                            {
                                gathered[i].component(cmpt) = gComps[cmpt][i];
                            }
                        }
                        writeField
                        (
                            boundaryTimeDir, gradFieldName,
                            reorderByPermutation
                            (
                                gathered, oldFaceSortPermutation_
                            )()
                        );
                    }
                }
                else
                {
                    writeField(boundaryTimeDir, gradFieldName, tgradT());
                }
            }
            else
            {
                WarningInFunction
                    << "Vector field '" << fieldName
                    << "' not found for full gradient tensor extraction"
                    << endl;
            }
        }
    }

    // v1.2 (extractRimFlux, off by default; development
    // stage 46): the source's face flux on the window faces, as the solver
    // leaves phi at the end of the step (relative to the mesh on a moving
    // mesh), written window-outward
    if (extractRimFlux_)
    {
        const auto* phiPtr = mesh_.findObject<surfaceScalarField>("phi");
        if (phiPtr)
        {
            const label nInt = mesh_.nInternalFaces();
            scalarField rimPhi(oldInternalFaceIndices_.size());
            forAll(rimPhi, i)
            {
                const label facei = oldInternalFaceIndices_[i];
                const scalar sgn =
                    (faceCellsInside_[i] == mesh_.faceOwner()[facei])
                  ? scalar(1) : scalar(-1);
                if (facei < nInt)
                {
                    rimPhi[i] = sgn*(*phiPtr)[facei];
                }
                else
                {
                    const label patchi = mesh_.boundaryMesh().whichPatch(facei);
                    const label pfi = facei - mesh_.boundaryMesh()[patchi].start();
                    rimPhi[i] = sgn*phiPtr->boundaryField()[patchi][pfi];
                }
            }
            writeRimScalars(boundaryTimeDir, "phi", rimPhi);
        }
        else
        {
            WarningInFunction
                << "extractRimFlux: no surfaceScalarField phi at t = "
                << timeName << endl;
        }
    }

    // v1.2: once, the sign that turns a normal gradient taken along
    // the source face normal to the window's outward normal (+1: the window
    // cell is the source owner of the face).  With the default orientation
    // the stored gradients are outward already and the file is only a record;
    // with normalGradientOrientation source it lets the replay turn them
    // (resimPressure gradpOutward)
    if (extractGradSign_ && !gradSignWritten_)
    {
        gradSignWritten_ = true;
        scalarField sgn(oldInternalFaceIndices_.size());
        forAll(sgn, i)
        {
            sgn[i] =
                (faceCellsInside_[i] == mesh_.faceOwner()[oldInternalFaceIndices_[i]])
              ? scalar(1) : scalar(-1);
        }
        writeRimScalars
        (
            outputDir_/"constant"/"boundaryData"/"oldInternalFaces",
            "gradpSign", sgn
        );
    }
}


void Foam::functionObjects::resimExtract::writeGhostCellData()
{
    if (!extractGhostCells_)
    {
        return;
    }


    // Note: do NOT return early when uniqueGhostCells_.empty() in parallel,
    // because gatherFieldToMaster() uses collective MPI operations that all
    // processes must participate in, even those with 0 local ghost cells.

    const word timeName = mesh_.time().timeName();

    // Create ghost cell output directory
    fileName ghostTimeDir =
        outputDir_ / "constant" / "boundaryData" / "ghostCells" / timeName;

    if (Pstream::master())
    {
        mkDir(ghostTimeDir);
    }

    if (Pstream::parRun())
    {
        UPstream::barrier(UPstream::worldComm);
    }

    // Write ghost cell centres once
    if (!ghostCellsWritten_)
    {
        vectorField centres(uniqueGhostCells_.size());
        {
            const vectorField& cc = mesh_.cellCentres();
            const label nGC = uniqueGhostCells_.size();
            // bit-safe threading: pure per-element copy
            #pragma omp parallel for schedule(static)
            for (label i = 0; i < nGC; i++)
            {
                centres[i] = cc[uniqueGhostCells_[i]];
            }
        }

        // Gather to master and write (reorder to globally-sorted order)
        if (Pstream::parRun())
        {
            tmp<vectorField> tgathered = gatherFieldToMaster(centres);
            if (Pstream::master())
            {
                fileName ghostDir =
                    outputDir_ / "constant" / "boundaryData" / "ghostCells";
                vectorField sorted(tgathered().size());
                forAll(ghostSortPermutation_, i)
                {
                    sorted[i] = tgathered()[ghostSortPermutation_[i]];
                }
                writeField(ghostDir, "cellCentres", sorted);

                // Write source mesh ghost cell indices for per-iteration
                // extraction by the solver.  sortedSourceGhostCells_ holds
                // the gathered source-mesh indices in the same canonical
                // order as the gathered frames, so this file is identical
                // to the one a serial extraction writes.
                {
                    OFstream os(ghostDir / "sourceGhostCells");
                    writeFoamFileHeader(os, "labelList", "sourceGhostCells");
                    os  << "// Source mesh cell indices in ghost data order"
                        << nl;
                    os  << sortedSourceGhostCells_;
                }
            }
        }
        else
        {
            fileName ghostDir =
                outputDir_ / "constant" / "boundaryData" / "ghostCells";
            writeField(ghostDir, "cellCentres", centres);

            // Write source mesh ghost cell indices for per-iteration
            // extraction by the solver.  In serial, uniqueGhostCells_ is
            // already sorted and matches the ghost data ordering.
            {
                OFstream os(ghostDir / "sourceGhostCells");
                writeFoamFileHeader(os, "labelList", "sourceGhostCells");
                os  << "// Source mesh cell indices in ghost data order"
                    << nl;
                os  << uniqueGhostCells_;
            }
        }

        ghostCellsWritten_ = true;

        // Report the true global band size: uniqueGhostCells_ is the local
        // count only (on the master it can even be 0 in parallel).  All
        // ranks execute this block, so the reduction is collective-safe.
        label nGhostGlobal = uniqueGhostCells_.size();
        reduce(nGhostGlobal, sumOp<label>());

        Info<< type() << " " << name()
            << ": Written ghost cell centres ("
            << nGhostGlobal << " cells)" << endl;
    }

    // Write cell-center values for each field at ghost cells.
    // These are the production data: extracted once by the source simulation,
    // transmitted to the datacenter, and used by the subset MUMPS solver.
    for (const word& fieldName : fieldNames_)
    {
        // Try scalar field
        const auto* sfPtr = mesh_.findObject<volScalarField>(fieldName);
        if (sfPtr)
        {
            scalarField values(uniqueGhostCells_.size());
            const label nGC = uniqueGhostCells_.size();
            // bit-safe threading: pure per-element copy
            #pragma omp parallel for schedule(static)
            for (label i = 0; i < nGC; i++)
            {
                values[i] = (*sfPtr)[uniqueGhostCells_[i]];
            }

            if (Pstream::parRun())
            {
                tmp<scalarField> tgathered = gatherFieldToMaster(values);
                if (Pstream::master())
                {
                    scalarField sorted(tgathered().size());
                    forAll(ghostSortPermutation_, i)
                    {
                        sorted[i] = tgathered()[ghostSortPermutation_[i]];
                    }
                    writeField(ghostTimeDir, fieldName, sorted);
                }
            }
            else
            {
                writeField(ghostTimeDir, fieldName, values);
            }
            continue;
        }

        // Try vector field
        const auto* vfPtr = mesh_.findObject<volVectorField>(fieldName);
        if (vfPtr)
        {
            vectorField values(uniqueGhostCells_.size());
            const label nGC = uniqueGhostCells_.size();
            // bit-safe threading: pure per-element copy
            #pragma omp parallel for schedule(static)
            for (label i = 0; i < nGC; i++)
            {
                values[i] = (*vfPtr)[uniqueGhostCells_[i]];
            }

            if (Pstream::parRun())
            {
                tmp<vectorField> tgathered = gatherFieldToMaster(values);
                if (Pstream::master())
                {
                    vectorField sorted(tgathered().size());
                    forAll(ghostSortPermutation_, i)
                    {
                        sorted[i] = tgathered()[ghostSortPermutation_[i]];
                    }
                    writeField(ghostTimeDir, fieldName, sorted);
                }
            }
            else
            {
                writeField(ghostTimeDir, fieldName, values);
            }
        }
    }

    // Write phi at ghost-interior faces
    if (ghostInteriorFaceIndices_.size() > 0 || Pstream::parRun())
    {
        fileName ghostDir =
            outputDir_ / "constant" / "boundaryData" / "ghostCells";

        // Write ghost-interior face centres once (first time this code
        // runs).  The once-only decision must be COLLECTIVE: only the
        // master consults the filesystem and the verdict is broadcast, so
        // every rank takes the same branch.  A per-rank isFile() here can
        // diverge under NFS attribute caching and split the ranks around
        // the collective gathers below — a latent deadlock.
        bool writeFaceGeometry = false;
        if (Pstream::master())
        {
            writeFaceGeometry =
                !isFile(ghostDir / "ghostInteriorFaceCentres");
        }
        Pstream::broadcast(writeFaceGeometry);

        if (writeFaceGeometry)
        {
            vectorField faceCentres(ghostInteriorFaceIndices_.size());
            vectorField faceSf(ghostInteriorFaceIndices_.size());
            forAll(ghostInteriorFaceIndices_, i)
            {
                faceCentres[i] =
                    mesh_.faceCentres()[ghostInteriorFaceIndices_[i]];
                faceSf[i] =
                    mesh_.faceAreas()[ghostInteriorFaceIndices_[i]];
            }

            if (Pstream::parRun())
            {
                tmp<vectorField> tgatheredCentres =
                    gatherFieldToMaster(faceCentres);
                tmp<vectorField> tgatheredSf =
                    gatherFieldToMaster(faceSf);
                if (Pstream::master())
                {
                    // Reorder from rank-concatenation order to canonical
                    // source-face order (decomposition-invariant, equal to
                    // the serial write order).  The SAME permutation orders
                    // every phi frame below, so centres/Sf/phi pairing is
                    // preserved by construction.
                    vectorField sortedCentres(tgatheredCentres().size());
                    vectorField sortedSf(tgatheredSf().size());
                    forAll(ghostFaceSortPermutation_, i)
                    {
                        sortedCentres[i] =
                            tgatheredCentres()[ghostFaceSortPermutation_[i]];
                        sortedSf[i] =
                            tgatheredSf()[ghostFaceSortPermutation_[i]];
                    }
                    writeField(
                        ghostDir, "ghostInteriorFaceCentres",
                        sortedCentres
                    );
                    writeField(
                        ghostDir, "ghostInteriorFaceSf",
                        sortedSf
                    );
                }
            }
            else
            {
                writeField(ghostDir, "ghostInteriorFaceCentres", faceCentres);
                writeField(ghostDir, "ghostInteriorFaceSf", faceSf);
            }

            // Report the true global face count: the local size is
            // meaningless on the master in parallel (it can even be 0).
            // Every rank reaches this point (collective decision above),
            // so the reduction is collective-safe.
            label nGIFacesGlobal = ghostInteriorFaceIndices_.size();
            reduce(nGIFacesGlobal, sumOp<label>());

            Info<< type() << " " << name()
                << ": Written ghost-interior face centres and Sf ("
                << nGIFacesGlobal << " faces)" << endl;
        }

        // Extract phi at ghost-interior faces
        const auto* phiPtr = mesh_.findObject<surfaceScalarField>("phi");
        if (phiPtr)
        {
            scalarField phiValues(ghostInteriorFaceIndices_.size());
            const label nIntFaces = mesh_.nInternalFaces();
            forAll(ghostInteriorFaceIndices_, i)
            {
                const label facei = ghostInteriorFaceIndices_[i];
                if (facei < nIntFaces)
                {
                    phiValues[i] = (*phiPtr)[facei];
                }
                else
                {
                    // Recovered processor-boundary interface face
                    // (parallel only; contributed by the
                    // orientation-preserving side, so the flux sign
                    // matches the serial value)
                    const label patchi =
                        mesh_.boundaryMesh().whichPatch(facei);
                    const label pfi =
                        facei - mesh_.boundaryMesh()[patchi].start();
                    phiValues[i] = phiPtr->boundaryField()[patchi][pfi];
                }
            }

            if (Pstream::parRun())
            {
                tmp<scalarField> tgathered =
                    gatherFieldToMaster(phiValues);
                if (Pstream::master())
                {
                    // Same canonical reordering as the face geometry above
                    scalarField sorted(tgathered().size());
                    forAll(ghostFaceSortPermutation_, i)
                    {
                        sorted[i] = tgathered()[ghostFaceSortPermutation_[i]];
                    }
                    writeField(ghostTimeDir, "phi", sorted);
                }
            }
            else
            {
                writeField(ghostTimeDir, "phi", phiValues);
            }
        }
    }

    // v1.2 (extractOuterFlux, off by default): the source's flux on
    // the band's outer faces, outward from the band (relative to the mesh on
    // a moving mesh), and once the faces themselves
    if (extractOuterFlux_)
    {
        const fileName ghostDir =
            outputDir_ / "constant" / "boundaryData" / "ghostCells";
        const label nOuterLocal = outerFaceIndices_.size();
        if (!outerStaticWritten_)
        {
            outerStaticWritten_ = true;
            vectorField oSf(nOuterLocal), oCf(nOuterLocal);
            forAll(outerFaceIndices_, i)
            {
                oSf[i] = outerSign_[i]*mesh_.faceAreas()[outerFaceIndices_[i]];
                oCf[i] = mesh_.faceCentres()[outerFaceIndices_[i]];
            }
            if (Pstream::parRun())
            {
                tmp<vectorField> tgSf = gatherFieldToMaster(oSf);
                tmp<vectorField> tgCf = gatherFieldToMaster(oCf);
                if (Pstream::master())
                {
                    writeField(ghostDir, "outerSf", reorderByPermutation(tgSf(), outerSortPermutation_)());
                    writeField(ghostDir, "outerCentres", reorderByPermutation(tgCf(), outerSortPermutation_)());
                }
            }
            else
            {
                writeField(ghostDir, "outerSf", oSf);
                writeField(ghostDir, "outerCentres", oCf);
            }
            if (Pstream::master())
            {
                {
                    OFstream os(ghostDir/"outerFaces");
                    writeFoamFileHeader(os, "labelList", "outerFaces");
                    os << outerStoreFaces_;
                }
                {
                    OFstream os(ghostDir/"outerOwner");
                    writeFoamFileHeader(os, "labelList", "outerOwner");
                    os << outerStoreOwner_;
                }
            }
            Info<< type() << " " << name()
                << ": Written the band's outer faces (outerFaces, outerOwner,"
                << " outerSf, outerCentres); outerPhi per frame" << endl;
        }
        const auto* phiPtr = mesh_.findObject<surfaceScalarField>("phi");
        if (phiPtr)
        {
            const label nInt = mesh_.nInternalFaces();
            scalarField oPhi(nOuterLocal);
            forAll(outerFaceIndices_, i)
            {
                const label facei = outerFaceIndices_[i];
                if (facei < nInt)
                {
                    oPhi[i] = outerSign_[i]*(*phiPtr)[facei];
                }
                else
                {
                    const label patchi = mesh_.boundaryMesh().whichPatch(facei);
                    const label pfi = facei - mesh_.boundaryMesh()[patchi].start();
                    oPhi[i] = outerSign_[i]*phiPtr->boundaryField()[patchi][pfi];
                }
            }
            if (Pstream::parRun())
            {
                tmp<scalarField> tg = gatherFieldToMaster(oPhi);
                if (Pstream::master())
                {
                    writeField(ghostTimeDir, "outerPhi", reorderByPermutation(tg(), outerSortPermutation_)());
                }
            }
            else
            {
                writeField(ghostTimeDir, "outerPhi", oPhi);
            }
        }
    }
}


void Foam::functionObjects::resimExtract::writeWallDistData()
{
    // FROZEN WALL-DISTANCE store (strict-0 remedy for wall-distance
    // shadowing): dump the SOURCE mesh wallDist y at every window cell
    // (ROI + ghost band) ONCE per store.  A window replay's own meshWave
    // cannot see walls OUTSIDE the window; band cells shadowed by such
    // walls get a different y, and SST-family F1/F2(y) leaks the
    // difference into the shared interior-band face diffusivities.  The
    // replay member loads these files (PIMPLE flag sourceWallDist) and
    // overwrites its wallDist y before the turbulence model's first use.
    //
    // y is taken from wallDist::New(mesh_) - the SAME MeshObject the
    // source solver's turbulence model uses (already computed; on a
    // solver without wall distance this constructs it once).  On a static
    // mesh y is never recomputed, so the once-only dump is exact for the
    // whole store; on a moving mesh it is a start-of-extraction snapshot.

    if (wallDistWritten_)
    {
        return;
    }

    fileName ghostDir =
        outputDir_ / "constant" / "boundaryData" / "ghostCells";

    // Once-only decision must be COLLECTIVE (same NFS-divergence trap as
    // the ghostInteriorFaceCentres gate): only the master consults the
    // filesystem, the verdict is broadcast.
    bool needWrite = false;
    if (Pstream::master())
    {
        needWrite = !isFile(ghostDir / "yWall");
    }
    Pstream::broadcast(needWrite);

    if (!needWrite)
    {
        wallDistWritten_ = true;
        return;
    }

    // Wall-distance availability guard: algebraic-LES sources (e.g. the
    // sqc sigma case) carry NO fvSchemes wallDist { method ...; } entry
    // and never construct wallDist - calling wallDist::New there is a
    // FATAL IO error ('method' not found). Such sources do not need the
    // frozen-y store either (no y in the closure), so skip with a note.
    {
        const bool haveWallDist =
            mesh_.thisDb().foundObject<wallDist>(wallDist::typeName)
         || static_cast<const fvSchemes&>(mesh_).subOrEmptyDict("wallDist")
                .found("method");

        if (!haveWallDist)
        {
            Info<< type() << " " << name()
                << ": extractWallDist skipped - no fvSchemes wallDist "
                << "method and no wallDist in the registry "
                << "(algebraic-LES source: frozen y not needed)" << endl;
            wallDistWritten_ = true;
            return;
        }
    }

    // The ROI cell list lives in the fvMeshSubset, which the AMI guard in
    // initializeSubset() skips on parallel runs with empty initialFields.
    // Strict-0 dumps run serial (where the subset always exists); in the
    // guarded parallel configuration skip the store with a warning rather
    // than disturb the AMI lazy state.
    if (!meshSubsetPtr_)
    {
        WarningInFunction
            << "extractWallDist: no fvMeshSubset available (parallel run "
            << "with empty initialFields - AMI guard); skipping the "
            << "frozen wall-distance store.  Strict-0 dumps run serial."
            << endl;
        wallDistWritten_ = true;
        return;
    }

    const volScalarField& y = wallDist::New(mesh_).y();

    // Local window cells: ROI (subset cellMap) + ghost band.  Disjoint by
    // construction (ghost cells lie outside the extraction region).
    const labelList& roiCells = meshSubsetPtr_->cellMap();

    labelList windowCells(roiCells.size() + uniqueGhostCells_.size());
    {
        label n = 0;
        forAll(roiCells, i)
        {
            windowCells[n++] = roiCells[i];
        }
        forAll(uniqueGhostCells_, i)
        {
            windowCells[n++] = uniqueGhostCells_[i];
        }
    }

    scalarField yValues(windowCells.size());
    forAll(windowCells, i)
    {
        yValues[i] = y[windowCells[i]];
    }

    // Translate to source-mesh (undecomposed) labels in parallel
    if (Pstream::parRun())
    {
        labelIOList cellProcAddr
        (
            IOobject
            (
                "cellProcAddressing",
                mesh_.facesInstance(),
                polyMesh::meshSubDir,
                mesh_,
                IOobject::MUST_READ,
                IOobject::NO_WRITE
            )
        );

        forAll(windowCells, i)
        {
            windowCells[i] = cellProcAddr[windowCells[i]];
        }
    }

    // Gather to master (rank-concatenation order), then sort by source
    // cell label: canonical, decomposition-invariant store order.
    // NOTE (parallel): the y VALUES themselves are the decomposed-mesh
    // meshWave result; serial-vs-decomposed meshWave identity is not
    // guaranteed at the ULP level.  Strict-0 dumps run serial.
    const labelField windowCellsField(windowCells);
    tmp<Field<label>> tallCells = gatherFieldToMaster(windowCellsField);
    tmp<scalarField> tallValues = gatherFieldToMaster(yValues);

    if (Pstream::master())
    {
        const Field<label>& allCells = tallCells();
        const scalarField& allValues = tallValues();

        const labelList order(sortedOrder(allCells));

        labelList sortedCells(order.size());
        scalarField sortedValues(order.size());
        forAll(order, i)
        {
            sortedCells[i] = allCells[order[i]];
            sortedValues[i] = allValues[order[i]];
        }

        mkDir(ghostDir);

        // Source cell labels (sorted ascending; NO comment line - the
        // binary reader must see the size token right after the header)
        {
            OFstream os
            (
                ghostDir / "yWallCells",
                IOstreamOption(writeFormat_)
            );
            writeFoamFileHeader(os, "labelList", "yWallCells", writeFormat_);
            os << sortedCells;
        }

        // Wall-distance values in the same order
        writeField(ghostDir, "yWall", sortedValues);

        Info<< type() << " " << name()
            << ": Written frozen wall-distance store ("
            << sortedCells.size() << " window cells: yWall "
            << fileSize(ghostDir / "yWall") << " B + yWallCells "
            << fileSize(ghostDir / "yWallCells") << " B)" << endl;
    }

    wallDistWritten_ = true;
}


void Foam::functionObjects::resimExtract::updateMetadataTimesteps()
{
    // Append timestep list to the metadata file
    fileName metadataPath = outputDir_ / "constant" / "boundaryData"
        / "oldInternalFaces" / "extractionMetadata";

    // Append to existing file
    OFstream os(metadataPath, IOstreamOption(), IOstreamOption::APPEND);

    os << nl << "// Extracted timesteps (precise directory names)" << nl;
    os << "timesteps" << nl << "(" << nl;
    for (const word& ts : extractedTimesteps_)
    {
        os << "    " << ts << nl;
    }
    os << ");" << nl;

    Info<< type() << " " << name() << ": Written " << extractedTimesteps_.size()
        << " timesteps to metadata" << endl;
}


template<class Type>
void Foam::functionObjects::resimExtract::writeNeighbourTable
(
    const fileName& dir,
    const word& fieldName,
    const GeometricField<Type, fvPatchField, volMesh>& vf
) const
{
    tmp<Field<Type>> tv = interpolateToFaces(vf, true);
    if (Pstream::parRun())
    {
        tmp<Field<Type>> tg = gatherFieldToMaster(tv());
        if (Pstream::master())
        {
            writeField(dir, "nbr" + fieldName, reorderByPermutation(tg(), oldFaceSortPermutation_)());
        }
    }
    else
    {
        writeField(dir, "nbr" + fieldName, tv());
    }
}


template<class Type>
void Foam::functionObjects::resimExtract::writeOutsideTable
(
    const fileName& dir,
    const word& tableName,
    const GeometricField<Type, fvPatchField, volMesh>& vf
) const
{
    tmp<Field<Type>> tv = interpolateToFaces(vf, true);
    if (Pstream::parRun())
    {
        tmp<Field<Type>> tg = gatherFieldToMaster(tv());
        if (Pstream::master())
        {
            writeField(dir, tableName, reorderByPermutation(tg(), oldFaceSortPermutation_)());
        }
    }
    else
    {
        writeField(dir, tableName, tv());
    }
}


// Refinement brief 6 (2026-11-19, the development line): the gradient of the
// outside cell, exactly the one the convection scheme of the source takes
// there (LimitedScheme: fvc::grad of the limited quantity -- the field itself
// for a scalar and for the V schemes, magSqr(field) for a vector with a plain
// scheme; cubic: gaussGrad)
void Foam::functionObjects::resimExtract::writeNeighbourGradient
(
    const fileName& dir,
    const word& fieldName,
    const volScalarField& sf
) const
{
    typedef resimRimScheme RS;
    const RS::nbrGradType g = RS::nbrGradNeed(mesh_, "div(phi," + fieldName + ')', false);
    if (g == RS::NBR_NONE) return;
    const word table(RS::nbrGradTable(g, fieldName));
    if (RS::firstSay("extract " + name() + " " + table))
    {
        Info<< type() << " " << name() << ": div(phi," << fieldName << ") takes the gradients of both cells of a face:"
            << " neighbour-gradient table " << table << " per frame (3 values per face)" << endl;
    }
    if (g == RS::NBR_GAUSSGRAD)
    {
        const tmp<volVectorField> tg = fv::gaussGrad<scalar>(mesh_).grad(sf);
        writeOutsideTable(dir, table, tg());
    }
    else
    {
        const tmp<volVectorField> tg = fvc::grad(sf);
        writeOutsideTable(dir, table, tg());
    }
}


void Foam::functionObjects::resimExtract::writeNeighbourGradient
(
    const fileName& dir,
    const word& fieldName,
    const volVectorField& vf
) const
{
    typedef resimRimScheme RS;
    const RS::nbrGradType g = RS::nbrGradNeed(mesh_, "div(phi," + fieldName + ')', true);
    if (g == RS::NBR_NONE) return;
    const word table(RS::nbrGradTable(g, fieldName));
    if (RS::firstSay("extract " + name() + " " + table))
    {
        Info<< type() << " " << name() << ": div(phi," << fieldName << ") takes the gradients of both cells of a face:"
            << " neighbour-gradient table " << table << " per frame (" << RS::nbrGradComponents(g, true)
            << " values per face)" << endl;
    }
    if (g == RS::NBR_GRADMAGSQR)
    {
        const volScalarField lPhi(magSqr(vf));
        const tmp<volVectorField> tg = fvc::grad(lPhi);
        writeOutsideTable(dir, table, tg());
    }
    else if (g == RS::NBR_GAUSSGRAD)
    {
        const tmp<volTensorField> tg = fv::gaussGrad<vector>(mesh_).grad(vf);
        writeOutsideTable(dir, table, tg());
    }
    else
    {
        const tmp<volTensorField> tg = fvc::grad(vf);
        writeOutsideTable(dir, table, tg());
    }
}


void Foam::functionObjects::resimExtract::writeNeighbourStatics() const
{
    const fileName dir = outputDir_/"constant"/"boundaryData"/"oldInternalFaces";
    // the outside cell centres (exchanged across processor faces as the values)
    tmp<vectorField> tCo = interpolateToFaces(mesh_.C(), true);
    const vectorField& Co = tCo();
    scalarField dn(Co.size());
    forAll(dn, i)
    {
        const label f = oldInternalFaceIndices_[i];
        const vector& Sf = mesh_.faceAreas()[f];
        const scalar sgn = (faceCellsInside_[i] == mesh_.faceOwner()[f]) ? scalar(1) : scalar(-1);
        const vector n = sgn*Sf/mag(Sf);
        dn[i] = n & (Co[i] - mesh_.faceCentres()[f]);
    }
    if (Pstream::parRun())
    {
        tmp<scalarField> tg = gatherFieldToMaster(dn);
        if (Pstream::master())
        {
            writeField(dir, "nbrDistance", reorderByPermutation(tg(), oldFaceSortPermutation_)());
        }
    }
    else
    {
        writeField(dir, "nbrDistance", dn);
    }
    // the centres of the outside cells (the positions of the nbr<field> values, nbrPoints): the second layer of the spatial recipe of a
    // refined window with a stepped rim (resimWindowRecipe, two layers) and the true neighbour centre of the exact
    // outflow face on a same-mesh fixed window.  At the time of points / pointsTime (the first frame).
    if (extractNeighbourPoints_)
    {
        if (Pstream::parRun())
        {
            tmp<vectorField> tg = gatherFieldToMaster(Co);
            if (Pstream::master())
            {
                writeField(dir, "nbrPoints", reorderByPermutation(tg(), oldFaceSortPermutation_)());
            }
        }
        else
        {
            writeField(dir, "nbrPoints", Co);
        }
    }
    const scalar dnMin = gMin(dn);
    Info<< type() << " " << name() << ": neighbour tables nbr<field> per frame, nbrDistance ["
        << dnMin << ", " << gMax(dn) << "] m" << (extractNeighbourPoints_ ? ", nbrPoints" : "")
        << (dnMin <= 0 ? " -- NON-POSITIVE distance: a window face whose outside cell centre lies on the window side" : "")
        << endl;
}


template<class Type>
Foam::tmp<Foam::Field<Type>>
Foam::functionObjects::resimExtract::interpolateToFaces
(
    const GeometricField<Type, fvPatchField, volMesh>& vf,
    const bool outsideOnly
) const
{
    auto tfaceValues = tmp<Field<Type>>::New(faceCellsInside_.size());
    Field<Type>& faceValues = tfaceValues.ref();

    // For parallel runs with processor boundary faces, we need to exchange
    // field values for remote cells
    Field<Type> remoteValues;

    if (Pstream::parRun() && hasProcessorBoundaryFaces_)
    {
        // Exchange field values across processor boundaries
        const polyBoundaryMesh& pbm = mesh_.boundaryMesh();

        PstreamBuffers pBufs(Pstream::commsTypes::nonBlocking);

        // Send our cell values to neighbours
        forAll(pbm, patchi)
        {
            const polyPatch& pp = pbm[patchi];

            if (isA_procNonCyclic(pp))
            {
                const processorPolyPatch& procPatch =
                    refCast<const processorPolyPatch>(pp);

                // Send field values for cells adjacent to this patch
                Field<Type> localValues(pp.size());
                forAll(pp, i)
                {
                    label owner = mesh_.faceOwner()[pp.start() + i];
                    localValues[i] = vf[owner];
                }

                UOPstream toNbr(procPatch.neighbProcNo(), pBufs);
                toNbr << localValues;
            }
        }

        pBufs.finishedSends();

        // Build map of patch face index to received value
        Map<Type> patchFaceToValue;

        forAll(pbm, patchi)
        {
            const polyPatch& pp = pbm[patchi];

            if (isA_procNonCyclic(pp))
            {
                const processorPolyPatch& procPatch =
                    refCast<const processorPolyPatch>(pp);

                Field<Type> receivedValues(pp.size());
                UIPstream fromNbr(procPatch.neighbProcNo(), pBufs);
                fromNbr >> receivedValues;

                // Store received values indexed by processor + patch face
                forAll(receivedValues, i)
                {
                    label facei = pp.start() + i;
                    patchFaceToValue.insert(facei, receivedValues[i]);
                }
            }
        }

        // Now interpolate, using remote values where needed
        forAll(faceValues, facei)
        {
            const Type& valueInside = vf[faceCellsInside_[facei]];
            const scalar w = faceWeights_[facei];

            // Check if outside cell is remote
            label origFaceIdx = oldInternalFaceIndices_[facei];
            auto iter = patchFaceToValue.find(origFaceIdx);

            if (iter.good())
            {
                // Remote cell - use exchanged value
                const Type& valueOutside = iter.val();
                faceValues[facei] =
                    outsideOnly ? valueOutside : w * valueInside + (1.0 - w) * valueOutside;
            }
            else
            {
                // Local cell
                const Type& valueOutside = vf[faceCellsOutside_[facei]];
                faceValues[facei] =
                    outsideOnly ? valueOutside : w * valueInside + (1.0 - w) * valueOutside;
            }
        }
    }
    else
    {
        // Serial or no processor boundary faces - simple case
        forAll(faceValues, facei)
        {
            const Type& valueInside = vf[faceCellsInside_[facei]];
            const Type& valueOutside = vf[faceCellsOutside_[facei]];
            const scalar w = faceWeights_[facei];

            faceValues[facei] =
                outsideOnly ? valueOutside : w * valueInside + (1.0 - w) * valueOutside;
        }
    }

    return tfaceValues;
}


template<class Type>
Foam::tmp<Foam::Field<Type>>
Foam::functionObjects::resimExtract::gatherFieldToMaster
(
    const Field<Type>& localField
) const
{
    if (!Pstream::parRun())
    {
        return tmp<Field<Type>>::New(localField);
    }

    // Canonical scale-safe gather (rank-ordered concatenation on master),
    // replacing the hand-rolled gatherList of nested List<Field> which
    // failed at MPICH-96 scale (resimFoam fix 2026-07-05).
    const globalIndex gi(localField.size());

    List<Type> allData;
    gi.gather(localField, allData);

    if (Pstream::master())
    {
        return tmp<Field<Type>>::New(std::move(allData));
    }

    // Non-master processors return empty field
    return tmp<Field<Type>>::New();
}


template<class Type>
void Foam::functionObjects::resimExtract::writeField
(
    const fileName& dir,
    const word& fieldName,
    const Field<Type>& field
) const
{
#ifdef FOAM_USE_SODIUM
    // Encryption: encrypt raw binary data
    if (useEncryption_)
    {
        if constexpr (std::is_same_v<Type, scalar> || std::is_same_v<Type, vector>)
        {
            // Serialize field to binary buffer
            std::vector<uint8_t> buffer;

            // Write a simple binary format: size + raw data
            label fieldSize = field.size();
            buffer.resize(sizeof(label) + fieldSize * sizeof(Type));

            std::memcpy(buffer.data(), &fieldSize, sizeof(label));
            std::memcpy(buffer.data() + sizeof(label), field.cdata(), fieldSize * sizeof(Type));

            std::vector<uint8_t> publicKey = sodiumCrypto::fromBase64(publicKeyBase64_);

            // Write encrypted file with .enc extension
            fileName outPath = dir / (fieldName + "." + sodiumCrypto::fileExtension);
            sodiumCrypto::encryptToFile(outPath, buffer, publicKey);
            return;
        }
    }
#endif

    // Standard OpenFOAM format
    OFstream os
    (
        dir / fieldName,
        IOstreamOption(writeFormat_, writeCompression_, IOstreamOption::currentVersion)
    );

    const word formatStr =
        (writeFormat_ == IOstreamOption::BINARY) ? "binary" : "ascii";

    os  << "FoamFile" << nl
        << "{" << nl
        << "    version     2.0;" << nl
        << "    format      " << formatStr << ";" << nl
        << "    class       " << Field<Type>::typeName << ";" << nl
        << "    object      " << fieldName << ";" << nl
        << "}" << nl << nl;

    // Write field data (format is determined by stream setting)
    os << field;
}


// * * * * * * * * * * * * * * * * Destructor  * * * * * * * * * * * * * * * //

Foam::functionObjects::resimExtract::~resimExtract()
{
    // Write final metadata with timestep list when the function object is destroyed
    if (meshWritten_ && !extractedTimesteps_.empty())
    {
        updateMetadataTimesteps();
    }
}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::functionObjects::resimExtract::resimExtract
(
    const word& name,
    const Time& runTime,
    const dictionary& dict
)
:
    fvMeshFunctionObject(name, runTime, dict),
    region_(),
    outputDir_(),
    fieldNames_(),
    initialFieldNames_(),
    extractGradients_(false),
    gradientFieldNames_(),
    extractVectorGradients_(false),
    vectorGradientFieldNames_(),
    extractFullGradientTensor_(false),
    fullGradientTensorFieldNames_(),
    writeFormat_(IOstreamOption::ASCII),
    writeCompression_(IOstreamOption::UNCOMPRESSED),
    useEncryption_(false),
    publicKeyBase64_(),
    meshSubsetPtr_(),
    subsetInitialized_(false),
    meshWritten_(false),
    oldInternalFaceIndices_(),
    faceCellsInside_(),
    faceCellsOutside_(),
    faceWeights_(),
    faceCentres_(),
    extractedTimesteps_(),
    globalFaceIndexPtr_(),
    nGlobalFaces_(0),
    outsideCellMapPtr_(),
    remoteFaceIndices_(),
    remoteCellIndices_(),
    remoteCellProcs_(),
    hasProcessorBoundaryFaces_(false),
    timestepCount_(0),
    extractGhostCells_(false),
    nGhostLayers_(1),
    extractWallDist_(false),
    frameRotating_(false),
    frameOrigin_(Zero),
    frameAxis_(0, 0, 1),
    frameOmega_(0),
    frameCellZone_(),
    multiMotionLayout_(false),
    motionEntries_(),
    userFrameDict_(),
    motionFrameResolved_(false),
    uniqueGhostCells_(),
    ghostCellsWritten_(false),
    wallDistWritten_(false)
{
    read(dict);
}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

bool Foam::functionObjects::resimExtract::read(const dictionary& dict)
{
    fvMeshFunctionObject::read(dict);

    // Read extraction region (box, cylinder or cellZone)
    if (dict.found("box"))
    {
        region_.type = extractionRegion::BOX;
        Tuple2<point, point> boxDef = dict.get<Tuple2<point, point>>("box");
        region_.p1 = boxDef.first();
        region_.p2 = boxDef.second();
    }
    else if (dict.found("cylinder"))
    {
        region_.type = extractionRegion::CYLINDER;
        ITstream& is = dict.lookup("cylinder");
        is.readBegin("cylinder");
        point p1(is);
        point p2(is);
        scalar r(readScalar(is));
        is.readEnd("cylinder");
        region_.p1 = p1;
        region_.p2 = p2;
        region_.radius = r;
    }
    else if (dict.found("cellZone"))
    {
        region_.type = extractionRegion::CELLZONE;
        region_.zoneName = dict.get<word>("cellZone");
        // v1.2: the window as a list of cells (zoneFile):
        // the zone is added when the mesh lacks it
        if (dict.found("zoneFile"))
        {
            addZoneFromFile(region_.zoneName, dict.get<fileName>("zoneFile"));
        }
    }
    else if (dict.found("planes"))
    {
        // v1.2: the window as the intersection of 1 ... 6 (or more)
        // half-spaces:  planes ( ((point) (outward normal)) ... );
        region_.type = extractionRegion::PLANES;
        const List<Tuple2<point, vector>> pl(dict.lookup("planes"));
        if (pl.empty())
        {
            FatalIOErrorInFunction(dict)
                << "planes: at least one ((point) (outward normal)) is needed"
                << exit(FatalIOError);
        }
        region_.planePoints.setSize(pl.size());
        region_.planeNormals.setSize(pl.size());
        forAll(pl, k)
        {
            const scalar m = mag(pl[k].second());
            if (m < VSMALL)
            {
                FatalIOErrorInFunction(dict)
                    << "planes: entry " << k << " has a zero normal"
                    << exit(FatalIOError);
            }
            region_.planePoints[k] = pl[k].first();
            region_.planeNormals[k] = pl[k].second()/m;
        }
        Info<< type() << " " << name() << ": window bounded by " << pl.size()
            << " cut plane(s); the source's own boundary closes it elsewhere" << endl;
    }
    else
    {
        FatalIOErrorInFunction(dict)
            << "Must specify 'box', 'cylinder', 'cellZone' or 'planes' extraction region"
            << exit(FatalIOError);
    }
    region_.init();

    // Region reference point: geometric centre, or (cellZone) the
    // volume-weighted centroid of the zone cells (global in parallel)
    if (region_.type == extractionRegion::CELLZONE)
    {
        const label zoneId = mesh_.cellZones().findZoneID(region_.zoneName);
        if (zoneId < 0)
        {
            FatalIOErrorInFunction(dict)
                << "cellZone '" << region_.zoneName
                << "' not found in the mesh. Available cellZones: "
                << mesh_.cellZones().names()
                << exit(FatalIOError);
        }
        const labelList& zc = mesh_.cellZones()[zoneId];
        const scalarField& V = mesh_.V();
        const vectorField& C = mesh_.cellCentres();
        vector cSum(Zero);
        scalar vSum = 0;
        for (const label celli : zc)
        {
            cSum += V[celli]*C[celli];
            vSum += V[celli];
        }
        reduce(cSum, sumOp<vector>());
        reduce(vSum, sumOp<scalar>());
        regionCentre_ = cSum/max(vSum, VSMALL);
    }
    else if (region_.type != extractionRegion::PLANES)
    {
        regionCentre_ = region_.centre();
    }

    // v1.2: the pressure reference point is the CENTRE OF A CELL of
    // the window -- the cell nearest to the volume centroid of the window's
    // cells.  resimFoam v1.1 used the geometric centre of the region: it can
    // lie exactly on a face between two processes (the reference cell is then
    // found on two ranks, or on none, and the parallel run stops), and for a
    // window bounded by planes or reaching beyond the source it need not lie
    // in the mesh at all.  A cell centre is strictly inside one cell.
    // controlDict resimLegacy: the v1.1 point (not for a planes window).
    if
    (
        !resimLegacy::on(mesh_.time())
     || region_.type == extractionRegion::PLANES
    )
    {
        const vectorField& C = mesh_.cellCentres();
        const scalarField& V = mesh_.V();
        bitSet inRegion(mesh_.nCells());
        if (region_.type == extractionRegion::CELLZONE)
        {
            inRegion.set(mesh_.cellZones()[mesh_.cellZones().findZoneID(region_.zoneName)]);
        }
        else
        {
            forAll(C, celli)
            {
                if (region_.contains(C[celli])) inRegion.set(celli);
            }
        }
        vector cSum(Zero);
        scalar vSum = 0;
        for (const label celli : inRegion)
        {
            cSum += V[celli]*C[celli];
            vSum += V[celli];
        }
        reduce(cSum, sumOp<vector>());
        reduce(vSum, sumOp<scalar>());
        if (vSum <= VSMALL)
        {
            FatalIOErrorInFunction(dict)
                << "The extraction region holds no cell centre of the mesh"
                << exit(FatalIOError);
        }
        const point target(cSum/vSum);
        // v1.2: the choice must not depend on the number of
        // processes.  On a window that is symmetric about its centroid
        // several cells are at the same distance from it; the nearest one was
        // then decided by the rounding of the parallel sums above and by the
        // rank number (2026-11-23: another cell with 8 than with 16 processes,
        // the stored pressure differing by a constant).  Now: of the cells
        // whose distance is the smallest within a tolerance (1e-6 of the mean
        // cell size of the window), the one with the smallest x, then the
        // smallest y, then the smallest z (each within the same tolerance).
        label nIn = 0;
        for (const label celli : inRegion)
        {
            (void)celli;
            ++nIn;
        }
        reduce(nIn, sumOp<label>());
        const scalar eps = 1e-6*Foam::cbrt(vSum/scalar(max(nIn, label(1))));
        scalar best = GREAT;
        for (const label celli : inRegion)
        {
            best = min(best, mag(C[celli] - target));
        }
        const scalar gBest = returnReduce(best, minOp<scalar>());
        DynamicList<label> cand;
        for (const label celli : inRegion)
        {
            if (mag(C[celli] - target) <= gBest + eps) cand.append(celli);
        }
        for (direction cmpt = 0; cmpt < 3; ++cmpt)
        {
            scalar lo = GREAT;
            for (const label celli : cand) lo = min(lo, C[celli][cmpt]);
            reduce(lo, minOp<scalar>());
            DynamicList<label> kept;
            for (const label celli : cand)
            {
                if (C[celli][cmpt] <= lo + eps) kept.append(celli);
            }
            cand.transfer(kept);
        }
        // (one cell is left, on one process; should two centres coincide
        // within the tolerance, the lowest rank and its first cell)
        label owner = cand.size() ? label(Pstream::myProcNo()) : labelMax;
        reduce(owner, minOp<label>());
        vector chosen((owner == label(Pstream::myProcNo())) ? vector(C[cand[0]]) : vector(Zero));
        reduce(chosen, sumOp<vector>());
        regionCentre_ = chosen;
        Info<< type() << " " << name() << ": pressure reference point = the centre "
            << regionCentre_ << " of the window cell nearest to the centroid "
            << target << " of the window" << endl;
    }

    // Enforce pRefPoint at center of extraction region in source simulation
    // This must be done early (in read()) before the pressure solver uses fvSolution
    {
        point pRefPoint = regionCentre_;

        // Get non-const reference to the solution dictionary
        // The fvMesh stores fvSolution internally, we access it through solutionDict()
        // and cast away const (safe because we're modifying in-memory only)
        dictionary& solnDict = const_cast<dictionary&>(mesh_.solutionDict());

        // Try PIMPLE first, then SIMPLE
        wordList solverTypes{"PIMPLE", "SIMPLE"};
        bool found = false;

        for (const word& solverType : solverTypes)
        {
            if (solnDict.found(solverType))
            {
                dictionary& solverSubDict = solnDict.subDict(solverType);

                // Check if pRefPoint already exists
                point existingPRefPoint(Zero);
                if (solverSubDict.readIfPresent("pRefPoint", existingPRefPoint))
                {
                    // Warn if existing pRefPoint differs
                    if (mag(existingPRefPoint - pRefPoint) > SMALL)
                    {
                        WarningInFunction
                            << "Overriding existing pRefPoint " << existingPRefPoint
                            << " with extraction box center " << pRefPoint << endl;
                    }
                }

                // Set/override pRefPoint and pRefValue
                solverSubDict.set("pRefPoint", pRefPoint);
                solverSubDict.set("pRefValue", scalar(0));

                Info<< type() << " " << name()
                    << ": ENFORCED pRefPoint = " << pRefPoint
                    << " (center of extraction box) in " << solverType << endl;

                found = true;
                break;
            }
        }

        if (!found)
        {
            WarningInFunction
                << "Could not find PIMPLE or SIMPLE in fvSolution to set pRefPoint" << nl
                << "Pressure reference may be inconsistent between source and reconstruction"
                << endl;
        }
    }

    dict.readEntry("outputDir", outputDir_);
    dict.readEntry("fields", fieldNames_);

    // Read optional initialFields. resimFoam default: EMPTY — re-simulation
    // initial conditions come from source checkpoints. Extracting initial
    // fields requires a live fvMeshSubset, which must never be constructed
    // as a side effect on AMI-bearing meshes (see the guard at setup).
    dict.readIfPresent("initialFields", initialFieldNames_);

    // Read ghost cell extraction option
    extractGhostCells_ = dict.getOrDefault<bool>("extractGhostCells", false);
    nGhostLayers_ = dict.getOrDefault<label>("nGhostLayers", 1);
    if (extractGhostCells_)
    {
        Info<< type() << " " << name()
            << ": Ghost cell extraction enabled, "
            << nGhostLayers_ << " layer(s)" << endl;
    }

    // --- Rotating-frame metadata (additive; see resimExtract.H) ----------
    // Auto-detect from the case's constant/dynamicMeshDict: motion solver
    // solidBody + solidBodyMotionFunction rotatingMotion, with a constant
    // scalar omega (a non-constant Function1 has no single omega to record;
    // it is reported and skipped).  An explicit optional 'frame' sub-dict
    // is validated ENTRY-BY-ENTRY against the detected values and refused
    // on any mismatch — the single source of truth stays dynamicMeshDict.
    {
        // Re-read (runTimeModifiable) after the window was selected: a
        // multi-layout frame already resolved from the window cells is
        // kept — initializeSubset() will not run again.  Everything
        // else is re-detected from scratch, as before.
        const bool keepResolved =
            multiMotionLayout_ && motionFrameResolved_ && subsetInitialized_;
        if (!keepResolved)
        {
            frameRotating_ = false;
        }

        dictionary dmd;
        // Calea GLOBALA a cazului: in paralel, constantPath() ar arata spre
        // processorN/constant, unde dynamicMeshDict nu exista (bug gasit la
        // prima inregistrare paralela pe TSG, 2026-09-26) — detectia tacea
        // si blocul frame lipsea din antet.
        const fileName dmdPath =
            mesh_.time().rootPath()/mesh_.time().globalCaseName()
           /"constant"/"dynamicMeshDict";
        if (isFile(dmdPath))
        {
            IFstream dmdIs(dmdPath);
            dmd.read(dmdIs);
        }

        // Multi-zone layouts (dynamicMultiMotionSolverFvMesh with one
        // sub-dict per moving zone, or a top-level multiSolidBody solver):
        // several motions coexist, so the frame is decided from the
        // window cells in initializeSubset() -> resolveMotionFrame().
        multiMotionLayout_ = collectMotionEntries(dmd);
        if (!keepResolved)
        {
            motionFrameResolved_ = false;
        }

        // optionalSubDict returns the dict itself when absent -> handles
        // both the flat layout and the solidBodyCoeffs { ... } layout.
        const dictionary& sb = dmd.optionalSubDict("solidBodyCoeffs");
        word sbmf;
        if
        (
            !multiMotionLayout_
         && sb.readIfPresent("solidBodyMotionFunction", sbmf)
         && sbmf == "rotatingMotion"
        )
        {
            const dictionary& rmc =
                sb.optionalSubDict("rotatingMotionCoeffs");

            // omega must be a plain scalar (optionally 'constant <val>')
            // to be recordable; mirror the tolerant parse used by
            // makeRotorFrameStore.py.
            const bool omegaOk = readConstantOmega(rmc, frameOmega_);

            if (omegaOk)
            {
                frameOrigin_ = rmc.get<vector>("origin");
                frameAxis_ = rmc.get<vector>("axis");
                sb.readIfPresent("cellZone", frameCellZone_);
                if (frameCellZone_ == "none") frameCellZone_.clear();
                frameRotating_ = true;

                Info<< type() << " " << name()
                    << ": rotating source detected (dynamicMeshDict): "
                    << "omega = " << frameOmega_
                    << ", axis = " << frameAxis_
                    << ", origin = " << frameOrigin_;
                if (!frameCellZone_.empty())
                {
                    Info<< ", cellZone = " << frameCellZone_;
                }
                Info<< nl
                    << "    frame block will be written into"
                    << " extractionMetadata"
                    << (
                           frameCellZone_.empty()
                         ? ""
                         : " if the window lies inside that zone"
                       )
                    << endl;

                // v1.2: a re-read after the window was found static (the
                // census of resolveMotionFrame) keeps that decision
                if (singleFrameStatic_ && subsetInitialized_)
                {
                    frameRotating_ = false;
                }
            }
            else
            {
                WarningInFunction
                    << "rotatingMotion with non-constant omega:"
                    << " frame block NOT written (no single omega"
                    << " to record)" << endl;
            }
        }

        // Explicit user 'frame' sub-dict: validate, never trust retyping
        const dictionary* userFramePtr = dict.findDict("frame");
        userFrameDict_.clear();
        if (userFramePtr && multiMotionLayout_)
        {
            // Multi layout: the governing entry is only known once the
            // window cells are selected; keep a copy and validate it in
            // resolveMotionFrame().  Refuse right away when no entry can
            // ever provide a frame.
            bool anyRotating = false;
            for (const motionZoneEntry& e : motionEntries_)
            {
                anyRotating = anyRotating || e.rotating;
            }
            if (!anyRotating)
            {
                FatalIOErrorInFunction(dict)
                    << "'frame' given explicitly but no motion entry of "
                    << dmdPath << " is a solidBody rotatingMotion with"
                    << " constant omega" << nl
                    << "The single source of truth for the frame is the"
                    << " source case's dynamicMeshDict (spec 5b)." << nl
                    << exit(FatalIOError);
            }
            userFrameDict_ = *userFramePtr;
            Info<< type() << " " << name()
                << ": explicit 'frame' block will be validated against"
                << " the governing motion entry at window selection"
                << endl;
        }
        else if (userFramePtr)
        {
            if (!frameRotating_)
            {
                FatalIOErrorInFunction(dict)
                    << "'frame' given explicitly but no solidBody"
                    << " rotatingMotion with constant omega was detected"
                    << " in " << dmdPath << nl
                    << "The single source of truth for the frame is the"
                    << " source case's dynamicMeshDict (spec 5b)." << nl
                    << exit(FatalIOError);
            }

            const vector uOrigin = userFramePtr->get<vector>("origin");
            const vector uAxis = userFramePtr->get<vector>("axis");
            const scalar uOmega = userFramePtr->get<scalar>("omega");

            if
            (
                uOrigin != frameOrigin_
             || uAxis != frameAxis_
             || uOmega != frameOmega_
            )
            {
                FatalIOErrorInFunction(dict)
                    << "Explicit 'frame' disagrees with dynamicMeshDict"
                    << " (bit-exact comparison, spec 5b):" << nl
                    << "    frame:           origin " << uOrigin
                    << " axis " << uAxis << " omega " << uOmega << nl
                    << "    dynamicMeshDict: origin " << frameOrigin_
                    << " axis " << frameAxis_
                    << " omega " << frameOmega_ << nl
                    << "Fix or remove the 'frame' block; omega is never"
                    << " retyped by hand." << nl
                    << exit(FatalIOError);
            }

            Info<< type() << " " << name()
                << ": explicit 'frame' block validated against"
                << " dynamicMeshDict (bit-exact)" << endl;
        }
    }

    // FROZEN WALL-DISTANCE store (strict-0 remedy for wall-distance
    // shadowing on transported-turbulence sources).  Default: follows
    // extractGhostCells (the store is a band+ROI construct).
    extractWallDist_ =
        dict.getOrDefault<bool>("extractWallDist", extractGhostCells_);
    if (extractWallDist_ && !extractGhostCells_)
    {
        WarningInFunction
            << "extractWallDist requested without extractGhostCells: "
            << "the wall-distance store needs the ghost band machinery; "
            << "disabling" << endl;
        extractWallDist_ = false;
    }
    if (extractWallDist_)
    {
        Info<< type() << " " << name()
            << ": Frozen wall-distance extraction enabled "
            << "(one-time yWall/yWallCells store)" << endl;
    }

    // Scalar normal gradients along the subset's outward normal (stage 44 of
    // the development line, 89241dd: the fix of resimFoam v1.1,
    // which projected on the source face normal).  normalGradientOrientation
    // source, or controlDict resimLegacy true: the v1.1 orientation.
    {
        const bool legacy = resimLegacy::on(mesh_.time());
        const word o = dict.getOrDefault<word>
        (
            "normalGradientOrientation", legacy ? "source" : "outward"
        );
        if (o != "outward" && o != "source")
        {
            FatalIOErrorInFunction(dict)
                << "normalGradientOrientation " << o << ": outward or source"
                << exit(FatalIOError);
        }
        orientNormalGradients_ = (o == "outward");
        if (!orientNormalGradients_)
        {
            Info<< type() << " " << name()
                << ": scalar normal gradients along the SOURCE face normal"
                << " (the resimFoam v1.1 orientation)" << endl;
        }
    }

    // The neighbour tables of the internal-face mode 3 (default on; off with
    // controlDict resimLegacy true: the v1.1 store)
    extractNeighbours_ = dict.getOrDefault<bool>
    (
        "extractNeighbours", !resimLegacy::on(mesh_.time())
    );
    extractNeighbourGradients_ =
        dict.getOrDefault<bool>("extractNeighbourGradients", true);

    // v1.2: physical patches stored as a cut boundary
    cutPatchNames_ = dict.getOrDefault<wordList>("cutPatches", wordList());

    // v1.2: the faces of a cyclic patch cut on one side are stored
    // as a cut boundary (false: the extraction stops instead)
    storeCutCoupledFaces_ =
        dict.getOrDefault<bool>("storeCutCoupledFaces", true);

    // v1.2: the optional tables (see resimExtract.H)
    extractRimFlux_ = dict.getOrDefault<bool>("extractRimFlux", false);
    extractOuterFlux_ =
        dict.getOrDefault<bool>("extractOuterFlux", false) && extractGhostCells_;
    frameAnglesWanted_ = dict.getOrDefault<bool>("frameAngles", false);
    extractGradSign_ = dict.getOrDefault<bool>
    (
        "extractGradSign", !resimLegacy::on(mesh_.time())
    );
    if (extractRimFlux_ || extractOuterFlux_ || frameAnglesWanted_)
    {
        Info<< type() << " " << name() << ": optional tables:"
            << (extractRimFlux_ ? " extractRimFlux (oldInternalFaces/<time>/phi)" : "")
            << (extractOuterFlux_ ? " extractOuterFlux (ghostCells/<time>/outerPhi)" : "")
            << (frameAnglesWanted_ ? " frameAngles (frameRotating, frameAngles)" : "")
            << endl;
    }
    extractNeighbourPoints_ =
        dict.getOrDefault<bool>("extractNeighbourPoints", true);

    // Read gradient extraction options (for pressure-coupled BC)
    extractGradients_ = dict.getOrDefault<bool>("extractGradients", false);
    if (extractGradients_)
    {
        dict.readEntry("gradientFields", gradientFieldNames_);
        Info<< type() << " " << name()
            << ": Gradient extraction enabled for fields: "
            << gradientFieldNames_ << endl;
    }

    // Option A (mode-3.5): per-component normal gradients of vector fields
    extractVectorGradients_ =
        dict.getOrDefault<bool>("extractVectorGradients", false);
    if (extractVectorGradients_)
    {
        dict.readEntry("vectorGradientFields", vectorGradientFieldNames_);
        Info<< type() << " " << name()
            << ": Vector gradient extraction enabled for fields: "
            << vectorGradientFieldNames_ << endl;
    }

    // Option A (mode-3.5, far-wake): full velocity-gradient tensor extraction.
    // gradientType-style choice: extractVectorGradients (normal-grad vector)
    // vs extractFullGradientTensor (full 9-comp tensor). May co-exist.
    extractFullGradientTensor_ =
        dict.getOrDefault<bool>("extractFullGradientTensor", false);
    if (extractFullGradientTensor_)
    {
        dict.readEntry
        (
            "fullGradientTensorFields",
            fullGradientTensorFieldNames_
        );
        Info<< type() << " " << name()
            << ": FULL gradient TENSOR extraction enabled for fields: "
            << fullGradientTensorFieldNames_
            << " (writes fullGrad<field>, 9-comp tensor)" << endl;
    }

    // Read write format (ascii or binary), default to binary
    const word writeFormatStr = dict.getOrDefault<word>("writeFormat", "binary");
    if (writeFormatStr == "binary")
    {
        writeFormat_ = IOstreamOption::BINARY;
    }
    else if (writeFormatStr == "ascii")
    {
        writeFormat_ = IOstreamOption::ASCII;
    }
    else
    {
        FatalIOErrorInFunction(dict)
            << "Invalid writeFormat '" << writeFormatStr << "'" << nl
            << "Valid options are: ascii, binary" << nl
            << exit(FatalIOError);
    }

    // Read write compression (on/off/true/false/compressed/uncompressed), default to off
    const word writeCompressionStr = dict.getOrDefault<word>("writeCompression", "off");
    if (writeCompressionStr == "on" || writeCompressionStr == "true"
        || writeCompressionStr == "compressed" || writeCompressionStr == "zstd"
        || writeCompressionStr == "gzip")
    {
        writeCompression_ = IOstreamOption::COMPRESSED;
    }
    else if (writeCompressionStr == "off" || writeCompressionStr == "false"
             || writeCompressionStr == "uncompressed")
    {
        writeCompression_ = IOstreamOption::UNCOMPRESSED;
    }
    else
    {
        FatalIOErrorInFunction(dict)
            << "Invalid writeCompression '" << writeCompressionStr << "'" << nl
            << "Valid options are: on, off, compressed, uncompressed" << nl
            << exit(FatalIOError);
    }

    // Make outputDir absolute if relative
    if (!outputDir_.isAbsolute())
    {
        outputDir_ = mesh_.time().globalPath() / outputDir_;
    }

    Info<< type() << " " << name() << ":" << nl
        << "    region:    " << region_.typeName() << " " << region_.p1 << " " << region_.p2;
    if (region_.type == extractionRegion::CYLINDER)
    {
        Info<< " R=" << region_.radius;
    }
    Info<< nl
        << "    outputDir: " << outputDir_ << nl
        << "    fields (boundaryData): " << fieldNames_ << nl
        << "    initialFields:         " << initialFieldNames_ << nl
        << "    writeFormat: " << writeFormatStr;

    Info<< nl;

    Info<< "    writeCompression: " << writeCompressionStr << endl;

    // Read optional encryption settings
    useEncryption_ = dict.getOrDefault<bool>("encrypt", false);
    if (useEncryption_)
    {
#ifdef FOAM_USE_SODIUM
        if (!sodiumCrypto::available())
        {
            FatalIOErrorInFunction(dict)
                << "Encryption requested but libsodium failed to initialize" << nl
                << exit(FatalIOError);
        }

        if (!dict.readIfPresent("publicKey", publicKeyBase64_))
        {
            FatalIOErrorInFunction(dict)
                << "Encryption enabled but 'publicKey' not specified" << nl
                << "Generate a keypair with resimKeygen utility" << nl
                << exit(FatalIOError);
        }

        // Validate the public key
        std::vector<uint8_t> pubKey = sodiumCrypto::fromBase64(publicKeyBase64_);
        if (pubKey.size() != sodiumCrypto::PUBLIC_KEY_SIZE)
        {
            FatalIOErrorInFunction(dict)
                << "Invalid public key size. Expected "
                << sodiumCrypto::PUBLIC_KEY_SIZE << " bytes, got "
                << pubKey.size() << " bytes" << nl
                << "Ensure you're using a valid base64-encoded 32-byte public key" << nl
                << exit(FatalIOError);
        }

        Info<< "    encryption: enabled (sealed box)" << endl;
#else
        FatalIOErrorInFunction(dict)
            << "Encryption requested but library was built without libsodium" << nl
            << "Rebuild with FOAM_USE_SODIUM=1 to enable encryption" << nl
            << exit(FatalIOError);
#endif
    }

    // Resume self-detection: if an extractionMetadata file already exists in
    // the output directory, this is a continuation of a previous extraction.
    // In that case write a mode-3 sample at the current time (= startTime, the
    // IC time) so the new run's first sample lines up with the prior run's
    // cadence and there is no time gap to interpolate across at the resume
    // boundary.
    //
    // For fresh extractions (no existing metadata), this block is skipped and
    // behavior is unchanged: the first mode-3 sample is written by execute()
    // at iter 2 (= startTime + deltaT) per the original design.
    //
    // The `meshWritten_` guard ensures we fire at most once even if read()
    // is invoked again (e.g., via controlDict file-modification re-read).
    const fileName boundaryDir =
        outputDir_ / "constant" / "boundaryData" / "oldInternalFaces";

    // Collective resume decision: only the master consults the filesystem
    // and the verdict is broadcast, so every rank takes the same branch.
    // The branch below runs initializeSubset()/writeSubsetMesh()/
    // writeBoundaryData(), all heavy with collectives — a per-rank
    // isFile() here can diverge under NFS attribute caching and split the
    // ranks around them (latent deadlock, same class as the ghost
    // face-geometry gate fixed in writeGhostCellData()).
    bool resumeDetected = false;
    if (Pstream::master())
    {
        resumeDetected = isFile(boundaryDir / "extractionMetadata");
    }
    Pstream::broadcast(resumeDetected);

    if (resumeDetected && !meshWritten_)
    {
        Info<< type() << " " << name()
            << ": Resume detected — writing initial mode-3 sample at "
            << mesh_.time().timeName()
            << " to close the resume-boundary gap." << endl;
        initializeSubset();
        // The subset mesh of the FIRST run is kept: for a rigidly moving window
        // (the runner channel) the stored points are the geometry of the first
        // frame, and rewriting them here would store the rotor at the resume
        // time instead (the PL recording of 2026-10-29: the blade store's mesh
        // was overwritten at the 21.7 s restart, the window could no longer be
        // matched to the source at 20.5 s).  Collective decision as above.
        bool meshOnDisk = false;
        if (Pstream::master())
        {
            meshOnDisk = isFile(outputDir_ / "constant" / "polyMesh" / "points");
        }
        Pstream::broadcast(meshOnDisk);
        if (meshOnDisk)
        {
            meshWritten_ = true;
            Info<< type() << " " << name()
                << ": the subset mesh of the first run is kept (not rewritten at the resume time)" << endl;
        }
        else
        {
            writeSubsetMesh();    // existing extractionMetadata preserved (see writeSubsetMesh)
        }
        writeBoundaryData();
    }

    return true;
}


bool Foam::functionObjects::resimExtract::execute()
{
    // Ensure subset is initialized
    initializeSubset();

    // Write the subset mesh on the first execute() call (fresh run only —
    // for resume runs, writeSubsetMesh() has already been invoked from read()
    // with `meshWritten_` set to true there).
    if (!meshWritten_)
    {
        writeSubsetMesh();
    }

    // Write initial fields at t_2 (cubic-safe start time)
    // The reconstruction starts at t_2 because cubic interpolation needs
    // t_0 and t_1 as lookback buffer. We call writeInitialFields() only at t_2.
    if (timestepCount_ == 2)
    {
        writeInitialFields();
    }

    // Write boundary data at EVERY timestep (not just write intervals)
    // This is critical - the resim BC needs data at every timestep
    writeBoundaryData();

    // v1.2: the rotating motion and the angle of this frame
    writeFrameAngles();

    // v1.2: the physical patches stored as a cut boundary
    writeCutPatchData();

    // Write ghost cell data alongside boundary data
    if (extractGhostCells_)
    {
        writeGhostCellData();

        // Frozen wall-distance store (once-only; see writeWallDistData)
        if (extractWallDist_)
        {
            writeWallDistData();
        }
    }

    // Increment timestep counter
    ++timestepCount_;

    return true;
}


bool Foam::functionObjects::resimExtract::write()
{
    // All work is done in execute() to ensure every timestep is captured
    // write() is only called at writeInterval, which would skip timesteps
    return true;
}


// Explicit instantiation of template functions
template Foam::tmp<Foam::Field<Foam::scalar>>
Foam::functionObjects::resimExtract::interpolateToFaces<Foam::scalar>
(
    const GeometricField<scalar, fvPatchField, volMesh>&, const bool
) const;

template Foam::tmp<Foam::Field<Foam::vector>>
Foam::functionObjects::resimExtract::interpolateToFaces<Foam::vector>
(
    const GeometricField<vector, fvPatchField, volMesh>&, const bool
) const;

template Foam::tmp<Foam::Field<Foam::tensor>>
Foam::functionObjects::resimExtract::interpolateToFaces<Foam::tensor>
(
    const GeometricField<tensor, fvPatchField, volMesh>&, const bool
) const;

template Foam::tmp<Foam::Field<Foam::scalar>>
Foam::functionObjects::resimExtract::gatherFieldToMaster<Foam::scalar>
(
    const Field<scalar>&
) const;

template Foam::tmp<Foam::Field<Foam::vector>>
Foam::functionObjects::resimExtract::gatherFieldToMaster<Foam::vector>
(
    const Field<vector>&
) const;

template void Foam::functionObjects::resimExtract::writeField<Foam::scalar>
(
    const fileName&,
    const word&,
    const Field<scalar>&
) const;

template void Foam::functionObjects::resimExtract::writeField<Foam::vector>
(
    const fileName&,
    const word&,
    const Field<vector>&
) const;

template void Foam::functionObjects::resimExtract::writeField<Foam::tensor>
(
    const fileName&,
    const word&,
    const Field<tensor>&
) const;


// ************************************************************************* //
