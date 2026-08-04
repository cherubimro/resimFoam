// writeStoredWallDist: dump the EFFECTIVE wall distance of a window member
// running with the pimpleFoamPrecise `sourceWallDist` remedy - i.e. the
// meshWave y with the frozen source y from the extraction store
// (constant/boundaryData/ghostCells/yWall + yWallCells, mapped through
// sourceCellMap when present) imposed on every stored window cell, then
// correctBoundaryConditions(), exactly as the solver does at startup.
//
// STANDALONE ON PURPOSE (2026-07-25 incident): the solver must never carry
// diagnostic-only code - strict-0 pair congruence is a property of the
// compiled solver image, and even flag-gated dead code in pimpleFoamPrecise
// changed the g3Congruent member's compiled numerics by 1 ULP. This tool
// reproduces the loader arithmetic (pure copies - no FP ops) outside the
// solver image and writes the result as <startTime>/yWallDist for the
// validation y-law gate. Serial only (the strict-0 recipe is serial).
#include "fvCFD.H"
#include "wallDist.H"
#include "IFstream.H"

static void readHeadered(Foam::IFstream& is)
{
    using namespace Foam;
    token firstToken(is);
    if (firstToken.isWord() && firstToken.wordToken() == "FoamFile")
    {
        dictionary hdr(is);
        if (hdr.getOrDefault<word>("format", "ascii") == "binary")
        {
            is.format(IOstreamOption::BINARY);
        }
    }
    else
    {
        is.putBack(firstToken);
    }
}

int main(int argc, char *argv[])
{
    #include "setRootCase.H"
    #include "createTime.H"
    #include "createMesh.H"

    if (Pstream::parRun())
    {
        FatalErrorInFunction
            << "serial only (strict-0 recipe)" << exit(FatalError);
    }

    const fileName gd =
        runTime.rootPath()/runTime.globalCaseName()
       /"constant"/"boundaryData"/"ghostCells";

    labelList storeCells;
    {
        IFstream is(gd/"yWallCells");
        if (!is.good())
        {
            FatalErrorInFunction
                << "cannot read " << (gd/"yWallCells") << exit(FatalError);
        }
        readHeadered(is);
        storeCells = labelList(is);
    }

    scalarField storeY;
    {
        IFstream is(gd/"yWall");
        if (!is.good())
        {
            FatalErrorInFunction
                << "cannot read " << (gd/"yWall") << exit(FatalError);
        }
        readHeadered(is);
        storeY = scalarField(is);
    }

    if (storeY.size() != storeCells.size())
    {
        FatalErrorInFunction
            << "yWall (" << storeY.size() << ") vs yWallCells ("
            << storeCells.size() << ") size mismatch" << exit(FatalError);
    }

    labelList subsetToSource;
    bool haveMap = false;
    if (isFile(gd/"sourceCellMap"))
    {
        IFstream is(gd/"sourceCellMap");
        readHeadered(is);
        subsetToSource = labelList(is);
        haveMap = true;
    }

    Map<label> srcToStore(2*storeCells.size());
    forAll(storeCells, i)
    {
        srcToStore.insert(storeCells[i], i);
    }

    volScalarField yOut
    (
        IOobject("yWallDist", runTime.timeName(), mesh,
                 IOobject::NO_READ, IOobject::AUTO_WRITE),
        wallDist::New(mesh).y()
    );

    label nImposed = 0;
    forAll(yOut, celli)
    {
        const label srcCell = haveMap ? subsetToSource[celli] : celli;
        const auto iter = srcToStore.cfind(srcCell);
        if (iter.good())
        {
            yOut[celli] = storeY[iter.val()];
            ++nImposed;
        }
    }
    yOut.correctBoundaryConditions();
    yOut.write();

    Info<< "wrote yWallDist (stored source y on " << nImposed << " of "
        << mesh.nCells() << " cells, mapping "
        << (haveMap ? "sourceCellMap" : "identity") << ") at "
        << runTime.timeName() << nl << "End" << endl;
    return 0;
}
