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

\*---------------------------------------------------------------------------*/

// FROZEN SOURCE WALL-DISTANCE (PIMPLE flag `sourceWallDist`, default false).
//
// Strict-0 remedy for WALL-DISTANCE SHADOWING on transported-turbulence
// (SST-family) sources: a window replay's own meshWave cannot see walls
// OUTSIDE the window, so band cells whose nearest wall lies outside get a
// different wallDist y than the source.  The SST blending functions
// F1/F2(y) at those cells enter the SHARED interior-band face diffusivities
// (DkEff/DomegaEff), leaking a ~1e-11-relative residual into the interior
// (measured on the TSG cylinder window: 6278 shadowed band cells, y off by
// up to 3.0 mm, omega residual 3.1e-7 abs at step 1 growing to 9.2e-7 by
// step 3).
//
// Remedy: load the source's wall distance from the extraction store
// (constant/boundaryData/ghostCells/yWall + yWallCells, written once by
// resimExtract with extractWallDist) and overwrite wallDist y at every
// stored window cell BEFORE the turbulence model is constructed (its
// constructor already evaluates F2(y) through correctNut).  On a static
// mesh wallDist is never recomputed, so this one-time overwrite holds for
// the whole run.  After the internal-field overwrite,
// correctBoundaryConditions() refreshes the zeroGradient rim-patch values
// from the (now source-exact) band cells; wall-patch values are fixedValue
// set by the local wave and identical across the pair by local geometry.
//
// Mapping: yWallCells holds SOURCE-mesh cell labels (sorted).  A window
// member translates its cells through constant/boundaryData/ghostCells/
// sourceCellMap (subset cell -> source cell, written by resimInit); a
// full-mesh member (no sourceCellMap) uses identity.  Parallel runs
// additionally translate local -> serial cells via cellProcAddressing.
//
// Pair state law: the congruent source member's native meshWave y IS the
// stored y (same mesh, deterministic meshWave), so imposing on the subset
// alone leaves the pair's EFFECTIVE y identical - verify with resimCompare
// on yWallDist; if stored != native on the source member, set the flag on
// BOTH members (both-or-neither).
//
// This block must run BEFORE turbulenceModel::New in createFields.H.

{
    const bool useSourceWallDist =
        pimple.dict().getOrDefault<bool>("sourceWallDist", false);

    if (useSourceWallDist)
    {
        const fileName swdDir =
            runTime.rootPath() / runTime.globalCaseName()
          / "constant" / "boundaryData" / "ghostCells";

        // ---- read yWallCells (source cell labels, sorted) --------------
        labelList storeCells;
        {
            IFstream is(swdDir / "yWallCells");
            if (!is.good())
            {
                FatalErrorInFunction
                    << "sourceWallDist: cannot read "
                    << (swdDir / "yWallCells") << nl
                    << "The frozen wall-distance store is written by the "
                    << "resimExtract FO (extractWallDist, default on with "
                    << "extractGhostCells)." << exit(FatalError);
            }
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
            storeCells = labelList(is);
        }

        // ---- read yWall (values, same order) ---------------------------
        scalarField storeY;
        {
            IFstream is(swdDir / "yWall");
            if (!is.good())
            {
                FatalErrorInFunction
                    << "sourceWallDist: cannot read " << (swdDir / "yWall")
                    << exit(FatalError);
            }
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
            storeY = scalarField(is);
        }

        if (storeY.size() != storeCells.size())
        {
            FatalErrorInFunction
                << "sourceWallDist: yWall (" << storeY.size()
                << " values) and yWallCells (" << storeCells.size()
                << " labels) disagree - corrupt store"
                << exit(FatalError);
        }

        // ---- optional subset -> source map (window members) ------------
        // resimInit writes sourceCellMap for the window mesh; a full-mesh
        // (congruent source) member has none and maps by identity.
        labelList subsetToSource;
        bool haveMap = false;
        if (isFile(swdDir / "sourceCellMap"))
        {
            IFstream is(swdDir / "sourceCellMap");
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
            subsetToSource = labelList(is);
            haveMap = true;
        }

        // ---- parallel: local cell -> serial-mesh cell ------------------
        labelList localToSerial;
        if (Pstream::parRun())
        {
            labelIOList cellProcAddr
            (
                IOobject
                (
                    "cellProcAddressing",
                    mesh.facesInstance(),
                    polyMesh::meshSubDir,
                    mesh,
                    IOobject::MUST_READ,
                    IOobject::NO_WRITE
                )
            );
            localToSerial = cellProcAddr;
        }

        // ---- impose ----------------------------------------------------
        Map<label> srcToStore(2*storeCells.size());
        forAll(storeCells, i)
        {
            srcToStore.insert(storeCells[i], i);
        }

        volScalarField& yWD =
            const_cast<volScalarField&>(wallDist::New(mesh).y());

        label nImposed = 0;
        forAll(yWD, celli)
        {
            const label serialCell =
                Pstream::parRun() ? localToSerial[celli] : celli;

            label srcCell = serialCell;
            if (haveMap)
            {
                if (serialCell >= subsetToSource.size())
                {
                    FatalErrorInFunction
                        << "sourceWallDist: cell " << serialCell
                        << " outside sourceCellMap ("
                        << subsetToSource.size()
                        << " entries) - map/mesh mismatch"
                        << exit(FatalError);
                }
                srcCell = subsetToSource[serialCell];
            }

            const auto iter = srcToStore.cfind(srcCell);
            if (iter.good())
            {
                yWD[celli] = storeY[iter.val()];
                ++nImposed;
            }
        }

        label nImposedGlobal = nImposed;
        reduce(nImposedGlobal, sumOp<label>());

        if (nImposedGlobal == 0)
        {
            FatalErrorInFunction
                << "sourceWallDist: no mesh cell matched the "
                << storeCells.size() << "-cell wall-distance store - "
                << "wrong store or wrong member?" << exit(FatalError);
        }

        // Refresh boundary values: zeroGradient (rim/oldInternalFaces)
        // patches pick up the imposed band-cell values; fixedValue wall
        // patches keep the local wave values (identical across the pair).
        yWD.correctBoundaryConditions();

        Info<< "sourceWallDist: frozen source wall-distance imposed on "
            << nImposedGlobal << " of " << returnReduce(mesh.nCells(), sumOp<label>())
            << " cells (store " << storeCells.size() << " cells, mapping "
            << (haveMap ? "sourceCellMap" : "identity") << ")" << endl;
    }
}

// ************************************************************************* //
