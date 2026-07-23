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

// Explicit ghost cell overwrite from extracted global simulation data.
// Called inside PIMPLE loop when useGhostCells is true.
// Uses currentGhostDir (set by caller) for per-iteration or standard mode.
// Uses ghostDataIndex (local->file mapping) for parallel support.
{
    const labelList& ghostCells = mesh.cellZones()["ghostCells"];

    if (ghostCells.size() > 0)
    {
        const fileName& ghostDir = currentGhostDir;

        // Read and apply U — gated on bitExactGhostOverwrite. In clean
        // mode-2, U at ghost cells is derived from the subset's local
        // pressure correction of the HbyA-anchored momentum predictor,
        // not from the source's pressure-corrected U.
        if (bitExactGhostOverwrite)
        {
            IFstream is(ghostDir / "U");
            if (is.good())
            {
                // Read FoamFile header if present and set stream format
                token firstToken(is);
                if (firstToken.isWord() && firstToken.wordToken() == "FoamFile")
                {
                    dictionary headerDict(is);
                    word fmt = headerDict.getOrDefault<word>("format", "ascii");
                    if (fmt == "binary")
                    {
                        is.format(IOstreamOption::BINARY);
                    }
                }
                else
                {
                    is.putBack(firstToken);
                }

                vectorField ghostU(is);
                const label nGC = ghostCells.size();
                // bit-safe threading: per-element op on unique cells,
                // no cross-element FP accumulation
                #pragma omp parallel for schedule(static)
                for (label i = 0; i < nGC; i++)
                {
                    // Sponge blend.  (Note: fvOption GhostCellConstraint
                    // also blends U via setValues at UEqn matrix solve;
                    // this explicit field write happens first but the
                    // fvOption is the final word on U[ghost].  Blending
                    // here too keeps both paths consistent.)
                    const scalar w = ghostSpongeWeight[i];
                    U[ghostCells[i]] =
                        w * ghostU[ghostDataIndex[i]]
                      + (1.0 - w) * U[ghostCells[i]];
                }
            }
            else
            {
                WarningInFunction
                    << "Ghost cell U data not found at " << ghostDir / "U"
                    << endl;
            }
        }

        // Read and apply p
        {
            IFstream is(ghostDir / "p");
            if (is.good())
            {
                // Read FoamFile header if present and set stream format
                token firstToken(is);
                if (firstToken.isWord() && firstToken.wordToken() == "FoamFile")
                {
                    dictionary headerDict(is);
                    word fmt = headerDict.getOrDefault<word>("format", "ascii");
                    if (fmt == "binary")
                    {
                        is.format(IOstreamOption::BINARY);
                    }
                }
                else
                {
                    is.putBack(firstToken);
                }

                scalarField ghostP(is);
                const label nGC = ghostCells.size();
                // bit-safe threading (see U loop above)
                #pragma omp parallel for schedule(static)
                for (label i = 0; i < nGC; i++)
                {
                    // Sponge blend (see U comment above).
                    const scalar w = ghostSpongeWeight[i];
                    p[ghostCells[i]] =
                        w * ghostP[ghostDataIndex[i]]
                      + (1.0 - w) * p[ghostCells[i]];
                }
            }
            else
            {
                WarningInFunction
                    << "Ghost cell p data not found at " << ghostDir / "p"
                    << endl;
            }
        }

    }

    // PARALLEL FIX 2026-05-31: correctBoundaryConditions is a COLLECTIVE
    // MPI operation — every rank must call it together. The previous
    // placement inside `if (ghostCells.size() > 0) { ... }` meant ranks
    // whose scotch partition contained no ghost cells skipped these
    // calls while ranks with ghost cells made them → MPI_Waitall failure
    // in GeometricBoundaryField::evaluate() at the next operation
    // requiring a sync (correctUf / makeRelative). Moving outside the
    // guard fixes this; ranks with empty ghostCells just sync identity.
    U.correctBoundaryConditions();
    p.correctBoundaryConditions();
}
