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

// G3 source-side band mirror (mode-1 three-pass C, 2026-07-06).
// Re-impose the frozen per-step ghost dump onto the source re-run's LIVE
// band cells so every assembly sees pinned values exactly as the subset's
// Dirichlet band does. Idempotent where values are already pinned.
// firstIter: the subset's band still holds the PREVIOUS step's converged
// state (its pre-UEqn overwrite skips firstIter) — mirror that by using
// the previous step's dump dir (g3SrcPrevDir; empty at step 1 = skip,
// matching the subset's IC-persisted band).
if (sourceGhostDirichlet && sourceGhostCells.size() > 0)
{
    fileName g3MirrorDir = currentSourceGhostDir;
    if (pimple.firstIter())
    {
        g3MirrorDir = g3SrcPrevDir;   // may be empty at very first step
    }
    if (!g3MirrorDir.empty())
    {
        auto g3ReadBin = [](const fileName& fpath, auto& fld) -> bool
        {
            IFstream is(fpath);
            if (!is.good()) return false;
            token t(is);
            if (t.isWord() && t.wordToken() == "FoamFile")
            {
                dictionary hdr(is);
                if (hdr.getOrDefault<word>("format","ascii") == "binary")
                {
                    is.format(IOstreamOption::BINARY);
                }
            }
            else
            {
                is.putBack(t);
            }
            is >> fld;
            return true;
        };

        vectorField g3U;
        if
        (
            g3ReadBin(g3MirrorDir/"U", g3U)
         && g3U.size() == sourceGhostCells.size()
        )
        {
            const label nSGC = sourceGhostCells.size();
            // bit-safe threading: pure per-element copy
            #pragma omp parallel for schedule(static)
            for (label i = 0; i < nSGC; i++)
            {
                U[sourceGhostCells[i]] = g3U[i];
            }
        }

        scalarField g3P;
        if
        (
            g3ReadBin(g3MirrorDir/"p", g3P)
         && g3P.size() == sourceGhostCells.size()
        )
        {
            const label nSGC = sourceGhostCells.size();
            // bit-safe threading: pure per-element copy
            #pragma omp parallel for schedule(static)
            for (label i = 0; i < nSGC; i++)
            {
                p[sourceGhostCells[i]] = g3P[i];
            }
        }

        U.correctBoundaryConditions();
        p.correctBoundaryConditions();
    }
}
