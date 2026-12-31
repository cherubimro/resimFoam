/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | resimFoam: 4D simulation-window reconstruction
   \\    /   O peration     | built on OpenFOAM
    \\  /    A nd           | https://dev.cs.upt.ro/alin.anton/resimFoam
     \\/     M anipulation  |
-------------------------------------------------------------------------------
    Copyright (C) 2026 Alin-Adrian Anton <alin.anton@upt.ro>
    Derived from OpenFOAM MeshWave,
    Copyright (C) 2011-2016 OpenFOAM Foundation, (C) 2020-2022 OpenCFD Ltd.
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
    along with this program.  If not, see <http://www.gnu.org/licenses/>.

Class
    Foam::MeshWaveFast

Description
    MeshWave (storage of the face and cell information plus the wave)
    driven by FaceCellWaveFast instead of FaceCellWave.

\*---------------------------------------------------------------------------*/

#ifndef Foam_MeshWaveFast_H
#define Foam_MeshWaveFast_H

#include "FaceCellWaveFast.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

/*---------------------------------------------------------------------------*\
                        Class MeshWaveFast Declaration
\*---------------------------------------------------------------------------*/

template<class Type, class TrackingData = int>
class MeshWaveFast
{
    // Private Data

        //- Wall information for all faces
        List<Type> allFaceInfo_;

        //- Wall information for all cells
        List<Type> allCellInfo_;

        //- Wave calculation engine
        FaceCellWaveFast<Type, TrackingData> calc_;


    // Private Member Functions

        //- No copy construct
        MeshWaveFast(const MeshWaveFast&) = delete;

        //- No copy assignment
        void operator=(const MeshWaveFast&) = delete;


public:

    // Constructors

        //- Construct from mesh and list of changed faces with the Type
        //  for these faces. Iterates until nothing changes or maxIter reached.
        MeshWaveFast
        (
            const polyMesh& mesh,
            const labelUList& initialChangedFaces,
            const UList<Type>& changedFacesInfo,
            const label maxIter,
            TrackingData& td = FaceCellWaveBase::dummyTrackData_
        )
        :
            allFaceInfo_(mesh.nFaces()),
            allCellInfo_(mesh.nCells()),
            calc_
            (
                mesh,
                initialChangedFaces,
                changedFacesInfo,
                allFaceInfo_,
                allCellInfo_,
                maxIter,
                td
            )
        {}


    // Member Functions

        //- Get allFaceInfo
        const List<Type>& allFaceInfo() const noexcept
        {
            return allFaceInfo_;
        }

        //- Get allCellInfo
        const List<Type>& allCellInfo() const noexcept
        {
            return allCellInfo_;
        }

        //- Additional data to be passed into container
        const TrackingData& data() const noexcept
        {
            return calc_.data();
        }

        //- Statistics of the wave
        const FaceCellWaveFastStats& stats() const noexcept
        {
            return calc_.stats();
        }

        //- Get number of unvisited cells
        label nUnvisitedCells() const noexcept
        {
            return calc_.nUnvisitedCells();
        }

        //- Get number of unvisited faces
        label nUnvisitedFaces() const noexcept
        {
            return calc_.nUnvisitedFaces();
        }
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
