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

Class
    Foam::spatialInterpolation2D

Description
    Spatial interpolation for 2D point clouds on planar surfaces.

    Supports two modes:
    - Refinement (more target points than source): Barycentric interpolation
      using 2D Delaunay triangulation of source points
    - Coarsening (fewer target points than source): Area-weighted averaging
      of all source points within a search radius

    Designed for interpolating boundary data on box faces (rectangular planes).
    Each box face is processed independently as a 2D problem.

    Triggered automatically by the resim table BCs (resimTable / resimValue /
    resimPressure) when the store's sampled points do not match the replay
    patch faces 1:1 -- i.e. a window replayed at a different mesh resolution
    than it was extracted at.  Reach it with resimInit -refineLevel N (finer ->
    Barycentric) or -coarsenLevel N (coarser -> area-weighted); a same-mesh,
    same-order replay skips it entirely (identity, no interpolation).  In
    practice this is a mode-3 (boundary-BC) path: mode-1 forbids it (the
    interpolation is lossy and would break strict-0) and mode-2 drives the
    store volumetrically via an fvOption rather than a boundary patch.  Handles
    axis-aligned box faces only, and needs the store's points file plus the
    extractionMetadata boundingBox.

SourceFiles
    spatialInterpolation2D.C

\*---------------------------------------------------------------------------*/

#ifndef spatialInterpolation2D_H
#define spatialInterpolation2D_H

#include "vectorField.H"
#include "scalarField.H"
#include "labelList.H"
#include "boundBox.H"
#include "indexedOctree.H"
#include "treeDataPoint.H"
#include "vector2D.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

/*---------------------------------------------------------------------------*\
                   Class spatialInterpolation2D Declaration
\*---------------------------------------------------------------------------*/

class spatialInterpolation2D
{
public:

    //- Interpolation mode enumeration
    enum class interpMode
    {
        NONE,           //!< No interpolation (same resolution)
        BARYCENTRIC,    //!< Barycentric interpolation (refinement)
        AREA_WEIGHTED   //!< Area-weighted averaging (coarsening)
    };

private:

    // Private Data

        //- Interpolation mode
        interpMode mode_;

        //- Number of source points
        label nSrcPoints_;

        //- Number of target points
        label nTgtPoints_;

        //- Source point indices for each target (3 for barycentric, N for area-weighted)
        labelListList sourceIndices_;

        //- Interpolation weights for each target
        List<scalarList> weights_;

        //- Octree for source point lookup (coarsening mode)
        autoPtr<indexedOctree<treeDataPoint>> octreePtr_;

        //- resimFoam v1.1 compatibility (default false): the search radius
        //  of the coarsening recipe handed UNSQUARED to findNearest /
        //  findSphere, which take the squared radius (v1.1: a coarse face
        //  then averaged almost every source face).  Set by the window
        //  conditions from controlDict resimLegacy.
        bool legacySearchRadius_;


    // Private Member Functions

        //- Identify which box face a point belongs to (0-5 for +-X, +-Y, +-Z)
        static label identifyBoxFace(const point& p, const boundBox& bb);

        //- Project 3D point to 2D for triangulation (drops the constant coordinate)
        static vector2D projectTo2D(const point& p, label faceIndex);

        //- Compute 2D Delaunay triangulation of points
        static labelListList triangulate2D
        (
            const vectorField& points,
            const labelList& indices,
            label faceIndex
        );

        //- Find containing triangle and compute barycentric coordinates
        static bool findTriangleAndBaryCoords
        (
            const vectorField& srcPoints,
            const labelListList& triangles,
            const point& tgtPoint,
            label faceIndex,
            labelList& triIndices,
            scalarList& baryCoords
        );

        //- Compute 2D barycentric coordinates
        static vector barycentricCoords2D
        (
            const vector2D& p,
            const vector2D& a,
            const vector2D& b,
            const vector2D& c
        );

        //- Build interpolation for refinement (barycentric)
        void buildBarycentricInterpolation
        (
            const vectorField& srcPoints,
            const vectorField& tgtPoints,
            const boundBox& bb
        );

        //- Build interpolation for coarsening (area-weighted)
        void buildAreaWeightedInterpolation
        (
            const vectorField& srcPoints,
            const vectorField& tgtPoints
        );


public:

    // Constructors

        //- Default constructor (no interpolation)
        spatialInterpolation2D();

        //- Construct from source and target points
        //  Automatically determines mode (none/barycentric/area-weighted).
        //  legacySearchRadius: the v1.1 search radius of the coarsening
        //  recipe (see legacySearchRadius_)
        spatialInterpolation2D
        (
            const vectorField& srcPoints,
            const vectorField& tgtPoints,
            const boundBox& bb,
            const bool legacySearchRadius = false
        );


    // Member Functions

        //- Return interpolation mode
        interpMode mode() const { return mode_; }

        //- Return true if interpolation is needed
        bool needsInterpolation() const { return mode_ != interpMode::NONE; }

        //- Return true if this is refinement (barycentric)
        bool isRefinement() const { return mode_ == interpMode::BARYCENTRIC; }

        //- Return true if this is coarsening (area-weighted)
        bool isCoarsening() const { return mode_ == interpMode::AREA_WEIGHTED; }

        //- Return number of source points
        label nSrcPoints() const { return nSrcPoints_; }

        //- Return number of target points
        label nTgtPoints() const { return nTgtPoints_; }

        //- The recipe: source indices and weights per target point (empty
        //  lists when mode() is NONE); read by resimWindowRecipe for the
        //  replay of a refined / coarsened window
        const labelListList& sourceIndices() const noexcept { return sourceIndices_; }
        const List<scalarList>& weights() const noexcept { return weights_; }

        //- Interpolate scalar field
        tmp<scalarField> interpolate(const scalarField& srcField) const;

        //- Interpolate vector field
        tmp<vectorField> interpolate(const vectorField& srcField) const;

        //- Templated interpolation
        template<class Type>
        tmp<Field<Type>> interpolate(const Field<Type>& srcField) const;
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
