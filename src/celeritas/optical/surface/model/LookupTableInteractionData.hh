//------------------------------- -*- C++ -*- -------------------------------//
// Copyright Celeritas contributors: see top-level COPYRIGHT file for details
// SPDX-License-Identifier: (Apache-2.0 OR MIT)
//---------------------------------------------------------------------------//
//! \file celeritas/optical/surface/model/LookupTableInteractionData.hh
//---------------------------------------------------------------------------//
#pragma once

#include "corecel/Macros.hh"
#include "corecel/Types.hh"
#include "corecel/cont/Array.hh"
#include "corecel/data/Collection.hh"
#include "corecel/grid/NonuniformGridData.hh"
#include "corecel/grid/UniformGridData.hh"
#include "celeritas/Types.hh"
#include "celeritas/optical/Types.hh"

namespace celeritas
{
namespace optical
{
//---------------------------------------------------------------------------//
//! Azimuth and elevation (radians) of a sampled photon, stored in single
//! precision regardless of \c real_type
using LookupTableAngles = Array<float, 2>;

//---------------------------------------------------------------------------//
/*!
 * Look-up table of a surface interaction.
 *
 * The \c incident_polar grid has \em N bins (\em N + 1 grid points) uniform
 * in the incidence polar angle (radians), and the \c reflectivity range has
 * one entry per bin. The \c reflection and
 * \c transmission entries are ranges (one per bin) of angle pairs in the
 * \c LookupTableInteractionData::blocks collection. An empty \c transmission
 * range means the table has no transmission data.
 */
struct LookupTableRecord
{
    UniformGridData incident_polar;
    ItemRange<real_type> reflectivity;
    ItemRange<ItemRange<LookupTableAngles>> reflection;
    ItemRange<ItemRange<LookupTableAngles>> transmission;

    //! Whether the table has transmission data
    CELER_FUNCTION bool has_transmission() const
    {
        return !transmission.empty();
    }

    //! Whether the record is assigned
    explicit CELER_FUNCTION operator bool() const
    {
        return incident_polar && reflectivity.size() == incident_polar.size - 1
               && reflection.size() == reflectivity.size()
               && (transmission.empty()
                   || transmission.size() == reflectivity.size());
    }
};

//---------------------------------------------------------------------------//
/*!
 * Per-surface data: the table and the optional detection efficiency.
 */
struct LookupTableSurfaceRecord
{
    LookupTableId table;
    NonuniformGridRecord efficiency;  //!< Unassigned if no detection
};

//---------------------------------------------------------------------------//
/*!
 * Storage for the look-up-table interaction model.
 */
template<Ownership W, MemSpace M>
struct LookupTableInteractionData
{
    //!@{
    //! \name Type aliases
    template<class T>
    using Items = Collection<T, W, M>;
    template<class T>
    using SurfaceItems = Collection<T, W, M, SubModelId>;
    template<class T>
    using TableItems = Collection<T, W, M, LookupTableId>;
    //!@}

    //// DATA ////

    SurfaceItems<LookupTableSurfaceRecord> surfaces;
    TableItems<LookupTableRecord> tables;

    //! Ranges of angle pairs for each bin of each table
    Items<ItemRange<LookupTableAngles>> blocks;
    Items<LookupTableAngles> angles;
    Items<real_type> reals;

    //// METHODS ////

    //! Whether data are assigned and valid
    explicit CELER_FUNCTION operator bool() const
    {
        return !surfaces.empty() && !tables.empty() && !blocks.empty()
               && !angles.empty() && !reals.empty();
    }

    //! Assign from another set of data
    template<Ownership W2, MemSpace M2>
    LookupTableInteractionData<W, M>& operator=(
        LookupTableInteractionData<W2, M2> const& other)
    {
        CELER_EXPECT(other);
        surfaces = other.surfaces;
        tables = other.tables;
        blocks = other.blocks;
        angles = other.angles;
        reals = other.reals;
        CELER_ENSURE(*this);
        return *this;
    }
};

//---------------------------------------------------------------------------//
}  // namespace optical
}  // namespace celeritas
