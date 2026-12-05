//------------------------------- -*- C++ -*- -------------------------------//
// Copyright Celeritas contributors: see top-level COPYRIGHT file for details
// SPDX-License-Identifier: (Apache-2.0 OR MIT)
//---------------------------------------------------------------------------//
//! \file celeritas/optical/surface/model/DavisInteractionData.hh
//---------------------------------------------------------------------------//
#pragma once

#include "corecel/Macros.hh"
#include "corecel/Types.hh"
#include "corecel/cont/Array.hh"
#include "corecel/data/Collection.hh"
#include "corecel/grid/NonuniformGridData.hh"
#include "celeritas/Types.hh"
#include "celeritas/optical/Types.hh"

namespace celeritas
{
namespace optical
{
//---------------------------------------------------------------------------//
//! Index of a look-up table (one per surface finish)
using DavisTableId = OpaqueId<struct DavisTable_>;

//! Azimuth and elevation (radians) of a sampled photon, stored in single
//! precision regardless of \c real_type
using DavisAngles = Array<float, 2>;

//---------------------------------------------------------------------------//
/*!
 * Look-up table of one DAVIS surface finish.
 *
 * Each of the three ranges has one entry per whole degree of incidence angle
 * (90 entries). The \c reflection and \c transmission entries are ranges of
 * angle pairs in the \c DavisInteractionData::blocks collection. An empty
 * \c transmission range means the finish does not transmit.
 */
struct DavisTableRecord
{
    ItemRange<real_type> reflectivity;
    ItemRange<ItemRange<DavisAngles>> reflection;
    ItemRange<ItemRange<DavisAngles>> transmission;

    //! Whether the finish has transmitted photons
    CELER_FUNCTION bool has_transmission() const
    {
        return !transmission.empty();
    }

    //! Whether the record is assigned
    explicit CELER_FUNCTION operator bool() const
    {
        return !reflectivity.empty()
               && reflection.size() == reflectivity.size()
               && (transmission.empty()
                   || transmission.size() == reflectivity.size());
    }
};

//---------------------------------------------------------------------------//
/*!
 * Per-surface DAVIS data: the finish table and the optional efficiency.
 */
struct DavisSurfaceRecord
{
    DavisTableId table;
    NonuniformGridRecord efficiency;  //!< Unassigned if no detection
};

//---------------------------------------------------------------------------//
/*!
 * Storage for the DAVIS look-up-table interaction model.
 */
template<Ownership W, MemSpace M>
struct DavisInteractionData
{
    //!@{
    //! \name Type aliases
    template<class T>
    using Items = Collection<T, W, M>;
    template<class T>
    using SurfaceItems = Collection<T, W, M, SubModelId>;
    template<class T>
    using TableItems = Collection<T, W, M, DavisTableId>;
    //!@}

    //// DATA ////

    SurfaceItems<DavisSurfaceRecord> surfaces;
    TableItems<DavisTableRecord> tables;

    //! Ranges of angle pairs for each degree of each table
    Items<ItemRange<DavisAngles>> blocks;
    Items<DavisAngles> angles;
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
    DavisInteractionData<W, M>& operator=(
        DavisInteractionData<W2, M2> const& other)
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
