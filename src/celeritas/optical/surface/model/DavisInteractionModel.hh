//------------------------------- -*- C++ -*- -------------------------------//
// Copyright Celeritas contributors: see top-level COPYRIGHT file for details
// SPDX-License-Identifier: (Apache-2.0 OR MIT)
//---------------------------------------------------------------------------//
//! \file celeritas/optical/surface/model/DavisInteractionModel.hh
//---------------------------------------------------------------------------//
#pragma once

#include <map>

#include "corecel/data/ParamsDataStore.hh"
#include "celeritas/inp/OpticalPhysics.hh"
#include "celeritas/optical/surface/SurfaceModel.hh"

#include "DavisInteractionData.hh"

namespace celeritas
{
namespace optical
{
//---------------------------------------------------------------------------//
/*!
 * DAVIS look-up-table interaction model for optical surface physics.
 *
 * Each surface selects a finish, and all surfaces of one finish share a
 * table. Only the tables used by a surface are loaded. The photon is
 * reflected, transmitted, absorbed, or detected by sampling the tables (see
 * \c DavisInteractor).
 */
class DavisInteractionModel : public SurfaceModel
{
  public:
    //!@{
    //! \name Type aliases
    using InputT = inp::DavisInteraction;
    using TableMap = std::map<DavisFinish, inp::DavisLookupTable>;
    //!@}

  public:
    // Construct the model from an ID, layer map, and tables
    DavisInteractionModel(SurfaceModelId,
                          std::map<PhysSurfaceId, InputT> const&,
                          TableMap const&);

    //! Get the list of physical surfaces this model applies to
    VecSurfaceLayer const& get_surfaces() const final { return surfaces_; }

    //! Access the model data on the host
    NativeCRef<DavisInteractionData> const& host_ref() const
    {
        return data_.host_ref();
    }

    // Execute the model with host data
    void step(CoreParams const&, CoreStateHost&) const final;

    // Execute the model with device data
    void step(CoreParams const&, CoreStateDevice&) const final;

  private:
    VecSurfaceLayer surfaces_;
    ParamsDataStore<DavisInteractionData> data_;
};

//---------------------------------------------------------------------------//
}  // namespace optical
}  // namespace celeritas
