//------------------------------- -*- C++ -*- -------------------------------//
// Copyright Celeritas contributors: see top-level COPYRIGHT file for details
// SPDX-License-Identifier: (Apache-2.0 OR MIT)
//---------------------------------------------------------------------------//
//! \file celeritas/optical/surface/model/DavisInteractionModel.cc
//---------------------------------------------------------------------------//
#include "DavisInteractionModel.hh"

#include <algorithm>

#include "corecel/data/CollectionBuilder.hh"
#include "celeritas/grid/NonuniformGridBuilder.hh"
#include "celeritas/optical/CoreParams.hh"
#include "celeritas/optical/CoreState.hh"
#include "celeritas/optical/action/ActionLauncher.hh"
#include "celeritas/optical/action/TrackSlotExecutor.hh"

#include "DavisInteractor.hh"
#include "SurfaceInteractionApplier.hh"

namespace celeritas
{
namespace optical
{
namespace
{
//---------------------------------------------------------------------------//
/*!
 * Insert the blocks of angle pairs for each degree of a table.
 *
 * Consecutive identical blocks (placeholders filled by the table builder) are
 * stored once.
 */
ItemRange<ItemRange<DavisAngles>>
insert_blocks(std::vector<inp::DavisLookupTable::AngleBin> const& bins,
              HostVal<DavisInteractionData>& data)
{
    auto build_blocks = CollectionBuilder{&data.blocks};
    auto build_angles = CollectionBuilder{&data.angles};

    std::vector<ItemRange<DavisAngles>> ranges;
    ranges.reserve(bins.size());
    for (auto i : range(bins.size()))
    {
        CELER_VALIDATE(!bins[i].empty(),
                       << "DAVIS table has an empty block of angles at "
                       << i << " degrees");
        if (i > 0 && bins[i] == bins[i - 1])
        {
            ranges.push_back(ranges.back());
        }
        else
        {
            ranges.push_back(
                build_angles.insert_back(bins[i].begin(), bins[i].end()));
        }
    }
    return build_blocks.insert_back(ranges.begin(), ranges.end());
}

//---------------------------------------------------------------------------//
/*!
 * Check a table of a finish that is used by a surface.
 */
void validate_table(DavisFinish finish, inp::DavisLookupTable const& table)
{
    CELER_VALIDATE(table && table.reflectivity.size() == 90,
                   << "invalid DAVIS table for finish '" << to_cstring(finish)
                   << "': expected 90 entries per degree");
    CELER_VALIDATE(
        std::all_of(table.reflectivity.begin(),
                    table.reflectivity.end(),
                    [](double r) { return 0 <= r && r <= 1; }),
        << "DAVIS reflectivity should be within the unit interval");
}

//---------------------------------------------------------------------------//
/*!
 * Insert the reflectivity and angle blocks of a table.
 */
DavisTableRecord insert_table(inp::DavisLookupTable const& table,
                              HostVal<DavisInteractionData>& data)
{
    DavisTableRecord record;
    record.reflectivity = CollectionBuilder{&data.reals}.insert_back(
        table.reflectivity.begin(), table.reflectivity.end());
    record.reflection = insert_blocks(table.reflection, data);
    if (table.has_transmission())
    {
        record.transmission = insert_blocks(table.transmission, data);
    }
    return record;
}

//---------------------------------------------------------------------------//
/*!
 * Insert the detection efficiency grid, if any, of a surface.
 */
NonuniformGridRecord insert_efficiency(inp::Grid const& grid,
                                       HostVal<DavisInteractionData>& data)
{
    if (!grid)
    {
        return {};
    }
    CELER_VALIDATE(std::all_of(grid.y.begin(),
                               grid.y.end(),
                               [](double y) { return 0 <= y && y <= 1; }),
                   << "efficiency grid should all be with unit interval "
                      "[0,1]");
    return NonuniformGridBuilder{&data.reals}(grid);
}

//---------------------------------------------------------------------------//
}  // namespace

//---------------------------------------------------------------------------//
/*!
 * Construct the model from an ID, a layer map, and the tables of each finish.
 */
DavisInteractionModel::DavisInteractionModel(
    SurfaceModelId id,
    std::map<PhysSurfaceId, InputT> const& layer_map,
    TableMap const& tables)
    : SurfaceModel(id, "davis-interaction")
{
    HostVal<DavisInteractionData> data;
    auto build_surfaces = CollectionBuilder{&data.surfaces};
    auto build_tables = CollectionBuilder{&data.tables};

    // Tables are only built for the finishes in use
    std::map<DavisFinish, DavisTableId> table_ids;

    surfaces_.reserve(layer_map.size());
    for (auto const& [surface, input] : layer_map)
    {
        CELER_VALIDATE(input,
                       << "DAVIS surface " << surface.get()
                       << " has no finish");
        surfaces_.push_back(surface);

        auto iter = table_ids.find(input.finish);
        if (iter == table_ids.end())
        {
            auto table_iter = tables.find(input.finish);
            CELER_VALIDATE(table_iter != tables.end(),
                           << "no DAVIS table for finish '"
                           << to_cstring(input.finish) << "'");
            validate_table(input.finish, table_iter->second);
            auto table_id = build_tables.push_back(
                insert_table(table_iter->second, data));
            iter = table_ids.emplace(input.finish, table_id).first;
        }

        DavisSurfaceRecord record;
        record.table = iter->second;
        record.efficiency = insert_efficiency(input.efficiency, data);
        build_surfaces.push_back(record);
    }

    CELER_ENSURE(data);
    CELER_ENSURE(data.surfaces.size() == layer_map.size());

    data_ = ParamsDataStore<DavisInteractionData>{std::move(data)};
}

//---------------------------------------------------------------------------//
/*!
 * Execute model with host data.
 */
void DavisInteractionModel::step(CoreParams const& params,
                                 CoreStateHost& state) const
{
    launch_action(state,
                  make_surface_physics_executor(
                      params.ptr<MemSpace::native>(),
                      state.ptr(),
                      SurfacePhysicsOrder::interaction,
                      this->surface_model_id(),
                      SurfaceInteractionApplier{
                          DavisInteractor::Executor{data_.host_ref()}}));
}

//---------------------------------------------------------------------------//
/*!
 * Execute model with device data.
 */
#if !CELER_USE_DEVICE
void DavisInteractionModel::step(CoreParams const&, CoreStateDevice&) const
{
    CELER_NOT_CONFIGURED("CUDA OR HIP");
}
#endif

//---------------------------------------------------------------------------//
}  // namespace optical
}  // namespace celeritas
