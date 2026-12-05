//------------------------------- -*- C++ -*- -------------------------------//
// Copyright Celeritas contributors: see top-level COPYRIGHT file for details
// SPDX-License-Identifier: (Apache-2.0 OR MIT)
//---------------------------------------------------------------------------//
//! \file celeritas/optical/surface/model/LookupTableInteractionModel.cc
//---------------------------------------------------------------------------//
#include "LookupTableInteractionModel.hh"

#include <algorithm>
#include <cmath>

#include "corecel/cont/Range.hh"
#include "corecel/data/CollectionBuilder.hh"
#include "corecel/math/SoftEqual.hh"
#include "celeritas/Constants.hh"
#include "celeritas/grid/NonuniformGridBuilder.hh"
#include "celeritas/optical/CoreParams.hh"
#include "celeritas/optical/CoreState.hh"
#include "celeritas/optical/action/ActionLauncher.hh"
#include "celeritas/optical/action/TrackSlotExecutor.hh"

#include "LookupTableInteractor.hh"
#include "SurfaceInteractionApplier.hh"

namespace celeritas
{
namespace optical
{
namespace
{
//---------------------------------------------------------------------------//
/*!
 * Check the incidence angle grid of a table and convert it to radians.
 */
UniformGridData validate_grid(inp::SurfaceLookupTable const& table)
{
    auto const& grid = table.incident_polar_grid;
    CELER_VALIDATE(grid,
                   << "look-up table '" << table.label
                   << "' needs at least one incidence angle bin with "
                      "increasing bounds");
    CELER_VALIDATE(grid.num_bins() == table.reflectivity.size(),
                   << "look-up table '" << table.label << "' has "
                   << table.reflectivity.size() << " reflectivities but "
                   << grid.num_bins() << " incidence angle bins");

    // The first bound must be exactly zero because the grid search requires
    // that the angle is not less than the first grid point
    double const lo = native_value_from(grid.bounds[Bound::lo]);
    double const hi = native_value_from(grid.bounds[Bound::hi]);
    CELER_VALIDATE(lo == 0 && soft_equal(double{constants::pi} / 2, hi),
                   << "look-up table '" << table.label
                   << "' incidence angles must span the range from 0 to pi/2");
    return UniformGridData::from_bounds({lo, hi}, grid.size);
}

//---------------------------------------------------------------------------//
/*!
 * Check a table that is used by a surface.
 */
void validate_table(inp::SurfaceLookupTable const& table)
{
    CELER_VALIDATE(table.reflection.size() == table.reflectivity.size(),
                   << "look-up table '" << table.label << "' has "
                   << table.reflection.size() << " reflection bins for "
                   << table.reflectivity.size() << " reflectivities");
    CELER_VALIDATE(table.transmission.empty()
                       || table.transmission.size()
                              == table.reflectivity.size(),
                   << "look-up table '" << table.label << "' has "
                   << table.transmission.size() << " transmission bins for "
                   << table.reflectivity.size() << " reflectivities");
    CELER_VALIDATE(std::all_of(table.reflectivity.begin(),
                               table.reflectivity.end(),
                               [](double r) { return 0 <= r && r <= 1; }),
                   << "look-up table '" << table.label
                   << "' has a reflectivity outside the unit interval");
}

//---------------------------------------------------------------------------//
/*!
 * Check the angle pairs of one bin.
 *
 * All angles must be finite. The elevation is measured from the normal that
 * points into the incident medium: reflected directions have an elevation in
 * [0, pi/2) and transmitted directions in (pi/2, pi]. The sign of the cosine
 * is evaluated in double precision from the stored single-precision value.
 */
void validate_angles(std::string const& label,
                     char const* name,
                     bool is_transmission,
                     size_type bin,
                     inp::SurfaceLookupTable::AngleBin const& angles)
{
    // Single-precision pi exceeds the double-precision value
    double const max_elevation = double{constants::pi} * (1 + 1e-6);
    for (auto const& pair : angles)
    {
        double const azimuth = pair[0];
        double const elevation = pair[1];
        CELER_VALIDATE(std::isfinite(azimuth) && std::isfinite(elevation),
                       << "look-up table '" << label << "' has a nonfinite "
                       << name << " angle (azimuth " << azimuth
                       << ", elevation " << elevation << ") in bin " << bin);
        if (is_transmission)
        {
            CELER_VALIDATE(
                std::cos(elevation) < 0 && elevation <= max_elevation,
                << "look-up table '" << label
                << "' has a transmission elevation " << elevation << " in bin "
                << bin << " outside the range (pi/2, pi]");
        }
        else
        {
            CELER_VALIDATE(std::cos(elevation) > 0 && elevation >= 0,
                           << "look-up table '" << label
                           << "' has a reflection elevation " << elevation
                           << " in bin " << bin
                           << " outside the range [0, pi/2)");
        }
    }
}

//---------------------------------------------------------------------------//
/*!
 * Insert the blocks of angle pairs for each bin of a table.
 *
 * Consecutive identical blocks (placeholders filled by the table builder) are
 * stored once.
 */
ItemRange<ItemRange<LookupTableAngles>> insert_blocks(
    std::string const& label,
    char const* name,
    bool is_transmission,
    std::vector<inp::SurfaceLookupTable::AngleBin> const& bins,
    HostVal<LookupTableInteractionData>& data)
{
    auto build_blocks = CollectionBuilder{&data.blocks};
    auto build_angles = CollectionBuilder{&data.angles};

    std::vector<ItemRange<LookupTableAngles>> ranges;
    ranges.reserve(bins.size());
    for (auto i : range(bins.size()))
    {
        CELER_VALIDATE(!bins[i].empty(),
                       << "look-up table '" << label << "' has an empty "
                       << name << " bin " << i);
        validate_angles(label, name, is_transmission, i, bins[i]);
        if (i > 0 && bins[i] == bins[i - 1])
        {
            ranges.push_back(ranges.back());
        }
        else
        {
            // Device angles are single precision
            std::vector<LookupTableAngles> angles;
            angles.reserve(bins[i].size());
            for (auto const& pair : bins[i])
            {
                angles.push_back(static_array_cast<float>(pair));
            }
            ranges.push_back(
                build_angles.insert_back(angles.begin(), angles.end()));
        }
    }
    return build_blocks.insert_back(ranges.begin(), ranges.end());
}

//---------------------------------------------------------------------------//
/*!
 * Validate and insert a table.
 */
LookupTableRecord insert_table(inp::SurfaceLookupTable const& table,
                               HostVal<LookupTableInteractionData>& data)
{
    validate_table(table);

    LookupTableRecord record;
    record.incident_polar = validate_grid(table);
    auto build_reals = CollectionBuilder{&data.reals};
    record.reflectivity = build_reals.insert_back(table.reflectivity.begin(),
                                                  table.reflectivity.end());
    record.reflection = insert_blocks(
        table.label, "reflection", false, table.reflection, data);
    if (table.has_transmission())
    {
        record.transmission = insert_blocks(
            table.label, "transmission", true, table.transmission, data);
    }
    return record;
}

//---------------------------------------------------------------------------//
/*!
 * Insert the detection efficiency grid, if any, of a surface.
 */
NonuniformGridRecord insert_efficiency(
    inp::Grid const& grid, HostVal<LookupTableInteractionData>& data)
{
    if (!grid)
    {
        return {};
    }
    CELER_VALIDATE(std::all_of(grid.y.begin(),
                               grid.y.end(),
                               [](double y) { return 0 <= y && y <= 1; }),
                   << "efficiency grid values must be within the unit "
                      "interval [0, 1]");
    return NonuniformGridBuilder{&data.reals}(grid);
}

//---------------------------------------------------------------------------//
}  // namespace

//---------------------------------------------------------------------------//
/*!
 * Construct the model from an ID, a layer map, and the shared tables.
 */
LookupTableInteractionModel::LookupTableInteractionModel(
    SurfaceModelId id,
    std::map<PhysSurfaceId, InputT> const& layer_map,
    VecTable const& tables)
    : SurfaceModel(id, "interaction-lookup-table")
{
    HostVal<LookupTableInteractionData> data;
    auto build_surfaces = CollectionBuilder{&data.surfaces};
    auto build_tables = CollectionBuilder{&data.tables};

    // Tables are only copied if a surface uses them: map the input table
    // index to the model's table ID
    std::vector<LookupTableId> table_ids(tables.size());

    surfaces_.reserve(layer_map.size());
    for (auto const& [surface, input] : layer_map)
    {
        CELER_VALIDATE(input.table && input.table.get() < tables.size(),
                       << "surface " << surface.get()
                       << " has an invalid look-up table ID");
        surfaces_.push_back(surface);

        LookupTableId& table_id = table_ids[input.table.get()];
        if (!table_id)
        {
            table_id = build_tables.push_back(
                insert_table(tables[input.table.get()], data));
        }

        LookupTableSurfaceRecord record;
        record.table = table_id;
        record.efficiency = insert_efficiency(input.efficiency, data);
        build_surfaces.push_back(record);
    }

    CELER_ENSURE(data);
    CELER_ENSURE(data.surfaces.size() == layer_map.size());

    data_ = ParamsDataStore<LookupTableInteractionData>{std::move(data)};
}

//---------------------------------------------------------------------------//
/*!
 * Execute model with host data.
 */
void LookupTableInteractionModel::step(CoreParams const& params,
                                       CoreStateHost& state) const
{
    launch_action(state,
                  make_surface_physics_executor(
                      params.ptr<MemSpace::native>(),
                      state.ptr(),
                      SurfacePhysicsOrder::interaction,
                      this->surface_model_id(),
                      SurfaceInteractionApplier{
                          LookupTableInteractor::Executor{data_.host_ref()}}));
}

//---------------------------------------------------------------------------//
/*!
 * Execute model with device data.
 */
#if !CELER_USE_DEVICE
void LookupTableInteractionModel::step(CoreParams const&,
                                       CoreStateDevice&) const
{
    CELER_NOT_CONFIGURED("CUDA OR HIP");
}
#endif

//---------------------------------------------------------------------------//
}  // namespace optical
}  // namespace celeritas
