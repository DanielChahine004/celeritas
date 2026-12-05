//------------------------------- -*- C++ -*- -------------------------------//
// Copyright Celeritas contributors: see top-level COPYRIGHT file for details
// SPDX-License-Identifier: (Apache-2.0 OR MIT)
//---------------------------------------------------------------------------//
//! \file celeritas/optical/LookupTableInteractionModel.test.cc
//---------------------------------------------------------------------------//
#include "celeritas/optical/surface/model/LookupTableInteractionModel.hh"

#include <cmath>
#include <limits>
#include <map>
#include <string>
#include <vector>

#include "corecel/Assert.hh"
#include "celeritas/Constants.hh"

#include "celeritas_test.hh"

namespace celeritas
{
namespace optical
{
namespace test
{
//---------------------------------------------------------------------------//

class LookupTableInteractionModelTest : public ::celeritas::test::Test
{
  protected:
    using AngleBin = inp::SurfaceLookupTable::AngleBin;
    using VecTable = LookupTableInteractionModel::VecTable;
    using LayerMap = std::map<PhysSurfaceId, inp::LookupTableInteraction>;

    //! Set the incidence angle grid (bounds in turns, number of points)
    static void set_grid(
        inp::SurfaceLookupTable& table, double lo, double hi, size_type n)
    {
        table.incident_polar_grid.bounds[Bound::lo] = inp::AngleGrid::Turn{lo};
        table.incident_polar_grid.bounds[Bound::hi] = inp::AngleGrid::Turn{hi};
        table.incident_polar_grid.size = n;
    }

    //! Build a valid table with two bins, optionally with transmission
    static inp::SurfaceLookupTable make_table(bool transmission = true)
    {
        inp::SurfaceLookupTable table;
        table.label = "test_table";
        set_grid(table, 0, 0.25, 3);
        table.reflectivity = {0.25, 0.75};
        table.reflection
            = {AngleBin{{0.f, 0.5f}}, AngleBin{{0.f, 0.6f}, {1.f, 0.7f}}};
        if (transmission)
        {
            table.transmission = {AngleBin{{0.f, 2.5f}}, AngleBin{{0.f, 2.6f}}};
        }
        return table;
    }

    //! Surfaces 0 and 3 use the given table
    static LayerMap make_layers(unsigned int table = 0)
    {
        inp::LookupTableInteraction input;
        input.table = LookupTableId{table};
        return {{PhysSurfaceId{0}, input}, {PhysSurfaceId{3}, input}};
    }

    //! Construct the model and return the error message (empty if none)
    static std::string build_error(VecTable const& tables,
                                   LayerMap const& layers = make_layers())
    {
        try
        {
            LookupTableInteractionModel model(
                SurfaceModelId{0}, layers, tables);
        }
        catch (RuntimeError const& e)
        {
            return e.details().what;
        }
        return {};
    }

    //! Check that the message contains the substring (and the table label)
    static void expect_message(std::string const& msg, std::string const& sub)
    {
        EXPECT_NE(std::string::npos, msg.find(sub)) << msg;
    }

    //! Expect an error from a table that the given function has changed
    template<class F>
    static void expect_table_error(std::string const& sub, F&& modify)
    {
        auto table = make_table();
        modify(table);
        auto const msg = build_error({table});
        expect_message(msg, "'test_table'");
        expect_message(msg, sub);
    }
};

//---------------------------------------------------------------------------//
// Surfaces sharing a table construct a model, and unused tables are ignored
TEST_F(LookupTableInteractionModelTest, shared_tables)
{
    // The table that is not used by any surface is invalid
    auto unused = make_table();
    unused.incident_polar_grid = {};
    VecTable tables{make_table(), unused, make_table(false)};

    auto layers = make_layers(0);
    inp::LookupTableInteraction other;
    other.table = LookupTableId{2};
    other.efficiency.x = {1e-9, 1e-3};
    other.efficiency.y = {0.5, 0.5};
    layers.emplace(PhysSurfaceId{5}, other);

    LookupTableInteractionModel model(SurfaceModelId{0}, layers, tables);
    EXPECT_EQ(3, model.get_surfaces().size());
    EXPECT_EQ(std::string{"interaction-lookup-table"}, model.label());
}

//---------------------------------------------------------------------------//
TEST_F(LookupTableInteractionModelTest, valid)
{
    EXPECT_EQ("", build_error({make_table()}));
    EXPECT_EQ("", build_error({make_table(false)}));
}

//---------------------------------------------------------------------------//
// Table IDs must be valid and refer to an existing table
TEST_F(LookupTableInteractionModelTest, invalid_table_id)
{
    VecTable tables{make_table()};
    expect_message(build_error(tables, make_layers(1)),
                   "invalid look-up table");

    LayerMap layers{{PhysSurfaceId{0}, inp::LookupTableInteraction{}}};
    expect_message(build_error(tables, layers), "invalid look-up table");
}

//---------------------------------------------------------------------------//
// Incidence angle grid
TEST_F(LookupTableInteractionModelTest, invalid_grid)
{
    expect_table_error("at least one incidence angle bin", [](auto& t) {
        t.reflectivity.clear();
        t.reflection.clear();
        t.transmission.clear();
        set_grid(t, 0, 0.25, 1);
    });
    expect_table_error("at least one incidence angle bin",
                       [](auto& t) { set_grid(t, 0.25, 0, 3); });
    expect_table_error("incidence angle bins",
                       [](auto& t) { set_grid(t, 0, 0.25, 4); });
    expect_table_error("from 0 to pi/2",
                       [](auto& t) { set_grid(t, 0.1, 0.25, 3); });
    expect_table_error("from 0 to pi/2",
                       [](auto& t) { set_grid(t, 0, 0.2, 3); });
    // The first bound must be exactly zero, not just close to it
    expect_table_error("from 0 to pi/2",
                       [](auto& t) { set_grid(t, 1e-12, 0.25, 3); });
}

//---------------------------------------------------------------------------//
// Azimuth and elevation of the angle pairs
TEST_F(LookupTableInteractionModelTest, invalid_angles)
{
    expect_table_error("nonfinite reflection angle", [](auto& t) {
        t.reflection[1][1][0] = std::numeric_limits<float>::quiet_NaN();
    });
    expect_table_error("nonfinite reflection angle", [](auto& t) {
        t.reflection[0][0][1] = std::numeric_limits<float>::infinity();
    });
    expect_table_error("nonfinite transmission angle", [](auto& t) {
        t.transmission[1][0][0] = -std::numeric_limits<float>::infinity();
    });
    expect_table_error("nonfinite transmission angle", [](auto& t) {
        t.transmission[0][0][1] = std::numeric_limits<float>::quiet_NaN();
    });

    // Reflected directions must stay in the incident medium
    expect_table_error("reflection elevation 1.6 in bin 1",
                       [](auto& t) { t.reflection[1][1][1] = 1.6f; });
    expect_table_error("reflection elevation 2.5 in bin 0",
                       [](auto& t) { t.reflection[0][0][1] = 2.5f; });
    expect_table_error("reflection elevation -0.5 in bin 0",
                       [](auto& t) { t.reflection[0][0][1] = -0.5f; });

    // Transmitted directions must enter the next medium
    expect_table_error("transmission elevation 1 in bin 0",
                       [](auto& t) { t.transmission[0][0][1] = 1.f; });
    expect_table_error("transmission elevation 0 in bin 1",
                       [](auto& t) { t.transmission[1][0][1] = 0.f; });
    expect_table_error("transmission elevation 3.5 in bin 1",
                       [](auto& t) { t.transmission[1][0][1] = 3.5f; });
}

//---------------------------------------------------------------------------//
// Reflection, transmission, and reflectivity data
TEST_F(LookupTableInteractionModelTest, invalid_data)
{
    expect_table_error("reflection bins",
                       [](auto& t) { t.reflection.pop_back(); });
    expect_table_error("transmission bins",
                       [](auto& t) { t.transmission.pop_back(); });
    expect_table_error("unit interval",
                       [](auto& t) { t.reflectivity[1] = 1.5; });
    expect_table_error("unit interval",
                       [](auto& t) { t.reflectivity[0] = -0.1; });
    expect_table_error("empty reflection bin 1",
                       [](auto& t) { t.reflection[1].clear(); });
    expect_table_error("empty transmission bin 0",
                       [](auto& t) { t.transmission[0].clear(); });
}

//---------------------------------------------------------------------------//
// Efficiency must be a probability
TEST_F(LookupTableInteractionModelTest, invalid_efficiency)
{
    auto layers = make_layers();
    layers.begin()->second.efficiency.x = {1e-9, 1e-3};
    layers.begin()->second.efficiency.y = {0.5, 1.5};
    expect_message(build_error({make_table()}, layers), "unit interval");
}

//---------------------------------------------------------------------------//
}  // namespace test
}  // namespace optical
}  // namespace celeritas
