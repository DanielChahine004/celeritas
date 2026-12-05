//------------------------------- -*- C++ -*- -------------------------------//
// Copyright Celeritas contributors: see top-level COPYRIGHT file for details
// SPDX-License-Identifier: (Apache-2.0 OR MIT)
//---------------------------------------------------------------------------//
//! \file celeritas/optical/DavisInteractionModel.test.cc
//---------------------------------------------------------------------------//
#include "celeritas/optical/surface/model/DavisInteractionModel.hh"

#include <map>
#include <vector>

#include "corecel/Assert.hh"

#include "celeritas_test.hh"

namespace celeritas
{
namespace optical
{
namespace test
{
//---------------------------------------------------------------------------//

class DavisInteractionModelTest : public ::celeritas::test::Test
{
  protected:
    using AngleBin = inp::DavisLookupTable::AngleBin;
    using TableMap = DavisInteractionModel::TableMap;

    static constexpr size_type num_bins = 90;

    //! Build a table where the entry at "change" and later have a new block
    static inp::DavisLookupTable make_table(size_type change = num_bins,
                                            bool transmission = true)
    {
        AngleBin const first{{0.f, 0.5f}};
        AngleBin const second{{0.f, 0.6f}, {1.f, 0.7f}};
        inp::DavisLookupTable table;
        table.reflectivity.assign(num_bins, 0.5);
        for (size_type i = 0; i < num_bins; ++i)
        {
            table.reflection.push_back(i < change ? first : second);
            if (transmission)
            {
                table.transmission.push_back(AngleBin{{0.f, 2.5f}});
            }
        }
        return table;
    }

    static inp::DavisInteraction make_input(DavisFinish finish)
    {
        inp::DavisInteraction result;
        result.finish = finish;
        return result;
    }

    //! Offset of the first element of a range
    template<class R>
    static size_type offset(R const& range)
    {
        return range.begin()->get();
    }
};

//---------------------------------------------------------------------------//
// A finish without a table is an error
TEST_F(DavisInteractionModelTest, missing_table)
{
    TableMap tables{{DavisFinish::polished, make_table()}};
    std::map<PhysSurfaceId, inp::DavisInteraction> layers{
        {PhysSurfaceId{0}, make_input(DavisFinish::polished)},
        {PhysSurfaceId{1}, make_input(DavisFinish::detector)}};
    EXPECT_THROW(DavisInteractionModel(SurfaceModelId{0}, layers, tables),
                 RuntimeError);
}

//---------------------------------------------------------------------------//
// An invalid table is an error
TEST_F(DavisInteractionModelTest, invalid_table)
{
    auto table = make_table();
    table.reflectivity.pop_back();
    TableMap tables{{DavisFinish::polished, table}};
    std::map<PhysSurfaceId, inp::DavisInteraction> layers{
        {PhysSurfaceId{0}, make_input(DavisFinish::polished)}};
    EXPECT_THROW(DavisInteractionModel(SurfaceModelId{0}, layers, tables),
                 RuntimeError);
}

//---------------------------------------------------------------------------//
// Surfaces with the same finish share a table; unused tables are not loaded
TEST_F(DavisInteractionModelTest, shared_tables)
{
    TableMap tables{{DavisFinish::polished, make_table()},
                    {DavisFinish::detector, make_table(num_bins, false)},
                    {DavisFinish::rough, make_table()}};
    std::map<PhysSurfaceId, inp::DavisInteraction> layers{
        {PhysSurfaceId{0}, make_input(DavisFinish::polished)},
        {PhysSurfaceId{3}, make_input(DavisFinish::polished)},
        {PhysSurfaceId{5}, make_input(DavisFinish::detector)}};
    DavisInteractionModel model(SurfaceModelId{0}, layers, tables);

    EXPECT_EQ(3, model.get_surfaces().size());
    auto const& data = model.host_ref();
    ASSERT_EQ(3, data.surfaces.size());
    ASSERT_EQ(2, data.tables.size());
    EXPECT_EQ(data.surfaces[SubModelId{0}].table,
              data.surfaces[SubModelId{1}].table);
    EXPECT_NE(data.surfaces[SubModelId{0}].table,
              data.surfaces[SubModelId{2}].table);
    EXPECT_TRUE(
        data.tables[data.surfaces[SubModelId{0}].table].has_transmission());
    EXPECT_FALSE(
        data.tables[data.surfaces[SubModelId{2}].table].has_transmission());
}

//---------------------------------------------------------------------------//
// Consecutive identical bins use one range of angles
TEST_F(DavisInteractionModelTest, dedupe_blocks)
{
    // Entries 0-39 are identical, and entries 40-89 differ from them
    constexpr size_type change = 40;
    TableMap tables{{DavisFinish::polished, make_table(change)}};
    std::map<PhysSurfaceId, inp::DavisInteraction> layers{
        {PhysSurfaceId{0}, make_input(DavisFinish::polished)}};
    DavisInteractionModel model(SurfaceModelId{0}, layers, tables);

    auto const& data = model.host_ref();
    auto const& table = data.tables[DavisTableId{0}];
    ASSERT_EQ(num_bins, table.reflection.size());
    ASSERT_EQ(num_bins, table.transmission.size());

    auto const refl = data.blocks[table.reflection];
    for (size_type i = 1; i < change; ++i)
    {
        EXPECT_EQ(offset(refl[0]), offset(refl[i])) << i;
        EXPECT_EQ(1, refl[i].size()) << i;
    }
    // New data start at the change, and are shared from there on
    EXPECT_NE(offset(refl[change - 1]), offset(refl[change]));
    EXPECT_EQ(2, refl[change].size());
    for (size_type i = change + 1; i < num_bins; ++i)
    {
        EXPECT_EQ(offset(refl[change]), offset(refl[i])) << i;
    }

    // All transmission entries are identical
    auto const trans = data.blocks[table.transmission];
    for (size_type i = 1; i < num_bins; ++i)
    {
        EXPECT_EQ(offset(trans[0]), offset(trans[i])) << i;
    }

    // Three distinct blocks of angles are stored: 1 + 2 + 1 pairs
    EXPECT_EQ(4, data.angles.size());
}

//---------------------------------------------------------------------------//
}  // namespace test
}  // namespace optical
}  // namespace celeritas
