//------------------------------- -*- C++ -*- -------------------------------//
// Copyright Celeritas contributors: see top-level COPYRIGHT file for details
// SPDX-License-Identifier: (Apache-2.0 OR MIT)
//---------------------------------------------------------------------------//
//! \file celeritas/optical/DavisGeant4Comparison.test.cc
//!
//! Sampling harness for comparing the DAVIS interactor against a patched
//! Geant4 (see g4audit/repro/davis/celeritas_compare). Inert unless the
//! environment variables G4REALSURFACEDATA and DAVIS_COMPARE_OUT are set.
//---------------------------------------------------------------------------//
#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <map>
#include <random>
#include <sstream>
#include <string>
#include <vector>
#include <G4OpticalSurface.hh>

#include "corecel/cont/Span.hh"
#include "corecel/data/CollectionBuilder.hh"
#include "corecel/data/ParamsDataStore.hh"
#include "corecel/math/ArrayUtils.hh"
#include "celeritas/inp/OpticalPhysics.hh"
#include "celeritas/optical/surface/DavisTableBuilder.hh"
#include "celeritas/optical/surface/model/DavisInteractor.hh"

#include "celeritas_test.hh"

namespace celeritas
{
namespace optical
{
namespace test
{
using Action = SurfaceInteraction::Action;
//---------------------------------------------------------------------------//
namespace
{
struct FinishInfo
{
    char const* name;
    G4OpticalSurfaceFinish g4;
    DavisFinish finish;
};

std::vector<FinishInfo> const& finishes()
{
    static std::vector<FinishInfo> const result{
        {"Rough", Rough_LUT, DavisFinish::rough},
        {"RoughTeflon", RoughTeflon_LUT, DavisFinish::rough_teflon},
        {"RoughESR", RoughESR_LUT, DavisFinish::rough_esr},
        {"RoughESRGrease", RoughESRGrease_LUT, DavisFinish::rough_esr_grease},
        {"Polished", Polished_LUT, DavisFinish::polished},
        {"PolishedTeflon", PolishedTeflon_LUT, DavisFinish::polished_teflon},
        {"PolishedESR", PolishedESR_LUT, DavisFinish::polished_esr},
        {"PolishedESRGrease",
         PolishedESRGrease_LUT,
         DavisFinish::polished_esr_grease},
        {"Detector", Detector_LUT, DavisFinish::detector}};
    return result;
}

//! Mirror of the (anonymous-namespace) insert_blocks in DavisInteractionModel
ItemRange<ItemRange<DavisAngles>>
insert_blocks(std::vector<inp::DavisLookupTable::AngleBin> const& bins,
              HostVal<DavisInteractionData>& data)
{
    auto build_blocks = CollectionBuilder{&data.blocks};
    auto build_angles = CollectionBuilder{&data.angles};
    std::vector<ItemRange<DavisAngles>> ranges;
    for (auto i : range(bins.size()))
    {
        CELER_VALIDATE(!bins[i].empty(), << "empty block " << i);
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
}  // namespace

//---------------------------------------------------------------------------//
TEST(DavisGeant4Comparison, sample)
{
    char const* data_dir = std::getenv("G4REALSURFACEDATA");
    char const* out_dir = std::getenv("DAVIS_COMPARE_OUT");
    if (!data_dir || !out_dir)
    {
        GTEST_SKIP() << "G4REALSURFACEDATA or DAVIS_COMPARE_OUT is not set";
    }
    std::filesystem::create_directories(out_dir);
    size_type num_photons = 200000;
    if (char const* n = std::getenv("DAVIS_COMPARE_N"))
    {
        num_photons = std::stoul(n);
    }
    constexpr double pi = 3.14159265358979323846;

    std::ofstream summary(std::string(out_dir) + "/counts.txt");
    summary << "# finish theta_deg eff N refl trans absorbed detected "
               "dir_viol pol_viol orth_viol\n";

    for (auto const& info : finishes())
    {
        // Build the table exactly as GeantSurfacePhysicsLoader::insert_davis
        G4OpticalSurface surf("davis");
        surf.SetType(dielectric_LUTDAVIS);
        surf.SetModel(DAVIS);
        surf.SetFinish(info.g4);
        constexpr int num_lut = 182 * 20000 * 2;
        std::vector<float> lut(num_lut);
        for (int i = 0; i < num_lut; ++i)
        {
            lut[i] = static_cast<float>(surf.GetAngularDistributionValueLUT(i));
        }
        std::vector<float> refl(90);
        for (int i = 0; i < 90; ++i)
        {
            refl[i] = static_cast<float>(surf.GetReflectivityLUTValue(i));
        }
        inp::DavisLookupTable table
            = build_davis_table(info.finish, make_span(lut), make_span(refl));

        // Host data as DavisInteractionModel's constructor does
        HostVal<DavisInteractionData> host;
        DavisTableRecord record;
        record.reflectivity = CollectionBuilder{&host.reals}.insert_back(
            table.reflectivity.begin(), table.reflectivity.end());
        record.reflection = insert_blocks(table.reflection, host);
        if (table.has_transmission())
        {
            record.transmission = insert_blocks(table.transmission, host);
        }
        CollectionBuilder{&host.tables}.push_back(record);
        CollectionBuilder{&host.surfaces}.push_back(
            DavisSurfaceRecord{DavisTableId{0}, {}});
        ParamsDataStore<DavisInteractionData> store{std::move(host)};
        auto const& ref = store.host_ref();

        std::vector<double> effs{0.0};
        if (info.finish == DavisFinish::detector)
        {
            effs.push_back(0.5);
        }
        for (double eff : effs)
        {
            for (double theta_deg : {0.5, 1.5, 30.5, 60.5, 86.5})
            {
                std::mt19937_64 rng(
                    12345 + static_cast<unsigned>(theta_deg * 10)
                    + 1000 * static_cast<unsigned>(info.finish)
                    + 100000 * static_cast<unsigned>(eff * 10));
                std::ostringstream name;
                name << out_dir << "/cel_" << info.name << "_" << theta_deg
                     << "_" << eff << ".txt";
                std::ofstream dump(name.str());
                dump << std::setprecision(10);

                double const theta = theta_deg * pi / 180;
                Real3 const dir{static_cast<real_type>(std::sin(theta)),
                                0,
                                static_cast<real_type>(std::cos(theta))};
                Real3 const normal{0, 0, -1};
                size_type n_refl = 0, n_trans = 0, n_abs = 0, n_det = 0;
                size_type v_dir = 0, v_pol = 0, v_orth = 0;
                for (size_type i = 0; i < num_photons; ++i)
                {
                    double const psi = 2 * pi * generate_canonical<double>(rng);
                    Real3 const e1{0, 1, 0};
                    Real3 const e2 = cross_product(dir, e1);
                    Real3 pol;
                    for (int k = 0; k < 3; ++k)
                    {
                        pol[k] = std::cos(psi) * e1[k] + std::sin(psi) * e2[k];
                    }
                    auto res = DavisInteractor{ref,
                                               ref.tables[DavisTableId{0}],
                                               static_cast<real_type>(eff),
                                               dir,
                                               pol,
                                               normal}(rng);
                    if (res.action == Action::absorbed)
                    {
                        ++n_abs;
                        continue;
                    }
                    if (res.action == Action::transmitted)
                    {
                        ++n_det;
                        continue;
                    }
                    auto const& d = res.direction;
                    auto const& p = res.polarization;
                    v_dir += std::fabs(norm(d) - 1) > 1e-6;
                    v_pol += std::fabs(norm(p) - 1) > 1e-6;
                    v_orth += std::fabs(dot_product(d, p)) > 1e-6;
                    double const el
                        = std::acos(std::clamp<double>(-d[2], -1, 1))
                          * 180 / pi;
                    double const az = std::atan2(-d[1], d[0]) * 180 / pi;
                    bool const reflected = res.action == Action::reflected;
                    (reflected ? n_refl : n_trans)++;
                    dump << (reflected ? 'R' : 'T') << ' ' << el << ' ' << az
                         << '\n';
                }
                summary << info.name << ' ' << theta_deg << ' ' << eff << ' '
                        << num_photons << ' ' << n_refl << ' ' << n_trans
                        << ' ' << n_abs << ' ' << n_det << ' ' << v_dir << ' '
                        << v_pol << ' ' << v_orth << std::endl;
            }
        }
    }
}

//---------------------------------------------------------------------------//
}  // namespace test
}  // namespace optical
}  // namespace celeritas
