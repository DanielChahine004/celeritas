//------------------------------- -*- C++ -*- -------------------------------//
// Copyright Celeritas contributors: see top-level COPYRIGHT file for details
// SPDX-License-Identifier: (Apache-2.0 OR MIT)
//---------------------------------------------------------------------------//
//! \file celeritas/optical/surface/model/DavisInteractor.hh
//---------------------------------------------------------------------------//
#pragma once

#include <cmath>
#include <limits>

#include "corecel/math/Algorithms.hh"
#include "corecel/math/ArrayOperators.hh"
#include "corecel/math/ArrayUtils.hh"
#include "corecel/random/distribution/BernoulliDistribution.hh"
#include "corecel/random/distribution/GenerateCanonical.hh"
#include "celeritas/Constants.hh"
#include "celeritas/grid/NonuniformGridCalculator.hh"
#include "celeritas/optical/CoreTrackView.hh"
#include "celeritas/optical/surface/SurfacePhysicsUtils.hh"

#include "DavisInteractionData.hh"
#include "SurfaceInteraction.hh"

namespace celeritas
{
namespace optical
{
//---------------------------------------------------------------------------//
/*!
 * Sample the DAVIS look-up-table interaction of a photon on a surface.
 *
 * The DAVIS model (Roncali et al., 2017, as implemented in Geant4's \c
 * G4OpBoundaryProcess) replaces the analytic optical surface models with
 * measured tables. For each whole degree of incidence angle there are a
 * reflectivity and a list of (azimuth, elevation) pairs for reflected and for
 * transmitted photons. The sampling is:
 *
 *  1. The incidence angle
 *     \f$ \theta = \arccos(-\mathbf{d} \cdot \mathbf{n}) \f$ selects the
 *     table entry
 *     \f$ i = \min(\lfloor \theta / 1^\circ \rfloor, 89) \f$. The \e global
 *     normal \f$ \mathbf{n} \f$ points into the incident volume.
 *  2. The photon is reflected if \f$ \xi \le R_i \f$ for uniform \f$ \xi \f$.
 *  3. Otherwise, if the efficiency is positive or the finish has no
 *     transmission, the photon is absorbed; it is "detected" (transmitted into
 *     the next volume without change) with probability equal to the
 *     efficiency. Else it is transmitted.
 *  4. One angle pair is chosen uniformly from the reflection or transmission
 *     entry.
 *  5. With \f$ \mathbf{s} = \mathbf{n} \times \mathbf{d} \f$ normalized (any
 *     unit vector perpendicular to \f$ \mathbf{n} \f$ at normal incidence) and
 *     \f$ \mathbf{t} = \mathbf{s} \times \mathbf{n} \f$, the new direction is
 *     \f$ \mathbf{d}' = \sin\epsilon\cos\alpha\,\mathbf{t}
 *     + \sin\epsilon\sin\alpha\,\mathbf{s} + \cos\epsilon\,\mathbf{n} \f$
 *     for azimuth \f$ \alpha \f$ and elevation \f$ \epsilon \f$.
 *  6. The polarization is mirrored in the plane that maps \f$ \mathbf{d} \f$
 *     onto \f$ \mathbf{d}' \f$: \f$ \mathbf{e}' = -\mathbf{e}
 *     + 2 (\mathbf{e} \cdot \mathbf{f}) \mathbf{f} \f$ with \f$ \mathbf{f} \f$
 *     the unit vector along \f$ \mathbf{d}' - \mathbf{d} \f$. It is unchanged
 *     if \f$ \mathbf{d}' = \mathbf{d} \f$.
 *  7. The result is a reflection if \f$ \cos\epsilon > 0 \f$ (the photon
 *     stays in the incident volume) and a refraction otherwise.
 *
 * Reflectivity and transmittance properties of the surface are not used, and
 * the tables are read by whole degree with no interpolation. The tables
 * carry no polarization information.
 *
 * Differences from Geant4 11.4.3:
 *  - Reflection and transmission use the angle block with the same incidence
 *    angle (Geant4 pairs reflection with block \f$ a - 1 \f$ and transmission
 *    with block \f$ 91 + a \f$).
 *  - Incidence below one degree uses the tables (Geant4 returns exact
 *    retro-reflection or straight-through transmission).
 *  - The reflected polarization is mirrored rather than left unchanged.
 *  - A detector finish with zero efficiency absorbs the photon (Geant4 loops
 *    forever).
 *  - Placeholder blocks and (0, 0) padding are removed on import, so no
 *    rejection loop is needed.
 *
 * The result is used by \c SurfaceInteractionApplier to update the track.
 */
class DavisInteractor
{
  public:
    //!@{
    //! \name Type aliases
    using DataRef = NativeCRef<DavisInteractionData>;
    //!@}

    struct Executor
    {
        DataRef data;

        // Build and sample the interactor for a track
        inline CELER_FUNCTION SurfaceInteraction
        operator()(CoreTrackView const&) const;
    };

  public:
    // Construct from the table, efficiency, and track state
    inline CELER_FUNCTION DavisInteractor(DataRef const& data,
                                          DavisTableRecord const& table,
                                          real_type efficiency,
                                          Real3 const& direction,
                                          Real3 const& polarization,
                                          Real3 const& normal);

    // Sample the interaction
    template<class Engine>
    inline CELER_FUNCTION SurfaceInteraction operator()(Engine&) const;

  private:
    DataRef const& data_;
    DavisTableRecord const& table_;
    real_type efficiency_;
    Real3 const& dir_;
    Real3 const& pol_;
    Real3 const& normal_;

    // Sample the new direction and polarization from a block of angles
    template<class Engine>
    inline CELER_FUNCTION SurfaceInteraction sample_angles(
        ItemRange<DavisAngles> const& block, Engine&) const;
};

//---------------------------------------------------------------------------//
// INLINE DEFINITIONS
//---------------------------------------------------------------------------//
/*!
 * Create an interactor and sample it for the given track.
 */
CELER_FUNCTION SurfaceInteraction
DavisInteractor::Executor::operator()(CoreTrackView const& track) const
{
    auto s_phys = track.surface_physics();
    auto sub_model_id = s_phys.interface(SurfacePhysicsOrder::interaction)
                            .internal_surface_id();
    CELER_ASSERT(sub_model_id < data.surfaces.size());

    DavisSurfaceRecord const& surface = data.surfaces[sub_model_id];
    CELER_ASSERT(surface.table < data.tables.size());

    real_type efficiency{0};
    if (surface.efficiency)
    {
        efficiency = NonuniformGridCalculator{surface.efficiency, data.reals}(
            value_as<units::MevEnergy>(track.particle().energy()));
    }

    auto rng = track.rng();
    auto const& dir = track.geometry().dir();
    auto const& pol = track.particle().polarization();
    auto const normal = s_phys.global_normal();
    return DavisInteractor{
        data, data.tables[surface.table], efficiency, dir, pol, normal}(rng);
}

//---------------------------------------------------------------------------//
/*!
 * Construct from the table, efficiency, and incident track state.
 *
 * The normal must be a unit vector pointing into the incident volume.
 */
CELER_FUNCTION DavisInteractor::DavisInteractor(DataRef const& data,
                                                DavisTableRecord const& table,
                                                real_type efficiency,
                                                Real3 const& direction,
                                                Real3 const& polarization,
                                                Real3 const& normal)
    : data_(data)
    , table_(table)
    , efficiency_(efficiency)
    , dir_(direction)
    , pol_(polarization)
    , normal_(normal)
{
    CELER_EXPECT(table_);
    CELER_EXPECT(0 <= efficiency_ && efficiency_ <= 1);
    CELER_EXPECT(is_soft_unit_vector(dir_));
    CELER_EXPECT(is_soft_unit_vector(normal_));
    CELER_EXPECT(is_entering_surface(dir_, normal_));
}

//---------------------------------------------------------------------------//
/*!
 * Sample the interaction.
 */
template<class Engine>
CELER_FUNCTION SurfaceInteraction DavisInteractor::operator()(
    Engine& rng) const
{
    // Select the degree bin from the incidence angle
    real_type cos_inc = clamp(
        -dot_product(dir_, normal_), real_type{0}, real_type{1});
    real_type theta_deg = std::acos(cos_inc) * (180 / constants::pi);
    size_type bin
        = min<size_type>(static_cast<size_type>(std::floor(theta_deg)),
                         table_.reflectivity.size() - 1);

    // Sample reflection
    real_type reflectivity = data_.reals[table_.reflectivity][bin];
    if (generate_canonical(rng) <= reflectivity)
    {
        return this->sample_angles(data_.blocks[table_.reflection][bin], rng);
    }

    if (efficiency_ > 0 || !table_.has_transmission())
    {
        // Absorbed, with the possibility of detection
        if (efficiency_ > 0 && BernoulliDistribution{efficiency_}(rng))
        {
            return SurfaceInteraction::from_transmission();
        }
        return SurfaceInteraction::from_absorption();
    }

    return this->sample_angles(data_.blocks[table_.transmission][bin], rng);
}

//---------------------------------------------------------------------------//
/*!
 * Sample an angle pair from a block and calculate the new track state.
 */
template<class Engine>
CELER_FUNCTION SurfaceInteraction DavisInteractor::sample_angles(
    ItemRange<DavisAngles> const& block, Engine& rng) const
{
    CELER_EXPECT(!block.empty());

    // Choose a pair uniformly
    size_type const num_pairs = block.size();
    size_type index = min<size_type>(
        static_cast<size_type>(generate_canonical(rng) * num_pairs),
        num_pairs - 1);
    DavisAngles const& angles = data_.angles[block][index];
    real_type azimuth = angles[0];
    real_type elevation = angles[1];

    // Build the local frame: s is the in-plane perpendicular direction
    Real3 s = cross_product(normal_, dir_);
    real_type s_norm = norm(s);
    if (s_norm < real_type{1e-12})
    {
        // Normal incidence: any unit vector perpendicular to the normal
        size_type axis = 0;
        for (size_type i = 1; i < 3; ++i)
        {
            if (std::fabs(normal_[i]) < std::fabs(normal_[axis]))
            {
                axis = i;
            }
        }
        Real3 unit{0, 0, 0};
        unit[axis] = 1;
        s = cross_product(normal_, unit);
    }
    s = make_unit_vector(s);
    Real3 const t = cross_product(s, normal_);

    // New direction
    real_type sin_el, cos_el, sin_az, cos_az;
    sincos(elevation, &sin_el, &cos_el);
    sincos(azimuth, &sin_az, &cos_az);

    Real3 new_dir;
    for (size_type i = 0; i < 3; ++i)
    {
        new_dir[i] = sin_el * cos_az * t[i] + sin_el * sin_az * s[i]
                     + cos_el * normal_[i];
    }
    new_dir = make_unit_vector(new_dir);

    // Mirror the polarization in the plane that maps the old direction onto
    // the new one
    SurfaceInteraction result;
    result.action = cos_el > 0 ? SurfaceInteraction::Action::reflected
                               : SurfaceInteraction::Action::refracted;
    result.direction = new_dir;
    result.polarization = pol_;

    Real3 diff = new_dir - dir_;
    real_type diff_norm = norm(diff);
    if (diff_norm > 100 * std::numeric_limits<real_type>::epsilon())
    {
        Real3 const f = diff / diff_norm;
        real_type const e_dot_f = dot_product(pol_, f);
        for (size_type i = 0; i < 3; ++i)
        {
            result.polarization[i] = -pol_[i] + 2 * e_dot_f * f[i];
        }
        result.polarization = make_unit_vector(result.polarization);
    }
    return result;
}

//---------------------------------------------------------------------------//
}  // namespace optical
}  // namespace celeritas
