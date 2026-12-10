#ifndef ERF_NEAR_SURFACE_DIAGNOSTICS_H_
#define ERF_NEAR_SURFACE_DIAGNOSTICS_H_

#include <AMReX_GpuQualifiers.H>
#include <AMReX_MultiFab.H>
#include <AMReX_iMultiFab.H>
#include <cmath>

#include "ERF_Constants.H"
#include "ERF_MOSTStress.H"
#include "ERF_SurfaceDiagnosticSource.H"

namespace near_surface_diagnostics
{

struct NativeBundle
{
    amrex::Real temperature_vegetated;
    amrex::Real temperature_bare;
    amrex::Real mixing_ratio_vegetated;
    amrex::Real mixing_ratio_bare;
    amrex::Real vegetation_fraction;
    amrex::Real temperature_urban = lsm_undefined;
    amrex::Real mixing_ratio_urban = lsm_undefined;
    amrex::Real urban_fraction = amrex::Real(0.0);
};

struct NativeAggregate
{
    amrex::Real temperature;
    amrex::Real mixing_ratio;
};

struct MostState
{
    amrex::Real theta_surface;
    amrex::Real theta_star;
    amrex::Real mixing_ratio_surface;
    amrex::Real mixing_ratio_star;
    amrex::Real roughness_height;
    amrex::Real obukhov_length;
};

struct MostProfile
{
    amrex::Real potential_temperature;
    amrex::Real mixing_ratio;
};

AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
bool valid_real (amrex::Real value) noexcept
{
    return std::isfinite(value);
}

AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
bool valid_noahmp_component (amrex::Real value) noexcept
{
    return valid_real(value) && value > amrex::Real(-9990.0) &&
           value < amrex::Real(0.5) * lsm_undefined;
}

AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
bool native_bundle_temperature_is_valid (const NativeBundle& bundle) noexcept;

AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
bool native_bundle_mixing_ratio_is_valid (const NativeBundle& bundle) noexcept;

AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
bool native_bundle_vegetation_fraction_is_valid (const NativeBundle& bundle) noexcept;

AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
bool native_bundle_urban_fraction_is_valid (const NativeBundle& bundle) noexcept
{
    return valid_noahmp_component(bundle.urban_fraction) &&
           bundle.urban_fraction >= amrex::Real(0.0) &&
           bundle.urban_fraction <= amrex::Real(1.0);
}

AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
bool native_bundle_is_valid (const NativeBundle& bundle) noexcept
{
    return native_bundle_temperature_is_valid(bundle) &&
           native_bundle_mixing_ratio_is_valid(bundle) &&
           native_bundle_vegetation_fraction_is_valid(bundle);
}

AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
bool native_bundle_temperature_is_valid (const NativeBundle& bundle) noexcept
{
    if (!native_bundle_urban_fraction_is_valid(bundle) ||
        !native_bundle_vegetation_fraction_is_valid(bundle)) {
        return false;
    }
    const amrex::Real fu = bundle.urban_fraction;
    const amrex::Real f  = bundle.vegetation_fraction;
    const bool urban_ok = (fu == amrex::Real(0.0)) ||
                          (valid_noahmp_component(bundle.temperature_urban) &&
                           bundle.temperature_urban > amrex::Real(0.0));
    // Noah-MP sets inactive tile diagnostics (e.g. T2MVXY when FVEG == 0 on
    // bare ground or leafless winter cells) to zero; validate only active tiles.
    const bool veg_ok   = (f == amrex::Real(0.0)) ||
                          (valid_noahmp_component(bundle.temperature_vegetated) &&
                           bundle.temperature_vegetated > amrex::Real(0.0));
    const bool bare_ok  = (f == amrex::Real(1.0)) ||
                          (valid_noahmp_component(bundle.temperature_bare) &&
                           bundle.temperature_bare > amrex::Real(0.0));
    const bool rural_ok = (fu == amrex::Real(1.0)) || (veg_ok && bare_ok);
    return urban_ok && rural_ok;
}

AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
bool native_bundle_mixing_ratio_is_valid (const NativeBundle& bundle) noexcept
{
    if (!native_bundle_urban_fraction_is_valid(bundle) ||
        !native_bundle_vegetation_fraction_is_valid(bundle)) {
        return false;
    }
    const amrex::Real fu = bundle.urban_fraction;
    const amrex::Real f  = bundle.vegetation_fraction;
    const bool urban_ok = (fu == amrex::Real(0.0)) ||
                          (valid_noahmp_component(bundle.mixing_ratio_urban) &&
                           bundle.mixing_ratio_urban >= amrex::Real(0.0));
    const bool veg_ok   = (f == amrex::Real(0.0)) ||
                          (valid_noahmp_component(bundle.mixing_ratio_vegetated) &&
                           bundle.mixing_ratio_vegetated >= amrex::Real(0.0));
    const bool bare_ok  = (f == amrex::Real(1.0)) ||
                          (valid_noahmp_component(bundle.mixing_ratio_bare) &&
                           bundle.mixing_ratio_bare >= amrex::Real(0.0));
    const bool rural_ok = (fu == amrex::Real(1.0)) || (veg_ok && bare_ok);
    return urban_ok && rural_ok;
}

AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
bool native_bundle_vegetation_fraction_is_valid (const NativeBundle& bundle) noexcept
{
    return valid_noahmp_component(bundle.vegetation_fraction) &&
           bundle.vegetation_fraction >= amrex::Real(0.0) &&
           bundle.vegetation_fraction <= amrex::Real(1.0);
}

AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
NativeAggregate aggregate_native_bundle (const NativeBundle& bundle) noexcept
{
    const amrex::Real f = bundle.vegetation_fraction;
    const amrex::Real fu = (valid_noahmp_component(bundle.urban_fraction) &&
                            bundle.urban_fraction >= amrex::Real(0.0) &&
                            bundle.urban_fraction <= amrex::Real(1.0))
                           ? bundle.urban_fraction : amrex::Real(0.0);

    amrex::Real temp = amrex::Real(0.0);
    amrex::Real qv   = amrex::Real(0.0);
    if (fu < amrex::Real(1.0)) {
        const amrex::Real tv  = (f > amrex::Real(0.0)) ? bundle.temperature_vegetated  : amrex::Real(0.0);
        const amrex::Real tb  = (f < amrex::Real(1.0)) ? bundle.temperature_bare       : amrex::Real(0.0);
        const amrex::Real qvv = (f > amrex::Real(0.0)) ? bundle.mixing_ratio_vegetated : amrex::Real(0.0);
        const amrex::Real qvb = (f < amrex::Real(1.0)) ? bundle.mixing_ratio_bare      : amrex::Real(0.0);
        temp = f * tv  + (amrex::Real(1.0) - f) * tb;
        qv   = f * qvv + (amrex::Real(1.0) - f) * qvb;
    }

    if (fu > amrex::Real(0.0)) {
        if (valid_noahmp_component(bundle.temperature_urban) &&
            bundle.temperature_urban > amrex::Real(0.0)) {
            temp = (amrex::Real(1.0) - fu) * temp + fu * bundle.temperature_urban;
        }
        if (valid_noahmp_component(bundle.mixing_ratio_urban) &&
            bundle.mixing_ratio_urban >= amrex::Real(0.0)) {
            qv = (amrex::Real(1.0) - fu) * qv + fu * bundle.mixing_ratio_urban;
        }
    }
    return {temp, qv};
}

AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
bool evaluate_most_factor (const MostState& state,
                           amrex::Real height,
                           amrex::Real& factor) noexcept
{
    if (!valid_real(state.roughness_height) ||
        !valid_real(state.obukhov_length) ||
        state.roughness_height <= amrex::Real(0.0) ||
        height <= state.roughness_height ||
        state.obukhov_length == amrex::Real(0.0)) {
        return false;
    }
    const similarity_funs sfuns;
    factor = std::log(height / state.roughness_height) -
             sfuns.calc_psi_h(height / state.obukhov_length);
    return valid_real(factor);
}

// Evaluate ERF's integrated scalar profile without changing the production
// surface-layer state. The inputs use theta and mixing-ratio scales.
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
bool evaluate_most_profile (const MostState& state,
                            amrex::Real height,
                            MostProfile& profile) noexcept
{
    if (!valid_real(state.theta_surface) || !valid_real(state.theta_star) ||
        !valid_real(state.mixing_ratio_surface) || !valid_real(state.mixing_ratio_star)) {
        return false;
    }

    amrex::Real profile_factor = amrex::Real(0.0);
    if (!evaluate_most_factor(state, height, profile_factor)) {
        return false;
    }

    profile.potential_temperature = state.theta_surface +
        state.theta_star / KAPPA * profile_factor;
    profile.mixing_ratio = state.mixing_ratio_surface +
        state.mixing_ratio_star / KAPPA * profile_factor;
    return valid_real(profile.potential_temperature) &&
           valid_real(profile.mixing_ratio) &&
           profile.potential_temperature > amrex::Real(0.0) &&
           profile.mixing_ratio >= amrex::Real(0.0);
}

struct Sources
{
    const amrex::MultiFab* native_temperature_vegetated = nullptr;
    const amrex::MultiFab* native_temperature_bare = nullptr;
    const amrex::MultiFab* native_mixing_ratio_vegetated = nullptr;
    const amrex::MultiFab* native_mixing_ratio_bare = nullptr;
    const amrex::MultiFab* native_vegetation_fraction = nullptr;
    const amrex::MultiFab* native_temperature_urban = nullptr;
    const amrex::MultiFab* native_mixing_ratio_urban = nullptr;
    const amrex::MultiFab* native_urban_fraction = nullptr;

    const amrex::MultiFab* theta_surface = nullptr;
    const amrex::MultiFab* theta_star = nullptr;
    const amrex::MultiFab* mixing_ratio_surface = nullptr;
    const amrex::MultiFab* mixing_ratio_star = nullptr;
    const amrex::MultiFab* roughness_height = nullptr;
    const amrex::MultiFab* obukhov_length = nullptr;
    const amrex::MultiFab* source_mask = nullptr;
    const amrex::iMultiFab* land_mask = nullptr;
    const amrex::MultiFab* cons = nullptr;
    const amrex::MultiFab* z_phys_nd = nullptr;

    amrex::Real dz = amrex::Real(0.0);
    int klo = 0;
    bool moist = false;
    bool has_lsm = false;
};

// Fill any requested unified 2-m components. A component index below zero
// means that the caller did not select that field. A source-only request uses
// the temperature path; provenance paired with humidity describes humidity
// without adding a temperature prerequisite. Dry runs retain a meaningful
// temperature source while humidity remains unavailable.
void fill (amrex::MultiFab& dst,
           int temperature_comp,
           int mixing_ratio_comp,
           int source_comp,
           const Sources& sources,
           amrex::Real missing_value = amrex::Real(-999.0));

} // namespace near_surface_diagnostics

#endif
