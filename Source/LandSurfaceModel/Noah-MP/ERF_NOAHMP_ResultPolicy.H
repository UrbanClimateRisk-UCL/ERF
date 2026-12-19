#ifndef ERF_NOAHMP_RESULT_POLICY_H_
#define ERF_NOAHMP_RESULT_POLICY_H_

#include <cmath>

#include <AMReX_GpuQualifiers.H>
#include <AMReX_REAL.H>

#include "ERF_Constants.H"
#include "ERF_NOAHMP_Fields.H"

namespace noahmp_result_policy
{

struct FluxSelection
{
    amrex::Real temperature;
    amrex::Real mixing_ratio;
    amrex::Real tau_ew;
    amrex::Real tau_ns;
};

AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
bool result_is_valid (amrex::Real value) noexcept
{
    // Noah-MP uses approximately -9999 for unprocessed cells. ERF also
    // rejects nonfinite values before storing provider data.
    return std::isfinite(value) && value > amrex::Real(-9990.0) &&
           value < amrex::Real(0.5) * lsm_undefined;
}

AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
bool result_is_valid_for_output (amrex::Real value, int output_comp) noexcept
{
    if (!result_is_valid(value)) {
        return false;
    }
    if (output_comp == NoahmpOutputComp::o_noahmp_q2m_veg ||
        output_comp == NoahmpOutputComp::o_noahmp_q2m_bare) {
        return value >= amrex::Real(0.0);
    }
    if (output_comp == NoahmpOutputComp::o_noahmp_t2m_urb ||
        output_comp == NoahmpOutputComp::o_noahmp_tt_urb ||
        output_comp == NoahmpOutputComp::o_noahmp_tvg_urb) {
        return value > amrex::Real(0.0);
    }
    // o_noahmp_et_tree_urb / o_noahmp_et_vg_urb: signed (dew and canopy
    // condensation are negative), so only the generic sentinel rule applies.
    if (output_comp == NoahmpOutputComp::o_noahmp_q2m_urb) {
        // SLUCM Q2_URB2D is specific humidity in [0, 1); converted to mixing ratio on copy.
        return value >= amrex::Real(0.0) && value < amrex::Real(1.0);
    }
    if (output_comp == NoahmpOutputComp::o_noahmp_fveg ||
        output_comp == NoahmpOutputComp::o_noahmp_frc_urb) {
        return value >= amrex::Real(0.0) && value <= amrex::Real(1.0);
    }
    if (output_comp == NoahmpOutputComp::o_znt) {
        // Strictly positive: result_is_valid accepts 0.0, but the MOST stress
        // kernels evaluate log(zref/z0) (ERF_MOSTStress.H), which is +inf at
        // z0 == 0 and NaN for z0 < 0.
        return value > amrex::Real(0.0);
    }
    return true;
}

AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
amrex::Real select_result (bool cell_processed,
                           amrex::Real value,
                           amrex::Real undefined_value,
                           int output_comp) noexcept
{
    return cell_processed && result_is_valid_for_output(value, output_comp)
        ? value : undefined_value;
}

struct CellPolicy
{
    amrex::Real hfx;
    bool processed;

    AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
    explicit CellPolicy (amrex::Real hfx_value) noexcept
        : hfx(hfx_value), processed(result_is_valid(hfx_value)) {}

    AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
    amrex::Real select (amrex::Real value,
                        amrex::Real undefined_value,
                        int output_comp) const noexcept
    {
        return select_result(processed, value, undefined_value, output_comp);
    }

    AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
    FluxSelection select_fluxes (amrex::Real moisture_flux,
                                 amrex::Real tau_ew_value,
                                 amrex::Real tau_ns_value,
                                 amrex::Real density,
                                 amrex::Real cp_d,
                                 amrex::Real undefined_value) const noexcept
    {
        if (!processed) {
            return {undefined_value, undefined_value, undefined_value, undefined_value};
        }
        return {hfx / (density * cp_d),
                result_is_valid(moisture_flux) ? moisture_flux / density : undefined_value,
                result_is_valid(tau_ew_value) ? tau_ew_value / density : undefined_value,
                result_is_valid(tau_ns_value) ? tau_ns_value / density : undefined_value};
    }
};

struct SlucmConfigFlags
{
    bool sf_urban_active = false;
    bool immersed_buildings = false;
    bool immersed_terrain = false;
    bool forest_drag = false;
    int  lev = 0;
    bool has_per_level_land_file = true;
    bool lev0_slucm_active = false;
};

// Validates SLUCM-incompatible option combinations. Returns nullptr if valid,
// or a static diagnostic string describing the conflict.
inline const char*
slucm_config_error (const SlucmConfigFlags& cfg) noexcept
{
    if (cfg.sf_urban_active && cfg.immersed_buildings) {
        return "SLUCM (SF_URBAN_PHYSICS > 0) cannot be combined with "
               "erf.buildings_type = ImmersedForcing (double-counts urban geometry and drag).";
    }
    if (cfg.sf_urban_active && cfg.immersed_terrain) {
        return "SLUCM (SF_URBAN_PHYSICS > 0) cannot be combined with "
               "erf.terrain_type = ImmersedForcing.";
    }
    if (cfg.sf_urban_active && cfg.forest_drag) {
        return "SLUCM (SF_URBAN_PHYSICS > 0) cannot be combined with "
               "erf.forest_file / do_forest_drag on the same level.";
    }
    if (cfg.lev > 0 && cfg.lev0_slucm_active && !cfg.has_per_level_land_file) {
        return "SLUCM (SF_URBAN_PHYSICS > 0) requires a per-level WRF input file "
               "(erf.nc_init_file_<lev>) on fine levels; urban morphology cannot be "
               "interpolated across levels via interp_from_lev0.";
    }
    return nullptr;
}

// Clamps a raw Noah-MP urban fraction (possibly a negative sentinel on rural/
// missing cells or nonfinite) into a valid [0, 1] area fraction for urb_frac_lev.
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
amrex::Real clamp_urban_fraction (amrex::Real value) noexcept
{
    if (!result_is_valid(value) || value <= amrex::Real(0.0)) {
        return amrex::Real(0.0);
    }
    return (value >= amrex::Real(1.0)) ? amrex::Real(1.0) : value;
}

} // namespace noahmp_result_policy

#endif
