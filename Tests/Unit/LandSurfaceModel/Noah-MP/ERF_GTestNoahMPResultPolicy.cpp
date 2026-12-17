#include <cmath>
#include <limits>

#include <gtest/gtest.h>

#include "ERF_NOAHMP_ResultPolicy.H"
#include "ERF_SurfaceLayerStress.H"

using amrex::Real;

namespace
{

constexpr Real undefined_value = lsm_undefined;

Real valid_registered_value (int output_comp)
{
    if (output_comp == NoahmpOutputComp::o_noahmp_t2m_veg ||
        output_comp == NoahmpOutputComp::o_noahmp_t2m_bare ||
        output_comp == NoahmpOutputComp::o_noahmp_t2m_urb ||
        output_comp == NoahmpOutputComp::o_noahmp_tt_urb ||
        output_comp == NoahmpOutputComp::o_noahmp_tvg_urb ||
        output_comp == NoahmpOutputComp::tsk) {
        return Real(290.0);
    }
    if (output_comp == NoahmpOutputComp::o_noahmp_q2m_veg ||
        output_comp == NoahmpOutputComp::o_noahmp_q2m_bare ||
        output_comp == NoahmpOutputComp::o_noahmp_q2m_urb) {
        return Real(0.005);
    }
    if (output_comp == NoahmpOutputComp::o_noahmp_fveg ||
        output_comp == NoahmpOutputComp::o_noahmp_frc_urb) {
        return Real(0.5);
    }
    return Real(0.3);
}

void expect_registered_results (const noahmp_result_policy::CellPolicy& policy,
                                bool expect_valid)
{
#define CHECK_RESULT(alias, lsm, out)                                      \
    EXPECT_EQ(policy.select(valid_registered_value(NoahmpOutputComp::out),   \
                            undefined_value, NoahmpOutputComp::out),        \
              expect_valid ? valid_registered_value(NoahmpOutputComp::out)   \
                           : undefined_value);
    NOAHMP_RESULT_FIELDS(CHECK_RESULT)
#undef CHECK_RESULT
}

} // namespace

// Motivation: the production HFX-derived policy must invalidate every
// plausible registered result for each provider sentinel/nonfinite gate.
TEST(NoahMPResultPolicy, InvalidHfxBlocksPlausibleRegisteredResults)
{
    for (const Real hfx : {Real(-9999.0), undefined_value,
                           std::numeric_limits<Real>::infinity(),
                           std::numeric_limits<Real>::quiet_NaN()}) {
        const noahmp_result_policy::CellPolicy policy(hfx);
        EXPECT_FALSE(policy.processed);
        expect_registered_results(policy, false);
    }
}

// Motivation: zero HFX is a valid processed result, and ordinary finite HFX
// values preserve valid field-specific representatives.
TEST(NoahMPResultPolicy, ValidHfxPreservesPlausibleRegisteredResults)
{
    for (const Real hfx : {Real(0.0), Real(25.0)}) {
        const noahmp_result_policy::CellPolicy policy(hfx);
        EXPECT_TRUE(policy.processed);
        expect_registered_results(policy, true);
    }
}

// Motivation: processed-cell field rules remain active after the HFX gate.
TEST(NoahMPResultPolicy, ProcessedFieldRulesRemainActive)
{
    const noahmp_result_policy::CellPolicy policy(Real(0.0));

    EXPECT_EQ(policy.select(Real(-0.001), undefined_value,
                            NoahmpOutputComp::o_noahmp_q2m_veg), undefined_value);
    EXPECT_EQ(policy.select(Real(-0.001), undefined_value,
                            NoahmpOutputComp::o_noahmp_q2m_bare), undefined_value);
    EXPECT_EQ(policy.select(Real(-0.001), undefined_value,
                            NoahmpOutputComp::o_noahmp_fveg), undefined_value);
    EXPECT_EQ(policy.select(Real(1.001), undefined_value,
                            NoahmpOutputComp::o_noahmp_fveg), undefined_value);
    EXPECT_EQ(policy.select(Real(0.0), undefined_value,
                            NoahmpOutputComp::o_noahmp_fveg), Real(0.0));
    EXPECT_EQ(policy.select(Real(1.0), undefined_value,
                            NoahmpOutputComp::o_noahmp_fveg), Real(1.0));
    EXPECT_EQ(policy.select(Real(-9999.0), undefined_value,
                            NoahmpOutputComp::o_grdflx), undefined_value);
    EXPECT_EQ(policy.select(Real(-12.5), undefined_value,
                            NoahmpOutputComp::o_grdflx), Real(-12.5));
    EXPECT_EQ(policy.select(Real(0.0), undefined_value,
                            NoahmpOutputComp::o_noahmp_t2m_urb), undefined_value);
    EXPECT_EQ(policy.select(Real(1.0), undefined_value,
                            NoahmpOutputComp::o_noahmp_q2m_urb), undefined_value);
    EXPECT_EQ(policy.select(Real(-0.01), undefined_value,
                            NoahmpOutputComp::o_noahmp_frc_urb), undefined_value);
    EXPECT_EQ(policy.select(Real(1.01), undefined_value,
                            NoahmpOutputComp::o_noahmp_frc_urb), undefined_value);
    EXPECT_EQ(policy.select(Real(0.3), undefined_value,
                            NoahmpOutputComp::o_noahmp_frc_urb), Real(0.3));
    // Urban NbS: temperatures must be positive; ET is signed (dew), and the
    // -9999 sentinel written with TREEOPTION = 0 maps to undefined.
    EXPECT_EQ(policy.select(Real(0.0), undefined_value,
                            NoahmpOutputComp::o_noahmp_tt_urb), undefined_value);
    EXPECT_EQ(policy.select(Real(-9999.0), undefined_value,
                            NoahmpOutputComp::o_noahmp_tvg_urb), undefined_value);
    EXPECT_EQ(policy.select(Real(301.5), undefined_value,
                            NoahmpOutputComp::o_noahmp_tvg_urb), Real(301.5));
    EXPECT_EQ(policy.select(Real(-2.0e-6), undefined_value,
                            NoahmpOutputComp::o_noahmp_et_tree_urb), Real(-2.0e-6));
    EXPECT_EQ(policy.select(Real(-9999.0), undefined_value,
                            NoahmpOutputComp::o_noahmp_et_vg_urb), undefined_value);
}

// Motivation: generic soil outputs use the HFX gate plus the generic result
// validity rule, without adding soil-specific physical restrictions.
TEST(NoahMPResultPolicy, SoilSelectionUsesHfxAndGenericRules)
{
    const noahmp_result_policy::CellPolicy invalid_hfx(Real(-9999.0));
    EXPECT_EQ(invalid_hfx.select(Real(0.3), undefined_value, -1), undefined_value);

    const noahmp_result_policy::CellPolicy valid_hfx(Real(0.0));
    EXPECT_EQ(valid_hfx.select(Real(0.3), undefined_value, -1), Real(0.3));
    EXPECT_EQ(valid_hfx.select(Real(-9999.0), undefined_value, -1), undefined_value);
    EXPECT_EQ(valid_hfx.select(undefined_value, undefined_value, -1), undefined_value);
}

// Motivation: heat, moisture (QFX), and signed stress fluxes share the
// production HFX gate while rejecting individual sentinel components.
TEST(NoahMPResultPolicy, FluxSelectionUsesHfxGate)
{
    constexpr Real density = Real(2.0);
    constexpr Real moisture_flux = Real(4.0e-5);
    constexpr Real tau_ew = Real(-4.0);
    constexpr Real tau_ns = Real(6.0);

    const auto invalid = noahmp_result_policy::CellPolicy(Real(-9999.0)).select_fluxes(
        moisture_flux, tau_ew, tau_ns, density, Cp_d, undefined_value);
    EXPECT_EQ(invalid.temperature, undefined_value);
    EXPECT_EQ(invalid.mixing_ratio, undefined_value);
    EXPECT_EQ(invalid.tau_ew, undefined_value);
    EXPECT_EQ(invalid.tau_ns, undefined_value);

    const auto zero_hfx = noahmp_result_policy::CellPolicy(Real(0.0)).select_fluxes(
        moisture_flux, tau_ew, tau_ns, density, Cp_d, undefined_value);
    EXPECT_EQ(zero_hfx.temperature, Real(0.0));
    EXPECT_EQ(zero_hfx.mixing_ratio, moisture_flux / density);
    EXPECT_EQ(zero_hfx.tau_ew, tau_ew / density);
    EXPECT_EQ(zero_hfx.tau_ns, tau_ns / density);

    const auto nonzero_hfx = noahmp_result_policy::CellPolicy(Real(10.0)).select_fluxes(
        moisture_flux, tau_ew, tau_ns, density, Cp_d, undefined_value);
    EXPECT_EQ(nonzero_hfx.temperature, Real(10.0) / (density * Cp_d));
    EXPECT_EQ(nonzero_hfx.mixing_ratio, moisture_flux / density);
    EXPECT_EQ(nonzero_hfx.tau_ew, tau_ew / density);
    EXPECT_EQ(nonzero_hfx.tau_ns, tau_ns / density);

    const auto sentinel_qfx = noahmp_result_policy::CellPolicy(Real(10.0)).select_fluxes(
        Real(-9999.0), tau_ew, tau_ns, density, Cp_d, undefined_value);
    EXPECT_EQ(sentinel_qfx.temperature, Real(10.0) / (density * Cp_d));
    EXPECT_EQ(sentinel_qfx.mixing_ratio, undefined_value);
    EXPECT_EQ(sentinel_qfx.tau_ew, tau_ew / density);
    EXPECT_EQ(sentinel_qfx.tau_ns, tau_ns / density);

    // Complete producer-to-consumer check with SurfaceLayer parameter reconstruction guard:
    // valid bundles pass; partial bundles with missing QFX fail when moist (pass when dry);
    // partial bundles with missing stress fail in both moist and dry modes.
    EXPECT_TRUE(surface_layer_stress::lsm_flux_bundle_is_valid(
        true, true, true, nonzero_hfx.temperature, true, nonzero_hfx.mixing_ratio,
        true, nonzero_hfx.tau_ew, true, nonzero_hfx.tau_ns, undefined_value));
    EXPECT_FALSE(surface_layer_stress::lsm_flux_bundle_is_valid(
        true, true, true, sentinel_qfx.temperature, true, sentinel_qfx.mixing_ratio,
        true, sentinel_qfx.tau_ew, true, sentinel_qfx.tau_ns, undefined_value));
    EXPECT_TRUE(surface_layer_stress::lsm_flux_bundle_is_valid(
        true, false, true, sentinel_qfx.temperature, false, undefined_value,
        true, sentinel_qfx.tau_ew, true, sentinel_qfx.tau_ns, undefined_value));

    const auto sentinel_tau = noahmp_result_policy::CellPolicy(Real(10.0)).select_fluxes(
        moisture_flux, Real(-9999.0), tau_ns, density, Cp_d, undefined_value);
    EXPECT_FALSE(surface_layer_stress::lsm_flux_bundle_is_valid(
        true, true, true, sentinel_tau.temperature, true, sentinel_tau.mixing_ratio,
        true, sentinel_tau.tau_ew, true, sentinel_tau.tau_ns, undefined_value));
    EXPECT_FALSE(surface_layer_stress::lsm_flux_bundle_is_valid(
        true, false, true, sentinel_tau.temperature, true, sentinel_tau.mixing_ratio,
        true, sentinel_tau.tau_ew, true, sentinel_tau.tau_ns, undefined_value));
}

// Motivation: SLUCM must abort when paired with immersed-forcing buildings/terrain,
// forest drag, or fine-level interpolation without a per-level land file, while
// permitting valid bulk-urban and per-level SLUCM configurations.
TEST(NoahMPResultPolicy, SlucmConfigGuardsRejectDoubleCountingAndFineInterp)
{
    using noahmp_result_policy::SlucmConfigFlags;
    using noahmp_result_policy::slucm_config_error;

    SlucmConfigFlags valid_bulk;
    valid_bulk.sf_urban_active = false;
    valid_bulk.immersed_buildings = true;
    valid_bulk.forest_drag = true;
    valid_bulk.lev = 1;
    valid_bulk.has_per_level_land_file = false;
    valid_bulk.lev0_slucm_active = false;
    EXPECT_EQ(slucm_config_error(valid_bulk), nullptr);

    SlucmConfigFlags valid_slucm;
    valid_slucm.sf_urban_active = true;
    valid_slucm.lev = 1;
    valid_slucm.has_per_level_land_file = true;
    valid_slucm.lev0_slucm_active = true;
    EXPECT_EQ(slucm_config_error(valid_slucm), nullptr);

    SlucmConfigFlags bad_buildings = valid_slucm;
    bad_buildings.immersed_buildings = true;
    EXPECT_NE(slucm_config_error(bad_buildings), nullptr);

    SlucmConfigFlags bad_terrain = valid_slucm;
    bad_terrain.immersed_terrain = true;
    EXPECT_NE(slucm_config_error(bad_terrain), nullptr);

    SlucmConfigFlags bad_forest = valid_slucm;
    bad_forest.forest_drag = true;
    EXPECT_NE(slucm_config_error(bad_forest), nullptr);

    SlucmConfigFlags bad_fine_interp;
    bad_fine_interp.sf_urban_active = false;
    bad_fine_interp.lev = 1;
    bad_fine_interp.has_per_level_land_file = false;
    bad_fine_interp.lev0_slucm_active = true;
    EXPECT_NE(slucm_config_error(bad_fine_interp), nullptr);
}

// Motivation: Noah-MP uses negative sentinels on missing/rural FRC_URB2D cells
// before fallback; urb_frac_lev must receive clean area fractions in [0, 1].
TEST(NoahMPResultPolicy, ClampUrbanFractionSanitizesSentinelsAndBounds)
{
    using noahmp_result_policy::clamp_urban_fraction;

    EXPECT_EQ(clamp_urban_fraction(Real(-9999.0)), Real(0.0));
    EXPECT_EQ(clamp_urban_fraction(Real(-1.0)), Real(0.0));
    EXPECT_EQ(clamp_urban_fraction(undefined_value), Real(0.0));
    EXPECT_EQ(clamp_urban_fraction(std::numeric_limits<Real>::quiet_NaN()), Real(0.0));
    EXPECT_EQ(clamp_urban_fraction(Real(0.0)), Real(0.0));
    EXPECT_EQ(clamp_urban_fraction(Real(0.65)), Real(0.65));
    EXPECT_EQ(clamp_urban_fraction(Real(1.25)), Real(1.0));
}
