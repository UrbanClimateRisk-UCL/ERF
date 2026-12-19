#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <memory>
#include <string>

#include <AMReX_BoxArray.H>
#include <AMReX_DistributionMapping.H>
#include <AMReX_MultiFab.H>
#include <AMReX_ParmParse.H>

#include <gtest/gtest.h>

#include "../../ERF_GTestAssertions.H"
#include "ERF_GTestKesslerCommon.H"
#include "ERF_TerrainMetrics.H"
#include "ERF_Utils.H"

using namespace kessler_test;

namespace {

void fill_two_layer_heights (amrex::MultiFab& z, amrex::Real lower_dz, amrex::Real upper_dz)
{
    for (amrex::MFIter mfi(z); mfi.isValid(); ++mfi) {
        const auto height = z.array(mfi);
        // Extend the end layers through the ghost nodes used by get_dzmin_terrain.
        amrex::ParallelFor(mfi.fabbox(), [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept {
            height(i,j,k) = k <= 1 ? k * lower_dz : lower_dz + (k - 1) * upper_dz;
        });
    }
    kessler_test::sync();
}

void initialize_kessler (Kessler& kessler,
                         SolverChoice& sc,
                         const amrex::Geometry& geom,
                         amrex::MultiFab& cons,
                         std::unique_ptr<amrex::MultiFab>& z_phys_nd,
                         std::unique_ptr<amrex::MultiFab>& detJ_cc)
{
    kessler.Define(sc);
    kessler.Set_dzmin(geom.CellSize(2));
    kessler.Init(cons, cons.boxArray(), geom, kDefaultDt, z_phys_nd, detJ_cc);
}

struct SedimentationColumnState {
    std::array<PrimitiveState, 2> states;
    amrex::Real rain_accum;
};

struct SedimentationColumnRegressionReference {
    SedimentationColumnState velocity_reference;
    SedimentationColumnState flux_like_reference;
    int velocity_substeps;
    int flux_like_substeps;
};

inline std::array<PrimitiveState, 2> make_velocity_cfl_sensitive_column_states ()
{
    amrex::Real qsat_bottom;
    amrex::Real qsat_top;
    erf_qsatw(amrex::Real(289.0), amrex::Real(900.0), qsat_bottom);
    erf_qsatw(amrex::Real(288.0), amrex::Real(900.0), qsat_top);

    return {
        make_primitive_state(amrex::Real(289.0), amrex::Real(900.0),
                             qsat_bottom + amrex::Real(2.0e-4), amrex::Real(0.0), amrex::Real(1.0e-3)),
        make_primitive_state(amrex::Real(288.0), amrex::Real(900.0),
                             qsat_top + amrex::Real(2.0e-4), amrex::Real(0.0), amrex::Real(0.0))
    };
}

inline void fill_velocity_cfl_sensitive_column_state_portable (
    amrex::MultiFab& cons,
    const std::array<PrimitiveState, 2>& states)
{
    for (amrex::MFIter mfi(cons, amrex::TilingIfNotGPU()); mfi.isValid(); ++mfi) {
        const amrex::Box& bx = mfi.tilebox();
        auto arr = cons.array(mfi);
        run_and_sync([=] {
            amrex::ParallelFor(bx, [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept {
                set_conserved_cell(arr, i, j, k, (k == 0) ? states[0] : states[1]);
            });
        });
    }
}

inline void fill_reference_rain_accum_portable (amrex::MultiFab& rain_accum,
                                                const amrex::Real bottom_rain_accum)
{
    for (amrex::MFIter mfi(rain_accum, amrex::TilingIfNotGPU()); mfi.isValid(); ++mfi) {
        const amrex::Box& bx = mfi.tilebox();
        auto arr = rain_accum.array(mfi);
        run_and_sync([=] {
            amrex::ParallelFor(bx, [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept {
                arr(i,j,k) = (k == 0) ? bottom_rain_accum : amrex::Real(0.0);
            });
        });
    }
}

inline KesslerFaceState reference_column_face_state (const std::array<PrimitiveState, 2>& states,
                                                     const int face_k)
{
    KesslerFaceState face_state{amrex::Real(0.0), amrex::Real(0.0)};
    // Mirror the production sedimentation face split: face-centered rho for the
    // z-face flux and donor/upwind qp for downward transport.
    if (face_k == 2) {
        face_state.rho = states[1].rho;
        face_state.qp = states[1].qp;
    } else if (face_k == 0) {
        face_state.rho = states[0].rho;
        face_state.qp = states[0].qp;
    } else {
        face_state.rho = amrex::Real(0.5) * (states[0].rho + states[1].rho);
        face_state.qp = states[1].qp;
    }

    face_state.qp = std::max(amrex::Real(0.0), face_state.qp);
    return face_state;
}

// Provenance: pow roundoff in terminal velocity, arithmetic over a small fixed
// column, accumulation over n substeps, and float-vs-double scaling.
inline amrex::Real sedimentation_cfl_reference_tol (const int n_substeps,
                                                    const amrex::Real scale)
{
    return std::max(backend_math_abs_tol(scale),
                    property_accumulation_tol(2 * std::max(1, n_substeps), scale));
}

inline SedimentationColumnState advance_reference_sedimentation_column (
    const std::array<PrimitiveState, 2>& initial_states,
    const amrex::Real dt,
    const amrex::Real dz,
    const int n_substeps)
{
    SedimentationColumnState result{initial_states, amrex::Real(0.0)};
    const amrex::Real substep_dt = dt / static_cast<amrex::Real>(n_substeps);
    const amrex::Real coef = substep_dt / dz;

    for (int nsub = 0; nsub < n_substeps; ++nsub) {
        std::array<amrex::Real, 3> face_fluxes{};
        for (int face_k = 0; face_k < 3; ++face_k) {
            const int donor_k = kessler_face_donor_k(face_k, 1);
            const KesslerFaceState face_state = reference_column_face_state(result.states, face_k);
            const amrex::Real terminal_velocity = reference_terminal_velocity(face_state.rho, face_state.qp);
            const amrex::Real donor_rho = result.states[donor_k].rho;
            const amrex::Real donor_qp = std::max(amrex::Real(0.0), result.states[donor_k].qp);
            // Mirror the production donor-cap limiter, which is separate from the
            // face-centered flux state.
            const amrex::Real max_flux = donor_rho * donor_qp / coef;
            face_fluxes[face_k] = amrex::min(
                reference_precip_flux(face_state.rho, terminal_velocity, face_state.qp), max_flux);
        }

        result.rain_accum += kessler_rain_accumulation_increment(face_fluxes[0] * substep_dt);
        for (int k = 0; k < 2; ++k) {
            amrex::Real dq_sed = reference_sedimentation_tendency(
                face_fluxes[k + 1], face_fluxes[k], result.states[k].rho, amrex::Real(1.0), coef);
            if (kessler_is_small_sedimentation_value(dq_sed)) {
                dq_sed = amrex::Real(0.0);
            }
            result.states[k].qp += dq_sed;
            result.states[k].qp = std::max(amrex::Real(0.0), result.states[k].qp);
        }
    }

    return result;
}

inline SedimentationColumnRegressionReference make_sedimentation_cfl_regression_reference (
    const std::array<PrimitiveState, 2>& initial_states,
    const amrex::Real dt,
    const amrex::Real dz)
{
    amrex::Real max_terminal_velocity = amrex::Real(0.0);
    amrex::Real max_flux_like_value = amrex::Real(0.0);
    for (int face_k = 0; face_k < 3; ++face_k) {
        const KesslerFaceState face_state = reference_column_face_state(initial_states, face_k);
        const amrex::Real terminal_velocity = reference_terminal_velocity(face_state.rho, face_state.qp);
        const amrex::Real flux_like_value = reference_precip_flux(face_state.rho, terminal_velocity, face_state.qp);
        max_terminal_velocity = std::max(max_terminal_velocity, terminal_velocity);
        max_flux_like_value = std::max(max_flux_like_value, flux_like_value);
    }

    const int velocity_substeps = reference_velocity_cfl_substeps(max_terminal_velocity, dt, dz);
    const int flux_like_substeps = reference_substeps_from_reduced_value(max_flux_like_value, dt, dz);

    return {
        advance_reference_sedimentation_column(initial_states, dt, dz, velocity_substeps),
        advance_reference_sedimentation_column(initial_states, dt, dz, flux_like_substeps),
        velocity_substeps,
        flux_like_substeps
    };
}

} // namespace

// Motivation: Local warm-rain source terms exchange water among qv, qc, and
// qp only. This closure-independent property must hold across representative
// condensation, cloud-evaporation, rain-evaporation, autoconversion, and mixed
// cases.
TEST(KesslerPhysicalProperties, PhysicalProperties_LocalSourcesConserveTotalWater)
{
    struct LocalSourceCase {
        amrex::Real qv;
        amrex::Real qc;
        amrex::Real qp;
        amrex::Real rho;
        amrex::Real pressure_mbar;
        amrex::Real qsat;
        amrex::Real dtqsat;
        amrex::Real dt;
        bool do_cond;
    };

    const std::array<LocalSourceCase, 6> cases = {{
        {amrex::Real(1.2e-2), amrex::Real(4.0e-4), amrex::Real(0.0), amrex::Real(1.1), amrex::Real(900.0), amrex::Real(1.0e-2), amrex::Real(0.02), amrex::Real(1.0), true},
        {amrex::Real(8.5e-3), amrex::Real(2.0e-3), amrex::Real(0.0), amrex::Real(1.0), amrex::Real(900.0), amrex::Real(1.0e-2), amrex::Real(0.02), amrex::Real(1.0), true},
        {amrex::Real(9.0e-3), amrex::Real(5.0e-4), amrex::Real(1.0e-3), amrex::Real(1.1), amrex::Real(900.0), amrex::Real(1.0e-2), amrex::Real(0.02), amrex::Real(10.0), true},
        {amrex::Real(1.0e-2), qcw0 + amrex::Real(5.0e-4), amrex::Real(0.0), amrex::Real(1.0), amrex::Real(900.0), amrex::Real(1.0e-2), amrex::Real(0.02), amrex::Real(1.0), true},
        {amrex::Real(1.0e-2), amrex::Real(8.0e-4), amrex::Real(1.5e-3), amrex::Real(1.0), amrex::Real(900.0), amrex::Real(1.0e-2), amrex::Real(0.02), amrex::Real(1.0), true},
        {amrex::Real(9.3e-3), amrex::Real(1.5e-3), amrex::Real(1.2e-3), amrex::Real(1.1), amrex::Real(900.0), amrex::Real(1.0e-2), amrex::Real(0.02), amrex::Real(5.0), true}
    }};

    for (const LocalSourceCase& test_case : cases) {
        SCOPED_TRACE("qv=" + std::to_string(static_cast<double>(test_case.qv)) +
                     " qc=" + std::to_string(static_cast<double>(test_case.qc)) +
                     " qp=" + std::to_string(static_cast<double>(test_case.qp)));
        const KesslerSourceTerms source_terms = kessler_warm_rain_sources(
            test_case.qv, test_case.qc, test_case.qp, test_case.rho, test_case.pressure_mbar,
            test_case.qsat, test_case.dtqsat, test_case.dt, test_case.do_cond,
            kSatAdjLatentOverCp);
        amrex::Real qv = test_case.qv;
        amrex::Real qc = test_case.qc;
        amrex::Real qp = test_case.qp;
        const amrex::Real total_before = qv + qc + qp;
        apply_local_sources(qv, qc, qp, source_terms);
        EXPECT_NEAR(qv + qc + qp, total_before, formula_abs_tol(total_before));
    }
}

// Motivation: The local Kessler caps should keep qv, qc, and qp nonnegative
// when the inputs are valid nonnegative mass fractions. This checks a physical
// sanity property independently of the exact closure coefficients.
TEST(KesslerPhysicalProperties, PhysicalProperties_LocalSourcesDoNotCreateNegativeSpeciesWhenCapsSuffice)
{
    const std::array<KernelCase, 4> cases = {make_kernel_cases()[0], make_kernel_cases()[1],
                                             make_kernel_cases()[2], make_kernel_cases()[3]};

    for (const KernelCase& test_case : cases) {
        SCOPED_TRACE(case_label(test_case));
        const KesslerSourceTerms source_terms = kessler_warm_rain_sources(
            test_case.qv, test_case.qc, test_case.qp, test_case.rho, test_case.pressure_mbar,
            test_case.qsat, test_case.dtqsat, test_case.dt, test_case.do_cond,
            kSatAdjLatentOverCp);
        amrex::Real qv = test_case.qv;
        amrex::Real qc = test_case.qc;
        amrex::Real qp = test_case.qp;
        apply_local_sources(qv, qc, qp, source_terms);
        EXPECT_GE(qv, -exact_zero_or_near_zero_tol());
        EXPECT_GE(qc, -exact_zero_or_near_zero_tol());
        EXPECT_GE(qp, -exact_zero_or_near_zero_tol());
    }
}

// Motivation: Availability caps are independent physical constraints. This
// protects the cloud-evaporation, cloud-to-rain, and rain-evaporation caps with
// representative inputs that exercise each branch.
TEST(KesslerPhysicalProperties, PhysicalProperties_WarmRainSourcesRespectAvailabilityCaps)
{
    const KesslerSourceTerms cloud_evap = kessler_warm_rain_sources(
        amrex::Real(8.0e-3), amrex::Real(1.0e-4), amrex::Real(0.0), amrex::Real(1.0),
        amrex::Real(900.0), amrex::Real(1.0e-2), amrex::Real(0.01), amrex::Real(1.0), true,
        kSatAdjLatentOverCp);
    const KesslerSourceTerms cloud_to_rain = kessler_warm_rain_sources(
        amrex::Real(1.0e-2), amrex::Real(2.0e-4), amrex::Real(1.0), amrex::Real(1.0),
        amrex::Real(900.0), amrex::Real(1.0e-2), amrex::Real(0.01), amrex::Real(10.0), true,
        kSatAdjLatentOverCp);
    const KesslerSourceTerms rain_evap = kessler_warm_rain_sources(
        amrex::Real(1.0e-3), amrex::Real(2.0e-4), amrex::Real(1.0e-4), amrex::Real(1.2),
        amrex::Real(900.0), amrex::Real(1.0e-2), amrex::Real(0.02), amrex::Real(200.0), true,
        kSatAdjLatentOverCp);

    EXPECT_LE(cloud_evap.dq_cloud_to_vapor, amrex::Real(1.0e-4) + formula_abs_tol(amrex::Real(1.0e-4)));
    EXPECT_LE(cloud_to_rain.dq_cloud_to_rain, amrex::Real(2.0e-4) + formula_abs_tol(amrex::Real(2.0e-4)));
    EXPECT_LE(rain_evap.dq_rain_to_vapor, amrex::Real(1.0e-4) + formula_abs_tol(amrex::Real(1.0e-4)));
}

// Motivation: For valid rho > 0 and qp >= 0, terminal velocity and precip flux
// should be nonnegative. This is closure-independent physical sanity coverage.
TEST(KesslerPhysicalProperties, PhysicalProperties_TerminalVelocityAndFluxAreNonnegativeForValidInputs)
{
    const std::array<amrex::Real, 3> rho_values = {amrex::Real(0.9), amrex::Real(1.16), amrex::Real(1.4)};
    const std::array<amrex::Real, 4> qp_values = {
        amrex::Real(0.0), amrex::Real(1.0e-6), amrex::Real(1.0e-3), amrex::Real(1.0e-2)};

    for (const amrex::Real rho : rho_values) {
        for (const amrex::Real qp : qp_values) {
            SCOPED_TRACE("rho=" + std::to_string(static_cast<double>(rho)) +
                         " qp=" + std::to_string(static_cast<double>(qp)));
            const amrex::Real velocity = kessler_terminal_velocity(rho, qp);
            const amrex::Real flux = kessler_precip_flux(rho, velocity, qp);
            EXPECT_GE(velocity, -exact_zero_or_near_zero_tol());
            EXPECT_GE(flux, -exact_zero_or_near_zero_tol());
        }
    }
}

// Motivation: Sedimentation tendency should follow the sign of the flux
// divergence with the current Kessler convention, and vanish for zero
// divergence. This is a physical-property sign test, not a formula copy test.
TEST(KesslerPhysicalProperties, PhysicalProperties_SedimentationTendencyHasFluxDivergenceSign)
{
    const amrex::Real positive_tendency = kessler_sedimentation_tendency(
        amrex::Real(5.0e-3), amrex::Real(1.0e-3), amrex::Real(1.0), amrex::Real(1.0), amrex::Real(0.5));
    const amrex::Real zero_tendency = kessler_sedimentation_tendency(
        amrex::Real(2.0e-3), amrex::Real(2.0e-3), amrex::Real(1.0), amrex::Real(1.0), amrex::Real(0.5));
    const amrex::Real negative_tendency = kessler_sedimentation_tendency(
        amrex::Real(1.0e-3), amrex::Real(5.0e-3), amrex::Real(1.0), amrex::Real(1.0), amrex::Real(0.5));

    EXPECT_GT(positive_tendency, amrex::Real(0.0));
    EXPECT_NEAR(zero_tendency, amrex::Real(0.0), exact_zero_or_near_zero_tol());
    EXPECT_LT(negative_tendency, amrex::Real(0.0));
}

// Motivation: Kessler_NoRain should not change qp or rain accumulation through
// the public Init -> Copy_State_to_Micro -> Advance -> Copy_Micro_to_State
// path, even if the conserved state carries rain water.
TEST(KesslerPhysicalProperties, PhysicalProperties_KesslerNoRainDoesNotAdvanceRainWaterOrAccumulation)
{
    const amrex::Geometry geom = make_geometry(1, 1, 4);
    amrex::BoxArray ba(geom.Domain());
    amrex::DistributionMapping dm(ba);
    amrex::MultiFab cons(ba, dm, RhoQ3_comp + 1, 1);
    amrex::MultiFab cons_before(ba, dm, RhoQ3_comp + 1, 1);
    amrex::MultiFab err(ba, dm, NumRainStateErrComps, 0);
    cons.setVal(amrex::Real(0.0));
    cons_before.setVal(amrex::Real(0.0));
    err.setVal(amrex::Real(0.0));
    fill_conserved_column_state_portable(cons);
    copy_multifab(cons, cons_before);

    std::unique_ptr<amrex::MultiFab> z_phys_nd;
    std::unique_ptr<amrex::MultiFab> detJ_cc;
    Kessler kessler;
    SolverChoice sc = make_solver_choice(MoistureType::Kessler_NoRain, false);

    initialize_kessler(kessler, sc, geom, cons, z_phys_nd, detJ_cc);
    run_and_sync([&] { kessler.Copy_State_to_Micro(cons); });
    amrex::MultiFab rain_before(ba, dm, 1, 1);
    copy_multifab(*kessler.Qmoist_Ptr(0), rain_before);
    run_and_sync([&] {
        kessler.Advance(kDefaultDt, sc);
        kessler.Copy_Micro_to_State(cons);
    });

    compute_rain_state_difference(cons, cons_before, *kessler.Qmoist_Ptr(0), rain_before, err);

    EXPECT_LE(err.max(RainStateErrQp), formula_abs_tol(cons_before.max(RhoQ3_comp)));
    EXPECT_LE(err.max(RainStateErrRainAccum), exact_zero_or_near_zero_tol());
}

// Motivation: The scalar substep helper test proves the terminal-velocity CFL
// formula, but it does not prove `AdvanceKessler` passes terminal velocity into
// that helper. This public-flow regression uses a column where velocity-based
// and flux-like substep counts differ, then compares the production result to
// an independent velocity-subcycled reference. It intentionally avoids the
// shared-face threshold branch and does not assert the full column water budget.
TEST(KesslerPhysicalProperties, KesslerPublicFlow_SedimentationSubstepsUseVelocityCFL)
{
    const amrex::Geometry geom = make_geometry(1, 1, 2);
    amrex::BoxArray ba(geom.Domain());
    amrex::DistributionMapping dm(ba);
    amrex::MultiFab cons(ba, dm, RhoQ3_comp + 1, 1);
    amrex::MultiFab velocity_cons(ba, dm, RhoQ3_comp + 1, 1);
    amrex::MultiFab flux_like_cons(ba, dm, RhoQ3_comp + 1, 1);
    amrex::MultiFab velocity_rain(ba, dm, 1, 1);
    amrex::MultiFab flux_like_rain(ba, dm, 1, 1);
    amrex::MultiFab velocity_err(ba, dm, NumRainStateErrComps, 0);
    amrex::MultiFab flux_like_err(ba, dm, NumRainStateErrComps, 0);
    cons.setVal(amrex::Real(0.0));
    velocity_cons.setVal(amrex::Real(0.0));
    flux_like_cons.setVal(amrex::Real(0.0));
    velocity_rain.setVal(amrex::Real(0.0));
    flux_like_rain.setVal(amrex::Real(0.0));
    velocity_err.setVal(amrex::Real(0.0));
    flux_like_err.setVal(amrex::Real(0.0));

    const std::array<PrimitiveState, 2> initial_states = make_velocity_cfl_sensitive_column_states();
    fill_velocity_cfl_sensitive_column_state_portable(cons, initial_states);
    const SedimentationColumnRegressionReference reference =
        make_sedimentation_cfl_regression_reference(initial_states, kDefaultDt, geom.CellSize(2));

    EXPECT_NE(reference.velocity_substeps, reference.flux_like_substeps);

    fill_velocity_cfl_sensitive_column_state_portable(velocity_cons, reference.velocity_reference.states);
    fill_velocity_cfl_sensitive_column_state_portable(flux_like_cons, reference.flux_like_reference.states);
    fill_reference_rain_accum_portable(velocity_rain, reference.velocity_reference.rain_accum);
    fill_reference_rain_accum_portable(flux_like_rain, reference.flux_like_reference.rain_accum);

    std::unique_ptr<amrex::MultiFab> z_phys_nd;
    std::unique_ptr<amrex::MultiFab> detJ_cc;
    Kessler kessler;
    SolverChoice sc = make_solver_choice(MoistureType::Kessler, true);
    run_kessler_public_flow(kessler, sc, geom, cons, z_phys_nd, detJ_cc);

    compute_rain_state_difference(cons, velocity_cons, *kessler.Qmoist_Ptr(0), velocity_rain, velocity_err);
    compute_rain_state_difference(cons, flux_like_cons, *kessler.Qmoist_Ptr(0), flux_like_rain, flux_like_err);

    const amrex::Real qp_scale = std::max(reference.velocity_reference.states[0].rho * reference.velocity_reference.states[0].qp,
                                          reference.velocity_reference.states[1].rho * reference.velocity_reference.states[1].qp);
    const amrex::Real qp_tol = sedimentation_cfl_reference_tol(reference.velocity_substeps, qp_scale);
    const amrex::Real rain_tol = sedimentation_cfl_reference_tol(reference.velocity_substeps,
                                                                 reference.velocity_reference.rain_accum);

    EXPECT_LE(velocity_err.max(RainStateErrQp), qp_tol);
    EXPECT_LE(velocity_err.max(RainStateErrRainAccum), rain_tol);
    EXPECT_GT(std::max(flux_like_err.max(RainStateErrQp), flux_like_err.max(RainStateErrRainAccum)),
              std::max(qp_tol, rain_tol));
}

// Motivation: Expected behavior:
//   In the no-sedimentation public-flow case, rho, rho*(qv+qc+qp), and the
//   latent-energy proxy rho*[T + (L_v/cp) qv] should be conserved.
// Observed current behavior:
//   The saturation solve and theta update should use the same latent factor.
// Minimal reproducer:
//   A 4x3x2 deterministic fixture with qp == 0 in every cell.
TEST(KesslerPhysicalProperties, KesslerPublicFlow_LocalSourcesConserveTotalWaterAndLatentEnergyProxy)
{
    const amrex::Geometry geom = make_geometry(4, 3, 2);
    amrex::BoxArray ba(geom.Domain());
    amrex::DistributionMapping dm(ba);
    amrex::MultiFab cons(ba, dm, RhoQ3_comp + 1, 1);
    amrex::MultiFab err(ba, dm, NumConservationErrComps, 0);
    cons.setVal(amrex::Real(0.0));
    err.setVal(amrex::Real(0.0));
    fill_local_source_only_state_portable(cons);
    amrex::MultiFab cons_before(ba, dm, RhoQ3_comp + 1, 1);
    copy_multifab(cons, cons_before);

    std::unique_ptr<amrex::MultiFab> z_phys_nd;
    std::unique_ptr<amrex::MultiFab> detJ_cc;
    Kessler kessler;
    SolverChoice sc = make_solver_choice(MoistureType::Kessler, false);
    run_kessler_public_flow(kessler, sc, geom, cons, z_phys_nd, detJ_cc);
    compute_kessler_conservation_errors(cons_before, cons, err);

    EXPECT_LE(err.max(ConservationErrRho), amrex::Real(1.0));
    EXPECT_LE(err.max(ConservationErrTotalWater), amrex::Real(1.0));
    EXPECT_LE(err.max(ConservationErrLatentProxy), amrex::Real(1.0));
    EXPECT_NEAR(sum_multifab_scalar(*kessler.Qmoist_Ptr(0)), amrex::Real(0.0), exact_zero_or_near_zero_tol());
}

// Motivation: Expected behavior:
//   In a flat column with zero top precipitation flux, total column water plus
//   surface rain accumulation should be conserved.
TEST(KesslerPhysicalProperties, KesslerPublicFlow_ColumnWaterBudgetIncludesSurfaceRain)
{
    const amrex::Geometry geom = make_geometry(1, 1, 4);
    amrex::BoxArray ba(geom.Domain());
    amrex::DistributionMapping dm(ba);
    amrex::MultiFab cons(ba, dm, RhoQ3_comp + 1, 1);
    cons.setVal(amrex::Real(0.0));
    fill_conserved_column_state_portable(cons);
    amrex::MultiFab cons_before(ba, dm, RhoQ3_comp + 1, 1);
    copy_multifab(cons, cons_before);

    std::unique_ptr<amrex::MultiFab> z_phys_nd;
    std::unique_ptr<amrex::MultiFab> detJ_cc;
    Kessler kessler;
    SolverChoice sc = make_solver_choice(MoistureType::Kessler, false);
    run_kessler_public_flow(kessler, sc, geom, cons, z_phys_nd, detJ_cc);

    const ColumnBudget before = compute_column_budget(geom, cons_before, *kessler.Qmoist_Ptr(0));
    const ColumnBudget after = compute_column_budget(geom, cons, *kessler.Qmoist_Ptr(0));
    const amrex::Real lhs = before.total_water_sum;
    const amrex::Real rhs = after.total_water_sum + after.rain_accum_sum;

    EXPECT_NEAR(lhs, rhs, property_accumulation_tol(4, lhs));
}

// Rain starts only in the upper cell. With a closed top and two substeps,
// only rain transferred on the first substep can reach the surface.
TEST(KesslerPhysicalProperties, KesslerPublicFlow_StretchedLayerRainMassReachesSurface)
{
    using namespace amrex;
    const Box domain(IntVect(0,0,0), IntVect(0,0,1));
    const RealBox extent({0., 0., 0.}, {1., 1., 840.});
    const Array<int, AMREX_SPACEDIM> periodic{0, 0, 0};
    const Geometry geom(domain, extent, CoordSys::cartesian, periodic);
    const BoxArray ba(domain);
    const DistributionMapping dm(ba);
    const Box lower = makeSlab(domain, 2, 0);
    const Box upper = makeSlab(domain, 2, 1);

    struct Column { Real lower_dz; bool force_cap; };
    const Column columns[] = {{420, false}, {140, false}, {700, false}, {700, true}};
    for (const auto& column : columns) {
        const Real lower_dz = column.lower_dz;
        const Real upper_dz = Real(840) - lower_dz;
        SCOPED_TRACE(::testing::Message() << "lower dz=" << lower_dz << " cap=" << column.force_cap);
        auto z = std::make_unique<MultiFab>(convert(ba, IntVect(1,1,1)), dm, 1, 1);
        auto detJ = std::make_unique<MultiFab>(ba, dm, 1, 0);
        fill_two_layer_heights(*z, lower_dz, upper_dz);
        make_J(geom, *z, *detJ);
        const Real dzmin = get_dzmin_terrain(*z);
        EXPECT_EQ(dzmin, std::min(lower_dz, upper_dz));
        ERF_EXPECT_NEAR(detJ->max(lower, 0) * geom.CellSize(2), lower_dz, formula_abs_tol(lower_dz));
        ERF_EXPECT_NEAR(detJ->max(upper, 0) * geom.CellSize(2), upper_dz, formula_abs_tol(upper_dz));

        // Disable condensation below. Supersaturation prevents evaporation
        // and zero cloud prevents conversion. The last case uses a synthetic
        // density jump to force the donor cap.
        const auto bottom = make_primitive_state(288, 900, Real(0.014), 0, 0);
        const auto top = column.force_cap
            ? make_primitive_state(230, 80, Real(0.003), 0, Real(0.001))
            : make_primitive_state(288, 900, Real(0.014), 0, Real(0.001));
        MultiFab cons(ba, dm, RhoQ3_comp + 1, 1);
        cons.setVal(0);
        fill_velocity_cfl_sensitive_column_state_portable(cons, {bottom, top});

        // The initial speed maximum includes the extrapolated top state.
        // CFL = 0.8 requires two substeps. Using 420 m instead of 140 m
        // for the stretched cases would give just one and no surface rain.
        const Real dt = Real(0.8) * dzmin / reference_terminal_velocity(top.rho, top.qp);
        SolverChoice sc = make_solver_choice(MoistureType::Kessler, true);
        Kessler kessler;
        kessler.Define(sc);
        kessler.Set_dzmin(dzmin);
        ParmParse pp("erf");
        const std::string key = "kessler_closed_rain_top";
        std::string previous;
        const bool restore = pp.query(key, previous);
        pp.remove(key);
        pp.add(key, 1);
        kessler.Init(cons, ba, geom, dt, z, detJ);
        pp.remove(key);
        if (restore) { pp.add(key, previous); }
        kessler.Copy_State_to_Micro(cons);
        kessler.Advance(dt, sc);
        kessler.Copy_Micro_to_State(cons);
        kessler_test::sync();

        // Independent mass balance in kg/m^2 using physical depths directly.
        const Real initial = top.rho * top.qp * upper_dz;
        const Real face_rho = myhalf * (top.rho + bottom.rho);
        const auto transfer = [=](Real rho, Real qp) {
            return myhalf * dt * rho * qp * reference_terminal_velocity(rho, qp);
        };
        const Real requested = transfer(face_rho, top.qp);
        EXPECT_EQ(requested > initial, column.force_cap);
        // For the 140 m donor at equal density the first transfer is 40%.
        // Using dzmin * detJ in the cap alone would limit it to one third.
        const Real first = std::min(initial, requested);
        const Real second = transfer(face_rho, (initial - first) / (top.rho * upper_dz));
        const Real fallout = transfer(bottom.rho, first / (bottom.rho * lower_dz));

        const auto rain = kessler.Get_Surface_Precip_Accumulation_Ptrs(0).rain;
        ASSERT_NE(rain.accum, nullptr);
        const Real surface = rain.accum->max(lower, 0) * rain.native_to_kg_m2;
        const Real received = cons.max(lower, RhoQ3_comp) * lower_dz;
        const Real remaining = cons.max(upper, RhoQ3_comp) * upper_dz;
        // Allow for two velocity evaluations, density conversions and roundoff
        // in the flux differences. Scale the small surface signal separately.
        const Real rel_tol = Real(128) * std::numeric_limits<Real>::epsilon();
        EXPECT_GE(cons.min(RhoQ3_comp), Real(0));
        EXPECT_EQ(rain.accum->max(upper, 0), Real(0));
        ERF_EXPECT_NEAR(surface, fallout, rel_tol * fallout);
        ERF_EXPECT_NEAR(remaining, initial - first - second, rel_tol * initial);
        ERF_EXPECT_NEAR(received, first + second - fallout, rel_tol * initial);
        ERF_EXPECT_NEAR(remaining + received + surface, initial, rel_tol * initial);
    }
}

// Motivation: With detJ weighting present, initial sum detJ*rho*(qv+qc+qp)*dz
// should equal final detJ-weighted column water plus surface rain.
TEST(KesslerPhysicalProperties, KesslerPublicFlow_DetJWeightedColumnWaterBudgetIncludesSurfaceRain)
{
    const amrex::Geometry geom = make_geometry(1, 1, 4);
    amrex::BoxArray ba(geom.Domain());
    amrex::DistributionMapping dm(ba);
    amrex::MultiFab cons(ba, dm, RhoQ3_comp + 1, 1);
    cons.setVal(amrex::Real(0.0));
    fill_conserved_column_state_portable(cons);
    amrex::MultiFab cons_before(ba, dm, RhoQ3_comp + 1, 1);
    copy_multifab(cons, cons_before);

    std::unique_ptr<amrex::MultiFab> z_phys_nd;
    std::unique_ptr<amrex::MultiFab> detJ_cc = std::make_unique<amrex::MultiFab>(ba, dm, 1, 1);
    detJ_cc->setVal(amrex::Real(1.0));
    fill_detj_portable(*detJ_cc);

    Kessler kessler;
    SolverChoice sc = make_solver_choice(MoistureType::Kessler, false);
    run_kessler_public_flow(kessler, sc, geom, cons, z_phys_nd, detJ_cc);

    const ColumnBudget before = compute_column_budget(geom, cons_before, *kessler.Qmoist_Ptr(0), detJ_cc.get());
    const ColumnBudget after = compute_column_budget(geom, cons, *kessler.Qmoist_Ptr(0), detJ_cc.get());

    EXPECT_NEAR(before.total_water_sum,
                after.total_water_sum + after.rain_accum_sum,
                property_accumulation_tol(4, before.total_water_sum));
}

// Motivation: Compressed cells with detJ < 1 tighten the donor-cell rho * qp *
// detJ capacity that can leave through a sedimentation face in one substep.
// The detJ-weighted column water budget should still balance against surface
// rain.
TEST(KesslerPhysicalProperties, KesslerPublicFlow_DetJWeightedColumnWaterBudgetIncludesSurfaceRainWithCompressedCells)
{
    const amrex::Geometry geom = make_geometry(1, 1, 4);
    amrex::BoxArray ba(geom.Domain());
    amrex::DistributionMapping dm(ba);
    amrex::MultiFab cons(ba, dm, RhoQ3_comp + 1, 1);
    cons.setVal(amrex::Real(0.0));
    fill_conserved_column_state_portable(cons);
    amrex::MultiFab cons_before(ba, dm, RhoQ3_comp + 1, 1);
    copy_multifab(cons, cons_before);

    std::unique_ptr<amrex::MultiFab> z_phys_nd;
    std::unique_ptr<amrex::MultiFab> detJ_cc = std::make_unique<amrex::MultiFab>(ba, dm, 1, 1);
    detJ_cc->setVal(amrex::Real(1.0));
    fill_compressed_detj_portable(*detJ_cc);

    Kessler kessler;
    SolverChoice sc = make_solver_choice(MoistureType::Kessler, false);
    run_kessler_public_flow(kessler, sc, geom, cons, z_phys_nd, detJ_cc);

    const ColumnBudget before = compute_column_budget(geom, cons_before, *kessler.Qmoist_Ptr(0), detJ_cc.get());
    const ColumnBudget after = compute_column_budget(geom, cons, *kessler.Qmoist_Ptr(0), detJ_cc.get());

    EXPECT_NEAR(before.total_water_sum,
                after.total_water_sum + after.rain_accum_sum,
                property_accumulation_tol(4, before.total_water_sum));
}

// Motivation: Kessler_NoRain through the public flow should leave rain water
// and rain accumulation untouched. This protects the distinction between the
// NoRain path and the full-rain path.
TEST(KesslerPhysicalProperties, KesslerNoRain_PublicFlowDoesNotModifyRainWaterOrRainAccum)
{
    const amrex::Geometry geom = make_geometry(1, 1, 4);
    amrex::BoxArray ba(geom.Domain());
    amrex::DistributionMapping dm(ba);
    amrex::MultiFab cons(ba, dm, RhoQ3_comp + 1, 1);
    amrex::MultiFab cons_before(ba, dm, RhoQ3_comp + 1, 1);
    amrex::MultiFab err(ba, dm, NumRainStateErrComps, 0);
    cons.setVal(amrex::Real(0.0));
    cons_before.setVal(amrex::Real(0.0));
    err.setVal(amrex::Real(0.0));
    fill_conserved_column_state_portable(cons);
    copy_multifab(cons, cons_before);

    std::unique_ptr<amrex::MultiFab> z_phys_nd;
    std::unique_ptr<amrex::MultiFab> detJ_cc;
    Kessler kessler;
    SolverChoice sc = make_solver_choice(MoistureType::Kessler_NoRain, true);

    initialize_kessler(kessler, sc, geom, cons, z_phys_nd, detJ_cc);
    run_and_sync([&] { kessler.Copy_State_to_Micro(cons); });
    amrex::MultiFab rain_before(ba, dm, 1, 1);
    copy_multifab(*kessler.Qmoist_Ptr(0), rain_before);
    run_and_sync([&] {
        kessler.Advance(kDefaultDt, sc);
        kessler.Copy_Micro_to_State(cons);
    });
    compute_rain_state_difference(cons, cons_before, *kessler.Qmoist_Ptr(0), rain_before, err);

    EXPECT_LE(err.max(RainStateErrQp), formula_abs_tol(cons_before.max(RhoQ3_comp)));
    EXPECT_LE(err.max(RainStateErrRainAccum), exact_zero_or_near_zero_tol());
}

// Motivation: Full Kessler with SHOC condensation disabled still advances
// warm-rain source terms and sedimentation. This protects the distinction
// between `Kessler && !do_cond` and the NoRain early-return path.
TEST(KesslerPhysicalProperties, KesslerFullRain_DoCondFalseStillRunsRainPath)
{
    const amrex::Geometry geom = make_geometry(1, 1, 4);
    amrex::BoxArray ba(geom.Domain());
    amrex::DistributionMapping dm(ba);
    amrex::MultiFab cons(ba, dm, RhoQ3_comp + 1, 1);
    cons.setVal(amrex::Real(0.0));
    fill_do_cond_false_rain_path_state_portable(cons);
    amrex::MultiFab cons_before(ba, dm, RhoQ3_comp + 1, 1);
    copy_multifab(cons, cons_before);

    std::unique_ptr<amrex::MultiFab> z_phys_nd;
    std::unique_ptr<amrex::MultiFab> detJ_cc;
    Kessler kessler;
    SolverChoice sc = make_solver_choice(MoistureType::Kessler, true);
    run_kessler_public_flow(kessler, sc, geom, cons, z_phys_nd, detJ_cc);

    const amrex::Real qv_before = cons_before.max(RhoQ1_comp);
    const amrex::Real qv_after = cons.max(RhoQ1_comp);
    const amrex::Real qc_before = cons_before.max(RhoQ2_comp);
    const amrex::Real qc_after = cons.max(RhoQ2_comp);
    const amrex::Real rain_accum_after = kessler.Qmoist_Ptr(0)->max(0);

    EXPECT_NEAR(qv_after, qv_before, property_accumulation_tol(4, qv_before));
    EXPECT_LT(qc_after, qc_before);
    EXPECT_GT(rain_accum_after, amrex::Real(0.0));
}
