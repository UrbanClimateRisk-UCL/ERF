#include <cmath>
#include <vector>

#include <gtest/gtest.h>

#include <AMReX_Geometry.H>
#include <AMReX_GpuMemory.H>
#include <AMReX_MultiFab.H>

#include "ERF_Constants.H"
#include "ERF_EOS.H"
#include "ERF_Utils.H"

namespace
{

struct RebalanceColumnMetrics
{
    bool all_finite_positive{true};
    amrex::Real max_abs_temp_err_k{0.0};
    amrex::Real max_abs_theta_err_k{0.0};
    amrex::Real max_abs_hse_resid_pa{0.0};
};

RebalanceColumnMetrics run_column_rebalance_case (bool maintain_Th, bool use_sfc)
{
    using namespace amrex;

    constexpr int nz = 40;
    const Box domain(IntVect(0, 0, 0), IntVect(1, 1, nz - 1));
    const RealBox real_box({0.0, 0.0, 0.0}, {1000.0, 1000.0, 16000.0});
    const Array<int, AMREX_SPACEDIM> is_periodic{0, 0, 0};
    const Geometry geom(domain, real_box, CoordSys::cartesian, is_periodic);

    const BoxArray ba(domain);
    const DistributionMapping dm(ba);
    const BoxArray nd_ba = amrex::convert(ba, IntVect(1, 1, 1));

    MultiFab rho(ba, dm, 1, 0);
    MultiFab theta(ba, dm, 1, 0);
    MultiFab qv(ba, dm, 1, 0);
    MultiFab qt(ba, dm, 1, 0);
    MultiFab z_phys(nd_ba, dm, 1, 0);

    // Build a realistic stratified moist column with stretched vertical spacing
    // (dz increasing from ~100 m near surface to ~700 m aloft) and a small
    // deliberate pressure perturbation (~0.2%) so Newton iterations are exercised.
    std::vector<Real> z_nd_col(nz + 1, Real(0.0));
    Real z_accum = Real(100.0); // non-zero terrain elevation
    z_nd_col[0] = z_accum;
    for (int k = 0; k < nz; ++k) {
        const Real dz_k = Real(100.0) + Real(15.0) * static_cast<Real>(k);
        z_accum += dz_k;
        z_nd_col[k + 1] = z_accum;
    }

    std::vector<Real> t_orig(nz), th_orig(nz), qv_col(nz), z_cc(nz);
    Real p_curr = Real(100000.0);
    for (int k = 0; k < nz; ++k) {
        z_cc[k] = Real(0.5) * (z_nd_col[k] + z_nd_col[k + 1]);
        const Real z_agl = z_cc[k] - z_nd_col[0];
        t_orig[k] = amrex::max(Real(215.0), Real(295.0) - Real(0.0065) * z_agl);
        qv_col[k] = Real(0.012) * std::exp(-z_agl / Real(2500.0));
        if (k > 0) {
            const Real dz = z_cc[k] - z_cc[k - 1];
            const Real t_mid = Real(0.5) * (t_orig[k] + t_orig[k - 1]);
            p_curr *= std::exp(-CONST_GRAV * dz / (R_d * t_mid));
        }
        // Apply a small 0.2% non-hydrostatic offset so rebalance has work to do.
        const Real p_init = p_curr * (Real(1.0) + Real(0.002) * std::sin(Real(0.2) * k));
        th_orig[k] = getThgivenTandP(t_orig[k], p_init, RdoCp);
    }

    for (MFIter mfi(z_phys); mfi.isValid(); ++mfi) {
        const Box bx = mfi.validbox();
        FArrayBox z_host(bx, 1, The_Pinned_Arena());
        const auto z_h = z_host.array();
        LoopOnCpu(bx, [&](int i, int j, int k) noexcept {
            z_h(i, j, k) = z_nd_col[k];
        });
        Gpu::htod_memcpy(z_phys[mfi].dataPtr(), z_host.dataPtr(), z_host.nBytes());
        Gpu::streamSynchronize();
    }

    for (MFIter mfi(rho); mfi.isValid(); ++mfi) {
        const Box bx = mfi.validbox();
        FArrayBox r_host(bx, 1, The_Pinned_Arena());
        FArrayBox th_host(bx, 1, The_Pinned_Arena());
        FArrayBox qv_host(bx, 1, The_Pinned_Arena());
        const auto r_h  = r_host.array();
        const auto th_h = th_host.array();
        const auto qv_h = qv_host.array();
        LoopOnCpu(bx, [&](int i, int j, int k) noexcept {
            const Real p_k = p_0 * std::pow(t_orig[k] / th_orig[k], Real(1.0) / RdoCp);
            r_h(i, j, k)  = getRhogivenTandPress(t_orig[k], p_k, qv_col[k]);
            th_h(i, j, k) = th_orig[k];
            qv_h(i, j, k) = qv_col[k];
        });
        Gpu::htod_memcpy(rho[mfi].dataPtr(), r_host.dataPtr(), r_host.nBytes());
        Gpu::htod_memcpy(theta[mfi].dataPtr(), th_host.dataPtr(), th_host.nBytes());
        Gpu::htod_memcpy(qv[mfi].dataPtr(), qv_host.dataPtr(), qv_host.nBytes());
        Gpu::htod_memcpy(qt[mfi].dataPtr(), qv_host.dataPtr(), qv_host.nBytes());
        Gpu::streamSynchronize();
    }

    rebalance_columns(rho, theta, qv, qt, &z_phys, geom, maintain_Th, use_sfc);
    Gpu::streamSynchronize();

    RebalanceColumnMetrics metrics{};
    for (MFIter mfi(rho); mfi.isValid(); ++mfi) {
        const Box bx = mfi.validbox();
        FArrayBox r_host(bx, 1, The_Pinned_Arena());
        FArrayBox th_host(bx, 1, The_Pinned_Arena());
        Gpu::dtoh_memcpy(r_host.dataPtr(), rho[mfi].dataPtr(), r_host.nBytes());
        Gpu::dtoh_memcpy(th_host.dataPtr(), theta[mfi].dataPtr(), th_host.nBytes());
        Gpu::streamSynchronize();
        const auto r_h  = r_host.const_array();
        const auto th_h = th_host.const_array();

        std::vector<Real> p_after(nz), r_after(nz);
        for (int k = 0; k < nz; ++k) {
            r_after[k] = r_h(0, 0, k);
            const Real th_k = th_h(0, 0, k);
            p_after[k] = getPgivenRTh(r_after[k] * th_k, qv_col[k]);
            const Real t_k = getTgivenPandTh(p_after[k], th_k, RdoCp);
            if (!(std::isfinite(r_after[k]) && r_after[k] > Real(0.0) &&
                  std::isfinite(th_k) && th_k > Real(0.0) &&
                  std::isfinite(p_after[k]) && p_after[k] > Real(0.0) &&
                  std::isfinite(t_k) && t_k > Real(0.0))) {
                metrics.all_finite_positive = false;
                continue;
            }
            metrics.max_abs_temp_err_k = amrex::max(metrics.max_abs_temp_err_k, std::abs(t_k - t_orig[k]));
            metrics.max_abs_theta_err_k = amrex::max(metrics.max_abs_theta_err_k, std::abs(th_k - th_orig[k]));
            if (k > 0) {
                const Real dz = z_cc[k] - z_cc[k - 1];
                const Real rtot_hi = r_after[k] * (Real(1.0) + qv_col[k]);
                const Real rtot_lo = r_after[k - 1] * (Real(1.0) + qv_col[k - 1]);
                const Real resid = (p_after[k] - p_after[k - 1])
                                 + Real(0.5) * (rtot_hi + rtot_lo) * CONST_GRAV * dz;
                if (!std::isfinite(resid)) {
                    metrics.all_finite_positive = false;
                } else {
                    metrics.max_abs_hse_resid_pa = amrex::max(metrics.max_abs_hse_resid_pa, std::abs(resid));
                }
            }
        }
    }
    return metrics;
}

} // namespace

// Motivation: rebalance_columns(..., maintain_Th=false) must preserve each
// level's original air temperature T(k) derived from cell k's own pressure,
// rather than inflating T(k) by (P_{k-1}/P_k)^(Rd/Cp) across all levels.
TEST(RebalanceColumns, PreservesTemperatureWhenMaintainThIsFalse)
{
#ifdef AMREX_USE_FLOAT
    constexpr amrex::Real temp_tol = amrex::Real(1.0e-2);
    constexpr amrex::Real hse_tol  = amrex::Real(5.0e-1);
#else
    constexpr amrex::Real temp_tol = amrex::Real(1.0e-6);
    constexpr amrex::Real hse_tol  = amrex::Real(1.0e-6);
#endif
    const auto m = run_column_rebalance_case(/*maintain_Th=*/false, /*use_sfc=*/false);
    EXPECT_TRUE(m.all_finite_positive);
    EXPECT_LT(m.max_abs_temp_err_k, temp_tol);
    EXPECT_LT(m.max_abs_hse_resid_pa, hse_tol);

    const auto m_sfc = run_column_rebalance_case(/*maintain_Th=*/false, /*use_sfc=*/true);
    EXPECT_TRUE(m_sfc.all_finite_positive);
    EXPECT_LT(m_sfc.max_abs_temp_err_k, temp_tol);
    EXPECT_LT(m_sfc.max_abs_hse_resid_pa, hse_tol);
}

TEST(RebalanceColumns, PreservesThetaWhenMaintainThIsTrue)
{
#ifdef AMREX_USE_FLOAT
    constexpr amrex::Real theta_tol = amrex::Real(1.0e-3);
    constexpr amrex::Real hse_tol   = amrex::Real(5.0e-1);
#else
    constexpr amrex::Real theta_tol = amrex::Real(1.0e-11);
    constexpr amrex::Real hse_tol   = amrex::Real(1.0e-6);
#endif
    const auto m = run_column_rebalance_case(/*maintain_Th=*/true, /*use_sfc=*/false);
    EXPECT_TRUE(m.all_finite_positive);
    EXPECT_LT(m.max_abs_theta_err_k, theta_tol);
    EXPECT_LT(m.max_abs_hse_resid_pa, hse_tol);
}
