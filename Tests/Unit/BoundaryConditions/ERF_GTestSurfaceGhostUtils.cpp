#include <cmath>
#include <gtest/gtest.h>

#include <AMReX_BoxArray.H>
#include <AMReX_DistributionMapping.H>
#include <AMReX_Geometry.H>
#include <AMReX_MultiFab.H>
#include <AMReX_iMultiFab.H>

#include <ERF_SurfaceGhostUtils.H>

using namespace amrex;

// Directly verify per-axis, periodicity-aware physical-boundary ghost clamping
// and coarse-to-fine coastal landmask interpolation on a fine grid touching a
// non-periodic physical south boundary (j=0) right across a coastal x-seam!
TEST(SurfaceGhostUtils, CoastalBoundaryTouchingCreationAndCornerGhosts)
{
    const IntVect ref_ratio(2, 2, 1);
    const Array<int, AMREX_SPACEDIM> non_periodic{0, 0, 0};
    const RealBox rb({0.0, 0.0, 0.0}, {12000.0, 12000.0, 1600.0});

    // Coarse 12x12x16 domain, fine 24x24x16 domain (2D slabs at k=0).
    const Box cdom(IntVect(0, 0, 0), IntVect(11, 11, 15));
    const Box fdom(IntVect(0, 0, 0), IntVect(23, 23, 15));
    Geometry cgeom(cdom, rb, 0, non_periodic);
    Geometry fgeom(fdom, rb, 0, non_periodic);

    const IntVect ngv(2, 2, 0);

    // Coarse coastal mask: i < 6 water (0), i >= 6 land (1), including ghosts.
    BoxArray cba(amrex::makeSlab(cdom, 2, 0));
    DistributionMapping cdm(cba);
    iMultiFab crse_lmask(cba, cdm, 1, ngv);
    MultiFab  crse_sst  (cba, cdm, 1, ngv);
    for (MFIter mfi(crse_lmask); mfi.isValid(); ++mfi) {
        const Box gbx = mfi.growntilebox();
        auto lm = crse_lmask.array(mfi);
        auto st = crse_sst.array(mfi);
        ParallelFor(gbx, [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept {
            const int ic = amrex::min(amrex::max(i, 0), 11);
            lm(i, j, k) = (ic < 6) ? 0 : 1;
            st(i, j, k) = (ic < 6) ? Real(288.0) : Real(291.0);
        });
    }
    crse_lmask.FillBoundary(cgeom.periodicity());
    crse_sst.FillBoundary(cgeom.periodicity());

    // Fine 2-box grid touching physical south boundary (j=0) and split right along
    // the coastline x-seam (box 0: i=4..11 water; box 1: i=12..19 land; both j=0..7)!
    BoxList fbl;
    fbl.push_back(Box(IntVect( 4, 0, 0), IntVect(11, 7, 0)));
    fbl.push_back(Box(IntVect(12, 0, 0), IntVect(19, 7, 0)));
    BoxArray fba(std::move(fbl));
    DistributionMapping fdm(fba);

    Vector<BCRec> bcs(BCVars::NumTypes);
    for (int n = 0; n < BCVars::NumTypes; ++n) {
        for (int d = 0; d < AMREX_SPACEDIM; ++d) {
            bcs[n].setLo(d, BCType::foextrap);
            bcs[n].setHi(d, BCType::foextrap);
        }
    }

    // 1. Coastal landmask creation: fine ghosts at physical south boundary (j < 0)
    //    AND adjacent to the coastal seam (box 0 at i=12..13, j=-2..-1 MUST be land=1,
    //    NOT corrupted to box 0's local water=0; box 1 at i=10..11, j=-2..-1 MUST be water=0!).
    iMultiFab fine_lmask(fba, fdm, 1, ngv);
    fine_lmask.setVal(1); // simulate init_stuff uniform is_land=1
    erf_surface_ghost::interp_coarse_lmask_to_fine(
        fine_lmask, crse_lmask, cgeom, fgeom, ref_ratio, bcs, 1);

    for (MFIter mfi(fine_lmask); mfi.isValid(); ++mfi) {
        const Box gbx = mfi.growntilebox();
        const auto lm = fine_lmask.const_array(mfi);
        LoopOnCpu(gbx, [&](int i, int j, int k) {
            const int expected = (i < 12) ? 0 : 1;
            EXPECT_EQ(lm(i, j, k), expected)
                << "lmask ghost/corner mismatch at (" << i << "," << j << "," << k << ")";
        });
    }

    // 2. SST/TSK coarse-to-fine interpolation + physical-boundary ghost clamp:
    //    Verify every cell in growntilebox() (including non-periodic j < 0 ghosts and
    //    coastal seam corners) is finite and holds the exact physical temperature.
    MultiFab fine_sst(fba, fdm, 1, ngv);
    fine_sst.setVal(Real(-9999.0)); // sentinel to detect any uninitialised ghost!
    InterpFromCoarseLevel(fine_sst, ngv, IntVect(0, 0, 0),
                          crse_sst, 0, 0, 1,
                          cgeom, fgeom, ref_ratio, &pc_interp,
                          bcs, BCVars::cons_bc);
    fine_sst.FillBoundary(fgeom.periodicity());
    erf_surface_ghost::clamp_2d_domain_bndry_ghosts(fine_sst, fgeom);

    for (MFIter mfi(fine_sst); mfi.isValid(); ++mfi) {
        const Box gbx = mfi.growntilebox();
        const auto st = fine_sst.const_array(mfi);
        LoopOnCpu(gbx, [&](int i, int j, int k) {
            const Real expected = (i < 12) ? Real(288.0) : Real(291.0);
            EXPECT_TRUE(std::isfinite(st(i, j, k)));
            EXPECT_NEAR(st(i, j, k), expected, Real(1.0e-12))
                << "SST/TSK ghost/corner mismatch at (" << i << "," << j << "," << k << ")";
        });
    }
}
