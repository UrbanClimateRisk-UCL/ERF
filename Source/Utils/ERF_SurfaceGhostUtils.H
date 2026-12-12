#ifndef ERF_SURFACE_GHOST_UTILS_H_
#define ERF_SURFACE_GHOST_UTILS_H_

#include <AMReX_Geometry.H>
#include <AMReX_Interpolater.H>
#include <AMReX_FillPatchUtil.H>
#include <AMReX_MultiFab.H>
#include <AMReX_iMultiFab.H>
#include <ERF_IndexDefines.H>

namespace erf_surface_ghost {

/**
 * Clamp non-periodic physical-domain exterior ghost cells of a 2D (k=0 slab)
 * MultiFab or iMultiFab per axis into the in-domain region of each box.
 *
 * Precondition: valid cells and in-domain interior/coarse-fine ghosts have
 * already been filled (e.g. via InterpFromCoarseLevel and/or FillBoundary).
 * Because every written cell (ox || oy) reads strictly from an in-domain cell
 * (!ox && !oy), reads and writes are disjoint and safe for GPU ParallelFor.
 */
template <typename FabArrayT>
void
clamp_2d_domain_bndry_ghosts (FabArrayT& mf, const amrex::Geometry& geom)
{
    const amrex::Box dom2d = amrex::makeSlab(geom.Domain(), 2, 0);
    const auto is_per      = geom.isPeriodic();
    const int d_ilo = dom2d.smallEnd(0), d_ihi = dom2d.bigEnd(0);
    const int d_jlo = dom2d.smallEnd(1), d_jhi = dom2d.bigEnd(1);
    const bool px = is_per[0];
    const bool py = is_per[1];

    for (amrex::MFIter mfi(mf, amrex::TilingIfNotGPU()); mfi.isValid(); ++mfi) {
        const amrex::Box& gbx = mfi.growntilebox();
        const amrex::Box& vbx = mfi.validbox();
        const int v_ilo = vbx.smallEnd(0), v_ihi = vbx.bigEnd(0);
        const int v_jlo = vbx.smallEnd(1), v_jhi = vbx.bigEnd(1);
        const auto arr = mf.array(mfi);
        amrex::ParallelFor(gbx, [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept {
            const bool ox = (!px && (i < d_ilo || i > d_ihi));
            const bool oy = (!py && (j < d_jlo || j > d_jhi));
            if (ox || oy) {
                const int ii = ox ? amrex::min(amrex::max(i, v_ilo), v_ihi) : i;
                const int jj = oy ? amrex::min(amrex::max(j, v_jlo), v_jhi) : j;
                arr(i, j, k) = arr(ii, jj, k);
            }
        });
    }
}

/**
 * Populate fine-level 2D landmask (valid cells + coarse-fine interior ghosts +
 * non-periodic physical-boundary ghosts) from the coarse level using piecewise
 * constant interpolation (pc_interp), preserving per-axis boundary corners.
 */
inline void
interp_coarse_lmask_to_fine (amrex::iMultiFab& fine_lmask,
                             const amrex::iMultiFab& crse_lmask,
                             const amrex::Geometry& crse_geom,
                             const amrex::Geometry& fine_geom,
                             const amrex::IntVect& ref_ratio,
                             const amrex::Vector<amrex::BCRec>& domain_bcs_type,
                             int default_is_land)
{
    const amrex::IntVect ngv_c = crse_lmask.nGrowVect();
    const amrex::IntVect ngv_f = fine_lmask.nGrowVect();

    amrex::MultiFab crse_lm(crse_lmask.boxArray(), crse_lmask.DistributionMap(), 1, ngv_c);
    for (amrex::MFIter mfi(crse_lm, amrex::TilingIfNotGPU()); mfi.isValid(); ++mfi) {
        const amrex::Box& gbx = mfi.growntilebox();
        const auto src = crse_lmask.const_array(mfi);
        const auto dst = crse_lm.array(mfi);
        amrex::ParallelFor(gbx, [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept {
            dst(i, j, k) = static_cast<amrex::Real>(src(i, j, k));
        });
    }
    crse_lm.FillBoundary(crse_geom.periodicity());

    amrex::MultiFab fine_lm(fine_lmask.boxArray(), fine_lmask.DistributionMap(), 1, ngv_f);
    fine_lm.setVal(static_cast<amrex::Real>(default_is_land));
    amrex::InterpFromCoarseLevel(fine_lm, ngv_f, amrex::IntVect(0,0,0),
                                 crse_lm, 0, 0, 1,
                                 crse_geom, fine_geom,
                                 ref_ratio, &amrex::pc_interp,
                                 domain_bcs_type, BCVars::cons_bc);
    fine_lm.FillBoundary(fine_geom.periodicity());
    clamp_2d_domain_bndry_ghosts(fine_lm, fine_geom);

    for (amrex::MFIter mfi(fine_lmask, amrex::TilingIfNotGPU()); mfi.isValid(); ++mfi) {
        const amrex::Box& gbx = mfi.growntilebox();
        const auto src = fine_lm.const_array(mfi);
        const auto dst = fine_lmask.array(mfi);
        amrex::ParallelFor(gbx, [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept {
            dst(i, j, k) = (src(i, j, k) > amrex::Real(0.5)) ? 1 : 0;
        });
    }
    fine_lmask.FillBoundary(fine_geom.periodicity());
    clamp_2d_domain_bndry_ghosts(fine_lmask, fine_geom);
}

} // namespace erf_surface_ghost

#endif
