#include <ERF.H>

using namespace amrex;

void ERF::advance_lsm (int lev,
                       MultiFab& cons_in,
                       MultiFab& xvel_in,
                       MultiFab& yvel_in,
                       const double& time,
                       const double& dt_advance)
{
    if (solverChoice.lsm_type == LandSurfaceType::None) { return; }

    // The active scheme decides which atmospheric inputs it needs. Borrow the
    // microphysics accumulators and their native-to-kg/m^2 conversion factors.
    const auto precip_sources = micro ? micro->Get_Surface_Precip_Accumulation_Ptrs(lev)
                                      : SurfacePrecipAccumulationSources{};
    lsm.Advance(lev, cons_in, xvel_in, yvel_in,
                SFS_hfx3_lev[lev].get(), SFS_q1fx3_lev[lev].get(),
                precip_sources, time, dt_advance, istep[0],
                lsm.Get_LSM_Update_Status(0), z_phys_nd[lev].get());
}
