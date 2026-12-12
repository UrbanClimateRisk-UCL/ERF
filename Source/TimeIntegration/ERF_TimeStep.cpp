#include <ERF.H>
#include <ERF_Utils.H>
#include <ERF_ReadFromWRFBdy.H>
#include <ERF_ReadFromERFBdy.H>

using namespace amrex;

/**
 * Function that coordinates the evolution across levels -- this calls Advance to do the
 * actual advance at this level,  then recursively calls itself at finer levels
 *
 * @param[in] lev level of refinement (coarsest level is 0)
 * @param[in] time start time for time advance
 * @param[in] iteration time step counter
 */

void
ERF::timeStep (int lev, double time, int /*iteration*/)
{
    //
    // We need to FillPatch the coarse level before assessing whether to regrid
    // We have not done the swap yet so we fill the "new" which will become the "old"
    //
    MultiFab& S_new = vars_new[lev][Vars::cons];
    MultiFab& U_new = vars_new[lev][Vars::xvel];
    MultiFab& V_new = vars_new[lev][Vars::yvel];
    MultiFab& W_new = vars_new[lev][Vars::zvel];

#ifdef ERF_USE_NETCDF
    //
    // Since we now only read in a subset of the time slices in wrfbdy and
    //     wrflowinp, we need to check whether it's time to read in more.
    //
    bool use_moist = (solverChoice.moisture_type != MoistureType::None);
    if (solverChoice.use_real_bcs && (lev==0))
    {
        MultiFab r_hse(base_state[lev], make_alias, BaseState::r0_comp, 1);
        Array<MultiFab*, AMREX_SPACEDIM> area_vec = {ax[lev].get(), ay[lev].get(), az[lev].get()};

        int ntimes = static_cast<int>(bdy_data_xlo.size());
        const double t_lo_abs = time + start_time;
        const double t_hi_abs = time + dt[lev] + start_time;
        if (m_fail_on_forcing_exhaustion &&
            (t_lo_abs < start_bdy_time - 1.0e-6 || t_hi_abs > final_bdy_time + 1.0e-6)) {
            amrex::Abort("ERF::timeStep: step interval [" + std::to_string(t_lo_abs) + ", " +
                         std::to_string(t_hi_abs) + "] outside wrfbdy coverage [" +
                         std::to_string(start_bdy_time) + ", " + std::to_string(final_bdy_time) + "].");
        }
        double time_since_start_bdy = std::max(0.0, t_lo_abs - start_bdy_time);
        int n_time_old = std::min(static_cast<int>( (time_since_start_bdy        ) /  bdy_time_interval), ntimes-1);
        int n_time_new = std::min(static_cast<int>( (time_since_start_bdy+dt[lev]) /  bdy_time_interval), ntimes-1);

        // O(1) eviction of expired wrfbdy slices (always retain itime == 0 for vertical interpolation).
        const int clear_start = std::max(1, m_bdy_last_cleared);
        bool any_bdy_cleared = false;
        for (int itime = clear_start; itime < n_time_old; ++itime) {
            if (!bdy_data_xlo[itime].empty()) {
                if (!any_bdy_cleared) {
                    amrex::Gpu::streamSynchronize();
                    any_bdy_cleared = true;
                }
                bdy_data_xlo[itime].clear();
                bdy_data_xhi[itime].clear();
                bdy_data_ylo[itime].clear();
                bdy_data_yhi[itime].clear();
            }
        }
        m_bdy_last_cleared = std::max(m_bdy_last_cleared, n_time_old);

        // O(1) load of active look-ahead window [n_time_old, min(n_time_new+1, ntimes-1)].
        const int load_end = std::min(n_time_new + 1, ntimes - 1);
        for (int itime = n_time_old; itime <= load_end; ++itime)
        {
            if (use_erfbdy) {
                if (bdy_data_xlo[itime].empty()) {
                    read_from_erfbdy(itime, erfbdy_file,
                                     bdy_data_xlo, bdy_data_xhi,
                                     bdy_data_ylo, bdy_data_yhi,
                                     nvars_erfbdy, real_width);
                }
            } else {
                if (bdy_data_xlo[itime].empty()) {
                    bool is_anelastic = (solverChoice.anelastic[0] == 1);
                    read_and_convert_from_wrfbdy(itime,nc_bdy_file,bdy_data_xlo,bdy_data_xhi,bdy_data_ylo,bdy_data_yhi,
                                                 wrf_MUB, wrf_C1H, wrf_C2H, wrf_RDNW, wrf_PHB, z_phys_nd[lev],
                                                 vars_new[lev][Vars::xvel], vars_new[lev][Vars::yvel], vars_new[lev][Vars::cons],
                                                 r_hse, *mapfac[lev][MapFacType::u_y], *mapfac[lev][MapFacType::v_x],
                                                 area_vec, geom[lev], use_moist, solverChoice.rebalance_wrf_input, domain_bcs_type,
                                                 real_width, bdy_time_interval, is_anelastic);
                }
            }
        }
    } // use_real_bcs && lev == 0

    if (!nc_low_file.empty() && (lev==0))
    {
        int ntimes = static_cast<int>(low_data_zlo.size());
        const double t_lo_abs = time + start_time;
        const double t_hi_abs = time + dt[lev] + start_time;
        if (m_fail_on_forcing_exhaustion &&
            (t_lo_abs < start_low_time - 1.0e-6 || t_hi_abs > final_low_time + 1.0e-6)) {
            amrex::Abort("ERF::timeStep: step interval [" + std::to_string(t_lo_abs) + ", " +
                         std::to_string(t_hi_abs) + "] outside wrflow coverage [" +
                         std::to_string(start_low_time) + ", " + std::to_string(final_low_time) + "].");
        }
        double time_since_start_low = std::max(0.0, t_lo_abs - start_low_time);
        int n_time_old = std::min(static_cast<int>( (time_since_start_low        ) /  low_time_interval), ntimes-1);
        int n_time_new = std::min(static_cast<int>( (time_since_start_low+dt[lev]) /  low_time_interval), ntimes-1);

        // O(1) bounded residency: synchronize GPU before releasing expired pinned FABs
        // and device SST MultiFabs across ALL active levels (lev=0..finest_level).
        // Executed only at lev==0 start, after all fine substeps of the prior step finished.
        const int low_clear_start = std::max(0, m_low_last_cleared);
        bool any_low_cleared = false;
        for (int itime = low_clear_start; itime < n_time_old; ++itime) {
            bool has_any = !low_data_zlo[itime].empty();
            for (int l = 0; l <= finest_level && !has_any; ++l) {
                if (itime < static_cast<int>(sst_lev[l].size()) && sst_lev[l][itime]) {
                    has_any = true;
                }
            }
            if (has_any) {
                if (!any_low_cleared) {
                    amrex::Gpu::streamSynchronize();
                    any_low_cleared = true;
                }
                low_data_zlo[itime].clear();
                for (int l = 0; l <= finest_level; ++l) {
                    if (m_SurfaceLayer) {
                        m_SurfaceLayer->update_sst_ptr(l, itime, nullptr);
                    }
                    if (itime < static_cast<int>(sst_lev[l].size())) {
                        sst_lev[l][itime].reset();
                    }
                    if (!m_sst_is_physical_kelvin && itime > 0 && itime < static_cast<int>(tsk_lev[l].size())) {
                        if (m_SurfaceLayer) { m_SurfaceLayer->update_tsk_ptr(l, itime, nullptr); }
                        tsk_lev[l][itime].reset();
                    }
                }
            }
        }
        m_low_last_cleared = std::max(m_low_last_cleared, n_time_old);

        const int low_load_end = std::min(n_time_new + 1, ntimes - 1);
        for (int itime = n_time_old; itime <= low_load_end; ++itime)
        {
            if (low_data_zlo[itime].empty() || !sst_lev[0][itime]) {
                read_from_wrflow(itime, nc_low_file, geom[lev].Domain(), low_data_zlo);

                update_sst_tsk(itime, geom[lev], ba2d[lev],
                               sst_lev[lev], tsk_lev[lev],
                               m_SurfaceLayer, low_data_zlo,
                               S_new, *mf_PSFC[lev],
                               solverChoice.rdOcp, lmask_lev[lev][0], use_moist,
                               m_sst_is_physical_kelvin);
                propagate_wrflow_sst_to_fine_levels(itime);
            } else {
                // Ensure any fine level added via regrid also has this resident record.
                propagate_wrflow_sst_to_fine_levels(itime);
            }
        }
    } // have nc_low_file && lev == 0
#endif

    //
    // NOTE: the momenta here are not fillpatched (they are only used as scratch space)
    //
    if (lev == 0) {
        FillPatchCrseLevel(lev, time, {&S_new, &U_new, &V_new, &W_new});
    } else if (lev < finest_level) {
        FillPatchFineLevel(lev, time, {&S_new, &U_new, &V_new, &W_new},
                           {&S_new, &rU_new[lev], &rV_new[lev], &rW_new[lev]},
                           base_state[lev], base_state[lev]);
    }

    if (regrid_int > 0)  // We may need to regrid
    {
        // help keep track of whether a level was already regridded
        // from a coarser level call to regrid
        static Vector<int> last_regrid_step(max_level+1, 0);

        // regrid changes level "lev+1" so we don't regrid on max_level
        // also make sure we don't regrid fine levels again if
        // it was taken care of during a coarser regrid
        if (lev < max_level)
        {
            if ( (istep[lev] % regrid_int == 0) && (istep[lev] > last_regrid_step[lev]) )
            {
                // regrid could add newly refine levels (if finest_level < max_level)
                // so we save the previous finest level index
                int old_finest = finest_level;

                if (solverChoice.coupling_type == CouplingType::TwoWay &&
                    solverChoice.moisture_type != MoistureType::None &&
                    Microphysics::modelType(solverChoice.moisture_type) == MoistureModelType::Lagrangian &&
                    finest_level >= 1) {
                    micro->AverageDownMicroVars(finest_level);
                    for (int flev = finest_level-1; flev >= lev; --flev) {
                        AverageDownMoistStateTo(flev);
                    }
                }

                regrid(lev, static_cast<Real>(time));

#ifdef ERF_USE_PARTICLES
                particleData.Redistribute(z_phys_nd);
#endif

                // mark that we have regridded this level already
                for (int k = lev; k <= finest_level; ++k) {
                    last_regrid_step[k] = istep[k];
                }

                // if there are newly created levels, set the time step
                for (int k = old_finest+1; k <= finest_level; ++k) {
                    dt[k] = dt[k-1] / static_cast<double>(nsubsteps[k]);
                }
            } // if
        } // lev
    }

    // Update what we call "old" and "new" time
    t_old[lev] = t_new[lev];
    t_new[lev] += dt[lev];

    if (Verbose()) {
        amrex::Print() << "[Level " << lev << " step " << istep[lev]+1 << "] ";
        amrex::Print() << std::setprecision(timeprecision)
                       << "ADVANCE from elapsed time = " << t_old[lev] << " to " << t_new[lev]
                       << " with dt = " << dt[lev] << std::endl;
    }

#ifdef ERF_USE_WW3_COUPLING
    amrex::Print() <<  " About to call send_to_ww3 from ERF_Timestep" << std::endl;
    send_to_ww3(lev);
    amrex::Print() <<  " About to call read_waves from ERF_Timestep"  << std::endl;
    read_waves(lev);
    //send_to_ww3(lev);
    //read_waves(lev);
    //send_to_ww3(lev);
#endif

    // Advance a single level for a single time step
    Advance(lev, time, dt[lev], istep[lev], nsubsteps[lev]);

    ++istep[lev];

    if (Verbose()) {
        amrex::Print() << "[Level " << lev << " step " << istep[lev] << "] ";
        amrex::Print() << "Advanced " << CountCells(lev) << " cells" << std::endl;
    }

    if (lev < finest_level)
    {
        // recursive call for next-finer level
        for (int i = 1; i <= nsubsteps[lev+1]; ++i)
        {
            double strt_time_for_fine = time + (i-1)*dt[lev+1];
            timeStep(lev+1, strt_time_for_fine, i);
        }
    }

    if ( verbose && lev == 0 && solverChoice.moisture_type != MoistureType::None) {
        amrex::Print() << "Cloud fraction " << time << "  " << cloud_fraction(time) << std::endl;
    }
}
