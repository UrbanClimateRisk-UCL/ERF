#ifndef ERF_NCPLOTFILE_H_
#define ERF_NCPLOTFILE_H_

#include <string>

#include <AMReX_Array.H>
#include <AMReX_Box.H>
#include <AMReX_MultiFab.H>
#include <AMReX_Vector.H>

#include "ERF_DataStruct.H"

#ifdef ERF_USE_NETCDF
namespace plotfile2d {
struct Plotfile2DOutputDescriptor;
} // namespace plotfile2d

// Both pointers are borrowed for one snapshot. Physical z holds 3D cell
// heights or bottom-face elevations on the cell-centred 2D slab.
struct NCPlotFileMetadata {
    const amrex::Vector<plotfile2d::Plotfile2DOutputDescriptor>* fields_2d = nullptr;
    const amrex::MultiFab* physical_z = nullptr;
    double time_origin = 0.0;
    bool dated = false;
};

void
writeNCPlotFile (int lev, int which_subdomain, const std::string& dir,
                 const amrex::Vector<const amrex::MultiFab*> &plotMF,
                 const amrex::Vector<std::string> &plot_var_names,
                 const amrex::Vector<int>& level_steps,
                 amrex::Array<amrex::Real,AMREX_SPACEDIM> prob_lo,
                 amrex::Array<amrex::Real,AMREX_SPACEDIM> prob_hi,
                 amrex::Array<amrex::Real,AMREX_SPACEDIM> dx_in,
                 const amrex::Box& subdomain,
                 const double& time,
                 const double& start_bdy_time,
                 const SolverChoice& solverChoice,
                 const amrex::Vector<amrex::Real>& zlevels_stag,
                 const NCPlotFileMetadata& metadata = {});
#endif

#endif
