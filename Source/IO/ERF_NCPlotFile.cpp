#include <algorithm>
#include <iomanip>
#include <iostream>
#include <string>
#include <ctime>

#include <AMReX_GpuContainers.H>
#include <AMReX_Utility.H>
#include <AMReX_MultiFab.H>
#include <AMReX_ParallelContext.H>

#include "ERF_Constants.H"
#include "ERF_DataStruct.H"
#include "ERF_EpochTime.H"
#include "ERF_NCPlotFile.H"
#include "ERF_NCInterface.H"
#include "ERF_Plotfile2DSampledLevel.H"

using namespace amrex;

namespace {

constexpr std::size_t coordinate_chunk = 256 * 1024;

// Each I/O box spans complete xy planes or complete x rows in a single
// plane. This gives one contiguous (z,y,x) write per box even when the
// simulation tiles split x. Only the height component is redistributed.
void
write_physical_z (const ncutils::NCVar& z, const MultiFab& heights, const Box& domain)
{
    const int nx = domain.length(0);
    const int ny = domain.length(1);
    const int ranks = ParallelContext::NProcsSub();
    const Long target = std::min<Long>(domain.numPts() / ranks, coordinate_chunk);
    const Long rows = std::max<Long>(1, target / nx);
    const int slab_y = static_cast<int>(std::min<Long>(ny, rows));
    const int slab_z = static_cast<int>(std::max<Long>(1, rows / ny));
    BoxArray slabs(domain);
    slabs.maxSize(IntVect(nx, slab_y, slab_z));
    MultiFab packed(slabs, DistributionMapping(slabs, ranks), 1, 0);
    packed.ParallelCopy(heights, 0, 0, 1, 0, 0);

#ifdef AMREX_USE_GPU
    Gpu::PinnedVector<Real> host;
#endif
    for (MFIter mfi(packed); mfi.isValid(); ++mfi) {
        const Box& bx = mfi.validbox();
        const auto first = static_cast<std::size_t>(domain.index(bx.smallEnd()));
        const auto count = static_cast<std::size_t>(bx.numPts());
        const Real* data = packed[mfi].dataPtr();
#ifdef AMREX_USE_GPU
        // Gpu::copy is blocking. NetCDF can consume the buffer immediately.
        host.resize(count);
        Gpu::copy(Gpu::deviceToHost, data, data + count, host.data());
        data = host.data();
#endif
        z.put(data, {first}, {count});
    }
}

} // namespace

void
writeNCPlotFile (int lev, int which_subdomain, const std::string& dir,
                 const Vector<const MultiFab*> &plotMF,
                 const Vector<std::string> &plot_var_names,
                 const Vector<int>& /*level_steps*/,
                 Array<Real,AMREX_SPACEDIM> prob_lo,
                 Array<Real,AMREX_SPACEDIM> prob_hi,
                 Array<Real,AMREX_SPACEDIM> dx_in,
                 const Box& subdomain,
                 const double& time,
                 const double& start_bdy_time,
                 const SolverChoice& solverChoice,
                 const Vector<Real>& zlevels_stag,
                 const NCPlotFileMetadata& metadata)
{
    const auto* fields = metadata.fields_2d;
    const auto* physical_z = metadata.physical_z;
    if (physical_z) {
        AMREX_ALWAYS_ASSERT(lev == 0 && plotMF.size() == 1 &&
                            solverChoice.mesh_type == MeshType::VariableDz &&
                            solverChoice.terrain_type == TerrainType::StaticFittedMesh);
        AMREX_ALWAYS_ASSERT(physical_z->nComp() == 1 &&
                            physical_z->boxArray() == plotMF[lev]->boxArray());
    }

    //
    // Set the full IO path for NetCDF output
    //
    std::string FullPath = dir;
    if (lev == 0) {
        const std::string& extension = amrex::Concatenate("_d",lev+1,2);
        FullPath += extension + ".nc";
    } else {
        const std::string& extension = amrex::Concatenate("_d",lev+1+which_subdomain,2);
        FullPath += extension + ".nc";
    }

    Print() << "Writing level " << lev << " NetCDF plot file " << FullPath << std::endl;

    //
    // Open netcdf file to write data
    //
    auto ncf = ncutils::NCFile::create_par(FullPath, NC_NETCDF4 | NC_MPIIO,
                                           amrex::ParallelContext::CommunicatorSub(), MPI_INFO_NULL);

    auto ba = plotMF[lev]->boxArray();

    int nblocks = ba.size();

    int nx = subdomain.length(0);
    int ny = subdomain.length(1);
    int nz = subdomain.length(2);

    const auto num_pts = static_cast<std::size_t>(subdomain.numPts());

    int n_data_items = plotMF[lev]->nComp();

    //
    // Start Define stuff
    //
    ncf.enter_def_mode();

    const std::string nt_name   = "num_time_steps";
    const std::string nb_name   = "num_blocks";
    const std::string np_name   = "num_pts";
    const std::string nx_name   = "nx";
    const std::string ny_name   = "ny";
    const std::string nz_name   = "nz";

    const std::string ndim_name = "num_geo_dims";

    ncf.put_attr("title", "ERF NetCDF Plot data output");

    ncf.def_dim(ndim_name, AMREX_SPACEDIM);
    ncf.def_dim(np_name  , num_pts);
    ncf.def_dim(nb_name  , nblocks);

    ncf.def_dim(nt_name, NC_UNLIMITED);
    ncf.def_dim(nx_name, nx);
    ncf.def_dim(ny_name, ny);
    ncf.def_dim(nz_name, nz);

    ncf.def_var("probLo"  ,   NC_FLOAT,  {ndim_name});
    ncf.def_var("probHi"  ,   NC_FLOAT,  {ndim_name});

    ncf.def_var("Geom.smallend", NC_INT, {ndim_name});
    ncf.def_var("Geom.bigend"  , NC_INT, {ndim_name});
    ncf.def_var("CellSize"     , NC_FLOAT, {ndim_name});

    ncf.def_var("x_grid", NC_DOUBLE, {np_name});
    ncf.def_var("y_grid", NC_DOUBLE, {np_name});
    ncf.def_var("z_grid", NC_DOUBLE, {np_name});

    if (physical_z) {
        ncf.var("x_grid").put_attr("units", "m");
        ncf.var("y_grid").put_attr("units", "m");
        const auto z = ncf.var("z_grid");
        z.put_attr("units", "m");
        z.put_attr("positive", "up");
        z.put_attr("long_name", fields
            ? "Terrain surface elevation above mean sea level at the bottom face centre"
            : "Cell centre height above mean sea level");
    }

    // The 2D writer supplies the same descriptors used by the AMReX
    // metadata sidecar. Ordinary 3D streams keep their existing schema.
    AMREX_ALWAYS_ASSERT(!fields || fields->size() == plot_var_names.size());
    for (int i = 0; i < plot_var_names.size(); i++) {
        ncf.def_var(plot_var_names[i], NC_DOUBLE, {nz_name, ny_name, nx_name});
        if (fields) {
            const auto& field = (*fields)[i];
            AMREX_ALWAYS_ASSERT(field.name == plot_var_names[i]);
            const auto var = ncf.var(field.name);
            var.put_attr("units", field.units);
            var.put_attr("long_name", field.long_name);
            // Zero is a valid value for fields whose optional source
            // defaults to zero. Avoid masking it in NetCDF readers.
            if (field.missing_policy == plotfile2d::MissingPolicy::FillMinus999WhenUnavailable) {
                var.put_attr("missing_value", std::vector<double>{field.missing_value});
            }
        }
    }

    ncf.exit_def_mode();
    //
    // End Define stuff
    //

    // We are doing single-level writes but it doesn't have to be level 0
    //
    // Write out the netcdf plotfile head information.
    //
    if (n_data_items == 0) {
      amrex::Error("Must specify at least one valid data item to plot");
    }

    ncf.put_attr("number_variables", std::vector<int>{n_data_items});
    ncf.put_attr("space_dimension", std::vector<int>{AMREX_SPACEDIM});
    ncf.put_attr("current_time", std::vector<double>{time});
    // start_time is the existing boundary clock, which can be zero for a
    // dated idealised case. Keep it separate from the simulation origin.
    ncf.put_attr("start_time", std::vector<double>{start_bdy_time});
    if (fields || physical_z) {
        ncf.put_attr("current_time_units", metadata.dated
            ? "seconds since " + getTimestamp(metadata.time_origin, "%Y-%m-%d %H:%M:%S UTC", false)
            : "seconds");
    }
    ncf.put_attr("CurrentLevel", std::vector<int>{lev});

    Real dx[AMREX_SPACEDIM];
    for (int i = 0; i < AMREX_SPACEDIM; i++) {
       dx[i] = dx_in[i];
    }

    amrex::Vector<Real> probLo;
    amrex::Vector<Real> probHi;
    for (int i = 0; i < AMREX_SPACEDIM; i++) {
      probLo.push_back(prob_lo[i]);
      probHi.push_back(prob_hi[i]);
    }

    auto nc_probLo = ncf.var("probLo");
    nc_probLo.par_access(NC_COLLECTIVE);
    nc_probLo.put(probLo.data(), {0}, {AMREX_SPACEDIM});

    auto nc_probHi = ncf.var("probHi");
    nc_probHi.par_access(NC_COLLECTIVE);
    nc_probHi.put(probHi.data(), {0}, {AMREX_SPACEDIM});

    amrex::Vector<int> smallend;
    amrex::Vector<int> bigend;
    smallend.clear(); bigend.clear();
    for (int j = 0; j < AMREX_SPACEDIM; j++) {
       smallend.push_back(subdomain.smallEnd(j));
         bigend.push_back(subdomain.bigEnd(j));
    }

    auto nc_Geom_smallend = ncf.var("Geom.smallend");
    nc_Geom_smallend.par_access(NC_COLLECTIVE);
    nc_Geom_smallend.put(smallend.data(), {0}, {AMREX_SPACEDIM});

    auto nc_Geom_bigend = ncf.var("Geom.bigend");
    nc_Geom_bigend.par_access(NC_COLLECTIVE);
    nc_Geom_bigend.put(bigend.data(), {0}, {AMREX_SPACEDIM});

    amrex::Vector<Real> CellSize;
    CellSize.clear();
    for (Real& j : dx) {
        CellSize.push_back(j);
    }
    auto nc_CellSize = ncf.var("CellSize");
    nc_CellSize.par_access(NC_COLLECTIVE);
    nc_CellSize.put(CellSize.data(), {0}, {AMREX_SPACEDIM});

    ncf.put_attr("DefaultGeometry", std::vector<int>{amrex::DefaultGeometry().Coord()});

    // Coordinate vectors have the same flattened (z,y,x) order as the
    // fields below. AMReX box order and per-box origins are not grid indices.
    // Divide analytic coordinates between ranks, irrespective of box ownership.
    if (solverChoice.mesh_type == MeshType::ConstantDz ||
        solverChoice.mesh_type == MeshType::StretchedDz || physical_z) {
        const auto rank = static_cast<std::size_t>(ParallelContext::MyProcSub());
        const auto ranks = static_cast<std::size_t>(ParallelContext::NProcsSub());
        const auto begin = num_pts * rank / ranks;
        const auto end = num_pts * (rank + 1) / ranks;
        auto x = ncf.var("x_grid");
        auto y = ncf.var("y_grid");
        auto z = ncf.var("z_grid");
        x.par_access(NC_INDEPENDENT);
        y.par_access(NC_INDEPENDENT);
        z.par_access(NC_INDEPENDENT);

        if (physical_z) { write_physical_z(z, *physical_z, subdomain); }

        // Bound the working storage even for large single-rank 3D files.
        const auto capacity = std::min(end - begin, coordinate_chunk);
        std::vector<Real> xc(capacity), yc(capacity), zc(physical_z ? 0 : capacity);
        for (auto first = begin; first < end; first += coordinate_chunk) {
            const auto count = std::min(end - first, coordinate_chunk);
            for (std::size_t q = 0; q < count; ++q) {
                const auto p = first + q;
                const auto i = subdomain.smallEnd(0) + static_cast<int>(p % nx);
                const auto j = subdomain.smallEnd(1) + static_cast<int>((p / nx) % ny);
                xc[q] = prob_lo[0] + dx[0] * (static_cast<Real>(i) + myhalf);
                yc[q] = prob_lo[1] + dx[1] * (static_cast<Real>(j) + myhalf);
                if (!physical_z) {
                    const auto k = subdomain.smallEnd(2) + static_cast<int>((p / nx) / ny);
                    zc[q] = solverChoice.mesh_type == MeshType::StretchedDz
                        ? myhalf * (zlevels_stag[k] + zlevels_stag[k+1])
                        : prob_lo[2] + dx[2] * (static_cast<Real>(k) + myhalf);
                }
            }
            x.put(xc.data(), {first}, {count});
            y.put(yc.data(), {first}, {count});
            if (!physical_z) { z.put(zc.data(), {first}, {count}); }
        }
    }

   const int ncomp = plotMF[lev]->nComp();

   // nc_var_par_access is documented as collective: configure every variable's
   // independent access mode once across all ranks before the rank-local MFIter
   // loop (where ranks may own different numbers of boxes inside subdomain).
   for (int k(0); k < ncomp; ++k) {
       ncf.var(plot_var_names[k]).par_access(NC_INDEPENDENT);
   }

   for (MFIter mfi(*plotMF[lev]); mfi.isValid(); ++mfi)
   {
       auto bx = mfi.validbox();

       if (subdomain.contains(bx))

       {
           //
           // These are the dimensions of the data we write for only this box
           //
           long unsigned local_nx = bx.length()[0];
           long unsigned local_ny = bx.length()[1];
           long unsigned local_nz = bx.length()[2];

           long unsigned local_start_x  = static_cast<long unsigned>(bx.smallEnd()[0]-subdomain.smallEnd()[0]);
           long unsigned local_start_y  = static_cast<long unsigned>(bx.smallEnd()[1]-subdomain.smallEnd()[1]);
           long unsigned local_start_z  = static_cast<long unsigned>(bx.smallEnd()[2]-subdomain.smallEnd()[2]);

           for (int k(0); k < ncomp; ++k) {
               FArrayBox tmp;
               tmp.resize(bx, 1, amrex::The_Pinned_Arena());
               tmp.template copy<RunOn::Device>((*plotMF[lev])[mfi.index()], k, 0, 1);
               Gpu::streamSynchronize();

               auto nc_plot_var = ncf.var(plot_var_names[k]);
               nc_plot_var.put(tmp.dataPtr(), {local_start_z,local_start_y,local_start_x},
                                              {local_nz, local_ny, local_nx});
           }
       }
   }
   ncf.close();
}
