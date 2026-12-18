#include <ERF_SUEWS.H>
#include <ERF_EOS.H>
#include <ERF_EpochTime.H>
#include <ERF_MicrophysicsUtils.H>
#ifdef ERF_USE_NETCDF
#include <ERF_NCInterface.H>
#endif
#include <AMReX_Gpu.H>
#include <AMReX_GpuBuffer.H>
#include <AMReX_Math.H>
#include <AMReX_ParallelDescriptor.H>
#include <ERF_TerrainMetrics.H>
#include <AMReX_Print.H>
#include <AMReX_VisMF.H>
#include <algorithm>
#include <climits>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <sstream>
#include <vector>

using namespace amrex;

namespace {
static_assert(ERF_SUEWS_ABI == 1, "Update the ERF consumer before using another SUEWS ABI");
constexpr int interval = 300;
// The first block follows the public SUEWS_EXCHANGE payload. The diagnostic
// stream and the optional text trace use the same values, in native units.
constexpr const char* exchange_names[] = {
    "suews_wind_ms", "suews_rh_pct", "suews_tair_c", "suews_pressure_hpa",
    "suews_rain_mm", "sw_flux_dn", "lw_flux_dn",
    "suews_qh", "suews_qe", "suews_evap_mm", "suews_ustar", "suews_tsurf_c", "albedo",
    "suews_heat_added", "suews_water_added", "suews_rho_theta", "suews_rho_qv",
    "suews_cumulative", "suews_qn", "suews_qf", "suews_qs", "suews_runoff_mm",
    "suews_sw_up", "suews_lw_up",
    "suews_exchange_time", "suews_grid_id", "suews_height", "suews_feedback",
    "suews_qh_applied", "suews_z0m", "suews_zdm", "t_sfc"
};
constexpr int n_exchange = std::size(exchange_names);
constexpr int trace_size = 24;
constexpr int flat_restart_version = 3;
constexpr int metgrid_restart_version = 4;
enum TerrainField { BottomDepth, UpperWeight, NumTerrainFields };
constexpr double minimum_wind = 0.01; // Lower bound of the SuPy forcing registry
constexpr double emissivity = 0.98; // ERF_Radiation default for absent sfc_emis
constexpr double stefan_boltzmann = 5.670374419e-8;

void require (bool ok, const std::string& msg)
{
    if (!ok) { Abort("SUEWS: " + msg); }
}

std::string column_id (int i, int j)
{
    return std::to_string(i) + "_" + std::to_string(j);
}

void check_call (int status, const char* op, int i, int j, const char* error)
{
    if (status != 0) {
        Abort(std::string("SUEWS ") + op + " failed at " + column_id(i,j) + ": " + error);
    }
}

// Read the global raster once. It is only needed while assigning local columns.
std::vector<int> read_grid_ids (const std::string& path, const Box& domain)
{
#ifdef ERF_USE_NETCDF
    const std::size_t nx = domain.length(0), ny = domain.length(1);
    require(nx * ny <= INT_MAX, "grid_file exceeds MPI broadcast limit");
    std::vector<int> ids(nx * ny);
    if (ParallelDescriptor::IOProcessor()) {
        Print() << "Reading SUEWS grid_file " << path << "\n";
        const auto file = ncutils::NCFile::open(path);
        const std::string label = path + ": suews_grid_id ";
        require(file.has_var("suews_grid_id"), label + "variable is missing");
        const auto var = file.var("suews_grid_id");
        int dims[2];
        require(var.ndim() == 2 && file.has_dim("y") && file.has_dim("x") &&
                nc_inq_vardimid(var.ncid, var.varid, dims) == NC_NOERR &&
                dims[0] == file.dim("y").dimid && dims[1] == file.dim("x").dimid,
                label + "must have dimensions (y,x) in that order");
        require(file.dim("y").len() == ny && file.dim("x").len() == nx,
                label + "must match global (y,x) shape (" + std::to_string(ny) + "," +
                std::to_string(nx) + ")");
        nc_type type;
        require(nc_inq_vartype(var.ncid, var.varid, &type) == NC_NOERR &&
                (type == NC_BYTE || type == NC_UBYTE || type == NC_SHORT || type == NC_USHORT ||
                 type == NC_INT || type == NC_UINT || type == NC_INT64 || type == NC_UINT64),
                label + "must be an integer variable");
        require(!var.has_attr("scale_factor") && !var.has_attr("add_offset"),
                label + "must contain unscaled site IDs");

        // Read sentinels as doubles so attributes outside the adapter's int
        // range are harmless. All usable IDs are exactly representable.
        std::vector<double> missing;
        if (var.has_attr("missing_value")) { var.get_attr("missing_value", missing); }
        if (var.has_attr("_FillValue")) {
            std::vector<double> fill;
            var.get_attr("_FillValue", fill);
            require(fill.size() == 1, label + "requires a scalar _FillValue");
            missing.push_back(fill.front());
        } else {
            // Only these default fill codes lie in the positive int range.
            if (type == NC_UBYTE) { missing.push_back(NC_FILL_UBYTE); }
            if (type == NC_USHORT) { missing.push_back(NC_FILL_USHORT); }
        }
        const int status = nc_get_var_int(var.ncid, var.varid, ids.data());
        require(status == NC_NOERR, label + "cannot read as int: " + nc_strerror(status));
        for (std::size_t p = 0; p < ids.size(); ++p) {
            if (ids[p] <= 0 || std::find(missing.begin(), missing.end(), ids[p]) != missing.end()) {
                Abort("SUEWS: " + label + "invalid or missing ID " + std::to_string(ids[p]) +
                      " at " + column_id(domain.smallEnd(0) + static_cast<int>(p % nx),
                                         domain.smallEnd(1) + static_cast<int>(p / nx)));
            }
        }
    }
    ParallelDescriptor::Bcast(ids.data(), static_cast<int>(ids.size()),
                              ParallelDescriptor::IOProcessorNumber());
    return ids;
#else
    amrex::ignore_unused(path, domain);
    Abort("SUEWS: erf.suews.grid_file requires a NetCDF-enabled ERF build");
    return {};
#endif
}
}

const std::array<std::string, SuewsSurface::Count> SuewsSurface::names = {
    "t_sfc", "suews_albedo", "sw_flux_dn", "lw_flux_dn", "suews_sw_sum",
    "suews_lw_sum", "suews_rain_base", "suews_qh", "suews_evap_mm",
    "suews_ustar", "suews_heat_added", "suews_water_added"
};

// Rebuild this rank-local layout on Init, including after repartitioning.
// No address, box number or buffer index is part of the restart format.
// Buffer aliases its host allocation in CPU builds. On accelerators it
// supplies device storage and a pinned mirror, reused across exchanges.
struct SuewsSurface::Batch {
    struct Input {
        Real wind, rh, tair, hpa, rain, sw, lw, bottom_centre;
        enum class Status : int { valid, lower, upper } status;
    };
    struct Reply {
        ErfSuewsFlux flux;
        Real skin;
        int id;
    };
    struct Site {
        int i, j, id;
    };
    using Trace = GpuArray<Real,trace_size>;
    using FieldViews = GpuArray<Array4<Real>,Count>;

    Vector<Long> offsets;
    Vector<Site> sites;
    Vector<void*> handles;
    Vector<ErfSuewsForcing> forcing;
    Vector<ErfSuewsFlux> flux;
    Gpu::Buffer<Input> input;
    Gpu::Buffer<Reply> reply;
    Gpu::Buffer<Trace> trace;

    // A failed step is fatal. Initialise this record once per rank and
    // leave it untouched on successful steps. Report the first error after
    // completing both face passes, including in release builds.
    struct FluxError {
        enum { None, Invalid, Exhausted, Stress };
        int kind, i, j;

        void check () const
        {
            if (kind == None) { return; }
            const char* reason = kind == Invalid ? "invalid state before surface forcing"
                               : kind == Exhausted ? "surface forcing exhausted bottom cell heat or vapour"
                               : "unstable surface stress, reduce fixed_dt";
            Abort(std::string("SUEWS: ") + reason + " at " + column_id(i,j));
        }

        AMREX_GPU_DEVICE
        void record (int code, int x, int y) noexcept
        {
#ifdef AMREX_USE_GPU
            if (Gpu::Atomic::CAS(&kind, int(None), code) == None) {
                i = x;
                j = y;
            }
#else
            FluxError{code, x, y}.check();
#endif
        }
    };
    Gpu::Buffer<FluxError> flux_error{FluxError{}};

    // The adapter owns the host workers and their Fortran stack sizes.
    // New headers allow one dispatch per rank. Existing ABI 1 installations
    // still use the scalar call, with the same order and per-column state.
    void advance ()
    {
        BL_PROFILE("SuewsSurface::library");
        char error[1024]{};
#ifdef ERF_SUEWS_HAS_BATCH
        std::size_t failed = sites.size();
        const int rc = erf_suews_step_batch(sites.size(), handles.data(), forcing.data(),
                                            flux.data(), &failed, error, sizeof error);
        if (rc != 0) {
            if (failed >= sites.size()) {
                Abort(std::string("SUEWS batch failed: ") + error);
            }
            check_call(rc, "step", sites[failed].i, sites[failed].j, error);
        }
#else
        for (std::size_t p = 0; p < sites.size(); ++p) {
            const int rc = erf_suews_step(handles[p], &forcing[p], &flux[p], error, sizeof error);
            check_call(rc, "step", sites[p].i, sites[p].j, error);
        }
#endif
    }

    // Handles stay on the host. These functors carry only scalars and
    // views accessible by the backend that owns the atmospheric fields.
    struct Gather {
        Box box;
        Input* samples;
        Array4<const Real> s, x, y, metric, rain;
        Array4<Real> rain_base;
        Array4<const Real> sw, lw;
        Real dz, scale, rain_depth;
        int divisor;
        bool metgrid;

        AMREX_GPU_HOST_DEVICE
        void operator() (int i, int j, int k) const noexcept
        {
            auto& a = samples[box.index(IntVect(i,j,k))];
            const Real rho = s(i,j,k,Rho_comp), rt = s(i,j,k,RhoTheta_comp);
            if (!(rho > 0 && rt > 0 && s(i,j,k,RhoQ1_comp) >= 0)) {
                a.status = Input::Status::lower;
                return;
            }
            Real qv = s(i,j,k,RhoQ1_comp)/rho;
            Real temperature = getTgivenRandRTh(rho, rt, qv);
            Real hpa = getPgivenRTh(rt, qv) / 100;
            Real u_sum = x(i,j,k) + x(i+1,j,k);
            Real v_sum = y(i,j,k) + y(i,j+1,k);
            if (metgrid) {
                const Real rho1 = s(i,j,k+1,Rho_comp), rt1 = s(i,j,k+1,RhoTheta_comp);
                const Real rv1 = s(i,j,k+1,RhoQ1_comp);
                if (!(rho1 > 0 && rt1 > 0 && rv1 >= 0 && amrex::Math::isfinite(rho1 + rt1 + rv1))) {
                    a.status = Input::Status::upper;
                    return;
                }
                const Real qv1 = rv1/rho1;
                const Real weight = metric(i,j,k,UpperWeight);
                const auto blend = [weight](Real lower, Real upper) {
                    return (1 - weight) * lower + weight * upper;
                };
                // Interpolate primitive variables at fixed AGL before
                // deriving relative humidity and wind speed.
                temperature = blend(temperature, getTgivenRandRTh(rho1, rt1, qv1));
                hpa = blend(hpa, getPgivenRTh(rt1, qv1) / 100);
                qv = blend(qv, qv1);
                u_sum = blend(u_sum, x(i,j,k+1) + x(i+1,j,k+1));
                v_sum = blend(v_sum, y(i,j,k+1) + y(i,j+1,k+1));
            }

            a.status = Input::Status::valid;
            a.wind = 0.5 * std::hypot(u_sum, v_sum);
            a.rh = 100 * hpa * qv / ((1/RvoRd + qv) * erf_esatw(temperature));
            a.tair = temperature - 273.15;
            a.hpa = hpa;
            a.sw = sw(i,j,k)/divisor;
            a.lw = lw(i,j,k)/divisor;
            a.bottom_centre = (metgrid ? metric(i,j,k,BottomDepth) : dz) / 2;
            Real& base = rain_base(i,j,k);
            if (rain) {
                const Real cumulative = rain(i,j,k) * scale;
                a.rain = cumulative - base;
                base = cumulative;
            } else {
                a.rain = rain_depth;
                base += rain_depth;
            }
        }
    };

    struct Publish {
        Box box;
        const Input* samples;
        const Reply* replies;
        Trace* traces;
        Array4<const Real> s;
        Array4<Real> result;
        FieldViews a;
        Real time, height;
        bool feedback, radiation;

        AMREX_GPU_HOST_DEVICE
        void operator() (int i, int j, int k) const noexcept
        {
            const Long p = box.index(IntVect(i,j,k));
            const auto& in = samples[p];
            const auto& out = replies[p].flux;
            const Real skin = replies[p].skin;
            const Real heat = a[HeatAdded](i,j,k);
            // Heat, water and the conserved state stay on the grid. Transfer
            // the trace only if the caller explicitly requested text output.
            const Real row[] = {
                amrex::max(in.wind, double(minimum_wind)), in.rh, in.tair, in.hpa,
                in.rain, in.sw, in.lw,
                out.qh, out.qe, out.evap_mm, out.ustar, out.tsurf_c, out.albedo,
                heat, a[WaterAdded](i,j,k), s(i,j,k,RhoTheta_comp), s(i,j,k,RhoQ1_comp),
                a[RainBase](i,j,k), out.qn, out.qf, out.qs, out.runoff_mm, out.sw_up, out.lw_up,
                time, Real(replies[p].id), height, Real(feedback), heat/interval,
                out.z0m, out.zdm, skin
            };
            static_assert(std::size(row) == n_exchange);
            for (int c = 0; c < n_exchange; ++c) { result(i,j,k,c) = row[c]; }
            if (traces != nullptr) {
                for (int c = 0; c < trace_size; ++c) { traces[p][c] = row[c]; }
            }
            a[QH](i,j,k) = out.qh;
            a[Evap](i,j,k) = out.evap_mm;
            a[Ustar](i,j,k) = out.ustar;
            if (feedback || !radiation) {
                a[Tskin](i,j,k) = skin;
                a[Albedo](i,j,k) = out.albedo;
            }
            a[SumSW](i,j,k) = a[SumLW](i,j,k) = 0;
            a[HeatAdded](i,j,k) = a[WaterAdded](i,j,k) = 0;
        }
    };
};

SuewsSurface::~SuewsSurface () = default;

SuewsSurface::SuewsSurface ()
{
    completed.names.assign(std::begin(exchange_names), std::end(exchange_names));
}

std::optional<AppliedLandFluxes> SuewsSurface::Lsm_Applied_Fluxes () const
{
    if (!applied) { return AppliedLandFluxes{}; }
    return AppliedLandFluxes{&applied_theta, &applied_vapour};
}

int SuewsSurface::Lsm_DataIndex (std::string name)
{
    // SUEWS supplies one broadband albedo. Use the same value in all four bands.
    // RRTMGP keeps its default emissivity and computes its own upward radiation.
    if (name == "sfc_alb_dir_vis" || name == "sfc_alb_dir_nir" ||
        name == "sfc_alb_dif_vis" || name == "sfc_alb_dif_nir") { return Albedo; }
    for (int n = 0; n < Count; ++n) {
        if (names[n] == name) { return n; }
    }
    return -1;
}

void SuewsSurface::Define (SolverChoice& sc)
{
#if defined(AMREX_USE_FLOAT) || (defined(AMREX_USE_GPU) && !defined(AMREX_USE_CUDA))
    Abort("SUEWS requires double precision on CPU or CUDA");
#endif
    ParmParse wall("zlo"), erf("erf"), pp("erf.suews");
    const bool land_columns = sc.buildings_type == BuildingsType::None && !sc.do_forest_drag &&
                              sc.is_land[0] == 1 && !sc.anelastic[0] && !sc.fixed_density[0];
    metgrid = sc.init_type == InitType::Metgrid;
    if (metgrid) {
        require(land_columns && sc.terrain_type == TerrainType::StaticFittedMesh &&
                sc.mesh_type == MeshType::VariableDz,
                "Metgrid requires static fitted terrain and fully compressible all-land columns "
                "without separate canopy drag");
        int width = 0, planes = 0;
        bool real_bcs = true;
        erf.query("real_width", width);
        erf.query("input_bndry_planes", planes);
        erf.query("use_real_bcs", real_bcs);
        require(sc.use_real_bcs && real_bcs && width > 0 && planes == 0,
                "use Metgrid lateral forcing with erf.real_width > 0 and no input boundary planes");
        require(sc.moisture_type == MoistureType::Kessler && !sc.if_use_most &&
                !sc.use_rotate_surface_flux, "Metgrid requires Kessler without MOST or flux rotation");
    } else {
        require(sc.mesh_type == MeshType::ConstantDz && sc.terrain_type == TerrainType::None &&
                land_columns,
                "requires flat, fully compressible, all-land columns without separate canopy drag");
        require(sc.init_type != InitType::WRFInput && sc.init_type != InitType::NCFile,
                "file-based land masks are unsupported");
    }
    require((sc.moisture_type == MoistureType::Kessler ||
             sc.moisture_type == MoistureType::Kessler_NoRain) &&
            !sc.moisture_tight_coupling, "requires end-of-step Kessler microphysics");
    cp = sc.c_p;
    require(cp > 0 && std::isfinite(cp), "invalid dry-air heat capacity");

    std::string bc;
    wall.get("type", bc);
    require(amrex::toLower(bc) == "slipwall" && !wall.contains("theta") &&
            !wall.contains("theta_grad") && !wall.contains("qv") &&
            !wall.contains("density") && !wall.contains("density_grad"),
            "requires an unforced zlo.type = SlipWall to avoid duplicate surface fluxes");
    pp.get("yaml", yaml);
    // A prescribed depth is an external water input to land. Do not also
    // sediment water out of the atmosphere in this experiment.
    if (sc.moisture_type == MoistureType::Kessler_NoRain) {
        pp.getarr("rain_mm", prescribed_rain);
        require(!prescribed_rain.empty(), "provide interval rain depths with Kessler_NoRain");
        for (auto mm : prescribed_rain) {
            require(std::isfinite(mm) && mm >= 0, "invalid prescribed rainfall");
        }
    } else {
        bool closed = false;
        erf.query("kessler_closed_rain_top", closed);
        require(closed, "set erf.kessler_closed_rain_top = true to avoid spurious rain inflow");
        require(!pp.contains("rain_mm"), "cannot prescribe rain with active sedimentation");
    }
    require(pp.contains("grid_id") != pp.contains("grid_file"),
            "set exactly one of erf.suews.grid_id and erf.suews.grid_file");
    if (pp.contains("grid_file")) {
        pp.get("grid_file", grid_file);
        require(!grid_file.empty(), "empty erf.suews.grid_file");
    } else {
        pp.get("grid_id", grid_id);
    }
    pp.get("feedback", feedback);
    pp.query("diagnostics", diagnostics);
    erf.get("fixed_dt", dt);
    require(std::isfinite(dt) && dt >= 1.e-6 && dt <= interval, "invalid fixed_dt");
    stride = static_cast<int>(std::round(interval / dt));
    require(std::abs(stride * dt - interval) < 1.e-10, "fixed_dt must divide 300 seconds");

    std::string date;
    ParmParse().get("start_datetime", date);
    if (date.size() == 16) { date += ":00"; }
    const std::string format = "%Y-%m-%d %H:%M:%S";
    epoch = getEpochTime(date, format);
    require(epoch >= 0 && epoch % interval == 0 && getTimestamp(epoch, format, false) == date,
            "use a valid UTC start_datetime on a five-minute boundary");
    require(erf_suews_abi_version() == ERF_SUEWS_ABI, "incompatible library ABI");
    pp.query("utc_offset_minutes", offset);
    require(offset >= -720 && offset <= 840 && offset % 5 == 0, "invalid standard time offset");
    epoch += offset * 60;

    radiation = sc.rad_type == RadiationType::RRTMGP;
    if (radiation) {
        erf.query("rad_freq_in_steps", radiation_stride);
        erf.query("rad_freq_in_steps_0", radiation_stride);
        // Radiation runs at the start of a step, before the land exchange
        // at its end. In a regional run it can refresh once per exchange
        // and hold the fields, including heating rates, for the same 300 s.
        require((radiation_stride == 1 || (metgrid && radiation_stride == stride)) &&
                !pp.contains("sw_down") && !pp.contains("lw_down"),
                "RRTMGP requires every step or a full Metgrid exchange, without prescribed radiation");
        // The default pool multiplier (12) overflows for short columns with
        // the bundled SW/LW tables. Reserve headroom for the RTE temporaries.
        int pool = 0;
        erf.query("rad_nvar", pool);
        require(pool >= 32, "set erf.rad_nvar >= 32 for RRTMGP with SUEWS");
    } else {
        pp.getarr("sw_down", prescribed_sw);
        pp.getarr("lw_down", prescribed_lw);
        require(!prescribed_sw.empty() && prescribed_sw.size() == prescribed_lw.size(),
                "provide one SW and LW pair per interval");
    }
}

void SuewsSurface::Init (const int& lev, const MultiFab& cons, const Geometry& geom,
                         const Geometry&, Vector<BCRec>&, IntVect&, const Real&,
                         Vector<Vector<std::string>>&)
{
    if (metgrid) {
        require(lev == 0 && !geom.isPeriodic(0) && !geom.isPeriodic(1) && !geom.isPeriodic(2),
                "Metgrid requires one nonperiodic level");
        require(geom.Domain().smallEnd(2) == 0 && geom.Domain().length(2) >= 2,
                "Metgrid requires atmospheric layers 0 and 1");
        // Every interior velocity face needs two valid columns, even across boxes.
        require(cons.boxArray().minimalBox() == geom.Domain() &&
                cons.boxArray().numPts() == geom.Domain().numPts(),
                "Metgrid requires complete coverage of the atmospheric domain");
    } else {
        require(lev == 0 && geom.isPeriodic(0) && geom.isPeriodic(1) && !geom.isPeriodic(2),
                "requires one level with horizontal periodicity only");
    }
    dz = geom.CellSize(2);
    ParmParse pp("erf.suews");
    pp.get("height", height);
    int workers = 1;
    pp.query("workers", workers);
    require(workers > 0, "erf.suews.workers must be positive");
#ifdef ERF_SUEWS_HAS_WORKERS
    char worker_error[512]{};
    if (erf_suews_set_workers(workers, worker_error, sizeof worker_error) != 0) {
        Abort(std::string("SUEWS workers: ") + worker_error);
    }
#else
    require(workers == 1, "this SUEWS adapter supports only one worker per MPI rank");
#endif
    if (metgrid) {
        require(height > 0 && std::isfinite(height), "invalid measurement height above ground");
    } else {
        require(height > 0 && std::abs(height - dz/2) < 1.e-8,
                "YAML forcing height must match the bottom cell centre (dz/2)");
    }
    require(columns.empty(), "regridding unsupported");
    BoxList slabs = cons.boxArray().boxList();
    for (auto& b : slabs) {
        require(b.length(2) == geom.Domain().length(2), "boxes must span the vertical domain");
        b.setRange(2,0);
    }
    BoxArray ba(std::move(slabs));
    RealBox domain = geom.ProbDomain();
    // Nominal slab for AMReX surface output only. Physical depths come from z_phys_nd.
    domain.setHi(2, domain.lo(2) + dz);
    surface.define(ba.minimalBox(), domain, geom.Coord(), geom.isPeriodic());
    for (auto& field : fields) {
        field.define(ba, cons.DistributionMap(), 1, 0);
        field.setVal(0);
    }
    snapshot.define(ba, cons.DistributionMap(), n_exchange + 2, 0);
    snapshot.setVal(-999);
    completed.values = MultiFab(snapshot, make_alias, 0, n_exchange);
    applied_theta = MultiFab(snapshot, make_alias, n_exchange, 1);
    applied_vapour = MultiFab(snapshot, make_alias, n_exchange + 1, 1);
    drag.define(ba, cons.DistributionMap(), 2, IntVect(1,1,0));
    if (radiation) {
        Real t, a;
        ParmParse("erf").get("rad_t_sfc", t);
        pp.get("initial_albedo", a);
        require(t > 0 && a >= 0 && a <= 1, "invalid initial radiative properties");
        fields[Tskin].setVal(t);
        fields[Albedo].setVal(a);
    }

    struct SiteRequest {
        int i, j, id;
        std::string path;
    };
    std::vector<SiteRequest> requests;
    if (grid_file.empty()) {
        for (MFIter mfi(fields[QH]); mfi.isValid(); ++mfi) {
            LoopOnCpu(mfi.validbox(), [&](int i, int j, int) {
                requests.push_back({i, j, grid_id, yaml});
            });
        }
    } else {
        const std::string token = "{grid_id}";
        const auto pos = yaml.find(token);
        auto literal = yaml;
        if (pos != std::string::npos) { literal.erase(pos, token.size()); }
        require(literal.find_first_of("{}") == std::string::npos,
                "erf.suews.yaml must be a shared path or contain a single {grid_id} token");

        // Group creates so the adapter can reuse its most recently parsed
        // site. Each coordinate still owns a separate evolving context.
        const Box& global = geom.Domain();
        const auto ids = read_grid_ids(grid_file, global);
        std::map<int, std::vector<Column>> local;
        for (MFIter mfi(fields[QH]); mfi.isValid(); ++mfi) {
            LoopOnCpu(mfi.validbox(), [&](int i, int j, int) {
                // File row zero is south, column zero west. x varies fastest.
                const int p = (j - global.smallEnd(1))*global.length(0) + (i - global.smallEnd(0));
                local[ids[p]].emplace_back(i, j);
            });
        }
        for (const auto& [id, cells] : local) {
            auto path = yaml;
            if (pos != std::string::npos) { path.replace(pos, token.size(), std::to_string(id)); }
            for (const auto& [i,j] : cells) {
                requests.push_back({i, j, id, path});
            }
        }
    }

    // Validation and diagnostics follow the original order, even when the
    // host library reads different sites concurrently.
    std::vector<Context> contexts;
    contexts.reserve(requests.size());
    {
        BL_PROFILE("SuewsSurface::create_columns");
        auto failed = [&](std::size_t n, const char* why) {
            if (n >= requests.size()) {
                Abort(std::string("SUEWS create failed: ") + why);
            }
            const auto& [i, j, id, path] = requests[n];
            Abort("SUEWS create failed at " + column_id(i,j) + " for grid " +
                  std::to_string(id) + " in " + path + ": " + why);
        };
        char error[1024]{};
#ifdef ERF_SUEWS_HAS_BATCH_CREATE
        std::vector<const char*> paths;
        std::vector<int> grids;
        paths.reserve(requests.size());
        grids.reserve(requests.size());
        for (const auto& r : requests) {
            paths.push_back(r.path.c_str());
            grids.push_back(r.id);
        }
        std::vector<void*> raw(requests.size());
        std::size_t index = 0;
        if (erf_suews_create_batch(raw.size(), paths.data(), grids.data(), interval,
                                   raw.data(), &index, error, sizeof error) != 0) {
            failed(index, error);
        }
        for (auto p : raw) { contexts.emplace_back(p, erf_suews_destroy); }
#else
        for (const auto& r : requests) {
            auto p = erf_suews_create(r.path.c_str(), r.id, interval, error, sizeof error);
            if (!p) { failed(contexts.size(), error); }
            contexts.emplace_back(p, erf_suews_destroy);
        }
#endif
    }
    for (std::size_t n = 0; n < requests.size(); ++n) {
        const auto& r = requests[n];
        const int i = r.i, j = r.j, id = r.id;
        auto& ctx = contexts[n];
        char error[1024]{};
        ErfSuewsMetadata meta{};
        check_call(erf_suews_metadata(ctx.get(), &meta, error, sizeof error),
                   "metadata", i, j, error);
        require(std::abs(meta.height_m - height) < 1.e-8,
                "height differs from selected YAML site " + std::to_string(id));
        require(std::abs(meta.utc_offset_hours * 60 - offset) < 1.e-8,
                "UTC offset differs from selected YAML site " + std::to_string(id));
        columns.emplace(Column{i,j}, ColumnState{id, std::move(ctx)});
        if (diagnostics && !grid_file.empty()) {
            AllPrint() << "SUEWS_SITE " << i << ' ' << j << ' ' << id << '\n';
        }
    }
    Gpu::LaunchSafeGuard launch(true);
    batch = std::make_unique<Batch>();
    batch->offsets.resize(fields[QH].local_size());
    batch->sites.reserve(columns.size());
    batch->handles.reserve(columns.size());
    batch->forcing.resize(columns.size());
    batch->flux.resize(columns.size());
    for (MFIter mfi(fields[QH]); mfi.isValid(); ++mfi) {
        const Box& b = mfi.validbox();
        batch->offsets[mfi.LocalIndex()] = Long(batch->sites.size());
        // Box::index is x-fastest. Retain cell identity independently of
        // the order of creation by grid ID and of the number of local boxes.
        for (int j = b.smallEnd(1); j <= b.bigEnd(1); ++j) {
            for (int i = b.smallEnd(0); i <= b.bigEnd(0); ++i) {
                auto const& column = columns.at({i,j});
                batch->sites.push_back({i,j,column.grid_id});
                batch->handles.push_back(column.context.get());
            }
        }
    }
    require(batch->sites.size() == columns.size(), "incomplete surface batch");
    batch->input.resize(columns.size());
    batch->reply.resize(columns.size());
    if (diagnostics) { batch->trace.resize(columns.size()); }
    Print() << "SUEWS grid " << (grid_file.empty() ? std::to_string(grid_id) : grid_file)
            << ", z = " << height
            << " m, steps per interval = " << stride << ", feedback = " << feedback
            << ", workers per rank = " << workers << "\n";
}

void SuewsSurface::Lsm_Validate_LandMask (const iMultiFab* mask) const
{
    if (metgrid) {
        require(mask && mask->min(0) == 1 && mask->max(0) == 1,
                "Metgrid requires LANDMASK = 1 everywhere. Represent inland water in SUEWS fractions.");
    }
}

namespace {
// Only initialisation needs a diagnostic with variable data. Claim one record
// on failure and leave the full-precision formatting to the host.
struct TerrainError {
    enum { None, Node, Layers };
    int kind, i, j;
    Real z0, z1;

    void check (double height) const
    {
        if (kind == Node) {
            Abort("SUEWS: non-increasing near-surface heights at node " + column_id(i,j));
        }
        if (kind == Layers) {
            std::ostringstream msg;
            msg << std::setprecision(17) << "invalid layers or unbracketed measurement height at "
                << column_id(i,j) << ": centres " << z0 << ", " << z1
                << " m AGL, requested " << height << " m AGL";
            Abort("SUEWS: " + msg.str());
        }
    }

    AMREX_GPU_DEVICE
    void record (int code, int x, int y, Real lower = 0, Real upper = 0,
                 [[maybe_unused]] double height = 0) noexcept
    {
#ifdef AMREX_USE_GPU
        if (Gpu::Atomic::CAS(&kind, int(None), code) == None) {
            i = x;
            j = y;
            z0 = lower;
            z1 = upper;
        }
#else
        // Preserve immediate CPU failure without sharing a flag across SIMD lanes.
        TerrainError{code, x, y, lower, upper}.check(height);
#endif
    }
};

// Named functors keep CUDA extended lambdas out of private member functions.
// All kernel arguments are views or values, never the host SuewsSurface.
struct CheckTerrainNodes {
    Array4<const Real> z;
    TerrainError* error;

    AMREX_GPU_DEVICE
    void operator() (int i, int j, int k) const noexcept
    {
        // A positive mean depth alone can hide a crossed pair of grid surfaces.
        if (!(z(i,j,k) < z(i,j,k+1) && z(i,j,k+1) < z(i,j,k+2))) {
            error->record(TerrainError::Node, i, j);
        }
    }
};

struct CacheTerrain {
    Array4<const Real> z;
    Array4<Real> metric;
    double height;
    TerrainError* error;

    AMREX_GPU_DEVICE
    void operator() (int i, int j, int k) const noexcept
    {
        // ERF's four-node face means give volume per unit plan area
        // (detJ * nominal dz) directly in metres, even on a slope.
        const Real ground = Compute_Z_AtWFace(i,j,k,z);
        const Real top = Compute_Z_AtWFace(i,j,k+1,z);
        const Real depth = top - ground;
        const Real above = Compute_Z_AtWFace(i,j,k+2,z) - top;
        const Real z0 = depth/2;
        const Real z1 = depth + above/2;
        if (!(depth > 0 && above > 0 && Math::isfinite(z1) &&
              z0 <= height && height <= z1)) {
            error->record(TerrainError::Layers, i, j, z0, z1, height);
            return;
        }
        metric(i,j,k,BottomDepth) = depth;
        metric(i,j,k,UpperWeight) = (height - z0) / (z1 - z0);
    }
};
}

void SuewsSurface::init_terrain (const MultiFab& cons, const MultiFab& z_phys_nd)
{
    require(z_phys_nd.isDefined() && z_phys_nd.nComp() == 1 &&
            z_phys_nd.boxArray() == convert(cons.boxArray(), IntVect(1,1,1)) &&
            z_phys_nd.DistributionMap() == cons.DistributionMap() &&
            cons.DistributionMap() == drag.DistributionMap(),
            "expected nodal heights on the atmospheric grid");
    Gpu::LaunchSafeGuard launch(true);
    terrain.define(drag.boxArray(), drag.DistributionMap(), NumTerrainFields, IntVect(1,1,0));
    Gpu::DeviceScalar<TerrainError> error(TerrainError{});
    // Order each nodal check before its cell checks on the stream used by dataValue().
    for (MFIter mfi(terrain, MFItInfo().UseDefaultStream().DisableDeviceSync()); mfi.isValid(); ++mfi) {
        const auto z = z_phys_nd.const_array(mfi);
        Box nodes = surroundingNodes(mfi.validbox());
        nodes.setBig(2,2);
        require(z_phys_nd.box(mfi.index()).contains(nodes),
                "expected nodal heights on the atmospheric grid");
        nodes.setBig(2,0);
        ParallelFor(nodes, CheckTerrainNodes{z, error.dataPtr()});
        ParallelFor(mfi.validbox(), CacheTerrain{z, terrain.array(mfi), height, error.dataPtr()});
    }
    error.dataValue().check(height);
    terrain.FillBoundary(surface.periodicity());
}

// Operator split after microphysics. The exchange at t supplies the fluxes for
// (t,t+300], so no atmospheric step consumes a future rain accumulation.
void SuewsSurface::Advance_With_State (const int&, MultiFab& cons, MultiFab& u, MultiFab& v,
                                       MultiFab*, MultiFab*, const SurfacePrecipAccumulationSources& rain,
                                       const Real& elapsed, const Real& step_dt, const int& nstep,
                                       const bool, const MultiFab* z_phys_nd)
{
    BL_PROFILE("SuewsSurface::Advance");
    require(nstep == steps && std::abs(step_dt - dt) < 1.e-12 &&
            std::abs(elapsed - (steps+1.0)*dt) < 1.e-8 * std::max(1.0, double(elapsed)),
            "discontinuous clock or shortened step (check fixed_dt, restart and stop_time)");
    require(prescribed_rain.empty() ? (rain.rain.accum && rain.rain.native_to_kg_m2 > 0)
                                    : !rain.rain.accum,
            "exactly one precipitation source is required");

    if (metgrid && !terrain.isDefined()) {
        require(z_phys_nd != nullptr, "missing Metgrid nodal heights");
        init_terrain(cons, *z_phys_nd);
    }

    applied = feedback && steps >= stride;
    if (applied) { apply_fluxes(cons, u, v); }
    if (radiation) {
        MultiFab::Add(fields[SumSW], fields[SW], 0, 0, 1, 0);
        MultiFab::Add(fields[SumLW], fields[LW], 0, 0, 1, 0);
    }
    ++steps;
    if (steps % stride == 0) { exchange(cons, u, v, rain.rain); }
}

namespace {
using FluxError = SuewsSurface::Batch::FluxError;

struct ApplyCellFluxes {
    Array4<Real> s;
    Array4<const Real> x, y;
    Array4<Real> d;
    Array4<const Real> metric, qh, evap, us;
    Array4<Real> applied_rt, applied_rv, heat, water;
    bool metgrid;
    double dz, dt, cp;
    FluxError* error;

    AMREX_GPU_DEVICE
    void operator() (int i, int j, int k) const noexcept
    {
        const Real depth = metgrid ? metric(i,j,k,BottomDepth) : dz;
        const Real rho = s(i,j,k,Rho_comp);
        Real& rt = s(i,j,k,RhoTheta_comp);
        Real& rv = s(i,j,k,RhoQ1_comp);
        if (!(rho > 0 && rt > 0 && rv >= 0)) {
            // Keep the subsequent halo and face reads defined until abort.
            d(i,j,k,0) = 1;
            d(i,j,k,1) = 0;
            error->record(FluxError::Invalid, i, j);
            return;
        }
        const Real exner = getExnergivenRTh(rt, R_d/cp, rv/rho);
        const Real old_rt = rt, old_rv = rv;
        rt += dt * qh(i,j,k) / (depth * cp * exner);
        rv += dt * evap(i,j,k) / (depth * interval);
        if (!(rt > 0 && rv >= 0 && Math::isfinite(rt + rv))) {
            d(i,j,k,0) = 1;
            d(i,j,k,1) = 0;
            error->record(FluxError::Exhausted, i, j);
            return;
        }
        // Measure the actual conserved-state increments, including rounding.
        heat(i,j,k) += (rt - old_rt) * depth * cp * exner;
        water(i,j,k) += (rv - old_rv) * depth;
        // ERF reports conservative fluxes from the step just taken,
        // before the next exchange can replace the held QH and Evap.
        applied_rt(i,j,k) = (rt - old_rt) * depth / dt;
        applied_rv(i,j,k) = (rv - old_rv) * depth / dt;

        const Real speed = 0.5 * std::hypot(x(i,j,k) + x(i+1,j,k), y(i,j,k) + y(i,j+1,k));
        d(i,j,k,0) = rho;
        d(i,j,k,1) = rho * us(i,j,k)*us(i,j,k) / std::max(speed, Real(minimum_wind));
    }
};

struct ApplyFaceStress {
    Array4<const Real> d, metric;
    Array4<Real> face;
    int dir;
    bool metgrid;
    double dz, dt;
    FluxError* error;

    AMREX_GPU_DEVICE
    void operator() (int i, int j, int k) const noexcept
    {
        const int l = i - (dir == 0), m = j - (dir == 1);
        // DiffusionSrcForMom averages adjacent detJ values. ERF's
        // VelocityToMomentum averages the two densities separately.
        const Real depth = metgrid
            ? 0.5 * (metric(i,j,k,BottomDepth) + metric(l,m,k,BottomDepth)) : dz;
        const Real frac = (dt/depth) * (d(i,j,k,1) + d(l,m,k,1)) /
                                        (d(i,j,k,0) + d(l,m,k,0));
        if (!(frac >= 0 && frac <= 1)) {
            error->record(FluxError::Stress, i, j);
            return;
        }
        face(i,j,k) *= 1 - frac;
    }
};
}

void SuewsSurface::apply_fluxes (MultiFab& cons, MultiFab& u, MultiFab& v)
{
    BL_PROFILE("SuewsSurface::apply_fluxes");
    // Keep valid cells, local halo copies and both face passes in stream order.
    // FillBoundary still handles any synchronisation required for MPI.
#ifdef AMREX_USE_GPU
    Gpu::LaunchSafeGuard launch(true);
    Gpu::SingleStreamRegion single_stream;
    Gpu::NoSyncRegion no_sync;
#endif
    if (!(cons.nComp() > RhoQ1_comp && u.nComp() > 0 && v.nComp() > 0 &&
          cons.DistributionMap() == drag.DistributionMap() &&
          u.DistributionMap() == drag.DistributionMap() &&
          v.DistributionMap() == drag.DistributionMap())) {
        Abort("SUEWS: incompatible atmospheric fields for surface forcing");
    }
    for (MFIter mfi(drag); mfi.isValid(); ++mfi) {
        const Box cells = mfi.validbox();
        const int idx = mfi.index();
        const Box atmos = cons.box(idx);
        if (!(atmos.sameType(cells) && atmos.contains(cells) &&
              u.box(idx) == surroundingNodes(atmos, 0) &&
              v.box(idx) == surroundingNodes(atmos, 1))) {
            Abort("SUEWS: expected bottom cells and staggered velocity faces on the atmospheric grid");
        }
        const auto metric = metgrid ? terrain.const_array(mfi) : Array4<const Real>{};
        ParallelFor(cells, ApplyCellFluxes{
            cons.array(mfi), u.const_array(mfi), v.const_array(mfi), drag.array(mfi),
            metric, fields[QH].const_array(mfi), fields[Evap].const_array(mfi),
            fields[Ustar].const_array(mfi), applied_theta.array(mfi), applied_vapour.array(mfi),
            fields[HeatAdded].array(mfi), fields[WaterAdded].array(mfi), metgrid, dz, dt, cp,
            batch->flux_error.data()});
    }

    // Interpolate stress coefficient and dry density to each staggered face.
    // Velocity is the prognostic field passed to the next ERF step.
    drag.FillBoundary(surface.periodicity());
    for (int dir = 0; dir < 2; ++dir) {
        MultiFab& vel = dir == 0 ? u : v;
        Box face_domain = surroundingNodes(surface.Domain(), dir);
        // realbdy_bc_bxs_xy imposes the outer normal faces. Only
        // internal neighbours have filled drag and depth halos.
        if (metgrid) { face_domain.grow(dir,-1); }
        for (MFIter mfi(drag); mfi.isValid(); ++mfi) {
            const auto metric = metgrid ? terrain.const_array(mfi) : Array4<const Real>{};
            const Box faces = surroundingNodes(mfi.validbox(), dir) & face_domain;
            ParallelFor(faces, ApplyFaceStress{
                drag.const_array(mfi), metric, vel.array(mfi), dir, metgrid, dz, dt,
                batch->flux_error.data()});
        }
    }
    // Buffer::copyToHost synchronises this stream. The caller may use a
    // different stream immediately, even on steps without a land exchange.
    batch->flux_error.copyToHost()->check();
}

void SuewsSurface::exchange (const MultiFab& cons, const MultiFab& u, const MultiFab& v,
                             const SurfacePrecipAccumulationSource& source)
{
    BL_PROFILE("SuewsSurface::exchange");
    Gpu::LaunchSafeGuard launch(true);
    const int n = steps / stride;
    long calm = 0;
    require(prescribed_rain.empty() || n <= prescribed_rain.size(), "prescribed rainfall exhausted");
    const std::time_t end = epoch + static_cast<std::time_t>(n)*interval;
    const std::tm* stamp = std::gmtime(&end);
    require(stamp != nullptr, "end time outside calendar");
    const auto date = *stamp;
    if (!radiation) {
        require(n <= prescribed_sw.size(), "prescribed radiation series exhausted");
        fields[SW].setVal(prescribed_sw[n-1]);
        fields[LW].setVal(prescribed_lw[n-1]);
    }
    // One compact gather across all local boxes. No SUEWS handle or
    // unneeded vertical level crosses the host/device boundary.
    auto& b = *batch;
    if (b.sites.empty()) { return; }
    {
        BL_PROFILE("SuewsSurface::gather");
        for (MFIter mfi(fields[QH]); mfi.isValid(); ++mfi) {
            const auto& box = mfi.validbox();
            const auto offset_local = b.offsets[mfi.LocalIndex()];
            ParallelFor(box, Batch::Gather{
                box, b.input.data()+offset_local,
                cons.const_array(mfi), u.const_array(mfi), v.const_array(mfi),
                metgrid ? terrain.const_array(mfi) : Array4<const Real>{},
                source.accum ? source.accum->const_array(mfi) : Array4<const Real>{},
                fields[RainBase].array(mfi),
                fields[radiation ? SumSW : SW].const_array(mfi),
                fields[radiation ? SumLW : LW].const_array(mfi),
                dz, source.native_to_kg_m2, prescribed_rain.empty() ? 0.0 : prescribed_rain[n-1],
                radiation ? stride : 1, metgrid});
        }
    }
    {
        BL_PROFILE("SuewsSurface::forcingToHost");
        b.input.copyToHost();
    }
    {
        BL_PROFILE("SuewsSurface::prepare");
        for (std::size_t p = 0; p < b.sites.size(); ++p) {
            const auto& [i,j,id] = b.sites[p];
            const auto& a = b.input[p];
            if (a.status == Batch::Input::Status::lower) {
                Abort("SUEWS: invalid atmospheric state at " + column_id(i,j));
            }
            if (a.status == Batch::Input::Status::upper) {
                Abort("SUEWS: invalid second-layer state at " + column_id(i,j));
            }
            if (!(std::isfinite(a.wind + a.rh + a.tair + a.hpa + a.rain + a.sw + a.lw) &&
                  a.rh >= 0 && a.rain >= 0 && a.sw >= 0 && a.lw > 0)) {
                Abort("SUEWS: invalid forcing or decreasing rain accumulator at " + column_id(i,j));
            }
            // Regularise scalar forcing only. Stress still uses the resolved velocity.
            if (a.wind < minimum_wind) { ++calm; }
            b.forcing[p] = ErfSuewsForcing{
                date.tm_year + 1900, date.tm_yday + 1, date.tm_hour, date.tm_min,
                std::max(a.wind, minimum_wind), a.rh, a.tair, a.hpa, a.rain, a.sw, a.lw};
        }
    }
    {
        BL_PROFILE(n == 1 ? "SuewsSurface::cold_start" : "SuewsSurface::continuation");
        b.advance();
    }
    {
        BL_PROFILE("SuewsSurface::validate");
        for (std::size_t p = 0; p < b.sites.size(); ++p) {
            const auto& [i,j,id] = b.sites[p];
            const auto& a = b.input[p];
            const auto& out = b.flux[p];
            auto& answer = b.reply[p];
            for (double value : {out.qh, out.qe, out.qs, out.qn, out.qf, out.evap_mm, out.runoff_mm,
                                 out.tsurf_c, out.albedo, out.z0m, out.zdm, out.ustar, out.lw_up, out.sw_up}) {
                if (!std::isfinite(value) || value == -999) {
                    Abort("SUEWS: invalid adapter output at " + column_id(i,j));
                }
            }
            // Drag acts at the bottom centre, which must clear zdm + z0m.
            require(out.albedo >= 0 && out.albedo <= 1 && out.tsurf_c > -273.15 &&
                    out.ustar >= 0 && out.z0m > 0 && out.zdm + out.z0m < a.bottom_centre,
                    "invalid surface properties or forcing below roughness height");
            const double emitted = out.lw_up - (1 - emissivity)*a.lw;
            require(emitted > 0, "non-positive emitted longwave");
            answer.skin = std::pow(emitted/(emissivity*stefan_boltzmann), 0.25);
            answer.id = id;
            answer.flux = out;
        }
    }
    {
        BL_PROFILE("SuewsSurface::fluxesToDevice");
        b.reply.copyToDeviceAsync();
        // The following MFIter may distribute boxes over multiple streams.
        Gpu::streamSynchronize();
    }
    {
        BL_PROFILE("SuewsSurface::publish");
        for (MFIter mfi(fields[QH]); mfi.isValid(); ++mfi) {
            const auto& box = mfi.validbox();
            const auto begin = b.offsets[mfi.LocalIndex()];
            Batch::FieldViews a;
            for (int f = 0; f < Count; ++f) { a[f] = fields[f].array(mfi); }
            ParallelFor(box, Batch::Publish{
                box, b.input.data()+begin, b.reply.data()+begin,
                diagnostics ? b.trace.data()+begin : nullptr,
                cons.const_array(mfi), completed.values.array(mfi), a,
                Real(n)*interval, height, feedback, radiation});
        }
    }
    if (diagnostics) {
        b.trace.copyToHost();
        for (std::size_t p = 0; p < b.sites.size(); ++p) {
            const auto& site = b.sites[p];
            std::ostringstream line;
            line << std::setprecision(17) << "SUEWS_EXCHANGE " << n << ' ' << steps
                 << ' ' << site.i << ' ' << site.j << ' ' << date.tm_year + 1900
                 << ' ' << date.tm_yday + 1 << ' ' << date.tm_hour << ' ' << date.tm_min;
            for (int c = 0; c < trace_size; ++c) { line << ' ' << b.trace[p][c]; }
            AllPrint() << line.str() << '\n';
        }
    }
    if (calm) {
        AllPrint() << "SUEWS_WIND_FLOOR exchange=" << n << " local_columns=" << calm << "\n";
    }
}

// The adapter verifies the YAML digest, grid, version and native state. Bind
// that state to this host clock, geometry and coupling mode as well. Mapped
// runs leave the uniform grid_id slot at zero. Each i_j.json binds the actual
// ID and YAML bytes even before the first exchange, independent of MPI layout.
std::string SuewsSurface::restart_header (int version) const
{
    std::ostringstream os;
    os << "ERF_SUEWS_" << version << ' ' << !prescribed_rain.empty() << ' '
       << steps << ' ' << stride << ' ' << epoch << ' '
       << grid_id << ' ' << feedback << ' ' << radiation << ' '
       << std::setprecision(17) << dz << ' ' << cp << ' ' << surface.Domain();
    if (metgrid) {
        os << " Metgrid StaticFittedMesh " << height << ' '
           << surface.CellSize(0) << ' ' << surface.CellSize(1) << ' ' << radiation_stride;
    }
    if (version >= 3) {
        for (const auto& name : completed.names) { os << ' ' << name; }
        os << " applied_rhotheta applied_rhoqv";
    }
    return os.str();
}

void SuewsSurface::Write_Lsm_Restart (const std::string& dir) const
{
    for (const auto& [ij, column] : columns) {
        const auto [i,j] = ij;
        const auto path = dir + "/" + column_id(i,j) + ".json";
        char error[1024]{};
        check_call(erf_suews_save(column.context.get(), path.c_str(), error, sizeof error),
                   "save", i, j, error);
    }
    VisMF::Write(snapshot, dir + "/Exchange");
    ParallelDescriptor::Barrier();
    if (ParallelDescriptor::IOProcessor()) {
        std::ofstream os(dir + "/Header");
        os << restart_header(metgrid ? metgrid_restart_version : flat_restart_version)
           << '\n' << applied << '\n';
        os.close();
        require(os.good(), "cannot write restart header");
    }
}

void SuewsSurface::Read_Lsm_Restart (const std::string& dir, int host_step)
{
    require(steps == host_step, "Inconsistent SUEWS and ERF checkpoint clocks");
    std::ifstream is(dir + "/Header");
    std::string header;
    require(bool(std::getline(is, header)), "missing restart header");
    if (!metgrid && header == restart_header(2)) {
        // Version 2 has exactly the same prognostic state but no output
        // snapshot. Leave diagnostics missing until the next update.
        Print() << "SUEWS legacy restart: no saved exchange diagnostics\n";
    } else {
        require(header == restart_header(metgrid ? metgrid_restart_version : flat_restart_version),
                "incompatible restart header");
        require((is >> applied) && (!applied || (feedback && steps > stride)),
                "invalid applied-flux status");
        VisMF::Read(snapshot, dir + "/Exchange");
    }
    for (const auto& [ij, column] : columns) {
        const auto [i,j] = ij;
        const auto path = dir + "/" + column_id(i,j) + ".json";
        char error[1024]{};
        check_call(erf_suews_load(column.context.get(), path.c_str(), error, sizeof error),
                   "load", i, j, error);
    }
    Print() << "Restored SUEWS columns after " << steps << " atmospheric steps\n";
}
