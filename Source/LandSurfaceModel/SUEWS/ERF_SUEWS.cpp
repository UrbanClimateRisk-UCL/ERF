#include <ERF_SUEWS.H>
#include <ERF_EOS.H>
#include <ERF_EpochTime.H>
#include <ERF_MicrophysicsUtils.H>
#ifdef ERF_USE_NETCDF
#include <ERF_NCInterface.H>
#endif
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
#if defined(AMREX_USE_GPU) || defined(AMREX_USE_FLOAT)
    Abort("SUEWS requires a double precision CPU build");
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

    auto create_column = [&](int i, int j, int id, const std::string& path) {
        char error[1024]{};
        Context ctx(erf_suews_create(path.c_str(), id, interval, error, sizeof error),
                    erf_suews_destroy);
        if (!ctx) {
            Abort("SUEWS create failed at " + column_id(i,j) + " for grid " +
                  std::to_string(id) + " in " + path + ": " + error);
        }
        ErfSuewsMetadata meta{};
        check_call(erf_suews_metadata(ctx.get(), &meta, error, sizeof error),
                   "metadata", i, j, error);
        require(std::abs(meta.height_m - height) < 1.e-8,
                "height differs from selected YAML site " + std::to_string(id));
        require(std::abs(meta.utc_offset_hours * 60 - offset) < 1.e-8,
                "UTC offset differs from selected YAML site " + std::to_string(id));
        columns.emplace(Column{i,j}, ColumnState{id, std::move(ctx)});
    };

    if (grid_file.empty()) {
        for (MFIter mfi(fields[QH]); mfi.isValid(); ++mfi) {
            LoopOnCpu(mfi.validbox(), [&](int i, int j, int) {
                create_column(i, j, grid_id, yaml);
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
                create_column(i, j, id, path);
                // Keep SUEWS_EXCHANGE rows unchanged. Site selection is static.
                if (diagnostics) { AllPrint() << "SUEWS_SITE " << i << ' ' << j << ' ' << id << '\n'; }
            }
        }
    }
    Print() << "SUEWS grid " << (grid_file.empty() ? std::to_string(grid_id) : grid_file)
            << ", z = " << height
            << " m, steps per interval = " << stride << ", feedback = " << feedback << "\n";
}

void SuewsSurface::Lsm_Validate_LandMask (const iMultiFab* mask) const
{
    if (metgrid) {
        require(mask && mask->min(0) == 1 && mask->max(0) == 1,
                "Metgrid requires LANDMASK = 1 everywhere. Represent inland water in SUEWS fractions.");
    }
}

void SuewsSurface::init_terrain (const MultiFab& cons, const MultiFab& z_phys_nd)
{
    require(z_phys_nd.isDefined() && z_phys_nd.nComp() == 1 &&
            z_phys_nd.boxArray() == convert(cons.boxArray(), IntVect(1,1,1)) &&
            z_phys_nd.DistributionMap() == cons.DistributionMap(),
            "expected nodal heights on the atmospheric grid");
    terrain.define(drag.boxArray(), drag.DistributionMap(), NumTerrainFields, IntVect(1,1,0));
    for (MFIter mfi(terrain); mfi.isValid(); ++mfi) {
        const auto z = z_phys_nd.const_array(mfi);
        const auto metric = terrain.array(mfi);
        // A positive mean depth alone can hide a crossed pair of grid surfaces.
        Box nodes = surroundingNodes(mfi.validbox());
        nodes.setBig(2,0);
        LoopOnCpu(nodes, [&](int i, int j, int k) {
            if (!(z(i,j,k) < z(i,j,k+1) && z(i,j,k+1) < z(i,j,k+2))) {
                Abort("SUEWS: non-increasing near-surface heights at node " + column_id(i,j));
            }
        });
        LoopOnCpu(mfi.validbox(), [&](int i, int j, int k) {
            // ERF's four-node face means give volume per unit plan area
            // (detJ * nominal dz) directly in metres, even on a slope.
            const Real ground = Compute_Z_AtWFace(i,j,k,z);
            const Real top = Compute_Z_AtWFace(i,j,k+1,z);
            const Real depth = top - ground;
            const Real above = Compute_Z_AtWFace(i,j,k+2,z) - top;
            const Real z0 = depth/2;
            const Real z1 = depth + above/2;
            if (!(depth > 0 && above > 0 && std::isfinite(z1) &&
                  z0 <= height && height <= z1)) {
                std::ostringstream msg;
                msg << std::setprecision(17) << "invalid layers or unbracketed measurement height at "
                    << column_id(i,j) << ": centres " << z0 << ", " << z1
                    << " m AGL, requested " << height << " m AGL";
                Abort("SUEWS: " + msg.str());
            }
            metric(i,j,k,BottomDepth) = depth;
            metric(i,j,k,UpperWeight) = (height - z0) / (z1 - z0);
        });
    }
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

void SuewsSurface::apply_fluxes (MultiFab& cons, MultiFab& u, MultiFab& v)
{
    for (MFIter mfi(drag); mfi.isValid(); ++mfi) {
        const auto s = cons.array(mfi);
        const auto x = u.const_array(mfi);
        const auto y = v.const_array(mfi);
        const auto d = drag.array(mfi);
        const auto metric = metgrid ? terrain.const_array(mfi) : Array4<const Real>{};
        const auto qh = fields[QH].const_array(mfi);
        const auto evap = fields[Evap].const_array(mfi);
        const auto us = fields[Ustar].const_array(mfi);
        const auto applied_rt = applied_theta.array(mfi);
        const auto applied_rv = applied_vapour.array(mfi);
        const auto heat = fields[HeatAdded].array(mfi);
        const auto water = fields[WaterAdded].array(mfi);
        LoopOnCpu(mfi.validbox(), [&](int i, int j, int k) {
            const Real depth = metgrid ? metric(i,j,k,BottomDepth) : dz;
            const Real rho = s(i,j,k,Rho_comp);
            Real& rt = s(i,j,k,RhoTheta_comp);
            Real& rv = s(i,j,k,RhoQ1_comp);
            require(rho > 0 && rt > 0 && rv >= 0, "invalid state before surface forcing");
            const Real exner = getExnergivenRTh(rt, R_d/cp, rv/rho);
            const Real old_rt = rt, old_rv = rv;
            rt += dt * qh(i,j,k) / (depth * cp * exner);
            rv += dt * evap(i,j,k) / (depth * interval);
            require(rt > 0 && rv >= 0 && std::isfinite(rt + rv),
                    "surface forcing exhausted bottom cell heat or vapour");
            // Measure the actual conserved-state increments, including rounding.
            heat(i,j,k) += (rt - old_rt) * depth * cp * exner;
            water(i,j,k) += (rv - old_rv) * depth;
            // ERF reports conservative fluxes from the step just taken,
            // before the next exchange can replace the held QH and Evap.
            applied_rt(i,j,k) = (rt - old_rt) * depth / dt;
            applied_rv(i,j,k) = (rv - old_rv) * depth / dt;

            const Real speed = 0.5 * std::hypot(x(i,j,k) + x(i+1,j,k), y(i,j,k) + y(i,j+1,k));
            d(i,j,k,0) = rho;
            d(i,j,k,1) = rho * us(i,j,k)*us(i,j,k) / std::max(speed, minimum_wind);
        });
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
            const auto d = drag.const_array(mfi);
            const auto metric = metgrid ? terrain.const_array(mfi) : Array4<const Real>{};
            const auto face = vel.array(mfi);
            const Box faces = surroundingNodes(mfi.validbox(), dir) & face_domain;
            LoopOnCpu(faces, [&](int i, int j, int k) {
                const int l = i - (dir == 0), m = j - (dir == 1);
                // DiffusionSrcForMom averages adjacent detJ values. ERF's
                // VelocityToMomentum averages the two densities separately.
                const Real depth = metgrid
                    ? 0.5 * (metric(i,j,k,BottomDepth) + metric(l,m,k,BottomDepth)) : dz;
                const Real frac = (dt/depth) * (d(i,j,k,1) + d(l,m,k,1)) /
                                                (d(i,j,k,0) + d(l,m,k,0));
                require(frac >= 0 && frac <= 1, "unstable surface stress, reduce fixed_dt");
                face(i,j,k) *= 1 - frac;
            });
        }
    }
}

void SuewsSurface::exchange (const MultiFab& cons, const MultiFab& u, const MultiFab& v,
                             const SurfacePrecipAccumulationSource& source)
{
    BL_PROFILE("SuewsSurface::exchange");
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
    for (MFIter mfi(fields[QH]); mfi.isValid(); ++mfi) {
        const auto s = cons.const_array(mfi);
        const auto x = u.const_array(mfi);
        const auto y = v.const_array(mfi);
        const auto metric = metgrid ? terrain.const_array(mfi) : Array4<const Real>{};
        const auto rain = source.accum ? source.accum->const_array(mfi) : Array4<const Real>{};
        const auto result = completed.values.array(mfi);
        std::array<Array4<Real>, Count> a;
        for (int f = 0; f < Count; ++f) { a[f] = fields[f].array(mfi); }
        LoopOnCpu(mfi.validbox(), [&](int i, int j, int k) {
            const Real rho = s(i,j,k,Rho_comp), rt = s(i,j,k,RhoTheta_comp);
            require(rho > 0 && rt > 0 && s(i,j,k,RhoQ1_comp) >= 0, "invalid atmospheric state");
            Real qv = s(i,j,k,RhoQ1_comp)/rho;
            Real temperature = getTgivenRandRTh(rho, rt, qv);
            Real hpa = getPgivenRTh(rt, qv) / 100;
            Real u_sum = x(i,j,k) + x(i+1,j,k);
            Real v_sum = y(i,j,k) + y(i,j+1,k);
            if (metgrid) {
                const Real rho1 = s(i,j,k+1,Rho_comp), rt1 = s(i,j,k+1,RhoTheta_comp);
                const Real rv1 = s(i,j,k+1,RhoQ1_comp);
                require(rho1 > 0 && rt1 > 0 && rv1 >= 0 && std::isfinite(rho1 + rt1 + rv1),
                        "invalid second-layer state at " + column_id(i,j));
                const Real qv1 = rv1/rho1;
                const Real weight = metric(i,j,k,UpperWeight);
                const auto blend = [weight](Real lower, Real upper) {
                    return (1 - weight) * lower + weight * upper;
                };
                // Interpolate primitive fields at fixed AGL before deriving RH
                // and speed. The common 1/2 for both face sums is applied below.
                temperature = blend(temperature, getTgivenRandRTh(rho1, rt1, qv1));
                hpa = blend(hpa, getPgivenRTh(rt1, qv1) / 100);
                qv = blend(qv, qv1);
                u_sum = blend(u_sum, x(i,j,k+1) + x(i+1,j,k+1));
                v_sum = blend(v_sum, y(i,j,k+1) + y(i,j+1,k+1));
            }
            const Real rh = 100 * hpa * qv / ((1/RvoRd + qv) * erf_esatw(temperature));
            const Real cumulative = prescribed_rain.empty() ? rain(i,j,k) * source.native_to_kg_m2
                                      : a[RainBase](i,j,k) + prescribed_rain[n-1];
            ErfSuewsForcing in{};
            in.year = date.tm_year + 1900;
            in.doy = date.tm_yday + 1;
            in.hour = date.tm_hour;
            in.minute = date.tm_min;
            in.wind_ms = 0.5 * std::hypot(u_sum, v_sum);
            // Regularise scalar forcing only. Face stresses still act on
            // the resolved velocity, so calm air acquires no momentum.
            if (in.wind_ms < minimum_wind) {
                in.wind_ms = minimum_wind;
                ++calm;
            }
            in.rh_pct = rh;
            in.tair_c = temperature - 273.15;
            in.pressure_hpa = hpa;
            in.rain_mm = prescribed_rain.empty() ? cumulative - a[RainBase](i,j,k)
                                                  : prescribed_rain[n-1];
            in.sw_down = radiation ? a[SumSW](i,j,k)/stride : a[SW](i,j,k);
            in.lw_down = radiation ? a[SumLW](i,j,k)/stride : a[LW](i,j,k);
            require(std::isfinite(in.wind_ms + rh + temperature + hpa + in.rain_mm +
                                  in.sw_down + in.lw_down) &&
                    rh >= 0 && in.rain_mm >= 0 && in.sw_down >= 0 && in.lw_down > 0,
                    "invalid forcing or decreasing rain accumulator at " + column_id(i,j));

            ErfSuewsFlux out{};
            char error[1024]{};
            const auto& column = columns.at({i,j});
            const int rc = erf_suews_step(column.context.get(), &in, &out, error, sizeof error);
            check_call(rc, "step", i, j, error);
            for (double value : {out.qh, out.qe, out.qs, out.qn, out.qf, out.evap_mm, out.runoff_mm,
                                 out.tsurf_c, out.albedo, out.z0m, out.zdm, out.ustar, out.lw_up, out.sw_up}) {
                require(std::isfinite(value) && value != -999, "invalid adapter output at " + column_id(i,j));
            }
            // Drag acts on layer 0. Its centre and the (higher or equal)
            // measurement height must both clear displacement plus roughness.
            const Real bottom_centre = (metgrid ? metric(i,j,k,BottomDepth) : dz) / 2;
            require(out.albedo >= 0 && out.albedo <= 1 && out.tsurf_c > -273.15 &&
                    out.ustar >= 0 && out.z0m > 0 && out.zdm + out.z0m < bottom_centre,
                    "invalid surface properties or forcing below roughness height");

            // Snapshot the completed interval before resetting its integrals.
            // Even when radiation feedback is off the diagnosed radiative
            // temperature is distinct from the temperature used by RRTMGP.
            const double emitted = out.lw_up - (1 - emissivity)*in.lw_down;
            require(emitted > 0, "non-positive emitted longwave");
            const double skin = std::pow(emitted/(emissivity*stefan_boltzmann), 0.25);
            // Applied integrals and conserved states are always for layer 0.
            const double row[] = {
                in.wind_ms, in.rh_pct, in.tair_c, in.pressure_hpa,
                in.rain_mm, in.sw_down, in.lw_down,
                out.qh, out.qe, out.evap_mm, out.ustar, out.tsurf_c, out.albedo,
                a[HeatAdded](i,j,k), a[WaterAdded](i,j,k), rt, s(i,j,k,RhoQ1_comp),
                cumulative, out.qn, out.qf, out.qs, out.runoff_mm, out.sw_up, out.lw_up,
                double(n)*interval, double(column.grid_id), height, double(feedback),
                a[HeatAdded](i,j,k)/interval, out.z0m, out.zdm, skin
            };
            static_assert(std::size(row) == n_exchange);
            for (int c = 0; c < n_exchange; ++c) { result(i,j,k,c) = row[c]; }

            if (diagnostics) {
                std::ostringstream line;
                line << std::setprecision(17) << "SUEWS_EXCHANGE " << n << ' ' << steps
                     << ' ' << i << ' ' << j << ' ' << in.year << ' ' << in.doy
                     << ' ' << in.hour << ' ' << in.minute;
                for (int c = 0; c < trace_size; ++c) { line << ' ' << row[c]; }
                AllPrint() << line.str() << '\n';
            }
            a[RainBase](i,j,k) = cumulative;
            a[QH](i,j,k) = out.qh;
            a[Evap](i,j,k) = out.evap_mm;
            a[Ustar](i,j,k) = out.ustar;
            if (feedback || !radiation) {
                a[Tskin](i,j,k) = skin;
                a[Albedo](i,j,k) = out.albedo;
            }
            a[SumSW](i,j,k) = a[SumLW](i,j,k) = 0;
            a[HeatAdded](i,j,k) = a[WaterAdded](i,j,k) = 0;
        });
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
