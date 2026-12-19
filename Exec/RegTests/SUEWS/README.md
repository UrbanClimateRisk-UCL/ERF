# SUEWS as an external land surface library

This is an experimental coupling in the UrbanClimateRisk-UCL research repository.
One SUEWS instance represents the entire horizontal cell, including any water
in its land-cover mix. ERF never multiplies the returned fluxes by an urban
fraction. Noah-MP and SLUCM remain separate choices.

## Reproduce the experiment

Use Linux, a double precision CPU build, GNU Make, CMake, a C++20 compiler,
Python with PyYAML for verification, and the
[installed adapter](../../../Source/LandSurfaceModel/SUEWS/adapter/README.md)
for [unmodified SUEWS](https://github.com/UMEP-dev/SUEWS/commit/96351d9672e7ab38eeaa510fd7e1b98d3b8da52c).
The adapter's make targets take the source checkout as `SUEWS_ROOT`. **ERF
takes the installation prefix** containing `include/erf_suews.h` and
`lib/liberf_suews.so`. A prefix enables SUEWS on a fresh build. In a reused
CMake build, set `ERF_ENABLE_SUEWS=ON` or `OFF` explicitly. With GNU Make
use `USE_SUEWS=TRUE` or `FALSE`. The executable calls
the shared library directly. Python only prepares and checks the cases.

Run from the ERF root in a checkout with the adapter present. Set `work` to
a fresh absolute directory and `source` to the dedicated pinned SUEWS checkout
described in the adapter instructions. Use paths without spaces.

```sh
git submodule update --init Submodules/AMReX
adapter=Source/LandSurfaceModel/SUEWS/adapter
case_dir=Exec/RegTests/SUEWS
prefix="$work/prefix"
make -C "$adapter" SUEWS_ROOT="$source" PREFIX="$prefix" install example
kcl="$PWD/$adapter/target/kcl.yml"
uv venv "$work/venv"
uv pip install --python "$work/venv/bin/python" PyYAML
export PATH="$work/venv/bin:$PATH"

flags='-DCMAKE_CXX_FLAGS_RELEASE="-O0 -DNDEBUG"'
make -C "$case_dir" BUILD="$work/control" CMAKE_FLAGS="$flags"
make -C "$case_dir" BUILD="$work/host" SUEWS_ROOT="$prefix" CMAKE_FLAGS="$flags"
make -C "$case_dir" check BUILD="$work/host" KCL="$kcl" \
    BASELINE="$work/control/Exec/erf_exec" OUTPUT="$work/prescribed"
```

The control and host must use the same compiler and optimisation flags for
exact comparisons. The case GNUmakefile drives CMake's Unix Makefiles with
eight jobs. The existing ERF GNU Make route also accepts the prefix directly.

```sh
make -C Exec -j8 USE_MPI=FALSE USE_NETCDF=FALSE SUEWS_ROOT="$prefix"
make -C "$case_dir" check EXE="$PWD/Exec/ERF3d.gnu.TEST.SUEWS.ex" \
    KCL="$kcl" OUTPUT="$work/gnu"
```

For interactive radiation, make MPI and NetCDF available first. The two
additional submodules and the nested EKAT dependencies must be at the ERF
gitlinks. The case uses the bundled 224/256 g-point gas and cloud tables.

```sh
git submodule update --init Submodules/RRTMGP Submodules/ekat
git -C Submodules/ekat -c url.https://github.com/.insteadOf=git@github.com: \
    submodule update --init
make -C "$case_dir" BUILD="$work/rad" SUEWS_ROOT="$prefix" RRTMGP=ON \
    CMAKE_FLAGS='-DCMAKE_CXX_FLAGS_RELEASE="-O1 -DNDEBUG"'
make -C "$case_dir" check BUILD="$work/rad" RRTMGP=ON KCL="$kcl" \
    OUTPUT="$work/interactive"
make -C "$case_dir" ranks BUILD="$work/rad" KCL="$kcl" OUTPUT="$work/ranks"
```

The ranks test uses two MPI slots and prescribed radiation. Set `MPIEXEC`
to the local launcher with any required flags. It checks the native state
of all 64 columns after switching from two ranks to one at 450 s and the
128 subsequent exchanges against a continuous single-rank run.

Each check requires a new output directory. It contains the exact input deck,
dynamic linkage, run logs and native checkpoints. The `on` and `off` runs both
advance the library. The `none` run selects ERF's null land surface. The
`resumed` process reads `on/chk00225` during rain at 450 s. Deliberately
invalid cases must fail with the expected diagnostic.

## NVIDIA GPU execution

For a library, compiler or device change, see the
[CUDA upgrade checks](../../../Docs/sphinx_doc/CouplingToSUEWS.rst#check-a-cuda-upgrade)
for a two-worker restart and a paired London simulation.

ERF uses AMReX for the atmospheric update, extraction of near-surface
weather, and application of heat, water and momentum. Every 300 s each MPI
rank gathers its columns into one persistent buffer. It copies these inputs
to pinned host memory, advances the external library on the CPU, then
copies a compact set of results back to the device. Each step that applies
fluxes returns three integers for error reporting. Reading this status
completes the velocity updates before ERF reuses the fields. Diagnostic text
(`erf.suews.diagnostics=true`) requests an extra copy. The coupling
never transfers the three-dimensional atmosphere to the host.
NetCDF output and checkpoints have their own I/O costs.

Use the same installed library for both builds. Rebuild it from the pinned
source when the **host** architecture changes, for example from x86-64
to AArch64. A100 uses CUDA target 80 and H100 or GH200 uses target 90.
The example below selects the target explicitly so configuration can run
on a build host without a visible GPU. Use compatible C++, CUDA, MPI and
parallel NetCDF installations. The comparison also needs NumPy, netCDF4
and PyYAML. Run the check on a compute node with one visible NVIDIA GPU.

```bash
arch=80
nc="-DNETCDF_INCLUDES=$(nc-config --includedir) -DNETCDF_LIBRARIES_C=$(nc-config --libdir)/libnetcdf.so"
make -C "$case_dir" BUILD="$work/cpu" SUEWS_ROOT="$prefix" NETCDF=ON \
    CMAKE_FLAGS="$nc -DERF_ENABLE_TINY_PROFILE=ON"
make -C "$case_dir" BUILD="$work/cuda" SUEWS_ROOT="$prefix" NETCDF=ON \
    CMAKE_FLAGS="$nc -DERF_ENABLE_TINY_PROFILE=ON -DERF_ENABLE_CUDA=ON -DAMReX_CUDA_ARCH=$arch -DCMAKE_CUDA_ARCHITECTURES=$arch"
make -C "$case_dir" check-accelerator KCL="$kcl" \
    EXE="$work/cpu/Exec/erf_exec" GPU_EXE="$work/cuda/Exec/erf_exec" \
    OUTPUT="$work/compare-cuda"
```

The test runs the mapped sounding and a separate Metgrid case with rain,
terrain and multiple boxes on one MPI rank. It requires the CUDA start-up
message and uses device memory with managed allocation disabled. The
initial AMReX memory pool is 256 MiB and can grow. The test checks
the forcing, fluxes and atmospheric response, switches feedback off, and
restarts during an unfinished exchange. The [test](check_accelerator.py)
sets an absolute floor for each continuous field and a relative tolerance
of 10⁻⁸ for short CPU versus GPU comparisons. It requires matching clocks,
site identities and metadata, and exact continuation of the CUDA run.
A separate copy of the flat checkpoint imposes excessive stress. It must
stop the first resumed step with a SUEWS diagnostic on both backends.
Use fresh output directories. Pass `RRTMGP=ON` to both builds and the
check to test interactive radiation with the additional dependencies above.

If you use ERF's GNU Make build, also check its CUDA link after a toolchain
change. Start in a clean ERF checkout with the same AMReX submodule,
library prefix and architecture as above. Check the executable selected
by the build against the installed library before repeating the comparison.

```bash
make -C Exec -j4 USE_SUEWS=TRUE SUEWS_ROOT="$prefix" USE_CUDA=TRUE \
    CUDA_ARCH="$arch" USE_NETCDF=TRUE USE_MPI=TRUE COMP=gnu PRECISION=DOUBLE
ldd Exec/ERF3d.gnu.TEST.MPI.CUDA.NC.SUEWS.ex | grep -F "$prefix/lib/liberf_suews.so"
```

The adapter uses one CPU worker per MPI rank by default. With a matching
worker-enabled library, set `erf.suews.workers` to parallelise the column
updates within a rank. Reserve that many CPUs per rank and check the MPI
binding. The adapter rejects requests above the available CPU count.
Pass `WORKERS=2` to `check-map` or `check-accelerator` to compare with
the default and restart with a single worker. Use a fresh `OUTPUT` for
each test. An installation with only the scalar ABI accepts one worker.

Use `tiny_profiler.print_threshold=0` to see the full timing breakdown.
The `SuewsSurface::create_columns` timer covers opening the sites during
initialisation. At run time, `SuewsSurface::exchange` includes `gather`, `forcingToHost`, `prepare`,
`library`, `validate`, `fluxesToDevice` and `publish`.
The `cold_start` and `continuation` timers separate the first library
call from subsequent calls. `SuewsSurface::apply_fluxes` runs on
atmospheric steps. Asynchronous
device work can be charged to a later synchronisation. Compare elapsed
times for identical domains, output schedules and simulated durations.
Do not add nested timers or interpret the [standalone library benchmark](../SUEWS_Cost)
as end-to-end speed.

## Forcing and feedback

The 4 × 4 × 8 periodic test has 80 m layers and a moist lower layer with a
dry cap. The test also sets a zero rain flux at the top boundary.
The shallow atmosphere is a numerical test. Its radiation and weather are
unsuitable for site evaluation. The mixed-cover KCL example uses grid 1,
a 40 m forcing height, UTC and the supplied-longwave physics option. The
script verifies these site coordinates in the resolved YAML. For other
sites the operator must keep `erf.suews.height` and `erf.suews.utc_offset_minutes`
(default 0) equal to the selected site's z and standard time offset. ERF checks the ABI version before creating handles, then checks
both quantities with `erf_suews_metadata`. On a flat periodic grid the forcing
height must equal half the cell thickness.

With Kessler, set `erf.kessler_closed_rain_top=true`. This sets only the top
sedimentation flux to zero. Otherwise a wet top layer can act as a donor
above the domain. The switch defaults to false for existing configurations.
On a flat periodic grid, you can also use `Kessler_NoRain` with `erf.suews.rain_mm`, one finite
non-negative depth per 300 s interval starting at the original time origin.
This represents an external water input to land. The two sources cannot be
combined. See the [tower experiments](../SUEWS_UK/README.md).

Set `erf.land_surface_model=SUEWS`. Use one all-land, fully compressible
level with full-height boxes, an unforced bottom SlipWall and end-of-step
microphysics. Separate building or forest drag, MOST, single precision, HIP and
SYCL are unsupported. Start on a UTC five-minute boundary and
choose a constant `erf.fixed_dt` dividing 300 s. A shortened last step is
rejected. A partial interval can be checkpointed.

The flat test is horizontally periodic. The
[regional London case](../SUEWS_London/README.md) uses a non-periodic
Metgrid domain with real boundary planes from WPS, static fitted terrain
and active Kessler sedimentation. Every WPS land mask must be 1. Use
SUEWS fractions for inland water. The two lowest cell centres must
bracket the forcing height above ground in every column.

Choose exactly one of `erf.suews.grid_id` (one site across the domain)
and `erf.suews.grid_file` (NetCDF integer `suews_grid_id(y,x)`).
Supply a resolved YAML containing the selected sites or, with the map,
a path with one `{grid_id}` placeholder. Each column has independent
state even if multiple cells select the same ID. The ERF side reads
and distributes the static map. The library has no ERF grid dependency.

After each 300 s ERF averages the opposing staggered velocities.
On the fitted mesh it interpolates wind components, temperature, pressure
and mixing ratio in physical height before computing wind speed and humidity.
The flat case uses bottom-cell values directly. ERF's moist equation
of state gives air temperature and pressure. Vapour mixing ratio gives
vapour pressure and relative humidity over liquid. The ABI receives m/s,
percent, °C, hPa, the difference in the typed Kessler accumulation in mm,
and mean incident SW and LW in W/m². The timestamp is the local standard
time at the end of the interval. The first call here is 11:50.

With `erf.suews.feedback=true`, the next 300 s consume these held fluxes in
an operator-split update after microphysics. The first interval has zero
land forcing. The last returned fluxes remain pending for continuation.
For each atmospheric step of duration Δt the bottom cell receives

```text
Δ(ρd θ)  = Δt QH / (Δz cp Π)
Δ(ρd qv) = Δt Evap / (300 Δz)
```

Δz is the local layer volume per unit plan area. Π is the local pre-update
Exner function. Evap is signed interval water
depth in mm, equivalent to kg/m². QE is the latent energy diagnostic.
Applying QE separately, adding QF again or removing rain again would
double count transfers. SUEWS supplies friction velocity. ERF interpolates
ρd u★² / max(|U|, 0.01 m/s) and ρd to each horizontal face and applies drag opposing its
velocity. The host floors scalar forcing at the registered minimum of
0.01 m/s and reports the local count as `SUEWS_WIND_FLOOR`. Exactly
stationary air receives no momentum. A step that would reverse
a face velocity through drag is rejected. No second surface-layer stress
or scalar flux is applied.

For `erf.radiation_model=None`, specify one pair of interval means per
exchange in `erf.suews.sw_down` and `erf.suews.lw_down`. For RRTMGP omit these
arrays, set `erf.rad_freq_in_steps=1`, `erf.rad_nvar=64`,
`erf.rad_t_sfc` in K and `erf.suews.initial_albedo`. Metgrid can also
refresh radiation once per complete exchange, for example every 30 steps
at 10 s. The first solve starts at time zero. The default RRTMGP
pool was too small for the short test column. The coupling requires a
multiplier of at least 32. ERF averages the live downwelling fields and
owns atmospheric radiative heating. The next radiation call uses broadband
albedo in all four bands and the effective temperature
`[(LW↑ − (1 − ε) LW↓)/(ε σ)]^(1/4)`, with ERF's default ε = 0.98. This
grey-body approximation distinguishes outgoing radiation from aerodynamic
Ts. RRTMGP calculates its own spectral fluxes. No upward flux or net
radiation is added directly to the atmosphere. With feedback disabled,
skin temperature and albedo stay at their initial values.

## Surface output

Use ERF's standard 2D streams. The [field reference](../../../Docs/sphinx_doc/plotfiles/Plotfile2DReference.rst)
lists all 32 exchange fields and their units. For the 2 s step in this
short case, add the following lines to a copy of `inputs` and change
`erf.suews.diagnostics` to `false` to disable the optional text trace.

```text
erf.plot2d_int_1 = 150
erf.plot2d_file_1 = surface
erf.plotfile2d_type_1 = netcdf
erf.plot2d_vars_1 = suews_exchange_time suews_qh suews_qe suews_evap_mm suews_qh_applied
```

The first exchange is in `surface00150_d01.nc`. The heat input in
`surface00300_d01.nc` comes from the first exchange. Use `amrex` in
place of `netcdf` to select native AMReX plotfiles with the same fields.

With MPI, parallel NetCDF-C, NumPy and netCDF4 for Python, run the
following test from the ERF root using the variables defined above.
The test uses two MPI slots and the default `mpiexec` launcher unless
`MPIEXEC` is set.

```sh
make -C "$case_dir" BUILD="$work/netcdf" SUEWS_ROOT="$prefix" NETCDF=ON
make -C "$case_dir" check-output BUILD="$work/netcdf" KCL="$kcl" OUTPUT="$work/output-check"
make -C "$case_dir" check-map BUILD="$work/netcdf" KCL="$kcl" OUTPUT="$work/map-check"
make -C "$case_dir" check-metgrid BUILD="$work/netcdf" KCL="$kcl" OUTPUT="$work/terrain-check"
```

This checks the AMReX and NetCDF fields and metadata, the initial fill,
held values between exchanges, the last applied conservative fluxes,
large negative heat increments, coordinates across boxes, and restart on
a different number of ranks. The [London example](../../../Docs/sphinx_doc/CouplingToSUEWS.rst)
uses a 10 s atmospheric step and writes every 30 steps. The map test
also checks malformed dimensions, missing values, remapping and site
digests. The Metgrid test constructs two weather records and deliberately
supersaturates a layer to produce rain. Use `RRTMGP=ON` with its matching
build to test radiation cadence, held fields and a mid-exchange restart.

## Restart and checks

ERF checkpoints hold the previous rain accumulation, held fluxes,
radiative properties, partial radiation sums and measured heat and water
increments. Each `suews_restart/i_j.json` stores one native column.
Version 3 adds the completed exchange and last applied conservative
fluxes in an AMReX MultiFab under `suews_restart/Exchange`. Version 2
checkpoints lack these diagnostics. On recovery the exchange fields are
missing until the next exchange and the step fluxes until the next
applied update.
Regional version 4 also records the sampling height, horizontal spacing
and radiation stride. The header binds the state to the step, clock, grid,
geometry and feedback mode. Resume with the same YAML, time origin, radiation inputs and solver
settings. The adapter checks the YAML digest and native state. Missing or
incompatible column state is fatal.

Set `erf.suews.diagnostics=true` for one `SUEWS_EXCHANGE` row per column per
exchange. [check.py](check.py) defines the field order. Heat (J/m²) and water
(kg/m²) measure the just-completed atmospheric updates. QH, QE, Evap and
u★ belong to the newly returned fluxes. The script checks the midpoint and
full interval against the previous exchange within 1e-5 J/m² and 1e-11
kg/m². The surface energy and radiation tolerances are 1e-8 W/m². The
atmospheric column balance checks vapour, cloud water and rain storage
plus fallen rain less applied evaporation within 1e-7 kg/m². This excludes
land storage, checked separately in the adapter's SuPy comparison.

The test requires exact agreement between the no-LSM and feedback-off
atmospheric fields. It also compares every resumed exchange, final
conserved fields, face velocities, rain, valid base-state cells, twelve
LSM fields and all native snapshots with the uninterrupted run.
Reconstructed base-state ghost cells and job metadata are excluded.
