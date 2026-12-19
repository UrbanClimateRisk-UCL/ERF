.. _CouplingToSUEWS:

Coupling to SUEWS
=================

At 12:00 UTC in the :ref:`London example <SUEWSLondon>`, SUEWS returns
a sensible heat flux (QH) of 237.73 W m⁻². By 12:05 ERF has added
71,320 J m⁻² to the lowest atmospheric layer. Find both values in the
:ref:`two consecutive NetCDF files <SUEWSOutput>` written by ERF.

.. figure:: figures/erf_suews_exchange.svg
   :alt: ERF passes meteorological forcing down through its adapter to SUEWS.
         Heat, water vapour and momentum feedback travel back up to ERF.
   :width: 100%
   :align: center

   London KSSW on 17 August 2012. Forcing travels down the left side
   and feedback travels up the right. Select the figure to enlarge it.

How the models exchange data
----------------------------

Set ``erf.land_surface_model = SUEWS`` in an ERF build with SUEWS enabled.
The UCL research version of ERF calls the Surface Urban Energy and Water
Balance Scheme (SUEWS) through its land surface interface. This experimental
scheme keeps one independent SUEWS state per horizontal cell. The fluxes
cover the whole cell, including vegetation and water. Weighting them again by the
urban fraction would double count some surfaces. ERF calls the library
through a C interface. Python prepares the case and scores the output
outside the time loop.

Every 300 s ERF samples wind, air temperature, relative humidity and
pressure at the configured height. It sends the interval end time, these four
values, mean downwelling shortwave and longwave radiation and accumulated
rain depth. The ERF adapter advances SUEWS and returns 14 quantities.

With ``erf.suews.feedback = true``, ERF holds the new fluxes over the
**next** 300 s. Sensible heat warms or cools the air. Signed evaporation
changes water vapour. Friction velocity sets the drag opposing the
wind. Latent heat flux (QE) is a diagnostic. Applying it again would count evaporation twice.
The first interval has no surface feedback. ERF saves the pending fluxes
in its checkpoints. The tower case prescribes incoming radiation.
With feedback enabled and interactive RRTMGP radiation, ERF also uses
albedo and the radiative temperature inferred from outgoing longwave
radiation.

.. _SUEWSLondon:

Run the London tower example
----------------------------

The King's College London tower (KSSW) is ``UK-KCL`` in the case scripts.
ERF runs a flat, periodic grid of 4 × 4 identical columns. The first cell
centre is at the tower height of 50.3 m. ERF takes 30 steps of 10 s per
exchange and nudges horizontal winds and potential temperature towards
tower-based profiles. These columns represent one site in an idealised
atmosphere. This configuration uses one flat, all-land grid
without refinement, periodic horizontal boundaries, Kessler microphysics and an
unforced lower slip wall. The wall prevents a second surface flux from
being applied. For spatially varying terrain and surface properties, see
:ref:`SUEWSRegion`. See the
`short regression case <https://github.com/UrbanClimateRisk-UCL/ERF/tree/development/Exec/RegTests/SUEWS>`_
for the detailed restrictions.

Build the library and ERF
~~~~~~~~~~~~~~~~~~~~~~~~~

Use Linux with Git, Bash, GNU Make, coreutils, sed, GCC with C++20 and
Fortran support, binutils, CMake 3.20 or later, Rust and Cargo with
lockfile v4 support, uv, curl and unzip. This example uses a double
precision CPU build with MPI and parallel NetCDF-C. Load matching MPI
and NetCDF modules, including ``nc-config``, ``netcdf_par.h`` and
``libnetcdf.so``. Start in an empty writable directory with
no spaces in its path. Save the blocks in order in a single script
and run it with Bash, or start a fresh Bash subshell for the example.
It exits on the first error. The commands use the UCL ``development``
branch by default. Set ``ERF_BRANCH`` first to try a feature branch.

Keep the printed ``RUN`` directory for the tower data, ERF build and results.
Also keep the ERF checkout. The adapter writes its source link and test
YAML under ``$ADAPTER/target``, the default Cargo build directory.

.. code-block:: bash

   set -eo pipefail
   git clone --depth 1 --branch "${ERF_BRANCH:-development}" \
       https://github.com/UrbanClimateRisk-UCL/ERF.git
   cd ERF
   git submodule update --init Submodules/AMReX

   RUN=$(mktemp -d "$(dirname "$PWD")/london.XXXXXXXX")
   echo "$RUN"
   SRC="$RUN/SUEWS"
   PREFIX="$RUN/prefix"
   ADAPTER=Source/LandSurfaceModel/SUEWS/adapter
   CASE=Exec/RegTests/SUEWS_UK
   EXE="$RUN/build/Exec/erf_exec"

The next block reads the verified revision from ``SUEWS_REVISION``.
The SUEWS build needs the Git tags and history to determine its version.
The adapter takes the source checkout as ``SUEWS_ROOT``. The ERF build
uses the **installation prefix** containing ``include/erf_suews.h`` and
``lib/liberf_suews.so``.

.. code-block:: bash

   PIN=$(cat "$ADAPTER/SUEWS_REVISION")
   git clone --filter=blob:none --no-checkout \
       https://github.com/UMEP-dev/SUEWS.git "$SRC"
   git -C "$SRC" checkout --detach "$PIN"

   uv venv --python 3.12 "$SRC/.venv"
   . "$SRC/.venv/bin/activate"
   uv pip install ninja netCDF4 PyYAML
   make -C "$SRC" dev
   make -C "$ADAPTER" install SUEWS_ROOT="$SRC" PREFIX="$PREFIX" JOBS=4
   test "$(nc-config --has-parallel4)" = yes
   inc=$(nc-config --includedir)
   lib=$(nc-config --libdir)
   test -f "$inc/netcdf_par.h"
   test -f "$lib/libnetcdf.so"
   make -C Exec/RegTests/SUEWS BUILD="$RUN/build" SUEWS_ROOT="$PREFIX" \
       NETCDF=ON JOBS=4 \
       CMAKE_FLAGS="-DNETCDF_INCLUDES=$inc -DNETCDF_LIBRARIES_C=$lib/libnetcdf.so"
   ldd "$EXE" | grep -E 'liberf_suews|libnetcdf'

Check that ``ldd`` resolves the adapter under ``$PREFIX/lib`` and finds
the parallel NetCDF library. The case Makefile enables
``ERF_ENABLE_SUEWS`` for a supplied prefix and enables MPI with
``NETCDF=ON``. For an existing CMake build, set ``ERF_ENABLE_SUEWS=ON``,
``SUEWS_ROOT``, ``ERF_ENABLE_MPI=ON`` and ``ERF_ENABLE_NETCDF=ON``
explicitly. Other ERF builds can use the native AMReX output without
NetCDF.

Get the tower data
~~~~~~~~~~~~~~~~~~

The preparation script reads London and Swindon together. Download the
`Urban-PLUMBER v1 collection <https://doi.org/10.5281/zenodo.7104984>`_
(about 684 MB, CC BY 4.0), verify the archive and extract just the four
NetCDF files. `Lipson et al. (2022) <https://doi.org/10.5194/essd-14-5157-2022>`_
describe the observations and forcing.

.. code-block:: bash

   INPUTS="$RUN/data"
   mkdir -p "$INPUTS"
   archive=Urban-PLUMBER_FullCollection_v1.zip
   curl -fL --retry 3 -o "$RUN/$archive" \
       "https://zenodo.org/api/records/7104984/files/$archive/content"
   echo "b8253cae3563884c288c29f1ac4d329d  $RUN/$archive" | md5sum -c -
   for site in UK-KingsCollege UK-Swindon; do
       for field in metforcing clean_observations; do
           unzip -j "$RUN/$archive" \
               "$site/timeseries/${site}_${field}_v1.nc" -d "$INPUTS"
       done
   done

Check the library, then run ERF
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

First compare the adapter with offline SuPy under identical forcing at
both sites. This checks all 14 outputs at each of 2,304 exchanges per
site. See ``$WORK/offline/UK-KCL/equivalence.csv`` for the London results.

.. code-block:: bash

   WORK="$RUN/tower"
   make -C "$CASE" check SUEWS_ROOT="$SRC" PREFIX="$PREFIX" \
       INPUTS="$INPUTS" WORK="$WORK"

Now run London with tower rainfall supplied to the land surface and
feedback to the atmosphere. The ``column`` target generates the ERF inputs,
runs the model and scores cell (0, 0). ``FORMAT=netcdf`` selects the
first ERF 2D plot stream and disables the optional text trace. The script
reads the full grid and checks its time, forcing and budgets before
selecting the tower cell.

.. code-block:: bash

   make -C "$CASE" column FORMAT=netcdf WORK="$WORK" EXE="$EXE" \
       SITE=UK-KCL RAIN=tower FEEDBACK=true
   GRID="$WORK/column/UK-KCL/true"
   OUT="$WORK/host_on/UK-KCL/i0_j0"
   head -n 3 "$OUT/metrics.csv"

.. _SUEWSOutput:

Read the output
---------------

ERF writes the grid fields directly to ``$GRID/surfaceNNNNN_d01.nc``.
Each file contains a single snapshot. The number in the filename is
the atmospheric step. Read ``current_time`` with
``current_time_units`` for seconds since 00:00 UTC on 15 August 2012.
The older ``start_time`` attribute describes the boundary clock and is zero
here. A 2D variable has shape
``(nz, ny, nx) = (1, 4, 4)``. Index cell (i, j) as ``[0, j, i]``.

There are **2,305 files**. The startup file ``surface00000_d01.nc``
has ``-999`` for all 32 exchange fields. NetCDF readers may mask those
values. The first complete exchange is in ``surface00030_d01.nc``.
ERF retains a completed exchange until the next one. If you write more
often than every 30 steps, use ``suews_exchange_time`` to avoid counting
the same exchange twice. The :ref:`2D field reference <sec:Plotfile2DSUEWS>`
lists all 32 names and the corresponding input settings.

For a quick comparison, open ``$OUT/metrics.csv``. In the ``qh`` row the observed and modelled
means are about 70.86 and 125.71 W m⁻². The mean bias error (``MBE``,
model minus observation) is therefore **+54.85 W m⁻²**. The mean absolute
error (``MAE``) is 60.79 W m⁻² and the root mean square error (``RMSE``)
is 70.23 W m⁻². These are reference values for this case.

The run spans 00:00 UTC on 15 August to 00:00 UTC on 23 August 2012.
After one day of spin-up, 327 of 336 half-hours have valid observed QH
with a quality flag of zero. Each flux has its own sample count ``N``.

The scoring script also writes four files under ``$OUT``.

``exchanges.csv``
   Five-minute forcing, returned fluxes and atmospheric increments,
   including spin-up. Timestamps mark interval ends in UTC. The figure
   uses the short column names, such as ``qh`` for ``suews_qh``.

``pairs.csv``
   Six-step model means paired with observations at half-hour ends.

``diurnal.csv``
   Paired statistics by half-hour **start** in UTC. The interval ending
   at midnight belongs to 23:30.

``scores.json``
   Cell, scoring window, case hash and a digest of the ordered NetCDF files.

The ERF inputs, vertical profiles and run log are in ``$GRID`` alongside
the native output. The original tower files remain in ``$INPUTS``. To use
the optional ``SUEWS_EXCHANGE`` trace for debugging, run ``FORMAT=log`` in
a separate work directory. This remains the default for earlier scripts.

Trace the exchange in the figure
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

.. code-block:: bash

   python - "$GRID" "$OUT" <<'PY'
   from pathlib import Path
   import sys
   import numpy as np
   import pandas as pd
   from netCDF4 import Dataset, num2date

   grid, out = map(Path, sys.argv[1:])
   def cell(step, *names):
       with Dataset(grid / f"surface{step:05d}_d01.nc") as ds:
           assert ds.current_time == step * 10 == ds["suews_exchange_time"][0, 0, 0]
           if len(names) > 1:
               print(num2date(ds.current_time, ds.current_time_units), "UTC")
           return [float(ds["suews_" + name][0, 0, 0]) for name in names]

   qh, qe, evap, ustar = cell(21600, "qh", "qe", "evap_mm", "ustar")
   heat, water, applied = cell(21630, "heat_added", "water_added", "qh_applied")
   print("12:00 UTC", qh, qe, evap, ustar)
   print("12:05 UTC", heat, water, applied)
   np.testing.assert_allclose(heat, 300 * qh, atol=1e-5, rtol=0)
   np.testing.assert_allclose(water, evap, atol=1e-11, rtol=0)

   qh30 = np.mean([cell(s, "qh")[0] for s in range(21450, 21601, 30)])
   pairs = pd.read_csv(out / "pairs.csv", parse_dates=["time_utc"])
   t = pd.Timestamp("2012-08-17 12:00", tz="UTC")
   row = pairs[(pairs.time_utc == t) & (pairs.flux == "qh")]
   np.testing.assert_allclose(qh30, row.model.item(), atol=1e-8, rtol=0)
   print("Half-hour QH", qh30, "Tower", row.obs.item())
   PY

At 12:00, ``suews_qh`` is 237.73 W m⁻², ``suews_qe`` is 39.57 W m⁻²,
``suews_evap_mm`` is 0.004829 mm and ``suews_ustar`` is 0.624 m s⁻¹.
At 12:05, ``suews_heat_added``
matches the full-precision 12:00 QH multiplied by 300 s to within
10⁻⁵ J m⁻². The corresponding ``suews_water_added`` is 0.004829 kg m⁻².
Positive turbulent fluxes point upwards.

At 12:05, ``suews_qh_applied`` is the heat added over the preceding 300 s
divided by 300 s, or 237.73 W m⁻². The new ``suews_qh`` is 233.81 W m⁻².
The standard ERF ``sensible_heat_flux`` and ``latent_heat_flux`` fields can
also be requested. They convert the last atmospheric step's conservative
fluxes with ERF's heat capacity and latent heat constants. Use
``suews_qh`` and ``suews_qe`` for the tower comparison.

For the tower comparison, average the six QH values from 11:35 to 12:00
inclusive. This gives **238.23 W m⁻²**, against **100.10 W m⁻²** observed.
Use the surface timestamps for this comparison. The five-minute delay
applies only to the atmospheric update.

Compare feedback and rainfall
-----------------------------

With feedback disabled, SUEWS still advances and reports its fluxes.
ERF applies no heat, moisture or drag from SUEWS. Find the scores in
``$WORK/host_off/UK-KCL/i0_j0/``.

.. code-block:: bash

   make -C "$CASE" column FORMAT=netcdf WORK="$WORK" EXE="$EXE" \
       SITE=UK-KCL RAIN=tower FEEDBACK=false

To replace the tower rain with precipitation from ERF's Kessler scheme,
prepare a separate directory. The output path encodes feedback and site
but omits the rain source. Reusing ``WORK`` would overwrite results.
Read ``metrics.csv`` under ``$RUN/erf-rain/host_on/UK-KCL/i0_j0/``.

.. code-block:: bash

   make -C "$CASE" prepare WORK="$RUN/erf-rain" \
       SUEWS_ROOT="$SRC" INPUTS="$INPUTS"
   make -C "$CASE" column FORMAT=netcdf WORK="$RUN/erf-rain" EXE="$EXE" \
       SITE=UK-KCL RAIN=erf FEEDBACK=true

.. list-table:: London QH for the same 327 half-hours (W m⁻²)
   :header-rows: 1

   * - Run
     - Mean bias
     - MAE
   * - Offline, tower forcing
     - +58.85
     - 63.70
   * - ERF, tower rain, feedback off
     - +58.85
     - 63.34
   * - ERF, tower rain, feedback on
     - +54.85
     - 60.79
   * - ERF, modelled rain, feedback on
     - +51.00
     - 62.28

The first two biases round to the same value. The ``qh`` rows in
``offline/UK-KCL/metrics.csv`` and ``host_off/UK-KCL/i0_j0/metrics.csv``
under ``$WORK`` give +58.850 and +58.847 W m⁻² respectively. The offline run
uses tower meteorology. The feedback-off run samples ERF's lowest cell.

The positive bias is already present offline. Enabling feedback with
tower rain reduces the bias by about 4 W m⁻². The short period and fixed
anthropogenic heat flux of 78.5 W m⁻² limit what this comparison can tell
us about the cause. The
`UK experiment guide <https://github.com/UrbanClimateRisk-UCL/ERF/tree/development/Exec/RegTests/SUEWS_UK>`_
details the site assumptions and the full two-site comparison.

.. _SUEWSRegion:

Run a three-dimensional London case
-----------------------------------

How much does the atmosphere change if the same area of roofs, trees and
water is distributed differently across London? The
`regional example <https://github.com/UrbanClimateRisk-UCL/ERF/tree/development/Exec/RegTests/SUEWS_London>`_
compares two runs on a single 36 × 24 × 40 mesh. The horizontal spacing is
1 km. Winds, moisture and temperature can evolve in all three directions.
Both runs use WPS terrain and six-hourly ERA5 lateral forcing. In the
control, the 448 interior cells share one land composition and one hourly
heat profile. Their total cover areas and hourly heat supply match the
mapped case. The 416 cells in the lateral bands keep their mapped inputs.

Selecting sites
~~~~~~~~~~~~~~~

To give different cells different properties, replace
``erf.suews.grid_id`` with ``erf.suews.grid_file``. The file supplies a
positive integer ``suews_grid_id(y,x)`` for every ERF horizontal cell in
increasing grid-index order. Values must fit a signed 32-bit integer.
Use one resolved YAML containing all the requested sites or a filename
with one ``{grid_id}`` placeholder. Repeated IDs share input parameters.
Each cell still has its own evolving state.

.. code-block:: text

   erf.land_surface_model = SUEWS
   erf.suews.grid_file = "../../setups/mapped/sites.nc"
   erf.suews.yaml = "../../setups/mapped/sites/site_{grid_id}.yml"
   erf.suews.height = 80
   erf.suews.feedback = true

This configuration uses ``erf.init_type = Metgrid`` on a static fitted mesh.
ERF interpolates primitive variables between the two lowest cell centres
at 80 m above the local ground. The update uses the actual depth of the
bottom layer. The slip wall provides no competing heat, water or momentum
source. All columns must have ``LANDMASK = 1``. Thames water is a fraction
within SUEWS. This example does not support an ocean mask, moving terrain,
refinement, a separate canopy drag scheme or MOST.

Running and reading the comparison
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

Start from the library, MPI NetCDF build and tower files above. The
`regional guide <https://github.com/UrbanClimateRisk-UCL/ERF/blob/development/Exec/RegTests/SUEWS_London/README.md>`_
lists the additional Python dependencies and WPS inputs. Set ``WPS`` and
``GEOG`` to the installation and geography directories. Use a separate
regional work directory. The first run needs only two analyses. Downloading
the global source chunks can take much longer than running this short test.

.. code-block:: bash

   REG=Exec/RegTests/SUEWS_London
   export WORK="$RUN/region" SUEWS_ROOT="$SRC" EXE INPUTS WPS GEOG
   uv pip install pyproj 'shapely>=2' 'zarr>=3' gcsfs
   make -C "$REG" tower site-data
   make -C "$REG" analyses wps weather HOURS=6
   make -C "$REG" sites
   make -C "$REG" run verify product replay

Open ``$WORK/tower/mapped-true/``. At step 180, ``atmos00180_d01.nc``
contains all 40 layers. ``surface00180_d01.nc`` contains the exchange
ending at 00:30 UTC. To recover the local height above ground subtract
``z_surf`` from ``z_phys``. In the derived ``analysis.nc``,
``suews_qh[0,12,17]`` averages six returned fluxes at the cell nearest KCL.
The first index is time and the final two are y and x. The applied flux
``suews_qh_applied`` lags by one exchange. The variable
``temp[0,:,12,17]`` is an instantaneous profile in K at five heights.

.. code-block:: bash

   make -C "$REG" perturb
   head -n 7 "$WORK/perturb/response.csv"

This two-hour test changes nine hourly heat profiles near KCL and no other
inputs. The first returned fluxes differ only inside that patch. The
atmosphere first responds during the following interval. Compare the
temperature changes outside the patch in the first and second layers.
The response includes horizontal transport, mixing and pressure adjustment.

The regional guide also gives an eight-day protocol, prescribed and
interactive radiation, and a feedback-off control. The prescribed runs use
one tower radiation series across London. RRTMGP computes radiation over
each column and heats the atmosphere. Compare land configurations within
each radiation experiment first. The 2015 land sample and 2010s heat
climatology do not provide contemporaneous surface observations for August
2012. Spatial sensitivity and agreement with the tower are separate tests.

For a change to SUEWS or its adapter, run the
:ref:`regional upgrade checks <SUEWSRegionUpgrade>` before comparing tower scores.

.. _SUEWSCUDA:

Run the same case with CUDA
---------------------------

The CPU and CUDA executables select the same scheme with
``erf.land_surface_model = SUEWS``. The CUDA build keeps the ERF
atmosphere on the device. Every 300 s each MPI rank gathers the
near-surface forcing, copies one batch to the host, calls the external
SUEWS library on the CPU and copies the results back to the device.
ERF applies the held fluxes on the device between exchanges. Each step
that applies them returns a status record of three integers so that
ERF can report a failure before continuing. The column
states and the checkpoint files remain on the host. Diagnostic text
requires an extra transfer.

Start with the CPU build, library prefix and shell variables from
:ref:`the tower tutorial <SUEWSLondon>`. Use an NVIDIA compute node with
one visible GPU for this test. Match the compiler and CUDA toolkit to
the host. Set ``arch=80`` for an A100 or ``arch=90`` for an H100 or GH200.
On an Arm host, rebuild the library and its dependencies for AArch64
using the same source revisions. Keep the two ERF build trees separate.
For a modular toolkit, check that the compiler can find the CUDA runtime,
cuRAND, cuSPARSE and ``cuda_profiler_api.h``. Point ``CUDACXX`` and
``CUDAToolkit_ROOT`` at the compiler and toolkit from the same installation.

.. code-block:: bash

   arch=${arch:-80}
   gpu_case=Exec/RegTests/SUEWS
   GPU_EXE="$RUN/cuda/Exec/erf_exec"
   nc="-DNETCDF_INCLUDES=$inc -DNETCDF_LIBRARIES_C=$lib/libnetcdf.so"
   flags="-DERF_ENABLE_CUDA=ON -DAMReX_CUDA_ARCH=$arch -DCMAKE_CUDA_ARCHITECTURES=$arch"
   make -C "$ADAPTER" example SUEWS_ROOT="$SRC"
   make -C "$gpu_case" BUILD="$RUN/cuda" SUEWS_ROOT="$PREFIX" NETCDF=ON \
       CMAKE_FLAGS="$nc $flags -DERF_ENABLE_TINY_PROFILE=ON"
   make -C "$gpu_case" check-accelerator EXE="$EXE" GPU_EXE="$GPU_EXE" \
       KCL="$PWD/$ADAPTER/target/kcl.yml" OUTPUT="$RUN/compare-cuda"

The check requires a CUDA initialisation message. It compares both
backends on a flat site map and on a fitted mesh with rain, exercises
the feedback switch and restarts the CUDA case halfway through a land
interval. It uses one MPI rank with multiple boxes. See the
`test description <https://github.com/UrbanClimateRisk-UCL/ERF/tree/development/Exec/RegTests/SUEWS#nvidia-gpu-execution>`_
for tolerances and profiling options.

For London, reuse the prepared regional inputs from the previous
section. Set the launcher to the one required by the site. Keep a
separate run directory so both sets of NetCDF files remain available.

.. code-block:: bash

   make -C "$REG" run verify product replay EXE="$GPU_EXE" RANKS=1 \
       RUN="$WORK/cuda/mapped-true" MINUTES=30 \
       ERF_ARGS="amrex.the_arena_init_size=268435456 amrex.use_gpu_aware_mpi=0"

The example requests an initial 256 MiB device memory pool. AMReX can
grow the pool as needed. The single rank uses no GPU-aware MPI transfers.

The library defaults to one CPU worker per MPI rank. If the scheduler
allocates several CPU cores to a rank, allow it to use those cores and
append, for example, ``erf.suews.workers=4`` to ``ERF_ARGS`` for four
workers. The adapter can then read sites in parallel at start-up
and advance independent columns during each exchange. It
commits the results in column order. Worker count can change on restart.
Older scalar libraries accept only one worker. To check the threaded
path, repeat ``check-accelerator`` with ``WORKERS=4`` and a fresh output
directory.

The output variables, units and exchange clock are identical on the two
backends. Compare the same grid, duration and output frequency. Include
start-up and file writes when measuring turnaround. A single GPU can
spend much of a small case waiting for host calls, synchronisation and
I/O. The library timing alone cannot predict the speed of the full run.
After a change to the library, ERF, AMReX or the toolchain, follow the
:ref:`CUDA upgrade checks <SUEWSCUDAUpgrade>`.

.. _SUEWSUpgrade:

When updating SUEWS
-------------------

ERF owns the `adapter <https://github.com/UrbanClimateRisk-UCL/ERF/tree/development/Source/LandSurfaceModel/SUEWS/adapter>`_
and its versioned C interface in ``erf_suews.h``. The adapter links the
unmodified SUEWS Fortran code through its Rust bridge. Changes to that
bridge, the resolved YAML or the native state may require adapter changes
even if the C interface stays the same. ERF checks the library's ABI
version at start-up. For incompatible changes to the C functions or
records, increment both ``ERF_SUEWS_ABI`` and the version returned by
``erf_suews_abi_version()``. The optional batch entry points for creating
and advancing columns preserve the scalar ABI and use the same state.
Keep the installed header and shared library from the same build.

When testing a new revision, change the adapter's ``SUEWS_REVISION`` file.
Keep the previous build and its inputs for comparison. Repeat the
:ref:`build steps <SUEWSLondon>` in a fresh ERF checkout with the new pin,
a separate ``RUN``, a matching SuPy environment and a new library prefix.
The library build and the regression cases share the pin.
Update the pinned links in the adapter and case README files. A different
C interface also needs a review of the consuming code in ``ERF_SUEWS.cpp``.

**Build and configuration.** Check the ``src/suews`` build target, the
``suews_bridge`` path and ``physics`` feature in ``Cargo.toml``, and the Cargo
lockfile. The adapter example reads ``sample_resolved.yml``. The UK scripts
use SuPy's ``SUEWSConfig``, the private ``supy._run_rust.config_to_engine_yaml``
helper and ``SUEWSSimulation``.

**Forcing and verification.** Check units and time conventions against
``ERF_SUEWS.cpp``, including the wind speed minimum of 0.01 m s⁻¹.
Rebuild from clean sources and compare with SuPy from the same revision
before interpreting changes in the London scores. These additional tests
check column independence, restart during rain, exchange timing and
agreement between the AMReX and NetCDF fields. The output test needs
two MPI slots. Set ``MPIEXEC`` if the launcher differs from ``mpiexec``.

.. code-block:: bash

   make -C "$ADAPTER" check SUEWS_ROOT="$SRC" PREFIX="$PREFIX" JOBS=4
   make -C Exec/RegTests/SUEWS check EXE="$EXE" \
       KCL="$PWD/$ADAPTER/target/kcl.yml" OUTPUT="$RUN/host-check"
   make -C Exec/RegTests/SUEWS check-output EXE="$EXE" \
       KCL="$PWD/$ADAPTER/target/kcl.yml" OUTPUT="$RUN/output-check"
   make -C Exec/RegTests/SUEWS check-map EXE="$EXE" \
       KCL="$PWD/$ADAPTER/target/kcl.yml" OUTPUT="$RUN/map-check"
   make -C Exec/RegTests/SUEWS check-metgrid EXE="$EXE" \
       KCL="$PWD/$ADAPTER/target/kcl.yml" OUTPUT="$RUN/metgrid-check"
   make -C Exec/RegTests/SUEWS ranks EXE="$EXE" \
       KCL="$PWD/$ADAPTER/target/kcl.yml" OUTPUT="$RUN/rank-check"

``check-metgrid`` resumes a rainy fitted-mesh run on one rank after a
two-rank checkpoint. ``ranks`` compares all 64 final column states and
128 resumed exchanges in a separate case. Keep the original library and
YAML to continue an existing run. The adapter rejects a checkpoint from
a different SUEWS revision or a changed YAML file.

.. _SUEWSRegionUpgrade:

Check an upgrade against three-dimensional London
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

Hold the weather, land data and tower records fixed. Use the dependencies
and raw ``INPUTS`` from :ref:`the regional case <SUEWSRegion>`. Set ``REF``
to its prepared work directory. The example assumes the same 1 km grid
and WPS processing. If either changes, repeat the weather preparation and
test that change separately. The reference run uses the 24 hourly
AH4GUC grids for August. Check the values in UTC order, independent of
the packaging of the NumPy archive. If the check fails, inspect the input
files before attributing a change in QH to SUEWS.

.. code-block:: bash

   python - "$INPUTS/heat/august.npz" <<'PY'
   import hashlib, sys
   import numpy as np
   with np.load(sys.argv[1]) as data:
       heat = np.asarray(data["flux"], dtype="<f8")
   expected = "e670ebb07fede5304fb19d795df515e0f4d0e695d1b1592f98387fb60b4a7d4d"
   if heat.shape != (24, 38, 75) or hashlib.sha256(heat.tobytes()).hexdigest() != expected:
       raise SystemExit("London AH4GUC data differ from the reference case")
   PY

Rebuild the tower configuration, grid map and site YAML with the candidate
version. Start each run from time zero. The Metgrid pressure and map
factor handling also affects runs with other land schemes. See the
:ref:`Metgrid input requirements <MetgridInputRequirements>` before
reusing boundary files.

.. code-block:: bash

   REG=Exec/RegTests/SUEWS_London
   REF=${REF:-"$RUN/region"}
   export WORK="$RUN/upgrade-3d" SUEWS_ROOT="$SRC" EXE INPUTS
   make -C "$REG" check-analysis
   mkdir "$WORK"
   mkdir "$WORK/weather"
   cp "$REF/weather/geo_em.d01.nc" "$WORK/weather/"
   cp -R "$REF/met" "$WORK/"
   make -C "$REG" tower sites
   for feedback in false true; do
       for variant in mapped interior_mean; do
           make -C "$REG" run product MINUTES=30 \
               VARIANT="$variant" FEEDBACK="$feedback" \
               RUN="$WORK/short/$variant-$feedback"
       done
       python "$REG/contrast.py" "$WORK/short" --minutes 30 --skip 0 \
           --feedback "$feedback"
   done
   make -C "$REG" replay RUN="$WORK/short/mapped-true" MINUTES=30
   make -C "$REG" perturb

**Check the exchange first.** ``product`` verifies the native NetCDF
files before writing ``analysis.nc`` and ``verification.json`` in each run
directory. Expect six exchanges over 864 columns. Check grid IDs, the
80 m forcing, rain increments and the heat and water added to ERF.
With feedback enabled, the first applied heat is zero. The second
interval applies the first interval's returned sensible heat flux.

**Replay the same forcing.** In ``$WORK/short/mapped-true/replay/``,
inspect each ``site_*/equivalence.csv`` and ``kernel_warnings.csv``.
SuPy at the candidate revision receives the recorded five-minute inputs
at sites 450, 449, 188 and 428. Require zero failures across all 14 outputs
at each site. The allowed absolute difference is
``1e-8 + 1e-10 * abs(reference)`` in each field's units. Investigate the
first differing exchange, including its UTC label, units, site and state,
before changing the pin used for production.

**Check what reaches the air.** Read ``mapped_vs_interior_mean_*.csv``
under ``$WORK/short``. With feedback off the surfaces should give different
QH but identical atmospheric fields and forcing. With feedback on the
80 m air temperatures should diverge. The nine-cell ``perturb`` test
checks where the first change occurs and when it reaches the atmosphere.

**Then compare versions.** Repeat the
`eight-day experiment <https://github.com/UrbanClimateRisk-UCL/ERF/blob/development/Exec/RegTests/SUEWS_London/README.md#full-eight-day-comparison>`_
for both revisions with 198 hours of weather and 11,520 simulated minutes.
Discard the first day for scoring. Compare mapped minus interior mean
within each radiation setup before comparing revisions. Record the ERF
and SUEWS revisions, input checksums, paired sample count, KCL QH bias
and mean absolute error alongside the spatial contrasts. A change in
tower bias can coexist with an exact replay. Use the tower-forced
``controls`` to investigate land and heat assumptions separately.

.. _SUEWSCUDAUpgrade:

Check a CUDA upgrade
~~~~~~~~~~~~~~~~~~~~

**Start with one change.** Record the ERF and SUEWS revisions, submodule
commits, compiler, CUDA toolkit, driver and device. Rebuild the
double-precision MPI and NetCDF executables in separate directories on
the target host. Use one installation of the external library for both.
Run the :ref:`CPU checks <SUEWSUpgrade>` and the
:ref:`single-worker CUDA example <SUEWSCUDA>` first. Check that both
``*-ldd.log`` files under ``$RUN/compare-cuda`` resolve
``liberf_suews.so`` to ``$PREFIX/lib``.

**Run the ERF unit tests on the device.** Reuse the CUDA build flags
from the example above. Initialise GoogleTest and run on one visible
GPU from a fresh directory. The command sets the initial memory pool
to 256 MiB and keeps host and device memory separate.

.. code-block:: bash

   git submodule update --init Submodules/googletest
   make -C "$gpu_case" configure BUILD="$RUN/cuda" SUEWS_ROOT="$PREFIX" NETCDF=ON \
       CMAKE_FLAGS="$nc $flags -DERF_ENABLE_TINY_PROFILE=ON -DERF_ENABLE_UNIT_TESTS=ON"
   make -C "$RUN/cuda" -j4 erf_unit_tests
   mkdir "$RUN/cuda-unit"
   (cd "$RUN/cuda-unit" && "$RUN/cuda/Tests/Unit/erf_unit_tests" \
       --gtest_output=xml:results.xml amrex.the_arena_init_size=268435456)

Check for ``CUDA initialized with 1 device.`` and inspect
``$RUN/cuda-unit/results.xml`` for failures. See :ref:`UnitTests` for
the other test targets. The coupled checks below exercise the exchange
and restart paths with the same library.

**Check the library before enabling parallel columns.** A stable C
interface alone cannot guarantee that two workers can enter a new
Fortran kernel safely. Check the
`worker requirements <https://github.com/UrbanClimateRisk-UCL/ERF/tree/development/Source/LandSurfaceModel/SUEWS/adapter#parallel-columns>`_
when changing the library or compiler. Keep one worker until the
kernel and its dependencies isolate mutable state between columns.

**Exercise the batch interface.** Use the matching header and library
with batch support. Give one rank at least two available CPU cores and
one visible GPU. Confirm that the MPI launcher allows the rank to use
both cores. Keep the same shell and use new output directories.

.. code-block:: bash

   make -C "$ADAPTER" check SUEWS_ROOT="$SRC" PREFIX="$PREFIX" WORKERS=2
   KCL="$PWD/$ADAPTER/target/kcl.yml"
   make -C "$gpu_case" check-map EXE="$EXE" KCL="$KCL" \
       WORKERS=2 OUTPUT="$RUN/map-workers"
   make -C "$gpu_case" check-accelerator EXE="$EXE" GPU_EXE="$GPU_EXE" \
       KCL="$KCL" WORKERS=2 OUTPUT="$RUN/cuda-workers"

The accelerator check compares a single-worker CPU run with a two-worker
CUDA run. It restarts the latter at step 225 with one worker. The resumed
fields and column states must reproduce the uninterrupted CUDA run exactly.
The two deliberate stress failures must stop at step 226. The short
CPU versus CUDA tests require exact clocks and site IDs. For continuous
fields the
`comparison script <https://github.com/UrbanClimateRisk-UCL/ERF/blob/development/Exec/RegTests/SUEWS/check_accelerator.py>`_
specifies a separate absolute tolerance per field and a relative tolerance
of 10⁻⁸.

**Test interactive radiation separately.** Follow the
`RRTMGP setup <https://github.com/UrbanClimateRisk-UCL/ERF/blob/development/Exec/RegTests/SUEWS_London/README.md#interactive-radiation>`_
for the submodules and CPU build. Use ``RRTMGP=ON`` in a fresh CUDA build
directory as well. Match the Kokkos target to the CUDA architecture.
For example, the A100 build adds ``-DKokkos_ARCH_AMPERE80=ON`` and
``-DKokkos_ENABLE_COMPILE_AS_CMAKE_LANGUAGE=ON`` to ``CMAKE_FLAGS``.
Use ``Kokkos_ARCH_HOPPER90`` for a Hopper target. Repeat
``check-accelerator`` with the two radiation executables, ``RRTMGP=ON``
and a fresh ``OUTPUT``. This exercises RRTMGP in the fitted-mesh test.

**Compare the same 30 minutes in London.** Use the regenerated
:ref:`regional inputs <SUEWSRegionUpgrade>`. Keep one rank, two host
workers, identical boxes and prescribed radiation on each backend.
``product`` checks the exchange budgets and ``replay`` tests each run
against SuPy with its own recorded forcing.

.. code-block:: bash

   export WORK="$RUN/upgrade-3d" SUEWS_ROOT="$SRC"
   REG=Exec/RegTests/SUEWS_London
   make -C "$REG" run product replay RANKS=1 MINUTES=30 \
       EXE="$EXE" RUN="$WORK/pair/cpu" ERF_ARGS="erf.suews.workers=2"
   make -C "$REG" run product replay RANKS=1 MINUTES=30 \
       EXE="$GPU_EXE" RUN="$WORK/pair/cuda" \
       ERF_ARGS="erf.suews.workers=2 amrex.the_arena_init_size=268435456 amrex.use_gpu_aware_mpi=0"
   grep -F 'CUDA initialized with 1 device.' "$WORK/pair/cuda/run.log"
   grep -F 'workers per rank = 2' "$WORK/pair/cpu/run.log"
   grep -F 'workers per rank = 2' "$WORK/pair/cuda/run.log"

Check the native files before rounding to the 32-bit analysis product.
This example compares the six surface exchanges and the final 3D air
temperature and water vapour. The file suffix counts 10 s steps.

.. code-block:: bash

   python - "$REG" "$WORK/pair" <<'PY'
   import sys
   from pathlib import Path
   import numpy as np
   sys.path.insert(0, sys.argv[1])
   from verify import snapshot

   pair = Path(sys.argv[2])
   def compare(step, surface, limits):
       cpu, gpu = (snapshot(pair / name, step, surface) for name in ("cpu", "cuda"))
       for key, floor in limits.items():
           label = f"step {step} {key}"
           if floor is None:
               np.testing.assert_array_equal(gpu[key], cpu[key], err_msg=label)
           else:
               np.testing.assert_allclose(gpu[key], cpu[key], atol=floor,
                                          rtol=1e-8, err_msg=label)
           print(label, np.max(np.abs(gpu[key] - cpu[key])))

   for step in range(30, 181, 30):
       compare(step, True, {"suews_grid_id": None, "suews_exchange_time": None,
                            "suews_qh": 1e-7, "suews_qh_applied": 1e-7,
                            "suews_qe": 1e-7, "suews_rain_mm": 1e-10})
   compare(180, False, {"temp": 1e-9, "qv": 1e-12})
   PY

**Measure speed after checking the numbers.** Compare wall time from
launch to exit, including initialisation and file writes. Keep the CPU
allocation, simulated duration, mesh, time step, radiation and output
schedule fixed. Record the ranks, workers, binding and boxes. Alternate
the run order and report the median times and their CPU to CUDA ratio.
Use the
`profiling timers <https://github.com/UrbanClimateRisk-UCL/ERF/tree/development/Exec/RegTests/SUEWS#nvidia-gpu-execution>`_
to distinguish host library time from transfers. On longer runs report
how the trajectories diverge, repeat the budget checks and compare tower
scores. The short-run tolerances apply only to the regression cases.
