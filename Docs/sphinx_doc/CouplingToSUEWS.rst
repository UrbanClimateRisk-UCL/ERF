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

Every 300 s ERF samples the lowest cell for wind speed, air temperature,
relative humidity and pressure. It sends the interval end time, these four
values, mean downwelling shortwave and longwave radiation and accumulated
rain depth. The ERF adapter advances SUEWS and returns 14 quantities.

With ``erf.suews.feedback = true``, ERF holds the new fluxes over the
**next** 300 s. Sensible heat warms or cools the air. Signed evaporation
changes water vapour. Friction velocity sets the drag opposing the
wind. Latent heat flux (QE) is a diagnostic. Applying it again would count evaporation twice.
The first interval has no surface feedback. ERF saves the pending fluxes
in its checkpoints. The London case prescribes incoming radiation.
With feedback enabled and interactive RRTMGP radiation, ERF also uses
albedo and the radiative temperature inferred from outgoing longwave
radiation.

.. _SUEWSLondon:

Run the London example
----------------------

The King's College London tower (KSSW) is ``UK-KCL`` in the case scripts.
ERF runs a flat, periodic grid of 4 × 4 identical columns. The first cell
centre is at the tower height of 50.3 m. ERF takes 30 steps of 10 s per
exchange and nudges horizontal winds and potential temperature towards
tower-based profiles. These columns represent one site in an idealised
atmosphere. The supported configuration uses one flat, all-land grid
without refinement, periodic horizontal boundaries, Kessler microphysics and an
unforced lower slip wall. The wall prevents a second surface flux from
being applied. See the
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

When updating SUEWS
-------------------

ERF owns the `adapter <https://github.com/UrbanClimateRisk-UCL/ERF/tree/development/Source/LandSurfaceModel/SUEWS/adapter>`_
and its versioned C interface in ``erf_suews.h``. The adapter links the
unmodified SUEWS Fortran code through its Rust bridge. Changes to that
bridge, the resolved YAML or the native state may require adapter changes
even if the C interface stays the same. ERF checks the library's ABI
version at start-up. For incompatible changes to the C functions or
records, increment both ``ERF_SUEWS_ABI`` and the version returned by
``erf_suews_abi_version()``.

When testing a new revision, change the adapter's ``SUEWS_REVISION`` file.
The library build and both regression cases read the same revision.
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

The restart test uses a separate 40 m fixture. Keep the original library and
YAML for continuing an existing run. The adapter rejects a checkpoint
from a different SUEWS revision or a changed YAML file.
