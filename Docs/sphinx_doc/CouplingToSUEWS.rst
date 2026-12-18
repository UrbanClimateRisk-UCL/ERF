.. _CouplingToSUEWS:

Coupling to SUEWS
=================

At 12:00 UTC in the :ref:`London example <SUEWSLondon>`, SUEWS returns
a sensible heat flux (QH) of 237.73 W m⁻². By 12:05 ERF has added
71,320 J m⁻² to the lowest atmospheric layer. Look for these two values
on **consecutive rows** of :ref:`the exchange file <SUEWSOutput>`.

.. figure:: figures/erf_suews_exchange.svg
   :alt: ERF passes meteorological forcing down through its adapter to SUEWS.
         Heat, water vapour and momentum feedback travel back up to ERF.
   :width: 100%
   :align: center

   London KSSW on 17 August 2012. Forcing travels down the left side
   and feedback travels up the right. Select the figure to enlarge it.

How the models exchange data
----------------------------

The UCL research version of ERF can call the Surface Urban Energy and Water
Balance Scheme (SUEWS) as an external library. This experimental option
uses one independent SUEWS state per horizontal cell. The fluxes cover the
whole cell, including vegetation and water. Weighting them again by the
urban fraction would double count some surfaces. ERF calls the library
through a C interface. Python prepares the case and scores the output
outside the time loop.

Every 300 s ERF samples the lowest cell for wind speed, air temperature,
relative humidity and pressure. It sends the interval end time, these four
values, mean downwelling shortwave and longwave radiation and accumulated
rain depth. The ERF adapter advances SUEWS and returns 14 quantities.

With ``erf.suews.feedback = true``, ERF holds the new fluxes over the
**next** 300 s. Sensible heat warms or cools the air. Signed evaporation
changes water vapour. Friction velocity sets the drag opposing the wind. Latent heat
flux (QE) is a diagnostic. Applying it again would count evaporation twice.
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
atmosphere.

Build the library and ERF
~~~~~~~~~~~~~~~~~~~~~~~~~

Use Linux with Git, Bash, GNU Make, coreutils, sed, GCC with C++20 and
Fortran support, binutils, CMake 3.20 or later, Rust and Cargo with
lockfile v4 support, uv, curl and unzip. The commands build a double
precision CPU executable. Start in an empty writable directory with
no spaces in its path. Save the blocks in order in a single script
and run it with Bash, or start a fresh Bash subshell for the example.
It exits on the first error.

Keep the printed ``RUN`` directory for the tower data, ERF build and results.
Also keep the ERF checkout. The adapter writes its source link and test
YAML under ``$ADAPTER/target``, the default Cargo build directory.

.. code-block:: bash

   set -eo pipefail
   git clone --depth 1 --branch development \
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

The next block reads the SUEWS revision from the ERF adapter Makefile.
The SUEWS build needs the Git tags and history to determine its version.
The adapter takes the source checkout as ``SUEWS_ROOT``. The ERF build
uses the **installation prefix** containing ``include/erf_suews.h`` and
``lib/liberf_suews.so``.

.. code-block:: bash

   PIN=$(sed -n 's/^override PIN := //p' "$ADAPTER/Makefile")
   git clone --filter=blob:none --no-checkout \
       https://github.com/UMEP-dev/SUEWS.git "$SRC"
   git -C "$SRC" checkout --detach "$PIN"

   uv venv --python 3.12 "$SRC/.venv"
   . "$SRC/.venv/bin/activate"
   uv pip install ninja netCDF4 PyYAML
   make -C "$SRC" dev
   make -C "$ADAPTER" install SUEWS_ROOT="$SRC" PREFIX="$PREFIX" JOBS=4
   make -C Exec/RegTests/SUEWS BUILD="$RUN/build" SUEWS_ROOT="$PREFIX" JOBS=4
   ldd "$EXE" | grep liberf_suews

Check that ``ldd`` resolves the library under ``$PREFIX/lib``.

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
runs the model and scores cell (0, 0).

.. code-block:: bash

   make -C "$CASE" column WORK="$WORK" EXE="$EXE" \
       SITE=UK-KCL RAIN=tower FEEDBACK=true
   OUT="$WORK/host_on/UK-KCL/i0_j0"
   head -n 3 "$OUT/metrics.csv"

.. _SUEWSOutput:

Read the output
---------------

Start with ``$OUT/metrics.csv``. In the ``qh`` row the observed and modelled
means are about 70.86 and 125.71 W m⁻². The mean bias error (``MBE``,
model minus observation) is therefore **+54.85 W m⁻²**. The mean absolute
error (``MAE``) is 60.79 W m⁻² and the root mean square error (``RMSE``)
is 70.23 W m⁻². These are reference values for this case.

The run spans 00:00 UTC on 15 August to 00:00 UTC on 23 August 2012.
After one day of spin-up, 327 of 336 half-hours have valid observed QH
with a quality flag of zero. Each flux has its own sample count ``N``.

The case uses NetCDF for the input data. It writes diagnostics to the ERF
log and the scoring script extracts the following files under ``$OUT``.

``exchanges.csv``
   Five-minute forcing, returned fluxes and atmospheric increments,
   including spin-up. Timestamps mark interval ends in UTC.

``pairs.csv``
   Six-step model means paired with observations at half-hour ends.

``diurnal.csv``
   Paired statistics by half-hour **start** in UTC. The interval ending
   at midnight belongs to 23:30.

``scores.json``
   Cell, scoring window and hashes of the case and source log.

The generated ERF ``inputs`` file, ``sounding_*`` profiles, ``column.yml``
and ``true.log`` are in ``$WORK/column/UK-KCL/true/``. The log contains
``SUEWS_EXCHANGE`` rows for all 16 cells. The original NetCDF files
remain in ``$RUN/data``.

Trace the exchange in the figure
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

.. code-block:: bash

   python - "$OUT" <<'PY'
   from pathlib import Path
   import sys
   import pandas as pd

   out = Path(sys.argv[1])
   x = pd.read_csv(out / "exchanges.csv", index_col="time_utc", parse_dates=True)
   t = pd.Timestamp("2012-08-17 12:00", tz="UTC")
   step = pd.Timedelta(minutes=5)
   print(x.loc[t, ["qh", "qe", "evap_mm", "ustar"]])
   print(x.loc[t + step, ["heat_added", "water_added"]])
   print("Mean QH", x.loc[t - 5 * step:t, "qh"].mean())
   pairs = pd.read_csv(out / "pairs.csv", parse_dates=["time_utc"])
   row = (pairs.time_utc == t) & (pairs.flux == "qh")
   print(pairs.loc[row, ["model", "obs"]])
   PY

At 12:00, ``qh`` is 237.73 W m⁻², ``qe`` is 39.57 W m⁻², ``evap_mm``
is 0.004829 mm and ``ustar`` is 0.624 m s⁻¹. At 12:05, ``heat_added``
matches the full-precision 12:00 QH multiplied by 300 s to within
10⁻⁵ J m⁻². The corresponding ``water_added`` is 0.004829 kg m⁻².
Positive turbulent fluxes point upwards.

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

   make -C "$CASE" column WORK="$WORK" EXE="$EXE" \
       SITE=UK-KCL RAIN=tower FEEDBACK=false

To replace the tower rain with precipitation from ERF's Kessler scheme,
prepare a separate directory. The output path encodes feedback and site
but omits the rain source. Reusing ``WORK`` would overwrite results.
Read ``metrics.csv`` under ``$RUN/erf-rain/host_on/UK-KCL/i0_j0/``.

.. code-block:: bash

   make -C "$CASE" prepare WORK="$RUN/erf-rain" \
       SUEWS_ROOT="$SRC" INPUTS="$INPUTS"
   make -C "$CASE" column WORK="$RUN/erf-rain" EXE="$EXE" \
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

When testing a new revision, update the pins in the adapter Makefile,
``Exec/RegTests/SUEWS/check.py`` and ``Exec/RegTests/SUEWS_UK/common.py``
together. Update the revision links in the three corresponding README files
and the checkout command in the adapter README.

**Build and configuration.** Check the ``src/suews`` build target, the
``suews_bridge`` path and ``physics`` feature in ``Cargo.toml``, and the Cargo
lockfile. The adapter example reads ``sample_resolved.yml``. The UK scripts
use SuPy's ``SUEWSConfig``, the private ``supy._run_rust.config_to_engine_yaml``
helper and ``SUEWSSimulation``.

**Forcing and verification.** Check units and time conventions against
``ERF_SUEWS.cpp``, including the wind speed minimum of 0.01 m s⁻¹.
Rebuild from clean sources and compare with SuPy from the same revision
before interpreting changes in the London scores. These additional tests
check column independence, restart during rain and the timing of
atmospheric updates.

.. code-block:: bash

   make -C "$ADAPTER" check SUEWS_ROOT="$SRC" PREFIX="$PREFIX" JOBS=4
   make -C Exec/RegTests/SUEWS check EXE="$EXE" \
       KCL="$PWD/$ADAPTER/target/kcl.yml" OUTPUT="$RUN/host-check"

The restart test uses a separate 40 m fixture. Keep the original library and
YAML for continuing an existing run. The adapter rejects a checkpoint
from a different SUEWS revision or a changed YAML file.
