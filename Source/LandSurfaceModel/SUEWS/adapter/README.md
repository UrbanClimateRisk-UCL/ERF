# SUEWS column library for the ERF research coupling

This Linux library exposes the functions in [erf_suews.h](erf_suews.h).
It links the `suews_bridge` Rust rlib with its `physics` feature and the native
Fortran archives from [UMEP-dev/SUEWS at the verified revision](https://github.com/UMEP-dev/SUEWS/commit/96351d9672e7ab38eeaa510fd7e1b98d3b8da52c).
Python is only needed for the offline comparison and upstream build tooling.
The ERF time loop calls the shared library directly.

## Build and run

Use a dedicated clean checkout with writable build directories. The upstream
Makefile creates ignored objects, module files and archives under `src/suews`.
The adapter checks the revision, checks for modified and extra source files,
and uses an ignored symlink to the checkout. Use a fresh checkout if changing
compiler or compiler flags. Existing ignored objects are outside Git's checks.
Use paths without spaces. The build needs Git, GNU Make, GNU coreutils and sed,
a C toolchain, gfortran, binutils, Python 3 for upstream version tooling, Rust
and Cargo with lockfile v4 support. The regression also uses C++17, uv, Ninja
and SuPy's development dependencies. A first build needs access to the
dependency registries or populated caches.

From the ERF root, set `work` to the absolute path of a new writable directory and run

```sh
: "${work:?Set work to a new absolute directory}"
adapter=Source/LandSurfaceModel/SUEWS/adapter
root="$work/SUEWS"
prefix="$work/prefix"
git clone --no-checkout https://github.com/UMEP-dev/SUEWS.git "$root"
git -C "$root" checkout --detach "$(cat "$adapter/SUEWS_REVISION")"
make -C "$adapter" SUEWS_ROOT="$root" PREFIX="$prefix" install
make -C "$adapter" SUEWS_ROOT="$root" PREFIX="$prefix" smoke
```

The default is four compilation jobs. Use
`JOBS=8` for eight. The first target installs `lib/liberf_suews.so` and
`include/erf_suews.h`. Link with `-I"$prefix/include" -L"$prefix/lib" -lerf_suews`
and provide the library path at runtime, for example via an rpath. Check
`ldd -r "$prefix/lib/liberf_suews.so"` for missing runtimes on the target host.
The smoke target also generates `$adapter/target/kcl.yml`, compiles the
[three-step C client](tests/smoke.c) against the installation and runs it.
The YAML alone can be generated with `make -C "$adapter" SUEWS_ROOT="$root" example`.

## Configuration and ownership

The bridge requires resolved values. The pinned SuPy sample uses named physics
schemes and estimates incoming longwave from air temperature. The example
starts from its resolved `test/fixtures/bridge/sample_resolved.yml`, removes
the archived source metadata and changes only the radiation selector from 3
to 1 (NARP with supplied longwave). The forcing filename, file period and
output cadence in the YAML do not drive this in-memory run. ERF supplies
each interval. No meteorological file is opened.

For KCL use `grid_id=1`, `dt_seconds=300`, local standard time at UTC+0 and
forcing at **40 m** above ground. The prescribed momentum roughness and
displacement are 1.9 m and 14.2 m. The grid includes 43% paving, 38% buildings,
2% deciduous trees, 3% grass and 14% water. Each call returns whole-grid
fluxes. Applying an urban fraction again or adding a second surface heat
or moisture scheme would double count the exchange.

Each ERF column needs a distinct handle, even when columns share one site.
Creation selects the unique integer `sites[].gridiv` before calling the
single-site bridge. The adapter checks the timestep, time convention,
coordinates, area, fractions, forcing height and roughness. Resolved vertical
layer and depth counts, when given, must be integers from 1 to 256. Use
SuPy to validate new site inputs first. The adapter checks compatibility
with its forcing and state contract and does not implement the full SuPy
configuration validator. Supported switches are NARP 1, OHM 1, emissions 2,
fixed momentum roughness 1, constant shortwave split 2, modelled soil moisture
and water use (both 0), modelled LAI 1, snow and STEBBS off. See the [UK trials](../../../../Exec/RegTests/SUEWS_UK/README.md) for two additional configurations tested against SuPy.

Before creating a column, compare `erf_suews_abi_version()` with
`ERF_SUEWS_ABI`. Increment both for any incompatible record or call change.
After creation, `erf_suews_metadata` returns the selected site's forcing
height in metres and standard time offset in hours east of UTC without
advancing the state. ERF checks both before its first step. Treat the returned
`ustar` as a speed. ERF owns wind direction and air density if using it to
apply an opposing stress of magnitude ρ u★². The interface supplies neither
vector stress nor a feedback schedule. ERF owns any interval accumulation,
holding of fluxes, atmospheric increments and restart of those quantities.

## Units and clock

The time fields are Gregorian year, one-based day of year, hour 0–23 and
minute 0, 5, …, 55 at the end of the interval, in local standard time without
daylight saving. After the first accepted row, every end must be exactly
300 s later. For example, 23:55 is followed by 00:00 on the next day.
The midnight row closes the preceding day's accumulation.

| Input | Meaning and accepted range |
| --- | --- |
| `wind_ms` | Scalar speed at forcing height, 0.01–60 m/s |
| `rh_pct` | Relative humidity, 0.0001–105% |
| `tair_c` | Air temperature, −60–90 °C |
| `pressure_hpa` | Air pressure, 680–1300 hPa. Divide Pa by 100. SuPy meteorological files use kPa, its in-memory interface uses hPa. |
| `rain_mm` | Non-negative precipitation accumulated over 300 s in mm, numerically equal to kg/m² |
| `sw_down`, `lw_down` | Interval mean downwelling irradiance, 0–1400 and 100–600 W/m² respectively |

These are the pinned SuPy forcing ranges in runtime units. No clipping or
resampling occurs. Supply finite values. The first four meteorological
inputs are instantaneous values.

| Output | SuPy variable and interpretation |
| --- | --- |
| `qh`, `qe` | QH, QE in W/m², positive upwards for sensible and latent heat |
| `qs`, `qn`, `qf` | QS into storage, QN net downwards, QF anthropogenic heat source, all W/m² |
| `evap_mm`, `runoff_mm` | Evap, RO in mm per interval. Divide by 300 for kg/m²/s. RO is generated runoff before routing. |
| `tsurf_c` | Ts in °C, the aerodynamic surface temperature for OHM. Use Lup for emitted and reflected longwave. |
| `albedo`, `z0m`, `zdm`, `ustar` | AlbBulk (fraction), z0m and zdm (m), UStar (m/s) |
| `lw_up`, `sw_up` | Lup and Kup, positive upwards in W/m² |

Use Evap for water vapour mass and QE as the corresponding energy diagnostic.
The native kernel and default in-memory SuPy output both give interval mm.
Explicit rate conversions and file exports can give kg/m²/s.

## Error handling and restart

Create returns null on failure. Step, save and load return zero on success.
Pass a writable error buffer and its size in bytes. A non-null buffer with
positive capacity receives a NUL-terminated diagnostic or an empty string on
success. Paths must be valid NUL-terminated UTF-8. Callers own valid, aligned
struct storage and must keep input, output and error storage disjoint and
alive for the call. Arbitrary invalid addresses cannot be checked. Destroy
accepts null or a previously destroyed handle. Treat handles as opaque and
process-local. Keep the library loaded for the process lifetime.

The default is one worker per process. Each worker has the bridge's
8 MiB stack size. Order calls on each handle and destroy it once callers
have finished. The first step uses the bridge's cold start. Subsequent steps
pass the evolved native state and elapsed timer directly to the kernel.
Kernel warnings, missing required outputs and bridge errors fail the step.
A rejected step leaves the state and output unchanged. Recreate a handle
after an internal panic. Native process faults cannot be recovered by Rust.

When the header defines `ERF_SUEWS_HAS_BATCH_CREATE`, pass arrays of
YAML paths and grid IDs to `erf_suews_create_batch`. The call opens one
independent handle per row in input order. Existing handles and output
slots are unchanged on failure. The same file may appear in several
rows. Keep all files unchanged for the duration of the call. The adapter
can parse different sites concurrently without sharing evolving state.
For older installations, ERF calls `erf_suews_create` for each row.

The optional ABI 1 extension `erf_suews_step_batch` takes parallel arrays
of handles, forcing records and output records. Use the matching header
and library from one installation. A consumer built with an older header
uses `erf_suews_step` once per column. With `ERF_SUEWS_HAS_BATCH` the
consumer dispatches the list once per rank and exchange. The native
state stays on the host.

### Parallel columns

At the pinned revision, `src/suews/Makefile.gfortran` uses `-frecursive`
to give concurrent calls their own local arrays. The error handler in
`src/suews/src/suews_ctrl_error_tls.c` keeps fatal errors in thread-local
storage. `suews_ctrl_error.f95` routes warnings to each grid's own state.
When changing SUEWS or the compiler, check those paths and inspect the
kernel and its dependencies for mutable shared variables, including
Fortran `SAVE` data. Compiler flags alone cannot isolate shared state.
If in doubt, keep the default of one worker. Repeat the
[CUDA upgrade checks](../../../../Docs/sphinx_doc/CouplingToSUEWS.rst#check-a-cuda-upgrade)
with the new build before using several workers.

With `ERF_SUEWS_HAS_WORKERS`, call `erf_suews_set_workers` before the
first column is created. Each rank can use up to the number of CPUs
available to its process. A second call must request the same count.
ERF reads the count from `erf.suews.workers`. With multiple workers
the adapter calculates candidate updates for independent columns in
bounded groups and commits them in input order. The count is a runtime
choice and can change when restarting from a checkpoint.

Both batch calls require a separate writable `size_t` for the error index.
An empty batch succeeds and may use null arrays. When stepping columns,
a missing, stale or duplicate handle is
rejected before any state advances. If a step fails, the successful prefix
has advanced and the failing and later rows are untouched. The index is
zero-based or equals the count for success or a non-column failure.
ERF aborts on an error and reports the affected cell where available.
Never replay the full batch after a partial update. Restore a consistent
checkpoint first.

Save each column to its own file and restore it into a newly created matching
handle. The versioned JSON includes the native schema-5 checkpoint (all 13
state members and elapsed timer), last interval end, source revision, grid
and SHA-256 of the original YAML bytes. A cold checkpoint has no previous
row or evolved state. Writes use a synced temporary file and atomic rename
in the destination directory. Load verifies the payload checksum, identity
and native compatibility before replacing state. Preserve even the formatting
of the original YAML across restarts. The checksum detects corruption but
does not authenticate untrusted input. The host must maintain the mapping
between columns and files when several columns share a grid ID.

## Regression and evidence

Use the same checkout for the library and the offline reference. From the
ERF root with the variables above set, run

```sh
(
  cd "$root"
  uv venv --python 3.12
  . .venv/bin/activate
  uv pip install ninja
  make dev
)
. "$root/.venv/bin/activate"
make -C "$adapter" SUEWS_ROOT="$root" PREFIX="$prefix" check
```

The [comparison](tests/compare.py) checks the imported SuPy package and
extension paths, uses full offline `SUEWSSimulation` runs and sends identical
forcing to a [native client](tests/drive.cpp) in separate processes. Each
column receives 432 five-minute intervals from 1 January 2012 00:05 to
2 January 12:00. Synthetic radiation, temperature, humidity and wind vary
over the day. One column receives 18 intervals of 0.75 mm rain across
midnight, the other remains dry. A process exits after row 286 at 23:50
during rain. A new one restores both columns and reverses the call order.
The harness also runs each column alone and in both paired orders.
[Boundary tests](tests/boundaries.cpp) cover invalid configuration, forcing,
clocks, handles and files, concurrent site selection, rollback, year rollover and
cold restart.

The test compares all 14 outputs by name with zero relative tolerance and
absolute tolerance 1e−10 in each field's units. It requires exact numerical
equality across native orderings and restart, and exact parsed checkpoint
equality with SuPy at interruption and completion. It also checks explicit
water rate conversions to 1e−15 mm. Per-row energy, radiation and water
residuals must be within 1e−10 W/m² or mm. These are numerical equivalence
checks against the same physics. They do not measure observational accuracy.

On Linux x86-64 with GNU Make 4.3, gfortran 11.5, Rust 1.95 and Python 3.12,
the maximum difference from SuPy was zero for every field in both columns.
Both state comparisons and the order and restart checks passed. The wet
column evaporated 1.18189411876 mm and generated 10.7291561354 mm runoff.
The dry column evaporated 0.992595939574 mm and generated no runoff.

| Residual | Largest absolute value across both columns |
| --- | ---: |
| QN + QF − QH − QE − QS | 2.85e−14 W/m² or less |
| SW↓ + LW↓ − Lup − Kup − QN | 1.43e−13 W/m² or less |
| Rain − Evap − RO − TotCh | 2.55e−13 mm or less |

The last calculation uses offline SuPy's change in water storage (TotCh).
The test checks that extra water sources and soil overflow are zero and
that all runoff goes to pipes. The simplified balance only applies under
these conditions. It cannot be reconstructed generally from this ABI.
The harness leaves forcing rows (`*.in`), fluxes (`*.out`, column index
followed by header order), SuPy references (`*.txt`) and JSON checkpoints
in `target/`. ERF feedback, host restart, GPU transfers, performance at scale
and site observations require separate experiments.
