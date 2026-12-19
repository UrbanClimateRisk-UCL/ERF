# Three-dimensional London case

What reaches the atmosphere when nine London cells release more heat? The
`perturb` target changes just the hourly anthropogenic heat profiles around
King's College London (KCL). At five minutes the land fluxes change inside
that square and the atmosphere is still identical. At ten minutes, look for
a temperature difference above and outside the square. The longer experiment
compares the whole London surface with a spatially uniform control.

This is a research case in [UCL ERF](https://github.com/UrbanClimateRisk-UCL/ERF).
It uses one continuous three-dimensional air domain, an independent state
for each of 864 land cells and the [external library](../../../Source/LandSurfaceModel/SUEWS/adapter/README.md).
All surface configurations use the same unmodified SUEWS revision.
The 4 × 4 [tower example](../SUEWS_UK/README.md) is a separate experiment.
When changing the library or adapter, follow the
[regional upgrade checks](../../../Docs/sphinx_doc/CouplingToSUEWS.rst#check-an-upgrade-against-three-dimensional-london)
to regenerate the sites, check feedback and replay the forcing before
comparing the eight-day scores.

## Build and data

Start in the ERF root on Linux. Follow the build and tower data sections in
[Coupling to SUEWS](../../../Docs/sphinx_doc/CouplingToSUEWS.rst) through
extraction of the four Urban-PLUMBER files. Keep the same shell, activated
environment, `SRC` (SUEWS source checkout), `PREFIX` (installed adapter),
`EXE` (MPI, double precision and parallel NetCDF), `INPUTS`, `RUN`,
`inc` and `lib`. Use an absolute, dedicated work directory. Install WPS with
geogrid, metgrid and the standard static geography, including MODIS lakes.
Set `WPS` to the directory containing `geogrid/` and `metgrid/` and `GEOG`
to the static data directory. Use a compatible MPI launcher. Set `MPIEXEC`
if it differs from `mpiexec`.

```bash
set -eo pipefail
REG=Exec/RegTests/SUEWS_London
export WORK="$RUN/region" SUEWS_ROOT="$SRC" EXE INPUTS
export WPS GEOG OMP_NUM_THREADS=1
uv pip install netCDF4 PyYAML pandas pyproj 'shapely>=2' 'zarr>=3' gcsfs
make -C "$REG" tower site-data
make -C "$REG" analyses wps weather HOURS=6
make -C "$REG" sites
```

The first preparation step resolves the KCL configuration with the
[UK preparation script](../SUEWS_UK/prepare.py). It retrieves public
[London SiteSelect](https://github.com/Urban-Meteorology-Reading/WRF-SUEWS/blob/cd6780996d30af4f85012d13bd3f8118b00d94c3/WSPS/sample-case/data/SUEWS_SiteSelect.txt)
and the London subset of [AH4GUC](https://doi.org/10.1038/s41597-021-00850-w).
The site builder checks the SiteSelect checksum and uses the same
baseline physics and initial stores across all configurations.
`heat.py` records the source URLs and checksums in `sources.json`.
The [upgrade check](../../../Docs/sphinx_doc/CouplingToSUEWS.rst#check-an-upgrade-against-three-dimensional-london)
compares the decoded heat grids with the reference run.

`analyses` reads public [ARCO-ERA5](https://github.com/google-research/arco-era5)
data and writes [WPS intermediate files](https://www2.mmm.ucar.edu/wrf/users/wrf_users_guide/build/html/wps.html).
The source chunks span the globe. Even a small domain requires substantial
transfers. To reuse inputs, put the unmodified intermediate files in
`$WORK/weather/` first. [The manifest](era5.json) pins the checksums.
A mismatch stops preparation. The conversion changes geopotential to
height, snow depth to water mass and one negative specific humidity value
from packing precision to 10⁻⁸ kg/kg outside the domain. Over land it fills
missing ocean temperature and ice cover for WPS only.

`wps` uses [namelist.wps](namelist.wps) with a four-rank metgrid step.
`weather` preserves those files and writes ERF inputs under `$WORK/met/`.
It derives relative humidity over liquid water from dew point at the
surface and specific humidity aloft. It reduces mean sea level pressure to
WPS ground elevation with an isothermal moist layer. The resulting surface
pressure differs from ERA5 pressure over its coarser terrain. ERA5 data are
modified Copernicus Climate Change Service information. Neither the European
Commission nor ECMWF is responsible for how it is used here.

The analysis routines also have a small test that needs only NumPy and
netCDF4. Run `make -C "$REG" check-analysis` to test the fitted heights,
half-hour aggregation and the feedback-off comparison between output times.
This check runs in CI without accessing London data.

## First 30 minutes

```bash
make -C "$REG" run verify product replay
cd "$WORK/tower/mapped-true"
ncdump -h surface00030_d01.nc
ncdump -h atmos00180_d01.nc
ncdump -h analysis.nc
cd -
```

For the [CUDA build](../SUEWS/README.md#nvidia-gpu-execution), perform
the same check in a fresh directory on a compute node with one visible
GPU. Use the same prepared inputs and a single MPI rank.

```bash
make -C "$REG" run verify product replay EXE="$GPU_EXE" RANKS=1 \
    RUN="$WORK/cuda/mapped-true" MINUTES=30 \
    ERF_ARGS="amrex.the_arena_init_size=268435456 amrex.use_gpu_aware_mpi=0"
```

For a new build, follow the
[paired CPU and CUDA checks](../../../Docs/sphinx_doc/CouplingToSUEWS.rst#check-a-cuda-upgrade)
to compare the native fields at the same exchange times.
Check for CUDA initialisation in `$WORK/cuda/mapped-true/run.log`. The
native output names and the analysis recipe are unchanged. The atmosphere
runs on the GPU and the external SUEWS library runs on the host.
`ERF_ARGS` passes runtime options after `inputs`. This example starts the
AMReX device memory pool at 256 MiB. It can grow on demand. The single
rank can run with MPI libraries that lack GPU support.

To test concurrent SUEWS columns, reserve four CPU cores for this rank
and append `erf.suews.workers=4` inside `ERF_ARGS`. For example, with
Open MPI on a four-core allocation use `MPIEXEC="mpiexec --bind-to none"`
if the launcher otherwise binds the rank to a single core. Check
`workers per rank = 4` in the log. Compare elapsed times with the default
of one worker using the same duration, grid layout and output schedule.

The default six boxes allow the CPU example to spread work across six
ranks. To measure the launch overhead on one GPU, repeat the single-rank
run in another directory with
`amr.max_grid_size=128 amr.max_grid_size_x=128 amr.max_grid_size_y=128`
appended to `ERF_ARGS`. This puts the 36 × 24 × 40 cells in one box.
Keep `amr.n_cell` and the forcing files unchanged. Check `num_blocks`
in both NetCDF streams. Measure the entire run, then use the
[profiling timers](../SUEWS/README.md#nvidia-gpu-execution) to separate
site loading and cold start from subsequent exchanges.

This first run prescribes KCL downwelling radiation across the domain.
It isolates land and dynamical differences under common radiation. The file
suffix is the atmospheric step at 10 s per step. `run` writes `inputs`
and `run.log` in a new run directory. It refuses to overwrite an experiment.
For a scheduler, use `setup` instead and launch ERF from that directory.
Six ranks own six full-height boxes. A different rank count is possible.

`verify` checks the clock, geometry, grid assignment, pressure at initialisation,
80 m sampling, anthropogenic heat, energy balance, rain and the lagged heat
and water feedback at every exchange where the relevant fields are present.
`product` checks the native files again before saving `verification.json`
and `analysis.nc`. It takes six non-overlapping five-minute intervals per
half hour. It averages heat fluxes and radiation, sums water depths and the heat
and water actually added to ERF, and samples atmospheric state at the end
of the interval. The applied heat and water follow the land exchange by
one five-minute interval. Even half-hour means can differ between
`suews_qh` and `suews_qh_applied`.

Three temperatures describe different quantities. The air sample
`suews_tair_c` is at 80 m above ground. SUEWS diagnoses `suews_tsurf_c`
from sensible heat and aerodynamic resistance in this configuration.
Both are in degrees Celsius. The radiative skin temperature `t_sfc` is
in kelvin. At each exchange the adapter solves
`LWup = 0.98 σ t_sfc⁴ + 0.02 LWdown` using the ERF surface emissivity.
Use all three fields at the interval end. The native five-minute files
contain coincident longwave fluxes. The half-hour file averages those
fluxes, so they cannot recover the end-of-interval skin temperature.

Profiles include temperature, all
three wind components, vapour, cloud water and rain. They are
linearly interpolated in physical height to 100, 300, 500, 1000 and 2000 m
above local ground. Subtract `z_surf` from `z_phys` when working with the
native files. ERF constructs a fitted mesh from nodal heights. Its cell
ground can differ from the WPS `elevation` used for site metadata and
the pressure comparison. Computations and tests use native precision.
Only the derived time-dependent variables are stored as 32-bit floats.

```bash
python - <<'PY'
import os
from pathlib import Path
from netCDF4 import Dataset, num2date
path = Path(os.environ["WORK"]) / "tower/mapped-true/analysis.nc"
with Dataset(path) as f:
    print(num2date(f["time"][0], f["time"].units))
    print(f["suews_grid_id"][12, 17])  # 450, nearest to UK-KCL
    print(f["suews_qh"][0, 12, 17], f["suews_qh"].units)
    print(f["height"][:], f["temp"][0, :, 12, 17], f["temp"].units)
PY
```

`replay` passes the **actual** five-minute forcing received in cells 450,
449, 188 and 428 to batch SuPy. It checks 14 outputs per exchange to
absolute tolerance 10⁻⁸ and relative tolerance 10⁻¹⁰ in the output's own
units. The YAML loader can warn about its default example forcing filename.
The replay supplies an in-memory forcing table and explicitly checks rain
and both downward radiation inputs. Inspect each `kernel_warnings.csv`.
Matching SuPy tests the library interface. It does not validate the weather.

## Local perturbation

```bash
make -C "$REG" perturb
head -n 7 "$WORK/perturb/response.csv"
```

This runs a two-hour uniform control and a repeat with nine changed hourly
profiles. It checks the YAML of each site, the exact footprint of the first
flux change, the absence of an early atmospheric response and subsequent
temperature and wind changes outside the square. The first two layer centres
are near 70 and 210 m above ground. Air can respond through transport,
mixing and pressure adjustment. The test cannot separate those mechanisms.

## Full eight-day comparison

Keep the same work directory to reuse the two verified analyses. Repeating
the surface build is unnecessary. Use fresh run directories so short and
long runs remain separate.

```bash
make -C "$REG" analyses wps weather HOURS=198
for choice in mapped-true interior_mean-true interior_cover-true interior_heat-true \
              mapped-false interior_mean-false; do
    make -C "$REG" run product MINUTES=11520 \
        VARIANT="${choice%-*}" FEEDBACK="${choice#*-}" \
        RUN="$WORK/full/$choice"
done
for f in true false; do
    python "$REG/contrast.py" "$WORK/full" --feedback "$f"
done
make -C "$REG" replay RUN="$WORK/full/mapped-true" MINUTES=11520
make -C "$REG" controls
```

Each native run produces 2305 surface and 385 atmospheric files including
the initial state. On this mesh allow several GB per run and extra space
for checkpoints. `CHECKPOINT=2160` saves a checkpoint every six hours.
Keep its matching `erfbdy` directory. Before restarting, copy the inputs to
a new sibling directory and run with `erf.restart=../mapped-true/chk02160`
and `erf.erfbdy_file=../mapped-true/erfbdy`. Use the same site files, clock,
radiation cadence, grid, boundary settings and end time.

All configurations retain the same terrain, grid, site coordinates and
initial atmosphere. The analysis excludes the four outer cells on each
side, leaving 448 cells. The primary controls preserve all 416 outer site
files exactly. Within the interior they preserve the integrated area of
each land cover and the total heat supply at each hour. Heights use the
area of the corresponding cover as weights. Frontal area indices and
roughness parameters use plan area. A representative mean roughness does
not guarantee equal total drag.

| Variant | Interior land and morphology | Interior heat | Outer bands |
| --- | --- | --- | --- |
| `mapped` | London | London | London |
| `interior_mean` | Interior mean | Interior mean | London |
| `interior_cover` | London | Interior mean | London |
| `interior_heat` | Interior mean | London | London |
| `mean` | Domain mean | Domain mean | Same as interior |
| `cover` | London | Domain mean | Same treatment |
| `heat` | Domain mean | London | Same treatment |
| `patch` | Domain mean | Domain mean except nine cells | Domain mean |

Use the first four rows to distinguish land and heat effects. For example,
compare `interior_cover` with `interior_mean` and compare `mapped` with
`interior_heat`. Both contrasts vary land alone. A difference between them
measures the interaction. The domain-wide mean controls retain the whole
domain's totals but can change the total heat entering the analysis area.
Use `--control mean` with `contrast.py` for this sensitivity.

`contrast.py` reports mapped minus control. Use the signed area-weighted
mean to assess a shift and the root mean square to assess spatial change.
They answer different questions. With feedback off, the two surfaces should
still give different QH, while all requested atmospheric fields agree every
half hour and forcing inputs agree at all five-minute exchanges. Failures
stop the comparison.

The scores use 2012-08-16 00:00 to 2012-08-23 00:00 UTC after one day of
spin-up. The nearest 1 km cell covers a different surface from the changing
tower footprint. Its 80 m forcing is above the tower instrument at 50.3 m.
`controls` keeps measured meteorology and tower height fixed. It crosses
tower and mapped land with fixed, local-mean, rescaled hourly and local
hourly heat. Read `metrics.csv` in each output directory. Each score uses
the half-hour observations passing the UK case QC filter. Do not treat
the two sampling heights as observations of the same air parcel.

## Interactive radiation

Use the same adapter and a second ERF build. The RRTMGP and EKAT
submodules and their nested dependencies must match the ERF gitlinks.

```bash
git submodule update --init Submodules/RRTMGP Submodules/ekat
git -C Submodules/ekat -c url.https://github.com/.insteadOf=git@github.com: \
    submodule update --init
make -C Exec/RegTests/SUEWS BUILD="$RUN/rad" SUEWS_ROOT="$PREFIX" \
    RRTMGP=ON NETCDF=ON JOBS=4 \
    CMAKE_FLAGS="-DNETCDF_INCLUDES=$inc -DNETCDF_LIBRARIES_C=$lib/libnetcdf.so"
make -C "$REG" coeff
for v in mapped interior_mean; do
    make -C "$REG" run product EXE="$RUN/rad/Exec/erf_exec" \
        RADIATION=rrtmgp VARIANT="$v" MINUTES=11520 \
        RUN="$WORK/live/$v-true"
done
python "$REG/contrast.py" "$WORK/live"
make -C "$REG" replay RUN="$WORK/live/mapped-true" MINUTES=11520
```

RRTMGP solves at the start of each 300 s interval, using ERF cloud water,
a fixed ozone mixing ratio and the last available surface properties. ERF
holds the fluxes and heating rates until the next radiation call. The
surface initialisation uses 289.42 K and broadband albedo 0.15. Compare
mapped and uniform surfaces **within** a radiation configuration. Switching
from prescribed radiation to RRTMGP changes atmospheric heating as well as
the incident radiation seen by the surface.

## Reference results for the eight-day run

The area mean conceals much of the local change in sensible heat. With
tower radiation, the mapped surface raised mean QH by 1.41 W m⁻² across
the 448 interior cells. The root mean square (RMS) difference was
23.85 W m⁻². With feedback disabled, the two land maps still produced
an RMS difference of 23.68 W m⁻² in QH, while the atmospheric fields
agreed at all saved times.

The table compares mapped minus `interior_mean` with feedback enabled.
It covers 336 half-hours after spin-up. Each flux is the mean of six
five-minute exchanges ending at the stated time. Temperatures are
instantaneous at heights above ground. The RMS pools area-weighted
squared differences over space and time.

| Quantity | Tower radiation | RRTMGP |
| --- | ---: | ---: |
| Mean QH difference (W m⁻²) | +1.41 | +1.65 |
| RMS QH difference (W m⁻²) | 23.85 | 26.94 |
| RMS QE difference (W m⁻²) | 21.78 | 29.26 |
| RMS temperature difference at 80 m (K) | 0.129 | 0.129 |
| RMS temperature difference at 500 m (K) | 0.062 | 0.066 |
| RMS temperature difference at 1,000 m (K) | 0.061 | 0.062 |

Read both `contrast.py` products after running the two examples above.

```bash
python - "$WORK/full" "$WORK/live" <<'PY'
from pathlib import Path
import csv, math, sys

for run in map(Path, sys.argv[1:]):
    with (run / "mapped_vs_interior_mean_coupled.csv").open() as f:
        rows = list(csv.DictReader(f))
    for field in ("suews_qh", "suews_qe", "T80_K", "T500_K", "T1000_K"):
        x = [r for r in rows if r["name"] == field]
        assert [int(r["minutes"]) for r in x] == list(range(1470, 11521, 30))
        mean = sum(float(r["delta"]) for r in x) / len(x)
        rms = math.sqrt(sum(float(r["rms"])**2 for r in x) / len(x))
        print(run.name, field, f"{mean:+.4f}", f"{rms:.4f}")
PY
```

The tower comparison asks a separate question. At UK-KCL, the mapped
run overestimated QH by 38.08 W m⁻² with tower radiation and 59.80 W m⁻²
with RRTMGP across 327 accepted half-hours. The corresponding RMSEs
were 64.54 and 96.40 W m⁻². Compare these values with the QH rows in
each mapped run's `replay/metrics.csv` file. The change between radiation
configurations includes the response of the atmosphere.

## Interpretation and provenance

The 36 × 24 × 40 fitted grid has 1 km horizontal spacing and a 16.8 km
model top. The atmosphere is driven by six-hourly ERA5 boundary analyses,
including an opt-in dry-density target. The case uses three-dimensional
Smagorinsky mixing, warm-rain Kessler microphysics and no separate MOST
or planetary boundary layer scheme. Kessler provides all rain. Inflow does
not prescribe cloud condensate. Check cloud water in `atmos*`,
downwelling radiation and rain in `surface*`, and pressure departures in
`verification.json` before interpreting flux errors. The domain size
and turbulence closure limit the use of this case to coupling research.

The land map bins 86588 equal-area London samples by centre after
normalising rounding in the seven fractions. The SiteSelect year is 2015.
The [WRF–SUEWS study](https://gmd.copernicus.org/articles/17/91/2024/)
provides background. This experiment uses neither its runtime nor its
standalone SUEWS version. Inland water enters the SUEWS fractions on this
all-land ERF mask. The hourly heat forcing uses area overlap with the
August AH4GUC present-day tiles labelled 2010. Both day types receive the
same profile, linearly interpolated to UTC exchange ends. These profiles
are a climatology. They do not reconstruct actual emissions in August 2012.

The KCL forcing and evaluation use [Urban-PLUMBER v1, Lipson et al.
(2022)](https://doi.org/10.5281/zenodo.7104984). The tower-controlled
case cannot validate downwelling radiation independently. Flux balance,
replay agreement and restart equivalence test numerical consistency.
None can rule out biases in the land inputs, boundary-layer mixing,
radiation or weather.
