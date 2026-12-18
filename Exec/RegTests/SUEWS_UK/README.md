# UK tower evaluation of the SUEWS library

This experiment asks two questions. Does a native client of `liberf_suews.so`
return the same fluxes as a batch SuPy simulation? How well do the fluxes
driven by tower meteorology match independent tower measurements? The two
tests use the same sites as the [WRF–SUEWS study](https://gmd.copernicus.org/articles/17/91/2024/).
They use a different period and experimental design. A separate command
scores subsequent ERF runs.

## Reproduce the offline comparison

Use Linux, GNU Make, a C compiler, Python 3.12 and the build prerequisites
for the [pinned, unmodified SUEWS source](https://github.com/UMEP-dev/SUEWS/commit/96351d9672e7ab38eeaa510fd7e1b98d3b8da52c).
Set `SUEWS_ROOT` to that clean checkout, `PREFIX` to a dedicated adapter
installation, `WORK` to a fresh result directory and `INPUTS` to a directory
containing only input data. Use absolute paths outside the ERF tree.
Run from the ERF root. Skip the installation steps for an existing matching
build and activate its virtual environment.

```sh
uv venv --python 3.12 "$SUEWS_ROOT/.venv"
. "$SUEWS_ROOT/.venv/bin/activate"
uv pip install ninja netCDF4 PyYAML
make -C "$SUEWS_ROOT" dev
make -C Source/LandSurfaceModel/SUEWS/adapter install \
    SUEWS_ROOT="$SUEWS_ROOT" PREFIX="$PREFIX" JOBS=4
make -C Exec/RegTests/SUEWS_UK check plot \
    SUEWS_ROOT="$SUEWS_ROOT" PREFIX="$PREFIX" WORK="$WORK" INPUTS="$INPUTS"
```

Obtain the four UTC NetCDF files from the two site `timeseries` directories
in `Urban-PLUMBER_FullCollection_v1.zip` from
[Urban-PLUMBER v1](https://doi.org/10.5281/zenodo.7104984) (CC BY 4.0).
Put these files directly in `INPUTS` before running `check`.

```text
UK-KingsCollege_clean_observations_v1.nc
UK-KingsCollege_metforcing_v1.nc
UK-Swindon_clean_observations_v1.nc
UK-Swindon_metforcing_v1.nc
```

The `check` target first runs `prepare`, `offline` and `evaluate`. It checks
the paired series independently against the original NetCDF files, including
QC coverage, error metrics, diurnal bins, radiation closure, roughness and
rejection of incomplete model series. The optional `plot` target uses
Matplotlib to draw `offline/diurnal.png`.

## Sites and forcing

Each `cases/<site>/` directory contains a single grid (`gridiv=1`).
`supy.yml` is the validated SuPy input. `config.yml` is the corresponding
resolved engine input for the external library. `case.json` records the
source and input hashes and site parameters. The site metadata in each
metforcing file supplies coordinates, elevation, forcing height, roughness,
displacement, building and tree heights, population, mean anthropogenic
heat and surface fractions. Paved cover includes roads and other paving
and equals impervious cover minus roof cover.

| Site | Height / z0m / displacement (m) | Paved | Buildings | Trees | Grass | Bare soil | Water |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: |
| UK-KCL, London KSSW | 50.3 / 1.68 / 14.65 | 0.39 | 0.40 | 0.03 | 0.04 | 0.00 | 0.14 |
| UK-SWN, Swindon | 12.5 / 0.50 / 3.50 | 0.33 | 0.16 | 0.09 | 0.36 | 0.06 | 0.00 |

Both sites assume a 20% evergreen share of tree cover, 80% initial soil
capacity, summer maximum leaf area and vegetation albedo, and no irrigation.
The pinned SuPy sample supplies common surface coefficients, including OHM
storage, conductance, frontal areas, water routing, a nominal area of
785,000 m² and pipe capacity of 100 mm. These are shared assumptions.
Other omitted fields use SuPy defaults. NARP uses supplied longwave
radiation. For J11, both day and night use resident density in persons
per hectare. Dividing site mean heat by this density for `qf_a`, setting
`qf_b` and `qf_c` to zero and using a flat profile gives constant QF
(78.5 and 8 W m⁻² respectively). The run checks this directly. No flux
observations enter the parameter selection.

The run starts at 00:00 UTC on 15 August 2012 and ends at 00:00 UTC on
23 August. UK standard time equals UTC throughout, with no daylight saving
shift. Following [Lipson et al. (2022)](https://doi.org/10.5194/essd-14-5157-2022),
the 384 half-hour timestamps mark interval ends. Each block supplies six
five-minute steps with the same meteorology. The first ends at 00:05
on day 228 and the last at 00:00 on day 236. This preserves incident
energy and rain totals but loses within-block variability.

`forcing.csv` gives UTC end time, then the ABI fields in declaration order,
then east and north wind, specific humidity, pressure in Pa and temperature
in K for host preparation. Wind speed is the magnitude of the two components.
Temperature and pressure convert to °C and hPa. For specific humidity q
(kg/kg), pressure p (Pa) and temperature T (°C), vapour pressure is
qp/(0.622 + 0.378q) and saturation pressure is
611.2 exp(17.67T/(243.5+T)) Pa. RH is 100 times their ratio.
Rain rate in kg m⁻² s⁻¹ times 300 gives interval mm. Snowfall must be zero.
Shortwave and longwave fluxes retain W m⁻². Gap-filled forcing is allowed
and flagged in `forcing_qc.csv`. The scored week has a separate count file.

## Implementation and science checks

`replay.c` runs one native context per site. SuPy independently consumes the
same forcing in memory, including pressure in hPa. `offline/<site>/equivalence.csv`
checks all 14 outputs for all 2,304 steps, including spin-up. The tolerance
is 1e−8 in each output's native units plus 1e−10 times the absolute SuPy value.
`linkage.log` and `run.json` identify the library and replay. Agreement checks
the interface. Both paths use the same physical model.

The first 24 hours let surface water and daily temperature history adjust.
One day cannot establish soil equilibrium. The predetermined scoring period
covers 16–22 August, with 336 possible half-hours. Model means use six
consecutive steps. Each observed variable must be finite with its own QC
flag equal to zero. Net radiation requires all four measured components
on the same interval, downward minus upward. Incoming radiation is forcing,
so the radiation comparisons use outgoing shortwave, outgoing longwave
and net radiation. Missing night-time shortwave limits net radiation coverage.

`pairs.csv` contains the observations and predictions at the matched interval
ends. `metrics.csv` reports pair count N, both means, MAE, RMSE and mean
bias (model minus tower). `diurnal.csv` uses 48 bins labelled by interval
**start** in UTC with the same paired mask. Empty bins have N = 0.
The observational scores have no acceptance threshold.

### Offline reference results

The native and SuPy paths agreed exactly on 64,512 scalar comparisons.
All errors below are in W m⁻².

| Site | Flux | N | MAE | RMSE | Mean bias |
| --- | --- | ---: | ---: | ---: | ---: |
| UK-KCL | QH | 327 | 63.70 | 73.95 | +58.85 |
| UK-KCL | QE | 276 | 24.52 | 34.03 | −4.83 |
| UK-KCL | Net radiation | 218 | 4.27 | 5.62 | −1.57 |
| UK-KCL | SW up | 218 | 2.57 | 3.27 | +0.90 |
| UK-KCL | LW up | 336 | 3.49 | 4.67 | +0.44 |
| UK-SWN | QH | 335 | 30.26 | 38.04 | −4.04 |
| UK-SWN | QE | 284 | 20.97 | 29.69 | +13.04 |
| UK-SWN | Net radiation | 203 | 12.67 | 15.88 | −12.33 |
| UK-SWN | SW up | 221 | 2.67 | 3.46 | +1.92 |
| UK-SWN | LW up | 336 | 6.90 | 10.07 | +6.76 |

London QH is high throughout the mean daily cycle. Swindon's small mean
QH bias conceals a daytime underestimate and a night-time overestimate.
The constant QF assumption, initial state, short period and differences in
instrument footprints limit inference. Swindon has 127 gap-filled incoming
shortwave intervals in the scoring week, including 119 derived from ERA5.
KCL has nine gap-filled wind intervals and five for pressure.

## Run the atmospheric columns

The [London example](../../../Docs/sphinx_doc/CouplingToSUEWS.rst) follows
one exchange from the SUEWS library to the ERF update and shows how to
compare the half-hour mean with the tower observation.

Use the [ERF CPU executable](../SUEWS/README.md) linked to the same library.
After the offline check above, keep `WORK` pointing to that result and set
`EXE` to the absolute path to `erf_exec`. For the commands below, build
with `NETCDF=ON`, MPI and parallel NetCDF-C. Run from the ERF root.

```sh
set -e
case_dir=Exec/RegTests/SUEWS_UK
for rain in tower erf; do
    make -C "$case_dir" prepare WORK="$WORK/$rain" SUEWS_ROOT="$SUEWS_ROOT" INPUTS="$INPUTS"
    for site in UK-KCL UK-SWN; do
        for feedback in false true; do
            make -C "$case_dir" column FORMAT=netcdf WORK="$WORK/$rain" EXE="$EXE" \
                SITE="$site" RAIN="$rain" FEEDBACK="$feedback"
        done
    done
done
make -C "$case_dir" compare FORMAT=netcdf WORK="$WORK/comparison" OFFLINE="$WORK" \
    TOWER="$WORK/tower" ERF_RAIN="$WORK/erf"
```

Each run advances an 8 km × 8 km periodic domain of 4 × 4 identical columns
for 69,120 steps of 10 s. The lowest cell centre coincides with the tower.
London uses 16 layers of 100.6 m and Swindon uses 64 layers of 25 m.
Initial profiles assume a potential temperature gradient of 0.003 K/m
above the tower and halve the water vapour mixing ratio towards the top.
The soundings constrain horizontal winds and potential temperature on a
900 s relaxation timescale. The diffusivities for temperature and scalars
are 5 m²/s. The experiment prescribes incoming shortwave and longwave
radiation. It tests surface feedback in an idealised atmosphere. It has
no horizontal advection of weather systems or regional boundary forcing.

With `RAIN=tower`, the measured or gap-filled rain is supplied only to land.
With `RAIN=erf`, Kessler supplies rain, and sedimentation has no inflow
at the top. The comparison uses column (0, 0) and checks the case digests,
the actual YAML, matching observations and exchange timing. Only the
directory-dependent source locator varies between resolved input files.
The comparison also checks net radiation and energy closure to 1e-8 W/m²,
cumulative rainfall to 1e-9 mm and the prescribed depths to 1e-10 mm.
It writes `metrics.csv`, `rain.csv` and `fluxes.png` in `comparison`.

### Atmospheric results

Mean absolute errors in W/m² use the same measured pairs as the offline
results above. With feedback off, ERF advances SUEWS and records its fluxes
without applying them to the atmosphere. With feedback on, ERF applies the
previous exchange. The rainfall totals include the initial day, whereas
heat flux errors exclude it.

| Rain source | Feedback | London QH | London QE | Swindon QH | Swindon QE |
| --- | --- | ---: | ---: | ---: | ---: |
| Tower | Off | 63.34 | 24.56 | 35.22 | 25.41 |
| Tower | On | 60.79 | 24.63 | 31.20 | 17.79 |
| ERF | Off | 64.14 | 24.84 | 35.65 | 25.30 |
| ERF | On | 62.28 | 24.99 | 33.58 | 22.94 |

With feedback, ERF produced 5.52 mm of rain in London and 16.41 mm in
Swindon. The tower series contained 1.80 and 23.20 mm respectively. London
sensible heat remained too high by 51.00 W/m² in the ERF rain case.
The improvement in Swindon latent heat with tower rain was smaller when
ERF generated the rain. These short experiments cannot establish an
improvement over offline SUEWS or a regional model.

An earlier trial with the extrapolated rain boundary produced 580.71 and
2,494.43 mm. Integrating the incoming sedimentation flux in a single-column
replay accounted for 571.87 and 2,477.65 mm. Those trials are excluded.
The [wet-top regression](../SUEWS/check.py) exercises the closed boundary
and compares the legacy setting against an independent control.

## Read or rescore a native grid

In `FORMAT=netcdf` runs the driver requests ERF's first 2D stream every
30 steps and turns off the text trace. For a tower-rain run the
directory `$WORK/tower/column/UK-KCL/true` contains a startup file and
2,304 exchange files from `surface00030_d01.nc` to `surface69120_d01.nc`.
Each has one time, stored in `current_time` in seconds with a UTC origin
in `current_time_units`. Use `[0, j, i]` for
the bottom slab. The [London guide](../../../Docs/sphinx_doc/CouplingToSUEWS.rst)
reads two consecutive files and checks QH against the tower.

The driver checks all 16 cells before scoring one column. To score a
different column without running ERF again, give its zero-based i and j.

```sh
make -C "$case_dir" host FORMAT=netcdf WORK="$WORK/tower" SITE=UK-KCL \
    FEEDBACK=true COLUMN="1 2"
```

The default source is the run directory for the requested site and
feedback setting. Set `SURFACE_DIR` to read another directory with
the same configuration. Check `exchanges.csv`, `metrics.csv`,
`pairs.csv`, `diurnal.csv` and `scores.json` under
`$WORK/tower/host_on/UK-KCL/i1_j2/`. The digest in `scores.json`
includes the startup file. The results for a given site, feedback
setting and column share a path. Keep different experiments in
separate work directories.

For builds without NetCDF, `FORMAT=log` remains the default for
`column`, `host` and `compare`. To compare two independent runs of
the same case at cell (0, 0), set `LOG_WORK` to the corresponding
log-based experiment directory and run the following check.

```sh
make -C "$case_dir" check-surface WORK="$WORK/tower" LOG_WORK="$LOG_WORK" \
    SITE=UK-KCL FEEDBACK=true
```

## Score an existing ERF log

Use one site per run with its resolved YAML, grid 1, zero UTC offset,
`start_datetime = "2012-08-15 00:00:00"`, 691,200 s duration and
`erf.suews.diagnostics = true`. Use the indicated measurement height for
`erf.suews.height` and twice that height for the uniform vertical cell depth.
For prescribed radiation, append the site's `radiation.inputs` to the ERF
inputs in place of any shorter series. Omit it for interactive radiation.
The host supplies the remaining meteorology and precipitation. Record
the atmospheric setup, forcing choice and tower column before scoring.

```sh
make -C Exec/RegTests/SUEWS_UK host WORK="$WORK" SITE=UK-KCL \
    LOG="$KCL_LOG" COLUMN="0 0"
make -C Exec/RegTests/SUEWS_UK host WORK="$WORK" SITE=UK-SWN \
    LOG="$SWN_LOG" COLUMN="0 0"
```

Supply the complete ERF log for each site and the chosen zero-based i and j.
The reader checks the grid, height, stride, exchange calendar, QF, radiation
balance and feedback increments. It scores the reported surface flux at exchange time.
The atmosphere receives held fluxes in the next interval. Results go to
`host_on/<site>/i<I>_j<J>/` or `host_off/<site>/i<I>_j<J>/`.
Keep separate work directories for different experiments. The log alone
cannot establish that the entire YAML or atmospheric configuration matches.
Retain those inputs with the run.

## Data attribution

The source is [Urban-PLUMBER v1](https://doi.org/10.5281/zenodo.7104984),
described by [Lipson et al. (2022)](https://doi.org/10.5194/essd-14-5157-2022).
London observations are documented by [Björkegren et al. (2015)](https://doi.org/10.1016/j.atmosenv.2015.10.012)
and Kotthaus and Grimmond [part 1](https://doi.org/10.1016/j.uclim.2013.10.002)
and [part 2](https://doi.org/10.1016/j.uclim.2013.10.001).
Swindon observations are documented by [Ward et al. (2013)](https://doi.org/10.5194/acp-13-4645-2013).
