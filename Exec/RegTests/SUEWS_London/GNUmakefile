# Use a dedicated absolute WORK directory outside the ERF source tree.
ERF := $(abspath ../../..)
PYTHON ?= python3
EXE ?= $(ERF)/build-suews/Exec/erf_exec
MPIEXEC ?= mpiexec
ERF_ARGS ?=
RANKS ?= 6
WORK ?=
WEATHER = $(WORK)/weather
INPUTS ?= $(WORK)/data
SITE_FILE ?= $(INPUTS)/SUEWS_SiteSelect.txt
HEAT_FILE ?= $(INPUTS)/heat/august.npz
SUEWS_ROOT ?=
WPS ?=
GEOG ?=
HOURS ?= 198
VARIANTS ?= mapped mean cover heat patch interior_mean interior_cover interior_heat
VARIANT ?= mapped
RADIATION ?= tower
FEEDBACK ?= true
MINUTES ?= 30
PLOT_MINUTES ?= 30
CHECKPOINT ?= -1
RUN ?= $(WORK)/$(RADIATION)/$(VARIANT)-$(FEEDBACK)
SELECT = --variant "$(VARIANT)" --feedback "$(FEEDBACK)" --minutes "$(MINUTES)"
PROFILE = $(SELECT) --radiation "$(RADIATION)"

.NOTPARALLEL:
.PHONY: help check-analysis paths analyses wps weather site-data tower sites coeff setup run verify product replay controls perturb

help:
	@echo 'Read README.md. Use an absolute WORK directory and an external ERF executable.'

check-analysis:
	$(PYTHON) check_analysis.py

paths:
	@test -n "$(WORK)" && test "$(WORK)" = "$(abspath $(WORK))" && test "$(WORK)" != / || \
	  { echo 'Set WORK to a dedicated absolute path'; exit 1; }
	mkdir -p "$(WORK)"

analyses: paths
	$(PYTHON) arco.py "$(WEATHER)" --hours "$(HOURS)"

wps: paths
	@test -n "$(WPS)" && test -x "$(WPS)/geogrid/geogrid.exe" && \
	  test -x "$(WPS)/metgrid/metgrid.exe" && test -d "$(GEOG)" || \
	  { echo 'Set WPS and GEOG to the WPS installation and static data'; exit 1; }
	@test -f "$(WEATHER)/ERA5:2012-08-15_00"
	$(PYTHON) weather.py "$(WEATHER)" "$(WORK)/met" --hours "$(HOURS)" \
	  --namelist "$(abspath namelist.wps)" --wps "$(WPS)" --geog "$(GEOG)"
	cd "$(WEATHER)" && "$(abspath $(WPS))/geogrid/geogrid.exe"
	cd "$(WEATHER)" && $(MPIEXEC) -n 4 "$(abspath $(WPS))/metgrid/metgrid.exe"

weather: paths
	$(PYTHON) weather.py "$(WEATHER)" "$(WORK)/met" --hours "$(HOURS)"

site-data: paths
	mkdir -p "$(INPUTS)"
	curl -fL --retry 3 -o "$(SITE_FILE).part" \
	  "https://raw.githubusercontent.com/Urban-Meteorology-Reading/WRF-SUEWS/cd6780996d30af4f85012d13bd3f8118b00d94c3/WSPS/sample-case/data/SUEWS_SiteSelect.txt"
	mv "$(SITE_FILE).part" "$(SITE_FILE)"
	$(PYTHON) heat.py "$(INPUTS)/heat"

tower: paths
	$(MAKE) -C ../SUEWS_UK prepare WORK="$(WORK)/tower" INPUTS="$(INPUTS)" \
	  SUEWS_ROOT="$(SUEWS_ROOT)" PYTHON="$(PYTHON)"

sites: paths
	$(PYTHON) sites.py "$(WEATHER)/geo_em.d01.nc" "$(SITE_FILE)" "$(HEAT_FILE)" \
	  "$(WORK)/tower/cases/UK-KCL/config.yml" "$(WORK)/setups" $(VARIANTS)

coeff: paths
	mkdir -p "$(WORK)/coeff"
	for src in "$(ERF)"/Submodules/RRTMGP/rrtmgp/data/rrtmgp-data-*.nc \
	           "$(ERF)"/Submodules/RRTMGP/extensions/cloud_optics/*.nc; do \
	  test -f "$$src" && cp "$$src" "$(WORK)/coeff/" || exit 1; \
	done

setup: paths
	$(PYTHON) prepare.py "$(WORK)" "$(RUN)" $(PROFILE) \
	  --plot-minutes "$(PLOT_MINUTES)" --checkpoint "$(CHECKPOINT)"

run: setup
	cd "$(RUN)" && $(MPIEXEC) -n $(RANKS) "$(abspath $(EXE))" inputs $(ERF_ARGS) >run.log 2>&1

verify: paths
	$(PYTHON) verify.py "$(WORK)" "$(RUN)" $(SELECT) --plot-minutes "$(PLOT_MINUTES)"

product: paths
	$(PYTHON) product.py "$(WORK)" "$(RUN)" $(PROFILE)

replay: paths
	@test -n "$(SUEWS_ROOT)"
	$(PYTHON) compare.py "$(SUEWS_ROOT)" "$(WORK)" "$(RUN)/replay" \
	  --run "$(RUN)" --variant "$(VARIANT)" --minutes "$(MINUTES)"

controls: paths
	@test -n "$(SUEWS_ROOT)"
	$(PYTHON) compare.py "$(SUEWS_ROOT)" "$(WORK)" "$(WORK)/tower_controls"

perturb: paths
	for variant in mean patch; do \
	  $(MAKE) run VARIANT="$$variant" FEEDBACK=true MINUTES=120 PLOT_MINUTES=5 \
	    RADIATION=tower RUN="$(WORK)/perturb/$$variant-true" || exit 1; \
	done
	$(PYTHON) perturb.py "$(WORK)" "$(WORK)/perturb" "$(WORK)/perturb/response.csv"
