# Set WORK to a dedicated output directory outside the source tree.
PYTHON ?= python3
WORK ?=
CASES = $(WORK)/cases
SUEWS_ROOT ?=
PREFIX ?=
FORMAT ?= log
COLUMN_DIR = $(WORK)/column/$(SITE)/$(FEEDBACK)
SURFACE_DIR ?= $(COLUMN_DIR)

.NOTPARALLEL:
.PHONY: paths prepare replay offline evaluate host check plot
check: prepare offline evaluate
	$(PYTHON) check.py "$(INPUTS)" "$(WORK)"

paths:
	@test -n "$(WORK)" || { echo "Set WORK"; exit 1; }
	mkdir -p "$(WORK)"

prepare: paths
	@test -n "$(SUEWS_ROOT)" && test -n "$(INPUTS)"
	$(PYTHON) prepare.py "$(SUEWS_ROOT)" "$(INPUTS)" "$(CASES)"

replay: paths
	@test -n "$(PREFIX)" && test -f "$(PREFIX)/lib/liberf_suews.so"
	$(CC) -std=c11 -Wall -Wextra -Werror -O2 -I"$(PREFIX)/include" replay.c \
	  -L"$(PREFIX)/lib" -Wl,-rpath,"$(abspath $(PREFIX))/lib" -lerf_suews -o "$(WORK)/replay"

offline: replay
	@test -n "$(SUEWS_ROOT)"
	$(PYTHON) offline.py "$(SUEWS_ROOT)" "$(WORK)" "$(PREFIX)"

evaluate: paths
	$(PYTHON) score.py offline "$(WORK)"

host: paths
	$(PYTHON) score.py host "$(WORK)" "$(SITE)" "$(if $(filter netcdf,$(FORMAT)),$(SURFACE_DIR),$(LOG))" \
	    $(COLUMN) --format "$(FORMAT)" $(if $(FEEDBACK),--feedback "$(FEEDBACK)")

plot: paths
	MPLCONFIGDIR="$(abspath $(WORK))/mpl" $(PYTHON) plot.py "$(WORK)"

.PHONY: column
# Use separate WORK directories for experiments with different rain sources or formats.
column: paths
	@case "$(FEEDBACK)" in true|false) ;; *) echo "Use FEEDBACK=true or false"; exit 1;; esac
	@case "$(SITE)" in UK-KCL|UK-SWN) ;; *) echo "Unknown SITE"; exit 1;; esac
	@test -x "$(EXE)" && test -f "$(CASES)/$(SITE)/case.json"
	$(PYTHON) column.py "$(CASES)/$(SITE)" "$(COLUMN_DIR)" --rain "$(RAIN)" --format "$(FORMAT)"
	cd "$(COLUMN_DIR)" && "$(abspath $(EXE))" inputs erf.suews.feedback=$(FEEDBACK) > "$(FEEDBACK).log" 2>&1
	$(MAKE) host WORK="$(WORK)" SITE="$(SITE)" COLUMN="0 0" FORMAT="$(FORMAT)" FEEDBACK="$(FEEDBACK)" \
	    LOG="$(COLUMN_DIR)/$(FEEDBACK).log" SURFACE_DIR="$(COLUMN_DIR)"

.PHONY: check-surface
check-surface:
	@test -n "$(WORK)" && test -n "$(LOG_WORK)"
	$(PYTHON) check_surface.py "$(WORK)" "$(LOG_WORK)" "$(SITE)" "$(FEEDBACK)"

.PHONY: compare
compare: paths
	@test -n "$(OFFLINE)" && test -n "$(TOWER)" && test -n "$(ERF_RAIN)"
	MPLCONFIGDIR="$(abspath $(WORK))/mpl" $(PYTHON) compare.py "$(WORK)" "$(OFFLINE)" "$(TOWER)" "$(ERF_RAIN)" \
	    --format "$(FORMAT)"
