# Run from this directory. Keep build trees and case outputs separate.
ERF := $(abspath ../../..)
BUILD ?= $(ERF)/build-suews
OUTPUT ?= $(BUILD)/verification
EXE ?= $(BUILD)/Exec/erf_exec
JOBS ?= 8
PYTHON ?= python3
RRTMGP ?= OFF
CMAKE_FLAGS ?=
.PHONY: all configure check
all: configure
	$(MAKE) -C "$(BUILD)" -j$(JOBS) erf_exec

configure:
	cmake -G "Unix Makefiles" -S "$(ERF)" -B "$(BUILD)" \
	  -DCMAKE_BUILD_TYPE=Release -DSUEWS_ROOT="$(SUEWS_ROOT)" \
	  -DERF_ENABLE_RRTMGP=$(RRTMGP) -DERF_ENABLE_MPI=$(RRTMGP) \
	  -DERF_ENABLE_NETCDF=$(RRTMGP) -DERF_ENABLE_HDF5=OFF $(CMAKE_FLAGS)

check:
	$(PYTHON) check.py --exe "$(EXE)" --yaml "$(KCL)" --output "$(OUTPUT)" \
	  $(if $(BASELINE),--baseline "$(BASELINE)") \
	  $(if $(filter ON,$(RRTMGP)),--rrtmgp "$(ERF)/Submodules/RRTMGP")

.PHONY: ranks
ranks:
	$(PYTHON) ranks.py "$(EXE)" "$(KCL)" "$(OUTPUT)"
