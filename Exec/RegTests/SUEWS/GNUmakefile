# Run from this directory. Keep build trees and case outputs separate.
ERF := $(abspath ../../..)
BUILD ?= $(ERF)/build-suews
OUTPUT ?= $(BUILD)/verification
EXE ?= $(BUILD)/Exec/erf_exec
JOBS ?= 8
WORKERS ?= 1
PYTHON ?= python3
RRTMGP ?= OFF
SUEWS ?= $(if $(strip $(SUEWS_ROOT)),ON,OFF)
NETCDF ?= $(RRTMGP)
MPI ?= $(NETCDF)
CMAKE_FLAGS ?=
.PHONY: all configure check
all: configure
	$(MAKE) -C "$(BUILD)" -j$(JOBS) erf_exec

configure:
	cmake -G "Unix Makefiles" -S "$(ERF)" -B "$(BUILD)" \
	  -DCMAKE_BUILD_TYPE=Release -DERF_ENABLE_SUEWS=$(SUEWS) -DSUEWS_ROOT="$(SUEWS_ROOT)" \
	  -DERF_ENABLE_RRTMGP=$(RRTMGP) -DERF_ENABLE_MPI=$(MPI) \
	  -DERF_ENABLE_NETCDF=$(NETCDF) -DERF_ENABLE_HDF5=OFF $(CMAKE_FLAGS)

check:
	$(PYTHON) check.py --exe "$(EXE)" --yaml "$(KCL)" --output "$(OUTPUT)" \
	  $(if $(BASELINE),--baseline "$(BASELINE)") \
	  $(if $(filter ON,$(RRTMGP)),--rrtmgp "$(ERF)/Submodules/RRTMGP")

.PHONY: check-output
check-output:
	$(PYTHON) check_output.py "$(EXE)" "$(KCL)" "$(OUTPUT)"

.PHONY: check-map
check-map:
	$(PYTHON) check_map.py "$(EXE)" "$(KCL)" "$(OUTPUT)" --workers "$(WORKERS)"

.PHONY: check-metgrid
check-metgrid:
	$(PYTHON) check_metgrid.py "$(EXE)" "$(KCL)" "$(OUTPUT)" \
	  $(if $(filter ON,$(RRTMGP)),--rrtmgp "$(ERF)/Submodules/RRTMGP")

.PHONY: check-accelerator
check-accelerator:
	$(PYTHON) check_accelerator.py --cpu "$(EXE)" --gpu "$(GPU_EXE)" --yaml "$(KCL)" --workers "$(WORKERS)" \
	  --output "$(OUTPUT)" $(if $(filter ON,$(RRTMGP)),--rrtmgp "$(ERF)/Submodules/RRTMGP")

.PHONY: ranks
ranks:
	$(PYTHON) ranks.py "$(EXE)" "$(KCL)" "$(OUTPUT)"
