# Linux shared library. SUEWS_ROOT must be a dedicated, clean source checkout.
override PIN := $(strip $(shell cat SUEWS_REVISION))
ifeq ($(PIN),)
  $(error Missing SUEWS_REVISION)
endif
ROOT := $(realpath $(SUEWS_ROOT))
CARGO_TARGET_DIR ?= $(CURDIR)/target
export CARGO_TARGET_DIR
export ERF_SUEWS_PIN := $(PIN)
JOBS ?= 4
WORKERS ?= 1
PYTHON ?= python3

.PHONY: all verify install example check
all: verify
	$(MAKE) -C "$(ROOT)/src/suews" -j$(JOBS) all
	cargo rustc --locked --release --lib --jobs $(JOBS) -- -C link-arg=-Wl,-z,defs

verify:
	@test -n "$(ROOT)" && test "$$(git -C "$(ROOT)" rev-parse HEAD)" = "$(PIN)" || \
	  { echo "Set SUEWS_ROOT to a checkout of UMEP-dev/SUEWS at $(PIN)" >&2; exit 1; }
	git -C "$(ROOT)" diff --exit-code --quiet HEAD -- src test/fixtures/bridge/sample_resolved.yml || \
	  { echo "Modified SUEWS source" >&2; exit 1; }
	@extra=$$(git -C "$(ROOT)" ls-files -o --exclude-standard -- src) && test -z "$$extra" || \
	  { echo "Untracked SUEWS source" >&2; exit 1; }
	@test "$$SUEWS_BRIDGE_LINT_ONLY" != 1 || { echo "Native bridge required" >&2; exit 1; }
	mkdir -p target
	ln -sfnT "$(ROOT)" target/suews

install: all
	@case "$(PREFIX)" in /*) ;; *) echo "Use an absolute PREFIX" >&2; exit 1;; esac
	install -Dm755 "$(CARGO_TARGET_DIR)/release/liberf_suews.so" "$(PREFIX)/lib/liberf_suews.so"
	install -Dm644 erf_suews.h "$(PREFIX)/include/erf_suews.h"

example: verify
	sed '/^_auto_generate_annotated:/,$$d; /^    net_radiation:$$/ {n;s/value: 3$$/value: 1/;}' \
	  "$(ROOT)/test/fixtures/bridge/sample_resolved.yml" > target/kcl.yml

.PHONY: smoke boundaries
CLIENT_FLAGS = -Wall -Wextra -Werror -I"$(PREFIX)/include"
CLIENT_LIBS = -L"$(PREFIX)/lib" -Wl,-rpath,"$(PREFIX)/lib" -lerf_suews
RUN = LD_LIBRARY_PATH="$(PREFIX)/lib$${LD_LIBRARY_PATH:+:$$LD_LIBRARY_PATH}"

smoke: install example
	$(CC) -std=c11 $(CLIENT_FLAGS) tests/smoke.c $(CLIENT_LIBS) -o target/smoke
	$(RUN) target/smoke target/kcl.yml

boundaries: smoke
	$(CXX) -std=c++17 -pthread $(CLIENT_FLAGS) tests/boundaries.cpp $(CLIENT_LIBS) -o target/boundaries
	cd target && $(RUN) ./boundaries
ifneq ($(WORKERS),1)
	cd target && $(RUN) ./boundaries "$(WORKERS)"
endif

check: boundaries
	$(CXX) -std=c++17 $(CLIENT_FLAGS) tests/drive.cpp $(CLIENT_LIBS) -o target/drive
	$(RUN) $(PYTHON) tests/compare.py "$(ROOT)" target "$(WORKERS)"
