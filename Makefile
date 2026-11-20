# FastFrac, Copyright (c) 2026 Carsten Dominik. MIT License (see LICENSE).
#
#   make            build bin/fastfrac
#   make run        build, then start the viewer (GUI); uses .venv if present
#   make test       builder, measurement, viewer and export tests (needs numpy, scipy)
#   make clean
#
# -ffp-contract=off is required: fused multiply-add changes results in the last
# bit (and differs between x86 and ARM), which breaks reproducibility and the
# bit-identical results across platforms. Do not add -ffast-math; allowing
# fused multiply-add (-ffp-contract=fast) gains only 1-8 % (measured) and breaks the reference hashes.
# On macOS/ARM, if -march=native is rejected, use: make ARCH=-mcpu=native

FC     ?= gfortran
ARCH   ?= -march=native
FFLAGS ?= -O3 $(ARCH) -ffp-contract=off -fopenmp -std=f2018 -Wall -Wno-maybe-uninitialized -Wno-character-truncation -ffpe-summary=none
BUILD  := build
BIN    := bin

SRC := src/ff_kinds.f90 src/ff_progress.f90 src/ff_rng.f90 src/ff_fdlibm.f90 src/ff_jkr.f90 src/ff_law.f90 \
       src/ff_grid.f90 src/ff_pc.f90 src/ff_proj.f90 src/ff_cca.f90 src/ff_io.f90 src/fastfrac.f90
OBJ := $(patsubst src/%.f90,$(BUILD)/%.o,$(SRC)) $(BUILD)/ff_buildinfo.o

# Rebuild whenever the sources, the Makefile or the compiler flags are DIFFERENT, not only
# newer (unpacked files keep old modification times). The checksum is also the build id
# shown by `fastfrac --version` and written to run.txt.
SRCSUM := $(shell (cat $(SRC) Makefile; echo '$(FC) $(FFLAGS)') | (sha256sum 2>/dev/null || shasum -a 256) | cut -c1-12)
STAMP  := $(BUILD)/.src-$(SRCSUM)

# gfortran on macOS from Homebrew is often installed as gfortran-14 etc.; override FC if needed.
ifeq ($(FC),f77)
  FC := gfortran
endif

# macOS: a gfortran from a conda environment links its library path twice (once itself, once via
# conda's environment variables); recent macOS versions refuse such binaries ("duplicate LC_RPATH").
UNAME_S ?= $(shell uname -s)
ifeq ($(UNAME_S),Darwin)
  ifneq (,$(findstring conda,$(shell command -v $(FC) 2>/dev/null)))
    $(warning $(FC) is from a conda environment ($(shell command -v $(FC))). On macOS its binaries may fail \
      to start ("duplicate LC_RPATH"). Use Homebrew's gfortran: run "conda deactivate" until no environment \
      is active, or "make FC=/opt/homebrew/bin/gfortran", then "make clean && make".)
  endif
endif

all: $(BIN)/fastfrac $(BIN)/fastfrac-check

$(BIN)/fastfrac: $(OBJ) | $(BIN)
	$(FC) $(FFLAGS) -o $@ $(OBJ)

$(BUILD)/%.o: src/%.f90 $(STAMP) | $(BUILD)
	$(FC) $(FFLAGS) -J$(BUILD) -c $< -o $@

$(STAMP): | $(BUILD)
	rm -f $(BUILD)/*.o $(BUILD)/*.mod $(BUILD)/.src-* $(BUILD)/ff_buildinfo.f90 $(BIN)/fastfrac $(BIN)/fdlibm_check $(BIN)/fastfrac-check
	printf 'module ff_buildinfo\n  implicit none\n  character(len=*), parameter :: FF_BUILD = "%s"\nend module ff_buildinfo\n' $(SRCSUM) > $(BUILD)/ff_buildinfo.f90
	touch $@

$(BUILD)/ff_buildinfo.o: $(STAMP)
	$(FC) $(FFLAGS) -J$(BUILD) -c $(BUILD)/ff_buildinfo.f90 -o $@

# module dependencies (compile order)
$(BUILD)/ff_rng.o:   $(BUILD)/ff_kinds.o
$(BUILD)/ff_law.o:   $(BUILD)/ff_kinds.o
$(BUILD)/ff_grid.o:  $(BUILD)/ff_kinds.o $(BUILD)/ff_jkr.o
$(BUILD)/ff_fdlibm.o: $(BUILD)/ff_kinds.o
$(BUILD)/ff_jkr.o:   $(BUILD)/ff_kinds.o $(BUILD)/ff_fdlibm.o
$(BUILD)/ff_pc.o:    $(BUILD)/ff_kinds.o $(BUILD)/ff_rng.o $(BUILD)/ff_grid.o $(BUILD)/ff_fdlibm.o $(BUILD)/ff_jkr.o
$(BUILD)/ff_proj.o:  $(BUILD)/ff_kinds.o $(BUILD)/ff_fdlibm.o
$(BUILD)/ff_progress.o: $(BUILD)/ff_kinds.o
$(BUILD)/ff_cca.o:   $(BUILD)/ff_progress.o $(BUILD)/ff_kinds.o $(BUILD)/ff_rng.o $(BUILD)/ff_grid.o $(BUILD)/ff_fdlibm.o $(BUILD)/ff_pc.o $(BUILD)/ff_jkr.o
$(BUILD)/ff_io.o:    $(BUILD)/ff_kinds.o
$(BUILD)/fastfrac.o: $(BUILD)/ff_buildinfo.o $(BUILD)/ff_progress.o $(BUILD)/ff_kinds.o $(BUILD)/ff_law.o $(BUILD)/ff_pc.o $(BUILD)/ff_cca.o $(BUILD)/ff_io.o

$(BUILD) $(BIN):
	mkdir -p $@

# fastfrac-check: Fortran measurements and checks of a run directory (very large N, no Python)
$(BIN)/fastfrac-check: $(BUILD)/ff_kinds.o $(BUILD)/ff_rng.o $(BUILD)/ff_grid.o $(BUILD)/ff_fdlibm.o \
		$(BUILD)/ff_jkr.o $(BUILD)/ff_proj.o src/fastfrac_check.f90 $(STAMP) | $(BIN)
	$(FC) $(FFLAGS) -I$(BUILD) -J$(BUILD) -o $@ $(BUILD)/ff_kinds.o $(BUILD)/ff_rng.o $(BUILD)/ff_grid.o \
		$(BUILD)/ff_fdlibm.o $(BUILD)/ff_jkr.o $(BUILD)/ff_proj.o src/fastfrac_check.f90

$(BIN)/fdlibm_check: $(BUILD)/ff_kinds.o $(BUILD)/ff_fdlibm.o tests/fdlibm_check.f90 $(STAMP) | $(BIN)
	$(FC) $(FFLAGS) -I$(BUILD) -o $@ $(BUILD)/ff_kinds.o $(BUILD)/ff_fdlibm.o tests/fdlibm_check.f90

test: all $(BIN)/fdlibm_check
	python3 tests/run_tests.py
	python3 tests/test_measure.py
	python3 tests/test_gui.py
	python3 tests/test_panel.py
	python3 tests/test_export.py
	python3 tests/test_check.py


# Start the viewer. Prefers the project environment (.venv, see README Installation);
# otherwise the system python3 must have the viewer dependencies installed.
# PYTHONPATH=python also works without `pip install -e`.
run: all
	@if [ -x .venv/bin/python3 ]; then \
	  PYTHONPATH=python .venv/bin/python3 -m fastfrac; \
	else \
	  PYTHONPATH=python python3 -m fastfrac; \
	fi

clean:
	rm -rf $(BUILD) $(BIN)

.PHONY: all run test clean
