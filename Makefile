CXX      ?= g++
CXXFLAGS ?= -O3 -march=native -ffast-math -fno-finite-math-only -fopenmp
PY       ?= python3

.PHONY: all test check figures tables proposal clean
all: bin/hoss bin/hoss_eps bin/hoss_cyl

bin/hoss: src/hoss.cpp
	@mkdir -p bin
	$(CXX) $(CXXFLAGS) -o $@ $<

bin/hoss_eps: src/hoss.cpp   # same solver with the WENO-Z constant as an option
	@mkdir -p bin
	$(CXX) $(CXXFLAGS) -DEPS_OPTION -o $@ $<

bin/hoss_cyl: src/hoss.cpp   # the blunt cylinder with an impinging shock
	@mkdir -p bin
	$(CXX) $(CXXFLAGS) -DCYLINDER -o $@ $<

test: bin/hoss        ## exact relations, stored data and a solver run (seconds)
	$(PY) -m pytest -q tests

check: bin/hoss       ## rerun four short cases and compare the fields byte for byte (under a minute)
	rm -rf data/rerun_check
	$(PY) scripts/run_cases.py --name dmr_muscl_60 --name dmr_wenojs_60 --name dmr_wenoz_60 --name dmr_teno_60 --check --out data/rerun_check

figures tables:       ## figures of the proposal and the printed tables in data/tables/ (several minutes)
	@mkdir -p data/tables
	$(PY) python/figures_theory.py > data/tables/theory.txt
	$(PY) python/schemes_1d.py > data/tables/schemes_1d.txt
	$(PY) python/vortex_table.py > data/tables/vortex.txt
	$(PY) python/double_mach.py > data/tables/double_mach.txt
	$(PY) python/inlet.py > data/tables/inlet.txt
	$(PY) python/laminar_interaction.py > data/tables/laminar_interaction.txt
	$(PY) python/separation_limits.py > data/tables/separation_limits.txt
	$(PY) python/shock_interference.py > data/tables/shock_interference.txt

proposal:             ## build the PDF (needs a TeX distribution)
	$(MAKE) -C proposal

clean:
	rm -rf bin data/rerun_check python/__pycache__ tests/__pycache__ .pytest_cache
