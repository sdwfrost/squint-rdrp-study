PYTHON ?= python3
UV ?= uv
SQUINT_THREADS ?= 8

.PHONY: all fetch core storage asr islands prototypes pareto figures verify render clean

all: fetch core storage asr islands prototypes pareto figures verify render

fetch:
	$(PYTHON) scripts/00_fetch_rdrp_scan.py

core:
	SQUINT_THREADS=$(SQUINT_THREADS) $(PYTHON) scripts/01_run_core_benchmarks.py

storage:
	$(PYTHON) scripts/02_run_storage_and_subset.py

asr:
	SQUINT_THREADS=$(SQUINT_THREADS) $(UV) run --with numpy --with scipy python3 scripts/03_run_ancestors_and_bubbles.py

islands:
	$(PYTHON) scripts/04_run_islands_ablation.py

prototypes:
	SQUINT_THREADS=$(SQUINT_THREADS) $(UV) run --with numpy --with scipy python3 scripts/05_prototype_new_features.py

pareto:
	SQUINT_THREADS=$(SQUINT_THREADS) $(PYTHON) scripts/05b_run_sensitivity_pareto.py

figures:
	MPLCONFIGDIR=/tmp/mpl_squint_rdrp $(UV) run --with matplotlib --with numpy --with scipy python3 scripts/06_make_figures.py

verify:
	$(PYTHON) scripts/08_verify_numbers.py

render:
	$(PYTHON) scripts/07_render_manuscript.py

clean:
	rm -rf .work
