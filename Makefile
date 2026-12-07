PYTHON ?= python3
UV ?= uv
SQUINT_THREADS ?= 8

.PHONY: all fetch core storage asr islands prototypes figures render clean

all: fetch core storage asr islands prototypes figures render

fetch:
	$(PYTHON) scripts/00_fetch_rdrp_scan.py

core:
	SQUINT_THREADS=$(SQUINT_THREADS) $(PYTHON) scripts/01_run_core_benchmarks.py

storage:
	$(PYTHON) scripts/02_run_storage_and_subset.py

asr:
	SQUINT_THREADS=$(SQUINT_THREADS) $(PYTHON) scripts/03_run_ancestors_and_bubbles.py

islands:
	$(PYTHON) scripts/04_run_islands_ablation.py

prototypes:
	SQUINT_THREADS=$(SQUINT_THREADS) $(PYTHON) scripts/05_prototype_new_features.py

figures:
	MPLCONFIGDIR=/tmp/mpl_squint_rdrp $(UV) run --with matplotlib --with numpy --with scipy python3 scripts/06_make_figures.py

render:
	$(PYTHON) scripts/07_render_manuscript.py

clean:
	rm -rf .work
