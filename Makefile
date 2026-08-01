# EpiRadar — common verification targets (GNU Make)
# Windows: use Git Bash `make test` or `python run_all.py`

PYTHON ?= python
ROOT   := $(dir $(abspath $(lastword $(MAKEFILE_LIST))))

.PHONY: test determinism smoke-gi align-japan align-fisher verify sim-a sim-b sim-c sim-all

test:
	cd "$(ROOT)" && $(PYTHON) -m pytest tests/test_suite.py -q -m "not slow"

determinism:
	cd "$(ROOT)" && $(PYTHON) experiments/determinism_check.py

smoke-gi:
	cd "$(ROOT)" && $(PYTHON) experiments/smoke_gi.py

align-japan:
	cd "$(ROOT)" && $(PYTHON) experiments/align_japan.py

align-fisher:
	cd "$(ROOT)" && $(PYTHON) experiments/align_fisher.py

verify: test determinism smoke-gi align-japan align-fisher

fetch-mhlw:
	cd "$(ROOT)" && $(PYTHON) code/fetch_mhlw_jpn_tests.py

sim-a:
	cd "$(ROOT)/code" && $(PYTHON) run_simulation_study.py a 1 6

sim-b:
	cd "$(ROOT)/code" && $(PYTHON) run_simulation_study.py b 1 6

sim-c:
	cd "$(ROOT)/code" && $(PYTHON) run_simulation_study.py c 1 6

sim-all:
	cd "$(ROOT)/code" && $(PYTHON) run_simulation_study.py all 1 6
