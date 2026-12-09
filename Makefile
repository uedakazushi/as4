PYTHON ?= .venv/bin/python
ROUNDS ?= 1
MINUTES ?= 20
VERIFY_MINUTES ?= 5
NODE ?= node
DOCUMENT ?= papers/as4

.PHONY: help setup doctor context check verify verify-current pdf research runtime-test cloud-setup cloud-start cloud-check cloud-smoke tex-proof-smoke
help:
	@echo 'setup         Create .venv and install the pinned Python dependency'
	@echo 'doctor        Read-only environment diagnosis'
	@echo 'context       Show current task and evidence paths without running verifiers'
	@echo 'check         Validate task state and repository workflow contracts'
	@echo 'verify        Validate contracts and run all exact mathematical verifiers'
	@echo 'verify-current Check current cubic-descent and Frobenius certificates'
	@echo 'pdf           Build DOCUMENT with LuaLaTeX (default: papers/as4)'
	@echo 'tex-proof-smoke  Build the proof-heading regression test with LuaLaTeX/latexmk'
	@echo 'research      Run bounded Codex cycles and save main (ROUNDS=1 MINUTES=20 VERIFY_MINUTES=5)'
	@echo 'runtime-test  Exercise the driver with a fake Codex process; no model calls'
	@echo 'cloud-setup   Install dependencies; check core and two small tangent calculations'
	@echo 'cloud-start   Show current research entry and local data catalog; no model calls'
	@echo 'cloud-check   Run bounded core/tangent checks; no full task gate or downloads'
	@echo 'cloud-smoke   Explicit native/Japanese-PDF smoke; separate from research startup'

setup:
	bash scripts/bootstrap.sh

doctor:
	$(PYTHON) scripts/doctor.py

context:
	$(PYTHON) scripts/research_context.py

check:
	$(PYTHON) scripts/check_project.py

verify:
	$(PYTHON) scripts/check_project.py --verify

verify-current: check
	$(NODE) code/audit_first_I_structural_descent.js
	$(PYTHON) code/verify_finite_cubic_descent.py
	$(PYTHON) code/verify_first_I_double_root_rank_zero.py
	$(PYTHON) code/verify_frobenius_witness.py --full-tor

pdf:
	$(PYTHON) code/build_pdfs.py --only $(DOCUMENT)

research:
	$(PYTHON) scripts/research_cycle.py --rounds $(ROUNDS) --minutes $(MINUTES) --verification-minutes $(VERIFY_MINUTES) --commit --push --expected-remote uedakazushi/as4

runtime-test:
	$(PYTHON) scripts/test_research_cycle.py
	$(PYTHON) scripts/test_research_progress.py
	$(PYTHON) scripts/test_research_context.py
	$(PYTHON) scripts/test_assets.py
	$(PYTHON) scripts/test_cloud_research_start.py

cloud-setup:
	bash scripts/cloud_codex_setup.sh

cloud-start:
	$(PYTHON) scripts/cloud_research_start.py

cloud-check:
	$(PYTHON) scripts/cloud_codex_check.py tangent

cloud-smoke:
	$(PYTHON) scripts/cloud_codex_check.py smoke

tex-proof-smoke:
	mkdir -p build/tex-proof-smoke
	latexmk -lualatex -outdir=build/tex-proof-smoke scripts/tex-proof-smoke.tex
