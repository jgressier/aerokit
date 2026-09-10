PYTHON ?= python3
VENV ?= .venv
VENV_BIN := $(VENV)/bin
PIP := $(VENV_BIN)/python -m pip
MKDOCS := $(VENV_BIN)/python -m mkdocs

.PHONY: help venv install docs-deps docs doc mkdocs serve-docs clean-docs

help:
	@echo "Available targets:"
	@echo "  make venv        Create the virtual environment"
	@echo "  make install     Install aerokit in editable mode"
	@echo "  make docs-deps   Install aerokit and documentation dependencies"
	@echo "  make docs        Build the MkDocs site in site/"
	@echo "  make serve-docs  Serve the documentation locally"
	@echo "  make clean-docs  Remove the generated MkDocs site"

$(VENV_BIN)/python:
	$(PYTHON) -m venv $(VENV)

venv: $(VENV_BIN)/python

install: venv
	$(PIP) install --editable .

docs-deps: install
	$(PIP) install --requirement docs/requirements.txt

docs: docs-deps
	$(MKDOCS) build

# Convenient aliases for the documentation build.
doc mkdocs: docs

serve-docs: docs-deps
	$(MKDOCS) serve

clean-docs:
	rm -rf site
