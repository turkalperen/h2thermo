# Contributing to h2thermo

## Development setup

The package depends on [Cantera](https://cantera.org), most reliably
installed through Conda:

```bash
conda env create -f environment.yml
conda activate ct-env
pip install -e ".[dev]"
```

Run the test suite and style check before opening a pull request:

```bash
pytest
flake8 src tests scripts examples
```

Both run in CI on every pull request (`Style and test suite`, a required
check). A second, optional workflow validates the pyCycle export inside a
live engine model; it only triggers when files under `src/h2thermo/`,
`tests/test_live_pycycle_cycle.py` or `pyproject.toml` change, and installs
pyCycle separately:

```bash
pip install -e ".[pycycle]"
pytest tests/test_live_pycycle_cycle.py -v
```

## Workflow

- Every change goes through a feature branch and a pull request; there is
  no direct push to `main`.
- Design rationale belongs in `docs/decisions.md`, not only in the pull
  request description. Pull request descriptions are not part of the
  repository's permanent history the way commits and files are, and this
  project has lost that history to a repository rebuild before.
- Validation claims are backed by a measurement against a stated reference,
  not an assumption. If a change touches how a property is computed or
  exported, `docs/validation.md` is the place to record what was checked,
  against what, and what the result was.
- Commit messages are imperative mood, no trailing period
  (`Add the pure-air row`, not `Added the pure-air row.`).

## Code style

- [PEP 8](https://peps.python.org/pep-0008/), enforced by flake8
  (see `.flake8`; line length 88).
- Public functions, classes and modules carry NumPy-style docstrings.
- Comments, docstrings and identifiers are in English.

## Scope

`docs/decisions.md` records what was deliberately left out of each change
and why, alongside what was included. Before proposing something outside
the current roadmap (see README), a short issue describing the intended
scope saves rework.

## Reporting issues

Please include the h2thermo version
(`python -c "import h2thermo; print(h2thermo.__version__)"`), the Cantera
version, and the Python version.
