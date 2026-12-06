# AGENTS.md

DeerLab is a Python package for analyzing dipolar EPR spectroscopy data (DEER/PELDOR): modeling, least-squares fitting, and uncertainty quantification.

## Layout

- `deerlab/`: the package (flat modules). Key ones: `model.py` (the `Model` class and model ops: link, merge, relate, lincombine), `fit.py` / `solvers.py` (SNLLS fitting), `dipolarmodel.py` / `dipolarkernel.py` (dipolar experiments and kernels), `dd_models.py` / `bg_models.py` (built-in distance and background models), `bootstrap_analysis.py` / `profile_analysis.py` (uncertainty).
- `test/`: pytest suite, one `test_<module>.py` per module.
- `benchmarks/`: `pytest-benchmark` suite (see below).
- `examples/`: sphinx-gallery scripts, executed in CI.
- `docsrc/`: Sphinx docs. Add user-facing changes to `docsrc/source/changelog.rst`.

## Setup and commands

```bash
pip install -e . --group test   # tests + benchmarks; needs pip >= 25.1
pytest                          # full test suite
pytest test/test_model_class.py # single file
pip install -e . --group docs   # docs deps
sphinx-build -b html docsrc/source docs -D plot_gallery=0   # build docs, skipping the examples
```

Supports Python >= 3.10. CI runs Ubuntu, macOS and Windows.

## Benchmarks for pull requests

Before opening a PR, benchmark your branch against `main` and put the before/after timings in the PR description.

```bash
python benchmarks/compare.py   # benchmarks main, then your working tree, side by side
```

`compare.py` fails if any mean time regresses by more than 10%. Explain any regression in the PR. Only compare runs made on the same machine.

## Authorship and accountability

AI tools may help write code, tests and documentation. Every contribution must still have an accountable human author.

- Every pull request must be opened by an identifiable human author, who is responsible for its content. AI agents must not open pull requests from their own or bot accounts.
- The author must have a verifiable research identity: real name, institutional affiliation, and a public profile with a track record (for example an ORCID, a publication record, or a GitHub contribution history).
- The author must review, understand and be able to defend every change, including the physics and numerics behind it.
- Commits and pull requests must not carry AI attribution: no `Co-Authored-By:` trailers for AI tools and no "Generated with ..." lines.

## Conventions

- **Never hide the physics.** The physical model must stay readable in the code. Keep equations, physical parameters and units explicit, and cite the reference or equation they come from. Don't bury them under opaque optimizations or abstractions, and when a speed-up changes how something is computed, add a comment explaining the physics it still implements.
- Keep comments and docstrings brief and simple. Say what the code does and why, not how.
- Public functions use numpydoc docstrings, which the API reference is built from. Keep them accurate when you change a signature.
- New features need tests in `test/`. Fitting tests use simulated data, so fix noise seeds (`whitegaussnoise(..., seed=...)`) to keep them deterministic.
- Dipolar kernels are memoized. Watch cache behavior when changing `dipolarkernel.py`.
- Packaging lives only in `pyproject.toml`, and the version lives in `VERSION` (format `vX.Y.Z`). The release process is in `releasing.md`.
