# DeerLab Benchmarking Suite

This folder contains a collection of benchmark problems for DeerLab. The purpose of these benchmarks is to see how changes to DeerLab affect the performance. This suite should be run for each pull request on both the main branch and the pull request branch, and the results should be compared to see if there are any performance regressions.

This is implemented using [`pytest-benchmark`](https://pytest-benchmark.readthedocs.io).

## Benchmarks

| Group | Benchmark | File |
|---|---|---|
| `fit` | Single pathway 4pDEER | `bench_fitting.py` |
| `fit` | Single pathway 4pDEER, with the `qp`, `cvx` and `daqp` NNLS solvers | `bench_fitting.py` |
| `fit` | 4pDEER with three pathways (1, 2, 3) | `bench_fitting.py` |
| `fit` | Single pathway 4pDEER, complex-valued data with receiver phase | `bench_fitting.py` |
| `fit` | Single pathway 4pDEER, long trace | `bench_fitting.py` |
| `fit` | Single pathway 4pDEER, very long trace (2000 time points, 8 ns step) | `bench_fitting.py` |
| `fit` | Single pathway 4pDEER, long trace, parametric (`dd_gauss`), unimodal distribution | `bench_fitting.py` |
| `fit` | Single pathway 4pDEER, long trace, parametric (`dd_gauss2`) | `bench_fitting.py` |
| `fit` | Global fit of two 4pDEER traces | `bench_fitting.py` |
| `fit` | Multiple pathways 5pDEER | `bench_fitting.py` |
| `fit` | Compactness criterion (4pDEER) | `bench_fitting.py` |
| `bootstrap` | Bootstrapped 4pDEER (1 core) | `bench_bootstrap.py` |
| `bootstrap` | Bootstrapped 4pDEER (4 cores) | `bench_bootstrap.py` |
| `bootstrap` | Profile-likelihood analysis of 4pDEER (10 grid points per non-linear parameter) | `bench_bootstrap.py` |
| `nnls` | NNLS solvers (`scipy`, `daqp`, `cvx`, `qp`) on the 10 problems of a regularization-parameter search, n = 150 and 400 | `bench_nnls.py` |

Planned: multivariate (three-spin) 4pDEER.

Design choices:

- **Simulated data with a fixed noise seed** (see `conftest.py`), so every run and every branch analyzes identical data.
- **Each benchmark times a complete analysis** as a user would write it: building the experiment and model, then fitting.
- **Cold caches.** DeerLab memoizes dipolar kernels. The caches are cleared before every round, so each round costs the same as a fresh script.
- **Results are checked.** After timing, each benchmark asserts that the fitted distribution still overlaps the ground truth (the `nnls` benchmarks: that the solution matches quadprog's exact one).
- **Optional solvers are skipped** when they are not installed, or when the DeerLab revision being benchmarked does not have them, so that `compare.py` still runs against older revisions. A change that makes a fit faster by breaking it fails the benchmark instead of looking like a speed-up.

The full suite takes about 2 minutes.

## Example Usage

Install DeerLab in editable mode with the `test` dependency group (requires pip 25.1 or newer):

```bash
pip install -e . --group test
```

Run the benchmark set from the repository root:

```bash
pytest benchmarks
```

Run a subset, e.g. only the fitting benchmarks:

```bash
pytest benchmarks -k fit
```

### Comparing against main

`compare.py` benchmarks another git revision (default `main`) and then the current working tree, and prints both side by side. The base revision is checked out into a temporary git worktree, so you do not need to switch branches. Both runs use the benchmark code of the current working tree. It exits with an error if any mean time regresses by more than 10%.

```bash
python benchmarks/compare.py                    # compare against main
python benchmarks/compare.py v1.1.0             # any branch, tag or commit
python benchmarks/compare.py main --fail 5      # stricter regression threshold (%)
python benchmarks/compare.py main -- -k 4pdeer  # extra pytest arguments after --
```

This requires DeerLab to be installed in editable mode (`pip install -e .`).

### Manual comparison

Results are saved in `.benchmarks/` (git-ignored) at the repository root.

```bash
pytest benchmarks --benchmark-save=main     # on the main branch
pytest benchmarks --benchmark-compare       # on the PR branch: compare with the latest saved run
pytest-benchmark compare                    # list and compare saved runs
```

Timings depend on the machine, so only compare runs made on the same machine.

## Adding a benchmark

Add a `test_*` function to a `bench_*.py` file. Benchmark files are named `bench_*.py` so that the regular test suite does not collect them. Then:

1. Use or add a dataset fixture in `conftest.py`.
2. Wrap the analysis in a function and time it with `run_cold(benchmark, analysis)`.
3. Assert on the result after timing it.
4. Assign a group with `@pytest.mark.benchmark(group=...)`.
