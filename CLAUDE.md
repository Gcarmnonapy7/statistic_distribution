# CLAUDE.md

This file provides guidance to Claude Code (claude.ai/code) when working with code in this repository.

## Project

Statistical distributions, confidence intervals and hypothesis tests implemented in C++17, with a Python module built with pybind11.

## Build and test

```bash
cmake -S . -B build && cmake --build build
ctest --test-dir build --output-on-failure

# Python module: reinstall after any C++ change, then test it
pip install . && python test/test_python.py
```

By default, CMake builds a static library from `src/*.cpp` and one test program, `build/test_distributions`. Sources are collected with `file(GLOB ...)`, so re-run `cmake -S . -B build` after adding a file to `src/`. `pip install .` goes through `pyproject.toml` (scikit-build-core), which sets `BUILD_PYTHON=ON` to build the module from `python/wrapper.cpp` instead of the tests. pybind11 is downloaded by pip, so the plain C++ build doesn't need it.

The numerical tests are in `test/test_distributions.cpp`, which uses no framework. It has no filter to run a single test: to focus on one, comment out the other calls in `main()`. Failed checks are printed by name. `test/test_python.py` (unittest) only covers the bindings; run one test with `python test/test_python.py TestPythonModule.test_seed`.

There is no linter or formatter config.

## Architecture

Each distribution is a standalone class, declared in `include/<name>.hpp` and implemented in `src/<name>.cpp`. There is no shared base class; the common interface is a convention:

- A default constructor, and one that takes the parameters and validates them.
- `fit(data)`: maximum likelihood estimate. Closed form where one exists; `Gamma`, `Beta` and `Weibull` are solved numerically. `Binomial` and `NegativeBinomial` estimate only `p` and keep their current `n` or `r`. `Hypergeometric`, `ChiSquared`, `StudentT` and `FisherF` have no `fit`, because their parameters come from the study design.
- `pmf(x)` with `int x` for discrete distributions, `pdf(x)` with `double x` for continuous ones. `Normal` also has `pmf`, an alias of `pdf` kept for existing code.
- `cdf(x)`, `sample()` and `get_<param>()` getters.
- `quantile(probability)`: the inverse of the CDF. Discrete distributions return the smallest `x` with `cdf(x) >= probability`. As they return `int`, those without an upper limit (`Poisson`, `Geometric`, `NegativeBinomial`) throw for a probability of 1, and any quantile too large for an `int` throws `std::overflow_error`.
- Invalid parameters or data throw `std::invalid_argument`. An `x` outside the support is not an error: the density is 0. The exception is `Bernoulli::pmf`, which throws unless `x` is 0 or 1.

Parameterizations that are easy to get wrong:

- `Geometric` counts trials including the success, so it starts at 1. `std::geometric_distribution` starts at 0.
- `NegativeBinomial` counts failures before the `r`-th success.
- `Exponential` takes a rate, while `Gamma` and `Weibull` take a scale.
- `LogNormal` takes the mean and standard deviation of the logarithm.
- `Normal::fit` and `LogNormal::fit` divide the variance by n, not n - 1.

Shared code:

- `special_functions.hpp` has the incomplete gamma and beta functions behind most of the CDFs, plus the digamma and trigamma functions used by the fits. `beta_inc` takes both `x` and `y = 1 - x`; compute `y` directly where possible, to keep precision when `x` is close to 1.
- `random_engine()` is the generator that every `sample()` uses. Call `random_engine().seed(n)` for reproducible samples. New distributions should use it instead of creating their own.
- `quantile_search.hpp` has the numerical searches behind the `quantile` methods without a closed formula.
- `welch.hpp` has the calculation shared by the two-sample t test and the interval for a difference of means.

Inference is in free functions, in the namespaces `confidence_interval` (which return an `Interval`) and `hypothesis_test` (which return a `TestResult`):

- Never compute a p-value as `1 - cdf(x)`: it rounds to 0 when it is very small. Use the lower tail of a symmetric or mirrored distribution, or `special::gamma_q`, as `hypothesis_test.cpp` does.
- `descriptive::variance` divides by n - 1. Use it for inference, not the `std` from `Normal::fit`.
- `t_test_two_samples` is Welch's test unless `equal_variances` is true, and `chi_squared_independence` doesn't apply Yates' correction, which SciPy does by default for 2x2 tables.

`ExpectedValue` is not a distribution. Use only its static `calculate(values, probabilities, f)`, which returns Σ f(xᵢ)·pᵢ. The class can't be instantiated: its default constructor is declared but never defined, and it has reference members. `calculate` checks that the sizes match, but not that the probabilities sum to 1.

When adding a distribution, bind it in `python/wrapper.cpp`, and add a line to `test_reference_values()` with values from an independent source (the current ones come from SciPy). That one line checks the density, the CDF, that the two agree, `quantile()` and `sample()`.

In Python, getters become read-only properties (`normal.mean`), `fit` returns the object, `sample(n)` returns a list, and `lambda` is spelled `lambda_` because it is a reserved word.

## Scripts

- `scripts/install_dependencies.sh` installs `build-essential` and `cmake` with apt. It asks for confirmation and uses sudo.
- `scripts/push_branches.sh <branch_name> <commit_message>` checks out an existing branch, runs `git add .`, commits and pushes to origin. The script's own usage message lists the arguments in the wrong order; the branch name comes first.
