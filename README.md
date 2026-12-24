# statistic_distribution
Implementing the statistical inference studies in C++ with a wrapper for python

## What it includes

- **Discrete distributions:** Bernoulli, Binomial, Poisson, Geometric, NegativeBinomial, Hypergeometric, DiscreteUniform
- **Continuous distributions:** Normal, Uniform, Exponential, Gamma, Beta, ChiSquared, StudentT, FisherF, LogNormal, Weibull
- **Confidence intervals:** mean, difference of means, variance, proportion
- **Hypothesis tests:** t (one sample, two samples, paired), F for two variances, one-way ANOVA, chi-squared (goodness of fit and independence), exact binomial

Every distribution has its density (`pmf` or `pdf`), `cdf`, `quantile` and `sample`. Most can also be fitted to data with `fit`.

## Python

Installing needs a C++17 compiler. Run this from the root of the repository:

```bash
pip install .
```

```python
import statistic_distributions as sd

data = [5.1, 4.9, 5.6, 5.8, 6.0, 5.3]

sd.Poisson(12).quantile(0.95)                        # 18
sd.Normal().fit(data).mean                           # 5.45
sd.confidence_interval.mean(data, confidence=0.95)   # from 5.006 to 5.894
sd.hypothesis_test.t_test(data, mean=5).p_value      # 0.048

sd.seed(42)                                          # Reproducible samples
sd.Gamma(2, 3).sample(5)                             # List of 5 values
```

`lambda` is a reserved word in Python, so `Poisson` and `Exponential` call that parameter `lambda_`.

## C++

```cpp
#include "confidence_interval.hpp"
#include "normal.hpp"

Normal normal;
normal.fit({5.1, 4.9, 5.6, 5.8, 6.0, 5.3});
double x = normal.quantile(0.975);
Interval interval = confidence_interval::mean({5.1, 4.9, 5.6, 5.8, 6.0, 5.3});
```

To build the library and run the tests:

```bash
cmake -S . -B build && cmake --build build
ctest --test-dir build --output-on-failure
```
