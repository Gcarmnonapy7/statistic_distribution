#include "bernoulli.hpp"
#include "beta.hpp"
#include "binomial.hpp"
#include "chi_squared.hpp"
#include "discrete_uniform.hpp"
#include "expected_value.hpp"
#include "exponential.hpp"
#include "fisher_f.hpp"
#include "gamma.hpp"
#include "geometric.hpp"
#include "hypergeometric.hpp"
#include "log_normal.hpp"
#include "negative_binomial.hpp"
#include "normal.hpp"
#include "poisson.hpp"
#include "random_engine.hpp"
#include "student_t.hpp"
#include "uniform.hpp"
#include "weibull.hpp"
#include <cmath>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>

int checks = 0;
int failures = 0;

void check_close(const std::string& name, double actual, double expected, double tolerance) {
    ++checks;
    if (!(std::fabs(actual - expected) <= tolerance)) {
        ++failures;
        std::cerr << "FAIL " << name << ": got " << actual << ", expected " << expected << "\n";
    }
}

template <typename Function>
void check_throws(const std::string& name, Function function) {
    ++checks;
    try {
        function();
    } catch (const std::invalid_argument&) {
        return;
    }
    ++failures;
    std::cerr << "FAIL " << name << ": expected std::invalid_argument\n";
}

// The fraction of samples up to x must agree with the CDF, within 5 standard errors
template <typename Distribution, typename Value>
void check_samples(const std::string& name, const Distribution& distribution, Value x) {
    const int n = 20000;
    int count = 0;
    for (int i = 0; i < n; ++i) {
        if (distribution.sample() <= x) {
            ++count;
        }
    }
    double p = distribution.cdf(x);
    check_close(name + " samples", static_cast<double>(count) / n, p, 5.0 * std::sqrt(p * (1.0 - p) / n));
}

template <typename Distribution>
void check_discrete(const std::string& name, const Distribution& distribution, int x, double pmf, double cdf) {
    check_close(name + " pmf", distribution.pmf(x), pmf, 1e-12);
    check_close(name + " cdf", distribution.cdf(x), cdf, 1e-12);
    check_close(name + " cdf step", distribution.cdf(x) - distribution.cdf(x - 1), pmf, 1e-12);
    check_samples(name, distribution, x);
}

template <typename Distribution>
void check_continuous(const std::string& name, const Distribution& distribution, double x, double pdf, double cdf) {
    const double h = 1e-5;
    check_close(name + " pdf", distribution.pdf(x), pdf, 1e-12);
    check_close(name + " cdf", distribution.cdf(x), cdf, 1e-12);
    check_close(name + " cdf slope", (distribution.cdf(x + h) - distribution.cdf(x - h)) / (2.0 * h), pdf, 1e-8);
    check_samples(name, distribution, x);
}

template <typename Value, typename Distribution>
std::vector<Value> draw(const Distribution& distribution) {
    std::vector<Value> data;
    for (int i = 0; i < 20000; ++i) {
        data.push_back(distribution.sample());
    }
    return data;
}

// Reference values computed with SciPy
void test_reference_values() {
    check_discrete("Bernoulli", Bernoulli(0.3), 0, 0.7, 0.7);
    check_discrete("DiscreteUniform", DiscreteUniform(-5, 9), 2, 0.0666666666666667, 0.533333333333333);
    check_discrete("Binomial", Binomial(10, 0.3), 4, 0.200120949, 0.8497316674);
    check_discrete("Poisson", Poisson(7.5), 6, 0.136718243353193, 0.378154694323469);
    check_discrete("Geometric", Geometric(0.2), 3, 0.128, 0.488);
    check_discrete("NegativeBinomial", NegativeBinomial(5, 0.2), 12, 0.0400222232510464, 0.241776781485671);
    check_discrete("Hypergeometric", Hypergeometric(50, 45, 20), 17, 0.234051992674961, 0.309970926390908);

    check_continuous("Normal", Normal(5.0, 2.0), 6.5, 0.150568716077402, 0.773372647623132);
    check_continuous("Uniform", Uniform(-2.0, 7.0), 1.0, 0.111111111111111, 0.333333333333333);
    check_continuous("Exponential", Exponential(0.5), 3.0, 0.111565080074215, 0.77686983985157);
    check_continuous("Gamma", Gamma(2.5, 0.3), 0.9, 0.64869564439522, 0.693781081586721);
    check_continuous("Beta", Beta(2.0, 5.0), 0.4, 1.5552, 0.76672);
    check_continuous("ChiSquared", ChiSquared(3.0), 4.0, 0.107981933026376, 0.738535870050889);
    check_continuous("StudentT", StudentT(3.5), -1.2, 0.171216077792512, 0.152507242688932);
    check_continuous("FisherF", FisherF(5.0, 12.0), 1.8, 0.204613304757898, 0.812651072522547);
    check_continuous("LogNormal", LogNormal(1.0, 0.5), 3.0, 0.260838872701926, 0.578174100802873);
    check_continuous("Weibull", Weibull(1.5, 10.0), 8.0, 0.0655964622670062, 0.511072837624914);
}

// Fitting samples from a known distribution must recover its parameters
void test_fit() {
    Bernoulli bernoulli;
    bernoulli.fit({1, 0, 1, 1});
    check_close("Bernoulli fit p", bernoulli.get_p(), 0.75, 1e-15);

    DiscreteUniform discrete_uniform;
    discrete_uniform.fit({3, -2, 8});
    check_close("DiscreteUniform fit a", discrete_uniform.get_a(), -2, 0);
    check_close("DiscreteUniform fit b", discrete_uniform.get_b(), 8, 0);

    Binomial binomial(10, 0.5);
    binomial.fit({2, 4, 3});
    check_close("Binomial fit p", binomial.get_p(), 0.3, 1e-15);

    Poisson poisson;
    poisson.fit({1, 2, 6});
    check_close("Poisson fit lambda", poisson.get_lambda(), 3.0, 1e-15);

    Geometric geometric;
    geometric.fit({1, 2, 9});
    check_close("Geometric fit p", geometric.get_p(), 0.25, 1e-15);

    NegativeBinomial negative_binomial(2, 0.5);
    negative_binomial.fit({4, 6, 8});
    check_close("NegativeBinomial fit p", negative_binomial.get_p(), 0.25, 1e-15);

    Normal normal;
    normal.fit({1.0, 3.0});
    check_close("Normal fit mean", normal.get_mean(), 2.0, 1e-15);
    check_close("Normal fit std", normal.get_std(), 1.0, 1e-15);

    Uniform uniform;
    uniform.fit({0.5, -1.5, 4.0});
    check_close("Uniform fit a", uniform.get_a(), -1.5, 0);
    check_close("Uniform fit b", uniform.get_b(), 4.0, 0);

    Exponential exponential;
    exponential.fit({1.0, 3.0});
    check_close("Exponential fit lambda", exponential.get_lambda(), 0.5, 1e-15);

    LogNormal log_normal;
    log_normal.fit({std::exp(1.0), std::exp(3.0)});
    check_close("LogNormal fit mu", log_normal.get_mu(), 2.0, 1e-12);
    check_close("LogNormal fit sigma", log_normal.get_sigma(), 1.0, 1e-12);

    Gamma gamma;
    gamma.fit(draw<double>(Gamma(2.5, 0.3)));
    check_close("Gamma fit shape", gamma.get_shape(), 2.5, 0.15);
    check_close("Gamma fit scale", gamma.get_scale(), 0.3, 0.02);

    Beta beta;
    beta.fit(draw<double>(Beta(2.0, 5.0)));
    check_close("Beta fit alpha", beta.get_alpha(), 2.0, 0.12);
    check_close("Beta fit beta", beta.get_beta(), 5.0, 0.3);

    Weibull weibull;
    weibull.fit(draw<double>(Weibull(1.5, 10.0)));
    check_close("Weibull fit shape", weibull.get_shape(), 1.5, 0.06);
    check_close("Weibull fit scale", weibull.get_scale(), 10.0, 0.35);
}

void test_edge_cases() {
    // Parameters at the limit of their range, where the formulas contain log(0)
    check_close("Binomial p = 0", Binomial(5, 0.0).pmf(0), 1.0, 0);
    check_close("Binomial p = 1", Binomial(5, 1.0).pmf(5), 1.0, 0);
    check_close("Poisson lambda = 0", Poisson(0.0).pmf(0), 1.0, 0);
    check_close("Geometric p = 1", Geometric(1.0).pmf(1), 1.0, 0);
    check_close("NegativeBinomial p = 1", NegativeBinomial(3, 1.0).pmf(0), 1.0, 0);

    // Outside the support
    check_close("Poisson below 0", Poisson(2.0).pmf(-1), 0.0, 0);
    check_close("Gamma below 0", Gamma(2.0, 1.0).pdf(-1.0), 0.0, 0);
    check_close("Beta above 1", Beta(2.0, 2.0).cdf(1.5), 1.0, 0);

    // Tiny parameters must not produce NaN samples
    Beta tiny(0.001, 0.001);
    for (int i = 0; i < 1000; ++i) {
        double x = tiny.sample();
        if (!(x >= 0.0 && x <= 1.0)) {
            check_close("Beta sample with tiny parameters", x, 0.5, 0.5);
        }
    }

    check_close("ExpectedValue", ExpectedValue::calculate({1.0, 2.0}, {0.5, 0.5}, [](double x) { return x * x; }),
                2.5, 1e-15);
}

void test_invalid_arguments() {
    check_throws("Bernoulli p", [] { Bernoulli(1.5); });
    check_throws("DiscreteUniform range", [] { DiscreteUniform(2, 1); });
    check_throws("Binomial n", [] { Binomial(0, 0.5); });
    check_throws("Poisson lambda", [] { Poisson(-1.0); });
    check_throws("Geometric p", [] { Geometric(0.0); });
    check_throws("NegativeBinomial r", [] { NegativeBinomial(0, 0.5); });
    check_throws("Hypergeometric draws", [] { Hypergeometric(10, 5, 11); });
    check_throws("Normal std", [] { Normal(0.0, 0.0); });
    check_throws("Uniform range", [] { Uniform(1.0, 1.0); });
    check_throws("Exponential lambda", [] { Exponential(std::nan("")); });
    check_throws("Gamma shape", [] { Gamma(0.0, 1.0); });
    check_throws("Beta alpha", [] { Beta(-1.0, 1.0); });
    check_throws("ChiSquared df", [] { ChiSquared(0.0); });
    check_throws("StudentT df", [] { StudentT(-2.0); });
    check_throws("FisherF df2", [] { FisherF(1.0, 0.0); });
    check_throws("LogNormal sigma", [] { LogNormal(0.0, -1.0); });
    check_throws("Weibull scale", [] { Weibull(1.0, 0.0); });

    check_throws("Empty data", [] { Normal().fit({}); });
    check_throws("Constant data, Normal", [] { Normal().fit({0.1, 0.1, 0.1}); });
    check_throws("Constant data, Gamma", [] { Gamma().fit({0.1, 0.1, 0.1}); });
    check_throws("Constant data, Beta", [] { Beta().fit({0.1, 0.1, 0.1}); });
    check_throws("Constant data, Weibull", [] { Weibull().fit({0.1, 0.1, 0.1}); });
    check_throws("Data out of range", [] { Beta().fit({0.5, 1.0}); });
}

int main() {
    random_engine().seed(42); // The sampling checks give the same result on every run

    test_reference_values();
    test_fit();
    test_edge_cases();
    test_invalid_arguments();

    std::cout << checks - failures << " of " << checks << " checks passed\n";
    return failures == 0 ? 0 : 1;
}
