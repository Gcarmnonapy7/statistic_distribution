#include "bernoulli.hpp"
#include "beta.hpp"
#include "binomial.hpp"
#include "chi_squared.hpp"
#include "confidence_interval.hpp"
#include "discrete_uniform.hpp"
#include "expected_value.hpp"
#include "exponential.hpp"
#include "fisher_f.hpp"
#include "gamma.hpp"
#include "geometric.hpp"
#include "hypergeometric.hpp"
#include "hypothesis_test.hpp"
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
#include <limits>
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
    check_close(name + " quantile", distribution.quantile(distribution.cdf(x)), x, 0);
    check_samples(name, distribution, x);
}

template <typename Distribution>
void check_continuous(const std::string& name, const Distribution& distribution, double x, double pdf, double cdf) {
    const double h = 1e-5;
    check_close(name + " pdf", distribution.pdf(x), pdf, 1e-12);
    check_close(name + " cdf", distribution.cdf(x), cdf, 1e-12);
    check_close(name + " cdf slope", (distribution.cdf(x + h) - distribution.cdf(x - h)) / (2.0 * h), pdf, 1e-8);
    check_close(name + " quantile", distribution.quantile(distribution.cdf(x)), x, 1e-12 * std::fabs(x));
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

void test_quantiles() {
    const double infinity = std::numeric_limits<double>::infinity();
    check_close("Normal quantile", Normal().quantile(0.975), 1.95996398454005, 1e-12);
    check_close("StudentT quantile", StudentT(9.0).quantile(0.975), 2.2621571627982, 1e-12);
    check_close("ChiSquared quantile", ChiSquared(5.0).quantile(0.95), 11.0704976935164, 1e-12);
    check_close("FisherF quantile", FisherF(3.0, 20.0).quantile(0.95), 3.09839121214078, 1e-12);
    check_close("Normal quantile in the tail", Normal().cdf(Normal().quantile(1e-30)) / 1e-30, 1.0, 1e-10);

    check_close("Uniform quantile 0", Uniform(2.0, 3.0).quantile(0.0), 2.0, 0);
    check_close("Gamma quantile 0", Gamma().quantile(0.0), 0.0, 0);
    check_close("Gamma quantile 1", Gamma().quantile(1.0) == infinity, true, 0);
    check_close("Normal quantile 0", Normal().quantile(0.0) == -infinity, true, 0);
    check_close("Hypergeometric quantile 0", Hypergeometric(50, 45, 20).quantile(0.0), 15, 0);
    check_close("Binomial quantile 1", Binomial(10, 0.3).quantile(1.0), 10, 0);
}

void check_interval(const std::string& name, Interval actual, double lower, double upper) {
    check_close(name + " lower", actual.lower, lower, 1e-12);
    check_close(name + " upper", actual.upper, upper, 1e-12);
}

void check_test(const std::string& name, const TestResult& actual, double statistic, double p_value,
                double df, double df2 = 0.0) {
    check_close(name + " statistic", actual.statistic, statistic, 1e-12);
    check_close(name + " p-value", actual.p_value, p_value, 1e-12);
    check_close(name + " df", actual.df, df, 1e-12);
    check_close(name + " df2", actual.df2, df2, 1e-12);
}

// Reference values computed with SciPy
void test_inference() {
    const std::vector<double> a = {5.1, 4.9, 5.6, 5.8, 6.0, 5.3};
    const std::vector<double> b = {4.2, 5.0, 4.8, 3.9, 4.6};
    const std::vector<double> c = {5.0, 4.4, 5.7, 5.1, 5.9, 5.0};
    const Alternative two_sided = Alternative::TwoSided;

    check_interval("Mean interval", confidence_interval::mean(a), 5.00600065985543, 5.89399934014457);
    check_interval("Mean difference interval", confidence_interval::mean_difference(a, b, 0.99),
                   0.0764927019735122, 1.82350729802649);
    check_interval("Variance interval", confidence_interval::variance(a), 0.0697447777850628, 1.07674145245128);
    check_interval("Proportion interval", confidence_interval::proportion(17, 100), 0.108935661140599, 0.255480047676011);
    check_close("Proportion interval, no successes", confidence_interval::proportion(0, 10).lower, 0.0, 0);

    check_test("t test", hypothesis_test::t_test(a, 5.0), 2.60532329993932, 0.0479399246663345, 5);
    check_test("t test, greater", hypothesis_test::t_test(a, 5.0, Alternative::Greater),
               2.60532329993932, 0.0239699623331673, 5);
    check_test("t test, less", hypothesis_test::t_test(a, 5.0, Alternative::Less),
               2.60532329993932, 1.0 - 0.0239699623331673, 5);
    check_test("Welch test", hypothesis_test::t_test_two_samples(a, b),
               3.59494474018227, 0.00644084106019036, 8.43710652531214);
    check_test("Pooled t test", hypothesis_test::t_test_two_samples(a, b, two_sided, true),
               3.61513311645898, 0.00561418734558925, 9);
    check_test("Paired t test", hypothesis_test::t_test_paired(a, c), 2.21880078490091, 0.0772446324059987, 5);
    check_test("F test", hypothesis_test::f_test_variances(a, b), 0.895, 0.883299669212612, 5, 4);
    check_test("ANOVA", hypothesis_test::anova({a, b, c}), 5.68096448273725, 0.0156178151021301, 2, 14);

    std::vector<double> expected(6, 100.0 / 6.0);
    check_test("Goodness of fit", hypothesis_test::chi_squared_goodness_of_fit({18, 22, 16, 25, 12, 7}, expected),
               12.92, 0.024140100172205, 5);
    check_test("Independence", hypothesis_test::chi_squared_independence({{10, 20}, {30, 15}}),
               8.03571428571428, 0.0045863920802535, 1);
    check_test("Binomial test", hypothesis_test::binomial_test(17, 100, 0.1), 0.17, 0.0284352972664846, 0);
    check_test("Binomial test, greater", hypothesis_test::binomial_test(17, 100, 0.1, Alternative::Greater),
               0.17, 0.0205988101453002, 0);

    // With 1 degree of freedom the p-value is erfc(sqrt(statistic / 2)), here about 5e-41
    double tiny = hypothesis_test::chi_squared_independence({{200, 50}, {50, 200}}).p_value;
    check_close("Tiny p-value", tiny / std::erfc(std::sqrt(90.0)), 1.0, 1e-10);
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

    check_throws("Quantile above 1", [] { Normal().quantile(1.1); });
    check_throws("Infinite discrete quantile", [] { Poisson(1.0).quantile(1.0); });
    check_throws("Confidence of 1", [] { confidence_interval::mean({1.0, 2.0}, 1.0); });
    check_throws("Interval of one value", [] { confidence_interval::mean({1.0}); });
    check_throws("Interval of constant data", [] { confidence_interval::variance({0.1, 0.1, 0.1}); });
    check_throws("Paired sizes", [] { hypothesis_test::t_test_paired({1.0, 2.0}, {1.0}); });
    check_throws("Constant groups", [] { hypothesis_test::anova({{1.0, 1.0}, {2.0, 2.0}}); });
    check_throws("Different totals", [] { hypothesis_test::chi_squared_goodness_of_fit({1, 2}, {5, 5}); });
    check_throws("Empty column", [] { hypothesis_test::chi_squared_independence({{1, 0}, {2, 0}}); });
}

int main() {
    random_engine().seed(42); // The sampling checks give the same result on every run

    test_reference_values();
    test_quantiles();
    test_inference();
    test_fit();
    test_edge_cases();
    test_invalid_arguments();

    std::cout << checks - failures << " of " << checks << " checks passed\n";
    return failures == 0 ? 0 : 1;
}
