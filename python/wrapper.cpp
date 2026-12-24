#include "bernoulli.hpp"
#include "beta.hpp"
#include "binomial.hpp"
#include "chi_squared.hpp"
#include "confidence_interval.hpp"
#include "descriptive.hpp"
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
#include <pybind11/functional.h>
#include <pybind11/pybind11.h>
#include <pybind11/stl.h>
#include <cstdint>
#include <vector>

namespace py = pybind11;
using py::arg;

// What every distribution has
template <typename D>
py::class_<D> bind_distribution(py::module_& m, const char* name, const char* doc) {
    using Value = decltype(D().sample());
    return py::class_<D>(m, name, doc)
        .def(py::init<>())
        .def("cdf", &D::cdf, arg("x"), "Probability of a value less than or equal to x")
        .def("quantile", &D::quantile, arg("probability"), "Inverse of the CDF")
        .def("sample", &D::sample, "One random value")
        .def("sample", [](const D& distribution, size_t size) {
            std::vector<Value> values(size);
            for (Value& value : values) {
                value = distribution.sample();
            }
            return values;
        }, arg("size"), "List of random values");
}

template <typename D>
py::class_<D> bind_discrete(py::module_& m, const char* name, const char* doc) {
    return bind_distribution<D>(m, name, doc).def("pmf", &D::pmf, arg("x"), "Probability of the value x");
}

template <typename D>
py::class_<D> bind_continuous(py::module_& m, const char* name, const char* doc) {
    return bind_distribution<D>(m, name, doc).def("pdf", &D::pdf, arg("x"), "Probability density at x");
}

// fit() returns the object in Python, to allow Normal().fit(data).mean
template <typename D, typename Value>
void bind_fit(py::class_<D>& c, const char* doc) {
    c.def("fit", [](py::object self, const std::vector<Value>& data) {
        self.cast<D&>().fit(data);
        return self;
    }, arg("data"), doc);
}

void bind_discrete_distributions(py::module_& m) {
    const char* fit_all = "Maximum likelihood fit. Returns the same object";

    auto bernoulli = bind_discrete<Bernoulli>(m, "Bernoulli", "1 with probability p, 0 otherwise")
        .def(py::init<double>(), arg("p"))
        .def_property_readonly("p", &Bernoulli::get_p)
        .def("__repr__", [](const Bernoulli& d) { return py::str("Bernoulli(p={})").format(d.get_p()); });
    bind_fit<Bernoulli, int>(bernoulli, fit_all);

    auto discrete_uniform = bind_discrete<DiscreteUniform>(m, "DiscreteUniform", "Every integer from a to b (both included) is equally likely")
        .def(py::init<int, int>(), arg("a"), arg("b"))
        .def_property_readonly("a", &DiscreteUniform::get_a)
        .def_property_readonly("b", &DiscreteUniform::get_b)
        .def("__repr__", [](const DiscreteUniform& d) { return py::str("DiscreteUniform(a={}, b={})").format(d.get_a(), d.get_b()); });
    bind_fit<DiscreteUniform, int>(discrete_uniform, fit_all);

    auto binomial = bind_discrete<Binomial>(m, "Binomial", "Successes in n independent trials with success probability p")
        .def(py::init<int, double>(), arg("n"), arg("p"))
        .def_property_readonly("n", &Binomial::get_n)
        .def_property_readonly("p", &Binomial::get_p)
        .def("__repr__", [](const Binomial& d) { return py::str("Binomial(n={}, p={})").format(d.get_n(), d.get_p()); });
    bind_fit<Binomial, int>(binomial, "Maximum likelihood fit of p, keeping n. Returns the same object");

    // lambda is a reserved word in Python, so the parameter is lambda_
    auto poisson = bind_discrete<Poisson>(m, "Poisson", "Events in an interval where lambda_ events are expected")
        .def(py::init<double>(), arg("lambda_"))
        .def_property_readonly("lambda_", &Poisson::get_lambda)
        .def("__repr__", [](const Poisson& d) { return py::str("Poisson(lambda_={})").format(d.get_lambda()); });
    bind_fit<Poisson, int>(poisson, fit_all);

    auto geometric = bind_discrete<Geometric>(m, "Geometric", "Trials up to and including the first success (1, 2, 3, ...)")
        .def(py::init<double>(), arg("p"))
        .def_property_readonly("p", &Geometric::get_p)
        .def("__repr__", [](const Geometric& d) { return py::str("Geometric(p={})").format(d.get_p()); });
    bind_fit<Geometric, int>(geometric, fit_all);

    auto negative_binomial = bind_discrete<NegativeBinomial>(m, "NegativeBinomial", "Failures before the r-th success, with success probability p")
        .def(py::init<int, double>(), arg("r"), arg("p"))
        .def_property_readonly("r", &NegativeBinomial::get_r)
        .def_property_readonly("p", &NegativeBinomial::get_p)
        .def("__repr__", [](const NegativeBinomial& d) { return py::str("NegativeBinomial(r={}, p={})").format(d.get_r(), d.get_p()); });
    bind_fit<NegativeBinomial, int>(negative_binomial, "Maximum likelihood fit of p, keeping r. Returns the same object");

    bind_discrete<Hypergeometric>(m, "Hypergeometric", "Successes in draws made without replacement from a finite population")
        .def(py::init<int, int, int>(), arg("population"), arg("successes"), arg("draws"))
        .def_property_readonly("population", &Hypergeometric::get_population)
        .def_property_readonly("successes", &Hypergeometric::get_successes)
        .def_property_readonly("draws", &Hypergeometric::get_draws)
        .def("__repr__", [](const Hypergeometric& d) {
            return py::str("Hypergeometric(population={}, successes={}, draws={})").format(d.get_population(), d.get_successes(), d.get_draws());
        });
}

void bind_continuous_distributions(py::module_& m) {
    const char* fit_all = "Maximum likelihood fit. Returns the same object";

    auto normal = bind_continuous<Normal>(m, "Normal", "Normal distribution with the given mean and standard deviation")
        .def(py::init<double, double>(), arg("mean"), arg("std"))
        .def_property_readonly("mean", &Normal::get_mean)
        .def_property_readonly("std", &Normal::get_std)
        .def("__repr__", [](const Normal& d) { return py::str("Normal(mean={}, std={})").format(d.get_mean(), d.get_std()); });
    bind_fit<Normal, double>(normal, fit_all);

    auto uniform = bind_continuous<Uniform>(m, "Uniform", "Every value between a and b is equally likely")
        .def(py::init<double, double>(), arg("a"), arg("b"))
        .def_property_readonly("a", &Uniform::get_a)
        .def_property_readonly("b", &Uniform::get_b)
        .def("__repr__", [](const Uniform& d) { return py::str("Uniform(a={}, b={})").format(d.get_a(), d.get_b()); });
    bind_fit<Uniform, double>(uniform, fit_all);

    auto exponential = bind_continuous<Exponential>(m, "Exponential", "Waiting time between events that happen at rate lambda_")
        .def(py::init<double>(), arg("lambda_"))
        .def_property_readonly("lambda_", &Exponential::get_lambda)
        .def("__repr__", [](const Exponential& d) { return py::str("Exponential(lambda_={})").format(d.get_lambda()); });
    bind_fit<Exponential, double>(exponential, fit_all);

    auto gamma = bind_continuous<Gamma>(m, "Gamma", "Gamma distribution with mean shape * scale")
        .def(py::init<double, double>(), arg("shape"), arg("scale"))
        .def_property_readonly("shape", &Gamma::get_shape)
        .def_property_readonly("scale", &Gamma::get_scale)
        .def("__repr__", [](const Gamma& d) { return py::str("Gamma(shape={}, scale={})").format(d.get_shape(), d.get_scale()); });
    bind_fit<Gamma, double>(gamma, fit_all);

    auto beta = bind_continuous<Beta>(m, "Beta", "Beta distribution on the interval from 0 to 1")
        .def(py::init<double, double>(), arg("alpha"), arg("beta"))
        .def_property_readonly("alpha", &Beta::get_alpha)
        .def_property_readonly("beta", &Beta::get_beta)
        .def("__repr__", [](const Beta& d) { return py::str("Beta(alpha={}, beta={})").format(d.get_alpha(), d.get_beta()); });
    bind_fit<Beta, double>(beta, fit_all);

    auto log_normal = bind_continuous<LogNormal>(m, "LogNormal", "Variable whose logarithm is normal with mean mu and standard deviation sigma")
        .def(py::init<double, double>(), arg("mu"), arg("sigma"))
        .def_property_readonly("mu", &LogNormal::get_mu)
        .def_property_readonly("sigma", &LogNormal::get_sigma)
        .def("__repr__", [](const LogNormal& d) { return py::str("LogNormal(mu={}, sigma={})").format(d.get_mu(), d.get_sigma()); });
    bind_fit<LogNormal, double>(log_normal, fit_all);

    auto weibull = bind_continuous<Weibull>(m, "Weibull", "Weibull distribution, used for lifetimes")
        .def(py::init<double, double>(), arg("shape"), arg("scale"))
        .def_property_readonly("shape", &Weibull::get_shape)
        .def_property_readonly("scale", &Weibull::get_scale)
        .def("__repr__", [](const Weibull& d) { return py::str("Weibull(shape={}, scale={})").format(d.get_shape(), d.get_scale()); });
    bind_fit<Weibull, double>(weibull, fit_all);

    bind_continuous<ChiSquared>(m, "ChiSquared", "Sum of the squares of df independent standard normal variables")
        .def(py::init<double>(), arg("df"))
        .def_property_readonly("df", &ChiSquared::get_df)
        .def("__repr__", [](const ChiSquared& d) { return py::str("ChiSquared(df={})").format(d.get_df()); });

    bind_continuous<StudentT>(m, "StudentT", "Student's t distribution")
        .def(py::init<double>(), arg("df"))
        .def_property_readonly("df", &StudentT::get_df)
        .def("__repr__", [](const StudentT& d) { return py::str("StudentT(df={})").format(d.get_df()); });

    bind_continuous<FisherF>(m, "FisherF", "Fisher's F distribution")
        .def(py::init<double, double>(), arg("df1"), arg("df2"))
        .def_property_readonly("df1", &FisherF::get_df1)
        .def_property_readonly("df2", &FisherF::get_df2)
        .def("__repr__", [](const FisherF& d) { return py::str("FisherF(df1={}, df2={})").format(d.get_df1(), d.get_df2()); });
}

void bind_inference(py::module_& m) {
    // __iter__ allows lower, upper = confidence_interval.mean(data)
    py::class_<Interval>(m, "Interval")
        .def_readonly("lower", &Interval::lower)
        .def_readonly("upper", &Interval::upper)
        .def("__iter__", [](const Interval& i) { return py::iter(py::make_tuple(i.lower, i.upper)); })
        .def("__repr__", [](const Interval& i) { return py::str("Interval(lower={}, upper={})").format(i.lower, i.upper); });

    py::class_<TestResult>(m, "TestResult")
        .def_readonly("statistic", &TestResult::statistic)
        .def_readonly("p_value", &TestResult::p_value)
        .def_readonly("df", &TestResult::df)
        .def_readonly("df2", &TestResult::df2)
        .def("__repr__", [](const TestResult& r) {
            return py::str("TestResult(statistic={}, p_value={}, df={}, df2={})").format(r.statistic, r.p_value, r.df, r.df2);
        });

    py::enum_<Alternative>(m, "Alternative")
        .value("TwoSided", Alternative::TwoSided)
        .value("Less", Alternative::Less)
        .value("Greater", Alternative::Greater);

    auto ci = m.def_submodule("confidence_interval", "Two-sided confidence intervals");
    ci.def("mean", &confidence_interval::mean, arg("data"), arg("confidence") = 0.95,
           "Mean of a normal population with unknown variance (Student's t)");
    ci.def("mean_difference", &confidence_interval::mean_difference, arg("a"), arg("b"), arg("confidence") = 0.95,
           "Mean of a minus mean of b (Welch)");
    ci.def("variance", &confidence_interval::variance, arg("data"), arg("confidence") = 0.95,
           "Variance of a normal population (chi-squared)");
    ci.def("proportion", &confidence_interval::proportion, arg("successes"), arg("n"), arg("confidence") = 0.95,
           "Proportion of successes in n trials (Wilson score)");

    auto test = m.def_submodule("hypothesis_test", "Hypothesis tests");
    const auto two_sided = Alternative::TwoSided;
    test.def("t_test", &hypothesis_test::t_test, arg("data"), arg("mean"), arg("alternative") = two_sided,
             "Is the mean of the population equal to mean?");
    test.def("t_test_two_samples", &hypothesis_test::t_test_two_samples, arg("a"), arg("b"),
             arg("alternative") = two_sided, arg("equal_variances") = false,
             "Do two independent samples have the same mean?");
    test.def("t_test_paired", &hypothesis_test::t_test_paired, arg("a"), arg("b"), arg("alternative") = two_sided,
             "Is the mean of a - b zero, for paired values?");
    test.def("f_test_variances", &hypothesis_test::f_test_variances, arg("a"), arg("b"), arg("alternative") = two_sided,
             "Do two normal populations have the same variance?");
    test.def("anova", &hypothesis_test::anova, arg("groups"), "Do all the groups have the same mean? (one-way ANOVA)");
    test.def("chi_squared_goodness_of_fit", &hypothesis_test::chi_squared_goodness_of_fit,
             arg("observed"), arg("expected"), arg("fitted_parameters") = 0,
             "Do the observed counts follow the expected counts?");
    test.def("chi_squared_independence", &hypothesis_test::chi_squared_independence, arg("table"),
             "Are the rows and columns of a table of counts independent?");
    test.def("binomial_test", &hypothesis_test::binomial_test, arg("successes"), arg("n"), arg("p"),
             arg("alternative") = two_sided, "Is the probability of success equal to p? (exact test)");
}

PYBIND11_MODULE(statistic_distributions, m) {
    m.doc() = "Statistical distributions, confidence intervals and hypothesis tests";

    bind_discrete_distributions(m);
    bind_continuous_distributions(m);
    bind_inference(m);

    m.def("mean", &descriptive::mean, arg("data"));
    m.def("variance", &descriptive::variance, arg("data"), "Unbiased variance, divided by n - 1");
    m.def("expected_value", &ExpectedValue::calculate, arg("values"), arg("probabilities"), arg("f"),
          "Sum of f(value) * probability");
    m.def("seed", [](std::uint32_t seed) { random_engine().seed(seed); }, arg("seed"),
          "Make the samples drawn in this thread reproducible");
}
