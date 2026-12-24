#include "student_t.hpp"
#include "quantile_search.hpp"
#include "random_engine.hpp"
#include "special_functions.hpp"
#include <algorithm>
#include <cmath>
#include <limits>
#include <random>
#include <stdexcept>

StudentT::StudentT() : df(1.0) {}

StudentT::StudentT(double df) : df(df) {
    if (!(df > 0.0 && std::isfinite(df))) {
        throw std::invalid_argument("df must be positive and finite");
    }
}

double StudentT::pdf(double x) const {
    return std::exp(-0.5 * (df + 1.0) * std::log1p(x * x / df) - special::log_beta(0.5 * df, 0.5))
           / std::sqrt(df);
}

double StudentT::cdf(double x) const {
    // P(T > |x|) = I_w(df / 2, 1 / 2) / 2, with w = df / (df + x^2)
    double ratio = x * x / df;
    double w = 1.0 / (1.0 + ratio);
    double tail = 0.5 * special::beta_inc(0.5 * df, 0.5, w, 1.0 / (1.0 + 1.0 / ratio));
    return x > 0.0 ? 1.0 - tail : tail;
}

double StudentT::quantile(double probability) const {
    quantile_search::check_probability(probability);
    if (probability == 0.5) {
        return 0.0;
    }
    // The distribution is symmetric, so search in the lower tail, where the CDF is more precise
    double tail = std::min(probability, 1.0 - probability);
    double x = std::numeric_limits<double>::infinity();
    if (tail > 0.0) {
        x = quantile_search::positive([&](double t) { return cdf(-t) <= tail; }, 1.0);
    }
    return probability < 0.5 ? -x : x;
}

double StudentT::sample() const {
    std::student_t_distribution<double> dis(df);
    return dis(random_engine());
}

double StudentT::get_df() const {
    return df;
}
