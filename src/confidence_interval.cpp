#include "confidence_interval.hpp"
#include "chi_squared.hpp"
#include "descriptive.hpp"
#include "normal.hpp"
#include "student_t.hpp"
#include "welch.hpp"
#include <algorithm>
#include <cmath>
#include <stdexcept>

namespace {

// Probability left out on each side of the interval
double tail_probability(double confidence) {
    if (!(confidence > 0.0 && confidence < 1.0)) {
        throw std::invalid_argument("confidence must be strictly between 0 and 1");
    }
    return (1.0 - confidence) / 2.0;
}

// A constant sample would give an interval of width 0, which claims a false certainty
double sample_variance(const std::vector<double>& data) {
    double variance = descriptive::variance(data);
    if (variance == 0.0) {
        throw std::invalid_argument("Data must contain at least two different values");
    }
    return variance;
}

Interval around(double center, double margin) {
    return {center - margin, center + margin};
}

} // namespace

namespace confidence_interval {

Interval mean(const std::vector<double>& data, double confidence) {
    double tail = tail_probability(confidence);
    double standard_error = std::sqrt(sample_variance(data) / data.size());
    double t = -StudentT(data.size() - 1.0).quantile(tail);
    return around(descriptive::mean(data), t * standard_error);
}

Interval mean_difference(const std::vector<double>& a, const std::vector<double>& b, double confidence) {
    double tail = tail_probability(confidence);
    Welch welch(a, b);
    double t = -StudentT(welch.df).quantile(tail);
    return around(welch.difference, t * welch.standard_error);
}

Interval variance(const std::vector<double>& data, double confidence) {
    double tail = tail_probability(confidence);
    double squares = sample_variance(data) * (data.size() - 1.0);
    ChiSquared chi_squared(data.size() - 1.0);
    return {squares / chi_squared.quantile(1.0 - tail), squares / chi_squared.quantile(tail)};
}

Interval proportion(int successes, int n, double confidence) {
    double tail = tail_probability(confidence);
    if (n < 1) {
        throw std::invalid_argument("n must be at least 1");
    }
    if (successes < 0 || successes > n) {
        throw std::invalid_argument("successes must be between 0 and n");
    }
    double p = static_cast<double>(successes) / n;
    double z = -Normal().quantile(tail);
    double z2 = z * z / n;
    double center = (p + z2 / 2.0) / (1.0 + z2);
    double margin = z * std::sqrt(p * (1.0 - p) / n + z2 / (4.0 * n)) / (1.0 + z2);

    // The limits are exactly 0 and 1 at the extremes, but rounding can move them slightly
    Interval interval = around(center, margin);
    interval.lower = successes == 0 ? 0.0 : std::max(interval.lower, 0.0);
    interval.upper = successes == n ? 1.0 : std::min(interval.upper, 1.0);
    return interval;
}

} // namespace confidence_interval
