#include "weibull.hpp"
#include "quantile_search.hpp"
#include "random_engine.hpp"
#include <algorithm>
#include <cmath>
#include <limits>
#include <random>
#include <stdexcept>

Weibull::Weibull() : shape(1.0), scale(1.0) {}

Weibull::Weibull(double shape, double scale) : shape(shape), scale(scale) {
    if (!(shape > 0.0 && std::isfinite(shape))) {
        throw std::invalid_argument("shape must be positive and finite");
    }
    if (!(scale > 0.0 && std::isfinite(scale))) {
        throw std::invalid_argument("scale must be positive and finite");
    }
}

void Weibull::fit(const std::vector<double>& data) {
    if (data.empty()) {
        throw std::invalid_argument("Data cannot be empty");
    }
    for (double value : data) {
        if (!(value > 0.0 && std::isfinite(value))) {
            throw std::invalid_argument("Data must be positive and finite");
        }
    }
    auto range = std::minmax_element(data.begin(), data.end());
    if (*range.first == *range.second) {
        throw std::invalid_argument("Data must contain at least two different values");
    }

    // Work with log(value / maximum), which is never positive, so the powers cannot overflow
    double maximum = *range.second;
    std::vector<double> logs;
    logs.reserve(data.size());
    double mean_log = 0.0;
    for (double value : data) {
        logs.push_back(std::log(value / maximum));
        mean_log += logs.back() / data.size();
    }

    // Derivative of the likelihood with respect to the shape, with the sign changed.
    // It increases with k and is zero at the maximum
    auto slope = [&](double k) {
        double powers = 0.0;
        double weighted = 0.0;
        for (double log_value : logs) {
            double power = std::exp(k * log_value);
            powers += power;
            weighted += power * log_value;
        }
        return weighted / powers - 1.0 / k - mean_log;
    };

    // Bracket the root and close in on it by bisection
    double low = 1.0;
    double high = 1.0;
    while (slope(low) > 0.0) {
        low /= 2.0;
    }
    while (slope(high) < 0.0) {
        high *= 2.0;
    }
    while (high - low > 1e-13 * high) {
        double middle = 0.5 * (low + high);
        if (slope(middle) < 0.0) {
            low = middle;
        } else {
            high = middle;
        }
    }
    double k = 0.5 * (low + high);

    double mean_power = 0.0;
    for (double log_value : logs) {
        mean_power += std::exp(k * log_value) / data.size();
    }
    *this = Weibull(k, maximum * std::pow(mean_power, 1.0 / k));
}

double Weibull::pdf(double x) const {
    if (x < 0.0 || std::isinf(x)) {
        return 0.0;
    }
    if (x == 0.0) {
        if (shape < 1.0) {
            return std::numeric_limits<double>::infinity();
        }
        return shape == 1.0 ? 1.0 / scale : 0.0;
    }
    double z = x / scale;
    return shape / scale * std::exp((shape - 1.0) * std::log(z) - std::pow(z, shape));
}

double Weibull::cdf(double x) const {
    if (x <= 0.0) {
        return 0.0;
    }
    return -std::expm1(-std::pow(x / scale, shape));
}

double Weibull::quantile(double probability) const {
    quantile_search::check_probability(probability);
    return scale * std::pow(-std::log1p(-probability), 1.0 / shape);
}

double Weibull::sample() const {
    std::weibull_distribution<double> dis(shape, scale);
    return dis(random_engine());
}

double Weibull::get_shape() const {
    return shape;
}

double Weibull::get_scale() const {
    return scale;
}
