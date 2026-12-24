#include "gamma.hpp"
#include "quantile_search.hpp"
#include "random_engine.hpp"
#include "special_functions.hpp"
#include <cmath>
#include <limits>
#include <random>
#include <stdexcept>

Gamma::Gamma() : shape(1.0), scale(1.0) {}

Gamma::Gamma(double shape, double scale) : shape(shape), scale(scale) {
    if (!(shape > 0.0 && std::isfinite(shape))) {
        throw std::invalid_argument("shape must be positive and finite");
    }
    if (!(scale > 0.0 && std::isfinite(scale))) {
        throw std::invalid_argument("scale must be positive and finite");
    }
}

void Gamma::fit(const std::vector<double>& data) {
    if (data.empty()) {
        throw std::invalid_argument("Data cannot be empty");
    }

    double sum = 0.0;
    for (double value : data) {
        if (!(value > 0.0 && std::isfinite(value))) {
            throw std::invalid_argument("Data must be positive and finite");
        }
        sum += value;
    }
    double mean = sum / data.size();

    // The likelihood is maximal where log(shape) - digamma(shape) = s,
    // with s = log(mean) - mean of the logarithms
    double s = 0.0;
    for (double value : data) {
        s -= std::log(value / mean) / data.size();
    }
    if (!(s > 1e-14)) { // Zero, up to rounding, when all the values are equal
        throw std::invalid_argument("Data must not be constant or almost constant");
    }

    // Start from a close approximation and refine it with Newton steps on 1 / shape
    double k = (3.0 - s + std::sqrt((s - 3.0) * (s - 3.0) + 24.0 * s)) / (12.0 * s);
    for (int i = 0; i < 100; ++i) {
        double error = std::log(k) - special::digamma(k) - s;
        double next = 1.0 / (1.0 / k + error / (k * k * (1.0 / k - special::trigamma(k))));
        bool converged = std::fabs(next - k) <= 1e-12 * k;
        k = next;
        if (converged) {
            break;
        }
    }

    *this = Gamma(k, mean / k);
}

double Gamma::pdf(double x) const {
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
    return std::exp((shape - 1.0) * std::log(z) - z - std::lgamma(shape)) / scale;
}

double Gamma::cdf(double x) const {
    return special::gamma_p(shape, x / scale);
}

double Gamma::quantile(double probability) const {
    quantile_search::check_probability(probability);
    if (probability == 0.0) {
        return 0.0;
    }
    if (probability == 1.0) {
        return std::numeric_limits<double>::infinity();
    }
    return quantile_search::positive([&](double x) { return cdf(x) >= probability; }, shape * scale);
}

double Gamma::sample() const {
    std::gamma_distribution<double> dis(shape, scale);
    return dis(random_engine());
}

double Gamma::get_shape() const {
    return shape;
}

double Gamma::get_scale() const {
    return scale;
}
