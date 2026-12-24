#include "uniform.hpp"
#include "quantile_search.hpp"
#include "random_engine.hpp"
#include <algorithm>
#include <cmath>
#include <random>
#include <stdexcept>

Uniform::Uniform() : a(0.0), b(1.0) {}

Uniform::Uniform(double a, double b) : a(a), b(b) {
    if (!(a < b && std::isfinite(b - a))) {
        throw std::invalid_argument("a must be less than b, and both must be finite");
    }
}

void Uniform::fit(const std::vector<double>& data) {
    if (data.empty()) {
        throw std::invalid_argument("Data cannot be empty");
    }
    for (double value : data) {
        if (!std::isfinite(value)) {
            throw std::invalid_argument("Data must be finite");
        }
    }

    auto range = std::minmax_element(data.begin(), data.end());
    if (*range.first == *range.second) {
        throw std::invalid_argument("Data must contain at least two different values");
    }
    *this = Uniform(*range.first, *range.second);
}

double Uniform::pdf(double x) const {
    if (x < a || x > b) {
        return 0.0;
    }
    return 1.0 / (b - a);
}

double Uniform::cdf(double x) const {
    if (x <= a) {
        return 0.0;
    }
    if (x >= b) {
        return 1.0;
    }
    return (x - a) / (b - a);
}

double Uniform::quantile(double probability) const {
    quantile_search::check_probability(probability);
    return a + probability * (b - a);
}

double Uniform::sample() const {
    std::uniform_real_distribution<double> dis(a, b);
    return dis(random_engine());
}

double Uniform::get_a() const {
    return a;
}

double Uniform::get_b() const {
    return b;
}
