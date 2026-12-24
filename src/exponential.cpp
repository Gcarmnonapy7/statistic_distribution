#include "exponential.hpp"
#include "quantile_search.hpp"
#include "random_engine.hpp"
#include <cmath>
#include <random>
#include <stdexcept>

Exponential::Exponential() : lambda(1.0) {}

Exponential::Exponential(double lambda) : lambda(lambda) {
    if (!(lambda > 0.0 && std::isfinite(lambda))) {
        throw std::invalid_argument("lambda must be positive and finite");
    }
}

void Exponential::fit(const std::vector<double>& data) {
    if (data.empty()) {
        throw std::invalid_argument("Data cannot be empty");
    }

    double sum = 0.0;
    for (double value : data) {
        if (!(value >= 0.0 && std::isfinite(value))) {
            throw std::invalid_argument("Data must be non-negative and finite");
        }
        sum += value;
    }
    if (sum == 0.0) {
        throw std::invalid_argument("Data must contain at least one positive value");
    }

    *this = Exponential(data.size() / sum);
}

double Exponential::pdf(double x) const {
    if (x < 0.0) {
        return 0.0;
    }
    return lambda * std::exp(-lambda * x);
}

double Exponential::cdf(double x) const {
    if (x <= 0.0) {
        return 0.0;
    }
    return -std::expm1(-lambda * x);
}

double Exponential::quantile(double probability) const {
    quantile_search::check_probability(probability);
    return -std::log1p(-probability) / lambda;
}

double Exponential::sample() const {
    std::exponential_distribution<double> dis(lambda);
    return dis(random_engine());
}

double Exponential::get_lambda() const {
    return lambda;
}
