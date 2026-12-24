#include "poisson.hpp"
#include "quantile_search.hpp"
#include "random_engine.hpp"
#include "special_functions.hpp"
#include <cmath>
#include <random>
#include <stdexcept>

Poisson::Poisson() : lambda(1.0) {}

Poisson::Poisson(double lambda) : lambda(lambda) {
    if (!(lambda >= 0.0 && std::isfinite(lambda))) {
        throw std::invalid_argument("lambda must be non-negative and finite");
    }
}

void Poisson::fit(const std::vector<int>& data) {
    if (data.empty()) {
        throw std::invalid_argument("Data cannot be empty");
    }

    double sum = 0.0;
    for (int value : data) {
        if (value < 0) {
            throw std::invalid_argument("Data must be non-negative");
        }
        sum += value;
    }

    lambda = sum / data.size();
}

double Poisson::pmf(int x) const {
    if (x < 0) {
        return 0.0;
    }
    if (lambda == 0.0) {
        return x == 0 ? 1.0 : 0.0;
    }
    return std::exp(x * std::log(lambda) - lambda - std::lgamma(x + 1.0));
}

double Poisson::cdf(int x) const {
    if (x < 0) {
        return 0.0;
    }
    return special::gamma_q(x + 1.0, lambda);
}

int Poisson::quantile(double probability) const {
    quantile_search::check_probability(probability);
    if (probability == 1.0) {
        throw std::invalid_argument("The quantile of 1 is infinite");
    }
    return quantile_search::integer([&](int x) { return cdf(x) >= probability; }, 0);
}

int Poisson::sample() const {
    if (lambda == 0.0) {
        return 0;
    }
    std::poisson_distribution<int> dis(lambda);
    return dis(random_engine());
}

double Poisson::get_lambda() const {
    return lambda;
}
