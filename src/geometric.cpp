#include "geometric.hpp"
#include "quantile_search.hpp"
#include "random_engine.hpp"
#include <cmath>
#include <random>
#include <stdexcept>

Geometric::Geometric() : p(0.5) {}

Geometric::Geometric(double p) : p(p) {
    if (!(p > 0.0 && p <= 1.0)) {
        throw std::invalid_argument("p must be greater than 0 and at most 1");
    }
}

void Geometric::fit(const std::vector<int>& data) {
    if (data.empty()) {
        throw std::invalid_argument("Data cannot be empty");
    }

    double sum = 0.0;
    for (int value : data) {
        if (value < 1) {
            throw std::invalid_argument("Data must be at least 1");
        }
        sum += value;
    }

    p = data.size() / sum;
}

double Geometric::pmf(int x) const {
    if (x < 1) {
        return 0.0;
    }
    if (p == 1.0) {
        return x == 1 ? 1.0 : 0.0;
    }
    return p * std::exp((x - 1.0) * std::log1p(-p));
}

double Geometric::cdf(int x) const {
    if (x < 1) {
        return 0.0;
    }
    // 1 - (1 - p)^x
    return -std::expm1(x * std::log1p(-p));
}

int Geometric::quantile(double probability) const {
    quantile_search::check_probability(probability);
    if (probability == 1.0) {
        throw std::invalid_argument("The quantile of 1 is infinite");
    }
    return quantile_search::integer([&](int x) { return cdf(x) >= probability; }, 1);
}

int Geometric::sample() const {
    if (p == 1.0) {
        return 1;
    }
    std::geometric_distribution<int> dis(p);
    return dis(random_engine()) + 1;
}

double Geometric::get_p() const {
    return p;
}
