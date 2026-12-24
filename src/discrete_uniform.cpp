#include "discrete_uniform.hpp"
#include "quantile_search.hpp"
#include "random_engine.hpp"
#include <algorithm>
#include <random>
#include <stdexcept>

DiscreteUniform::DiscreteUniform() : a(0), b(1) {}

DiscreteUniform::DiscreteUniform(int a, int b) : a(a), b(b) {
    if (a > b) {
        throw std::invalid_argument("a cannot be greater than b");
    }
}

void DiscreteUniform::fit(const std::vector<int>& data) {
    if (data.empty()) {
        throw std::invalid_argument("Data cannot be empty");
    }
    auto range = std::minmax_element(data.begin(), data.end());
    a = *range.first;
    b = *range.second;
}

double DiscreteUniform::pmf(int x) const {
    if (x < a || x > b) {
        return 0.0;
    }
    return 1.0 / (static_cast<double>(b) - a + 1.0);
}

double DiscreteUniform::cdf(int x) const {
    if (x < a) {
        return 0.0;
    }
    if (x >= b) {
        return 1.0;
    }
    return (static_cast<double>(x) - a + 1.0) / (static_cast<double>(b) - a + 1.0);
}

int DiscreteUniform::quantile(double probability) const {
    quantile_search::check_probability(probability);
    return quantile_search::integer([&](int x) { return cdf(x) >= probability; }, a);
}

int DiscreteUniform::sample() const {
    std::uniform_int_distribution<int> dis(a, b);
    return dis(random_engine());
}

int DiscreteUniform::get_a() const {
    return a;
}

int DiscreteUniform::get_b() const {
    return b;
}
