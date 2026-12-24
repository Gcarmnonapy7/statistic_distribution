#include "binomial.hpp"
#include "quantile_search.hpp"
#include "random_engine.hpp"
#include "special_functions.hpp"
#include <cmath>
#include <random>
#include <stdexcept>

Binomial::Binomial() : n(1), p(0.0) {}

Binomial::Binomial(int n, double p) : n(n), p(p) {
    if (n < 1) {
        throw std::invalid_argument("n must be at least 1");
    }
    if (!(p >= 0.0 && p <= 1.0)) {
        throw std::invalid_argument("p must be between 0 and 1");
    }
}

void Binomial::fit(const std::vector<int>& data) {
    if (data.empty()) {
        throw std::invalid_argument("Data cannot be empty");
    }

    double sum = 0.0;
    for (int value : data) {
        if (value < 0 || value > n) {
            throw std::invalid_argument("Data must be between 0 and n");
        }
        sum += value;
    }

    p = sum / data.size() / n;
}

double Binomial::pmf(int x) const {
    if (x < 0 || x > n) {
        return 0.0;
    }
    // The logarithms below are infinite at the extremes of p
    if (p == 0.0) {
        return x == 0 ? 1.0 : 0.0;
    }
    if (p == 1.0) {
        return x == n ? 1.0 : 0.0;
    }
    return std::exp(special::log_choose(n, x) + x * std::log(p) + (n - x) * std::log1p(-p));
}

double Binomial::cdf(int x) const {
    if (x < 0) {
        return 0.0;
    }
    if (x >= n) {
        return 1.0;
    }
    return special::beta_inc(n - x, x + 1.0, 1.0 - p, p);
}

int Binomial::quantile(double probability) const {
    quantile_search::check_probability(probability);
    return quantile_search::integer([&](int x) { return cdf(x) >= probability; }, 0);
}

int Binomial::sample() const {
    std::binomial_distribution<int> dis(n, p);
    return dis(random_engine());
}

int Binomial::get_n() const {
    return n;
}

double Binomial::get_p() const {
    return p;
}
