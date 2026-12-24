#include "negative_binomial.hpp"
#include "quantile_search.hpp"
#include "random_engine.hpp"
#include "special_functions.hpp"
#include <cmath>
#include <random>
#include <stdexcept>

NegativeBinomial::NegativeBinomial() : r(1), p(0.5) {}

NegativeBinomial::NegativeBinomial(int r, double p) : r(r), p(p) {
    if (r < 1) {
        throw std::invalid_argument("r must be at least 1");
    }
    if (!(p > 0.0 && p <= 1.0)) {
        throw std::invalid_argument("p must be greater than 0 and at most 1");
    }
}

void NegativeBinomial::fit(const std::vector<int>& data) {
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

    p = r / (r + sum / data.size());
}

double NegativeBinomial::pmf(int x) const {
    if (x < 0) {
        return 0.0;
    }
    if (p == 1.0) {
        return x == 0 ? 1.0 : 0.0;
    }
    return std::exp(special::log_choose(x + r - 1.0, x) + r * std::log(p) + x * std::log1p(-p));
}

double NegativeBinomial::cdf(int x) const {
    if (x < 0) {
        return 0.0;
    }
    return special::beta_inc(r, x + 1.0, p, 1.0 - p);
}

int NegativeBinomial::quantile(double probability) const {
    quantile_search::check_probability(probability);
    if (probability == 1.0) {
        throw std::invalid_argument("The quantile of 1 is infinite");
    }
    return quantile_search::integer([&](int x) { return cdf(x) >= probability; }, 0);
}

int NegativeBinomial::sample() const {
    if (p == 1.0) {
        return 0;
    }
    std::negative_binomial_distribution<int> dis(r, p);
    return dis(random_engine());
}

int NegativeBinomial::get_r() const {
    return r;
}

double NegativeBinomial::get_p() const {
    return p;
}
