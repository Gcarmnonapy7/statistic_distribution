#include "bernoulli.hpp"
#include "quantile_search.hpp"
#include "random_engine.hpp"
#include <random>
#include <stdexcept>


Bernoulli::Bernoulli(){
    p = 0.0; // Default value, can be set using fit method
}

Bernoulli::Bernoulli(double p) : p(p) {
    if (!(p >= 0.0 && p <= 1.0)) {
        throw std::invalid_argument("p must be between 0 and 1");
    }
}

void Bernoulli::fit(const std::vector<int>& data) {
    if (data.empty()) {
        throw std::invalid_argument("Data cannot be empty");
    }
    
    int count_ones = 0;
    for (int value : data) {
        if (value != 0 && value != 1) {
            throw std::invalid_argument("Data must be binary (0 or 1)");
        }
        count_ones += value;
    }
    
    p = static_cast<double>(count_ones) / data.size();
}

double Bernoulli::pmf(int x) const {
    if (x != 0 && x != 1) {
        throw std::invalid_argument("Input must be binary (0 or 1)");
    }
    return x == 1 ? p : (1 - p);
}

double Bernoulli::cdf(int x) const {
    if (x < 0) {
        return 0.0;
    }
    if (x >= 1) {
        return 1.0;
    }
    return 1 - p;
}

int Bernoulli::quantile(double probability) const {
    quantile_search::check_probability(probability);
    return quantile_search::integer([&](int x) { return cdf(x) >= probability; }, 0);
}

int Bernoulli::sample() const {
    std::bernoulli_distribution dis(p);
    return dis(random_engine());
}

double Bernoulli::get_p() const {
    return p;
}