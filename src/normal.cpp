#include "normal.hpp"
#include "quantile_search.hpp"
#include "random_engine.hpp"
#include <algorithm>
#include <cmath>
#include <limits>
#include <random>
#include <stdexcept>


// Default constructor for standard normal distribution
Normal::Normal() : mean(0.0), std(1.0) {}

Normal::Normal(double mean, double std) : mean(mean), std(std) {
    if (!std::isfinite(mean)) {
        throw std::invalid_argument("mean must be finite");
    }
    if (!(std > 0.0 && std::isfinite(std))) {
        throw std::invalid_argument("std must be positive and finite");
    }
}

void Normal::fit(const std::vector<double>& data) {
    if (data.empty()) {
        throw std::invalid_argument("Data cannot be empty");
    }

    double sum = 0.0;
    bool all_equal = true;
    for (double value : data) {
        if (!std::isfinite(value)) {
            throw std::invalid_argument("Data must be finite");
        }
        sum += value;
        all_equal = all_equal && value == data[0];
    }
    if (all_equal) {
        throw std::invalid_argument("Data must contain at least two different values");
    }
    double new_mean = sum / data.size();

    double squares = 0.0;
    for (double value : data) {
        squares += (value - new_mean) * (value - new_mean);
    }

    mean = new_mean;
    std = sqrt(squares / data.size());
}


double Normal::pdf(double x) const {
    static const double inv_sqrt_2pi = 0.3989422804014327; // 1/sqrt(2*pi)
    double z = (x - mean) / std;
    return inv_sqrt_2pi / std * exp(-0.5 * z * z);
}

double Normal::pmf(double x) const {
    return pdf(x);
}

double Normal::cdf(double x) const {
    // erfc stays precise in the lower tail, where 1 + erf(...) would round to 0
    return 0.5 * erfc((mean - x) / (std * sqrt(2)));
}

double Normal::quantile(double probability) const {
    quantile_search::check_probability(probability);
    if (probability == 0.5) {
        return mean;
    }
    // The distribution is symmetric, so search in the lower tail, where the CDF is more precise
    double tail = std::min(probability, 1.0 - probability);
    double z = std::numeric_limits<double>::infinity();
    if (tail > 0.0) {
        Normal standard;
        z = quantile_search::positive([&](double t) { return standard.cdf(-t) <= tail; }, 1.0);
    }
    return probability < 0.5 ? mean - std * z : mean + std * z;
}

double Normal::sample() const {
    // Box-Muller transform
    std::mt19937& gen = random_engine();
    std::uniform_real_distribution<> dis(0.0, 1.0);

    double u1 = 1.0 - dis(gen); // In (0, 1], so the logarithm is finite
    double u2 = dis(gen);

    double z0 = sqrt(-2.0 * log(u1)) * cos(2.0 * M_PI * u2);
    return mean + z0 * std;
} 

double Normal::get_mean() const {
    return mean;
}

double Normal::get_std() const {
    return std;
}
