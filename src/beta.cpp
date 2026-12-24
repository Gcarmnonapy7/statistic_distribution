#include "beta.hpp"
#include "quantile_search.hpp"
#include "random_engine.hpp"
#include "special_functions.hpp"
#include <cmath>
#include <limits>
#include <random>
#include <stdexcept>

Beta::Beta() : alpha(1.0), beta(1.0) {}

Beta::Beta(double alpha, double beta) : alpha(alpha), beta(beta) {
    if (!(alpha > 0.0 && std::isfinite(alpha))) {
        throw std::invalid_argument("alpha must be positive and finite");
    }
    if (!(beta > 0.0 && std::isfinite(beta))) {
        throw std::invalid_argument("beta must be positive and finite");
    }
}

void Beta::fit(const std::vector<double>& data) {
    if (data.empty()) {
        throw std::invalid_argument("Data cannot be empty");
    }

    double sum = 0.0;
    double sum_log_x = 0.0;
    double sum_log_y = 0.0; // y = 1 - x
    bool all_equal = true;
    for (double value : data) {
        if (!(value > 0.0 && value < 1.0)) {
            throw std::invalid_argument("Data must be strictly between 0 and 1");
        }
        sum += value;
        sum_log_x += std::log(value);
        sum_log_y += std::log1p(-value);
        all_equal = all_equal && value == data[0];
    }
    if (all_equal) {
        throw std::invalid_argument("Data must contain at least two different values");
    }
    double mean = sum / data.size();
    double mean_log_x = sum_log_x / data.size();
    double mean_log_y = sum_log_y / data.size();

    double variance = 0.0;
    for (double value : data) {
        variance += (value - mean) * (value - mean);
    }
    variance /= data.size();

    // Start from the parameters that match the mean and variance of the data
    double total = mean * (1.0 - mean) / variance - 1.0;
    double a = mean * total;
    double b = (1.0 - mean) * total;

    // Mean log-likelihood. It is concave, so Newton steps that never decrease it reach the maximum
    auto log_likelihood = [&](double a_, double b_) {
        return (a_ - 1.0) * mean_log_x + (b_ - 1.0) * mean_log_y - special::log_beta(a_, b_);
    };
    for (int i = 0; i < 100; ++i) {
        double gradient_a = special::digamma(a + b) - special::digamma(a) + mean_log_x;
        double gradient_b = special::digamma(a + b) - special::digamma(b) + mean_log_y;
        double common = special::trigamma(a + b);
        double h_aa = common - special::trigamma(a);
        double h_bb = common - special::trigamma(b);
        double determinant = h_aa * h_bb - common * common;
        double step_a = -(h_bb * gradient_a - common * gradient_b) / determinant;
        double step_b = -(h_aa * gradient_b - common * gradient_a) / determinant;

        // Shorten the step while it leaves the valid range or lowers the likelihood
        double current = log_likelihood(a, b);
        double tolerance = 1e-13 * (1.0 + std::fabs(current));
        double t = 1.0;
        while (t > 1e-10 && (a + t * step_a <= 0.0 || b + t * step_b <= 0.0
               || log_likelihood(a + t * step_a, b + t * step_b) < current - tolerance)) {
            t /= 2.0;
        }
        if (t <= 1e-10) {
            break;
        }
        a += t * step_a;
        b += t * step_b;
        if (std::fabs(step_a) <= 1e-12 * a && std::fabs(step_b) <= 1e-12 * b) {
            break;
        }
    }

    *this = Beta(a, b);
}

double Beta::pdf(double x) const {
    if (x < 0.0 || x > 1.0) {
        return 0.0;
    }
    if (x == 0.0 || x == 1.0) {
        // At 0 the density depends on alpha, and at 1 on beta
        double exponent = x == 0.0 ? alpha : beta;
        if (exponent < 1.0) {
            return std::numeric_limits<double>::infinity();
        }
        return exponent > 1.0 ? 0.0 : std::exp(-special::log_beta(alpha, beta));
    }
    return std::exp((alpha - 1.0) * std::log(x) + (beta - 1.0) * std::log1p(-x)
                    - special::log_beta(alpha, beta));
}

double Beta::cdf(double x) const {
    if (x <= 0.0) {
        return 0.0;
    }
    if (x >= 1.0) {
        return 1.0;
    }
    return special::beta_inc(alpha, beta, x, 1.0 - x);
}

double Beta::quantile(double probability) const {
    quantile_search::check_probability(probability);
    if (probability == 0.0 || probability == 1.0) {
        return probability;
    }
    return quantile_search::positive([&](double x) { return cdf(x) >= probability; }, 0.5);
}

double Beta::sample() const {
    // If X and Y are gamma variables with the same scale, X / (X + Y) is beta.
    // Work with their logarithms, because X and Y can underflow to 0 when the shape is small:
    // a gamma variable with this shape is one with shape + 1 times U^(1 / shape), U uniform
    std::mt19937& gen = random_engine();
    std::uniform_real_distribution<double> uniform(0.0, 1.0);
    auto log_gamma_sample = [&](double shape) {
        std::gamma_distribution<double> dis(shape + 1.0, 1.0);
        return std::log(dis(gen)) + std::log(1.0 - uniform(gen)) / shape;
    };
    double log_x = log_gamma_sample(alpha);
    double log_y = log_gamma_sample(beta);
    return 1.0 / (1.0 + std::exp(log_y - log_x));
}

double Beta::get_alpha() const {
    return alpha;
}

double Beta::get_beta() const {
    return beta;
}
