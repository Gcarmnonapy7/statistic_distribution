#include "log_normal.hpp"
#include "normal.hpp"
#include "quantile_search.hpp"
#include "random_engine.hpp"
#include <cmath>
#include <random>
#include <stdexcept>

LogNormal::LogNormal() : mu(0.0), sigma(1.0) {}

LogNormal::LogNormal(double mu, double sigma) : mu(mu), sigma(sigma) {
    if (!std::isfinite(mu)) {
        throw std::invalid_argument("mu must be finite");
    }
    if (!(sigma > 0.0 && std::isfinite(sigma))) {
        throw std::invalid_argument("sigma must be positive and finite");
    }
}

void LogNormal::fit(const std::vector<double>& data) {
    std::vector<double> logs;
    logs.reserve(data.size());
    for (double value : data) {
        if (!(value > 0.0 && std::isfinite(value))) {
            throw std::invalid_argument("Data must be positive and finite");
        }
        logs.push_back(std::log(value));
    }

    Normal normal;
    normal.fit(logs);
    mu = normal.get_mean();
    sigma = normal.get_std();
}

double LogNormal::pdf(double x) const {
    if (x <= 0.0 || std::isinf(x)) {
        return 0.0;
    }
    return Normal(mu, sigma).pdf(std::log(x)) / x;
}

double LogNormal::cdf(double x) const {
    if (x <= 0.0) {
        return 0.0;
    }
    return Normal(mu, sigma).cdf(std::log(x));
}

double LogNormal::quantile(double probability) const {
    quantile_search::check_probability(probability);
    return std::exp(Normal(mu, sigma).quantile(probability));
}

double LogNormal::sample() const {
    std::lognormal_distribution<double> dis(mu, sigma);
    return dis(random_engine());
}

double LogNormal::get_mu() const {
    return mu;
}

double LogNormal::get_sigma() const {
    return sigma;
}
