#include "chi_squared.hpp"
#include "gamma.hpp"
#include "quantile_search.hpp"
#include "random_engine.hpp"
#include <cmath>
#include <random>
#include <stdexcept>

ChiSquared::ChiSquared() : df(1.0) {}

ChiSquared::ChiSquared(double df) : df(df) {
    if (!(df > 0.0 && std::isfinite(df))) {
        throw std::invalid_argument("df must be positive and finite");
    }
}

// A chi-squared variable is a gamma variable with shape = df / 2 and scale = 2
double ChiSquared::pdf(double x) const {
    return Gamma(df / 2.0, 2.0).pdf(x);
}

double ChiSquared::cdf(double x) const {
    return Gamma(df / 2.0, 2.0).cdf(x);
}

double ChiSquared::quantile(double probability) const {
    quantile_search::check_probability(probability);
    return Gamma(df / 2.0, 2.0).quantile(probability);
}

double ChiSquared::sample() const {
    std::chi_squared_distribution<double> dis(df);
    return dis(random_engine());
}

double ChiSquared::get_df() const {
    return df;
}
