#include "fisher_f.hpp"
#include "quantile_search.hpp"
#include "random_engine.hpp"
#include "special_functions.hpp"
#include <cmath>
#include <limits>
#include <random>
#include <stdexcept>

FisherF::FisherF() : df1(1.0), df2(1.0) {}

FisherF::FisherF(double df1, double df2) : df1(df1), df2(df2) {
    if (!(df1 > 0.0 && std::isfinite(df1))) {
        throw std::invalid_argument("df1 must be positive and finite");
    }
    if (!(df2 > 0.0 && std::isfinite(df2))) {
        throw std::invalid_argument("df2 must be positive and finite");
    }
}

double FisherF::pdf(double x) const {
    if (x < 0.0 || std::isinf(x)) {
        return 0.0;
    }
    if (x == 0.0) {
        if (df1 < 2.0) {
            return std::numeric_limits<double>::infinity();
        }
        return df1 == 2.0 ? 1.0 : 0.0;
    }
    double ratio = df1 * x / df2;
    return std::exp(-0.5 * df1 * std::log1p(1.0 / ratio) - 0.5 * df2 * std::log1p(ratio)
                    - special::log_beta(0.5 * df1, 0.5 * df2)) / x;
}

double FisherF::cdf(double x) const {
    if (x <= 0.0) {
        return 0.0;
    }
    // I_w(df1 / 2, df2 / 2), with w = df1 * x / (df1 * x + df2)
    double ratio = df1 * x / df2;
    return special::beta_inc(0.5 * df1, 0.5 * df2, 1.0 / (1.0 + 1.0 / ratio), 1.0 / (1.0 + ratio));
}

double FisherF::quantile(double probability) const {
    quantile_search::check_probability(probability);
    if (probability == 0.0) {
        return 0.0;
    }
    if (probability == 1.0) {
        return std::numeric_limits<double>::infinity();
    }
    return quantile_search::positive([&](double x) { return cdf(x) >= probability; }, 1.0);
}

double FisherF::sample() const {
    std::fisher_f_distribution<double> dis(df1, df2);
    return dis(random_engine());
}

double FisherF::get_df1() const {
    return df1;
}

double FisherF::get_df2() const {
    return df2;
}
