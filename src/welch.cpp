#include "welch.hpp"
#include "descriptive.hpp"
#include <cmath>
#include <stdexcept>

Welch::Welch(const std::vector<double>& a, const std::vector<double>& b) {
    double error_a = descriptive::variance(a) / a.size();
    double error_b = descriptive::variance(b) / b.size();
    double total = error_a + error_b;
    if (total == 0.0) {
        throw std::invalid_argument("At least one sample must contain different values");
    }

    difference = descriptive::mean(a) - descriptive::mean(b);
    standard_error = std::sqrt(total);

    // Written with the shares of the total, so that very small variances do not underflow
    double share_a = error_a / total;
    double share_b = error_b / total;
    df = 1.0 / (share_a * share_a / (a.size() - 1.0) + share_b * share_b / (b.size() - 1.0));
}
