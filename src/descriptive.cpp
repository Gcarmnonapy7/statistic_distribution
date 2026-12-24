#include "descriptive.hpp"
#include <cmath>
#include <stdexcept>

namespace descriptive {

double mean(const std::vector<double>& data) {
    if (data.empty()) {
        throw std::invalid_argument("Data cannot be empty");
    }
    double sum = 0.0;
    for (double value : data) {
        if (!std::isfinite(value)) {
            throw std::invalid_argument("Data must be finite");
        }
        sum += value;
    }
    return sum / data.size();
}

double variance(const std::vector<double>& data) {
    if (data.size() < 2) {
        throw std::invalid_argument("Data must contain at least two values");
    }
    double center = mean(data);
    double squares = 0.0;
    bool all_equal = true;
    for (double value : data) {
        squares += (value - center) * (value - center);
        all_equal = all_equal && value == data[0];
    }
    // Rounding in the mean can leave a tiny sum of squares when every value is the same
    return all_equal ? 0.0 : squares / (data.size() - 1);
}

} // namespace descriptive
