#include "quantile_search.hpp"
#include <cmath>
#include <limits>
#include <stdexcept>

namespace quantile_search {

void check_probability(double p) {
    if (!(p >= 0.0 && p <= 1.0)) {
        throw std::invalid_argument("The probability must be between 0 and 1");
    }
}

double positive(const std::function<bool(double)>& reached, double start) {
    // Find low and high = 2 * low with the answer between them
    double low = start;
    double high = start;
    if (reached(start)) {
        while (low > 0.0 && reached(low)) {
            high = low;
            low /= 2.0;
        }
    } else {
        while (std::isfinite(high) && !reached(high)) {
            low = high;
            high *= 2.0;
        }
    }

    // Halve the interval until low and high are consecutive doubles
    while (true) {
        double middle = low + (high - low) / 2.0;
        if (!(middle > low && middle < high)) {
            return high;
        }
        if (reached(middle)) {
            high = middle;
        } else {
            low = middle;
        }
    }
}

int integer(const std::function<bool(int)>& reached, int lowest) {
    if (reached(lowest)) {
        return lowest;
    }

    // Move up in steps that double, then halve the last interval
    const int largest = std::numeric_limits<int>::max();
    int low = lowest;
    int high = lowest;
    int step = 1;
    while (true) {
        if (high == largest) {
            throw std::overflow_error("The quantile does not fit in an int");
        }
        high = low > largest - step ? largest : low + step;
        if (reached(high)) {
            break;
        }
        low = high;
        step = step > largest / 2 ? largest : step * 2;
    }
    while (high - low > 1) {
        int middle = low + (high - low) / 2;
        if (reached(middle)) {
            high = middle;
        } else {
            low = middle;
        }
    }
    return high;
}

} // namespace quantile_search
