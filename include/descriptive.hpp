#ifndef DESCRIPTIVE_HH
#define DESCRIPTIVE_HH
#include <vector>

// Statistics that describe a sample
namespace descriptive {

    double mean(const std::vector<double>& data);

    // Unbiased variance, divided by n - 1. Needs at least two values.
    // (Normal::fit divides by n, because it returns the maximum likelihood estimate)
    double variance(const std::vector<double>& data);
}

#endif
