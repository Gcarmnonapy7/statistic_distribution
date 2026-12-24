#ifndef WELCH_HH
#define WELCH_HH
#include <vector>

// Difference between two sample means without assuming equal variances.
// Shared by the confidence interval and the t test
struct Welch {
    double difference; // Mean of a minus mean of b
    double standard_error;
    double df; // Welch-Satterthwaite degrees of freedom

    // Throws std::invalid_argument if both samples are constant
    Welch(const std::vector<double>& a, const std::vector<double>& b);
};

#endif
