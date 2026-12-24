#ifndef CONFIDENCE_INTERVAL_HH
#define CONFIDENCE_INTERVAL_HH
#include <vector>

struct Interval {
    double lower;
    double upper;
};

// Two-sided confidence intervals. confidence is the probability of covering the true value
namespace confidence_interval {

    // Mean of a normal population with unknown variance (Student's t)
    Interval mean(const std::vector<double>& data, double confidence = 0.95);

    // Mean of a minus mean of b, without assuming equal variances (Welch)
    Interval mean_difference(const std::vector<double>& a, const std::vector<double>& b, double confidence = 0.95);

    // Variance of a normal population (chi-squared)
    Interval variance(const std::vector<double>& data, double confidence = 0.95);

    // Proportion of successes in n trials (Wilson score, which also works for small n)
    Interval proportion(int successes, int n, double confidence = 0.95);
}

#endif
