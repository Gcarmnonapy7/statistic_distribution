#ifndef BETA_HH
#define BETA_HH
#include <vector>

// Beta distribution on the interval from 0 to 1, with mean alpha / (alpha + beta)
class Beta {
    private:
    double alpha;
    double beta;

    public:
    // Defaults to alpha = 1, beta = 1
    Beta();
    Beta(double alpha, double beta);

    // Maximum likelihood fit, solved numerically. Data must be strictly between 0 and 1
    void fit(const std::vector<double>& data);

    // Probability Density Function
    double pdf(double x) const;

    // Cumulative Distribution Function
    double cdf(double x) const;

    // Inverse of the CDF: the x with cdf(x) = probability
    double quantile(double probability) const;

    // Generate a random sample
    double sample() const;

    double get_alpha() const;
    double get_beta() const;
};

#endif
