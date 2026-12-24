#ifndef EXPONENTIAL_HH
#define EXPONENTIAL_HH
#include <vector>

// Waiting time between events that happen at rate lambda, so the mean is 1 / lambda
class Exponential {
    private:
    double lambda;

    public:
    // Defaults to lambda = 1
    Exponential();
    explicit Exponential(double lambda);

    // Maximum likelihood fit: 1 / mean of the data
    void fit(const std::vector<double>& data);

    // Probability Density Function
    double pdf(double x) const;

    // Cumulative Distribution Function
    double cdf(double x) const;

    // Inverse of the CDF: the x with cdf(x) = probability
    double quantile(double probability) const;

    // Generate a random sample
    double sample() const;

    double get_lambda() const;
};

#endif
