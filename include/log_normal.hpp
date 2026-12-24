#ifndef LOG_NORMAL_HH
#define LOG_NORMAL_HH
#include <vector>

// Variable whose logarithm is normal with mean mu and standard deviation sigma
class LogNormal {
    private:
    double mu;
    double sigma;

    public:
    // Defaults to mu = 0, sigma = 1
    LogNormal();
    LogNormal(double mu, double sigma);

    // Maximum likelihood fit (the variance is divided by n, not n - 1)
    void fit(const std::vector<double>& data);

    // Probability Density Function
    double pdf(double x) const;

    // Cumulative Distribution Function
    double cdf(double x) const;

    // Inverse of the CDF: the x with cdf(x) = probability
    double quantile(double probability) const;

    // Generate a random sample
    double sample() const;

    double get_mu() const;
    double get_sigma() const;
};

#endif
