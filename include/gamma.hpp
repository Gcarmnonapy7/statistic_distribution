#ifndef GAMMA_HH
#define GAMMA_HH
#include <vector>

// Gamma distribution with mean shape * scale (scale is 1 / rate)
class Gamma {
    private:
    double shape;
    double scale;

    public:
    // Defaults to shape = 1, scale = 1
    Gamma();
    Gamma(double shape, double scale);

    // Maximum likelihood fit, solved numerically
    void fit(const std::vector<double>& data);

    // Probability Density Function
    double pdf(double x) const;

    // Cumulative Distribution Function
    double cdf(double x) const;

    // Inverse of the CDF: the x with cdf(x) = probability
    double quantile(double probability) const;

    // Generate a random sample
    double sample() const;

    double get_shape() const;
    double get_scale() const;
};

#endif
