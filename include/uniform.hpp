#ifndef UNIFORM_HH
#define UNIFORM_HH
#include <vector>

// Every value between a and b is equally likely
class Uniform {
    private:
    double a;
    double b;

    public:
    // Defaults to a = 0, b = 1
    Uniform();
    Uniform(double a, double b);

    // Maximum likelihood fit: the minimum and maximum of the data
    void fit(const std::vector<double>& data);

    // Probability Density Function
    double pdf(double x) const;

    // Cumulative Distribution Function
    double cdf(double x) const;

    // Inverse of the CDF: the x with cdf(x) = probability
    double quantile(double probability) const;

    // Generate a random sample
    double sample() const;

    double get_a() const;
    double get_b() const;
};

#endif
