#ifndef NORMAL_HH
#define NORMAL_HH
#include <vector>

class Normal {
    private:
    double mean;
    double std;

    public:

    Normal();
    Normal(double mean, double std);

    // Maximum likelihood fit (the variance is divided by n, not n - 1)
    void fit(const std::vector<double>& data);

    // Probability Density Function
    double pdf(double x) const;

    // Same as pdf, kept for existing code
    double pmf(double x) const;

    double cdf(double x) const;

    double sample() const;

    double get_mean() const;

    double get_std() const;


};

#endif