#ifndef POISSON_HH
#define POISSON_HH
#include <vector>

// Number of events in an interval where lambda events are expected
class Poisson {
    private:
    double lambda;

    public:
    // Defaults to lambda = 1
    Poisson();
    explicit Poisson(double lambda);

    // Maximum likelihood fit: the mean of the data
    void fit(const std::vector<int>& data);

    // Probability Mass Function
    double pmf(int x) const;

    // Cumulative Distribution Function
    double cdf(int x) const;

    // Smallest x with cdf(x) >= probability
    int quantile(double probability) const;

    // Generate a random sample
    int sample() const;

    double get_lambda() const;
};

#endif
