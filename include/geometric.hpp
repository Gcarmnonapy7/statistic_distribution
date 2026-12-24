#ifndef GEOMETRIC_HH
#define GEOMETRIC_HH
#include <vector>

// Number of trials up to and including the first success, so x = 1, 2, 3, ...
// (std::geometric_distribution counts only the failures and starts at 0)
class Geometric {
    private:
    double p;

    public:
    // Defaults to p = 0.5
    Geometric();
    explicit Geometric(double p);

    // Maximum likelihood fit: 1 / mean of the data
    void fit(const std::vector<int>& data);

    // Probability Mass Function
    double pmf(int x) const;

    // Cumulative Distribution Function
    double cdf(int x) const;

    // Smallest x with cdf(x) >= probability
    int quantile(double probability) const;

    // Generate a random sample
    int sample() const;

    double get_p() const;
};

#endif
