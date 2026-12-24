#ifndef NEGATIVE_BINOMIAL_HH
#define NEGATIVE_BINOMIAL_HH
#include <vector>

// Number of failures before the r-th success, where p is the success probability
class NegativeBinomial {
    private:
    int r;
    double p;

    public:
    // Defaults to r = 1, p = 0.5
    NegativeBinomial();
    NegativeBinomial(int r, double p);

    // Maximum likelihood fit of p. r is known and keeps its current value
    void fit(const std::vector<int>& data);

    // Probability Mass Function
    double pmf(int x) const;

    // Cumulative Distribution Function
    double cdf(int x) const;

    // Smallest x with cdf(x) >= probability
    int quantile(double probability) const;

    // Generate a random sample
    int sample() const;

    int get_r() const;
    double get_p() const;
};

#endif
