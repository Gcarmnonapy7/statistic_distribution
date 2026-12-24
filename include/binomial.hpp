#ifndef BINOMIAL_HH
#define BINOMIAL_HH
#include <vector>

// Number of successes in n independent trials with success probability p
class Binomial {
    private:
    int n;
    double p;

    public:
    // Defaults to n = 1, p = 0
    Binomial();
    Binomial(int n, double p);

    // Maximum likelihood fit of p. n is known and keeps its current value
    void fit(const std::vector<int>& data);

    // Probability Mass Function
    double pmf(int x) const;

    // Cumulative Distribution Function
    double cdf(int x) const;

    // Smallest x with cdf(x) >= probability
    int quantile(double probability) const;

    // Generate a random sample
    int sample() const;

    int get_n() const;
    double get_p() const;
};

#endif
