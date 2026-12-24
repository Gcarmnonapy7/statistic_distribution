#ifndef DISCRETE_UNIFORM_HH
#define DISCRETE_UNIFORM_HH
#include <vector>

// Every integer from a to b (both included) is equally likely
class DiscreteUniform {
    private:
    int a;
    int b;

    public:
    // Defaults to a = 0, b = 1
    DiscreteUniform();
    DiscreteUniform(int a, int b);

    // Maximum likelihood fit: the minimum and maximum of the data
    void fit(const std::vector<int>& data);

    // Probability Mass Function
    double pmf(int x) const;

    // Cumulative Distribution Function
    double cdf(int x) const;

    // Smallest x with cdf(x) >= probability
    int quantile(double probability) const;

    // Generate a random sample
    int sample() const;

    int get_a() const;
    int get_b() const;
};

#endif
