#ifndef HYPERGEOMETRIC_HH
#define HYPERGEOMETRIC_HH

// Number of successes in draws made without replacement from a finite population.
// There is no fit: the parameters come from how the sample is drawn.
class Hypergeometric {
    private:
    int population;
    int successes; // Successes in the population
    int draws;

    public:
    // Defaults to population = 1, successes = 0, draws = 1
    Hypergeometric();
    Hypergeometric(int population, int successes, int draws);

    // Probability Mass Function
    double pmf(int x) const;

    // Cumulative Distribution Function
    double cdf(int x) const;

    // Smallest x with cdf(x) >= probability
    int quantile(double probability) const;

    // Generate a random sample
    int sample() const;

    int get_population() const;
    int get_successes() const;
    int get_draws() const;
};

#endif
