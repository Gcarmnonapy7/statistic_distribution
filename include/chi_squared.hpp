#ifndef CHI_SQUARED_HH
#define CHI_SQUARED_HH

// Sum of the squares of df independent standard normal variables.
// There is no fit: the degrees of freedom come from the sample size.
class ChiSquared {
    private:
    double df; // Degrees of freedom

    public:
    // Defaults to df = 1
    ChiSquared();
    explicit ChiSquared(double df);

    // Probability Density Function
    double pdf(double x) const;

    // Cumulative Distribution Function
    double cdf(double x) const;

    // Inverse of the CDF: the x with cdf(x) = probability
    double quantile(double probability) const;

    // Generate a random sample
    double sample() const;

    double get_df() const;
};

#endif
