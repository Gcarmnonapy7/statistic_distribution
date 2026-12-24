#ifndef FISHER_F_HH
#define FISHER_F_HH

// Fisher's F distribution, used to compare two variances (for example in ANOVA).
// There is no fit: the degrees of freedom come from the sample size.
class FisherF {
    private:
    double df1; // Degrees of freedom of the numerator
    double df2; // Degrees of freedom of the denominator

    public:
    // Defaults to df1 = 1, df2 = 1
    FisherF();
    FisherF(double df1, double df2);

    // Probability Density Function
    double pdf(double x) const;

    // Cumulative Distribution Function
    double cdf(double x) const;

    // Inverse of the CDF: the x with cdf(x) = probability
    double quantile(double probability) const;

    // Generate a random sample
    double sample() const;

    double get_df1() const;
    double get_df2() const;
};

#endif
