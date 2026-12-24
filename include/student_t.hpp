#ifndef STUDENT_T_HH
#define STUDENT_T_HH

// Student's t distribution, used for the mean of a normal sample with unknown variance.
// There is no fit: the degrees of freedom come from the sample size.
class StudentT {
    private:
    double df; // Degrees of freedom

    public:
    // Defaults to df = 1
    StudentT();
    explicit StudentT(double df);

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
