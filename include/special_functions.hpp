#ifndef SPECIAL_FUNCTIONS_HH
#define SPECIAL_FUNCTIONS_HH

// Numerical functions shared by the distributions
namespace special {

    // Logarithm of the binomial coefficient "n choose k"
    double log_choose(double n, double k);

    // Logarithm of the beta function B(a, b)
    double log_beta(double a, double b);

    // Regularized lower incomplete gamma function P(a, x)
    double gamma_p(double a, double x);

    // Regularized upper incomplete gamma function Q(a, x) = 1 - P(a, x)
    double gamma_q(double a, double x);

    // Regularized incomplete beta function I_x(a, b), where y = 1 - x.
    // The caller passes y because computing 1 - x here loses precision when x is close to 1.
    double beta_inc(double a, double b, double x, double y);

    // First and second derivatives of log(gamma(x)), for x > 0
    double digamma(double x);
    double trigamma(double x);
}

#endif
