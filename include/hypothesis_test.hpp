#ifndef HYPOTHESIS_TEST_HH
#define HYPOTHESIS_TEST_HH
#include <vector>

struct TestResult {
    double statistic;
    double p_value;
    double df;  // Degrees of freedom (of the numerator, in the F tests). 0 in the binomial test
    double df2; // Degrees of freedom of the denominator in the F tests, 0 in the others
};

// What the test looks for: any difference, a smaller value or a greater value
enum class Alternative { TwoSided, Less, Greater };

namespace hypothesis_test {

    // Is the mean of the population equal to mean?
    TestResult t_test(const std::vector<double>& data, double mean,
                      Alternative alternative = Alternative::TwoSided);

    // Do two independent samples have the same mean?
    // Uses Welch's test, or the classic pooled test if equal_variances is true
    TestResult t_test_two_samples(const std::vector<double>& a, const std::vector<double>& b,
                                  Alternative alternative = Alternative::TwoSided, bool equal_variances = false);

    // Is the mean of a - b zero, when each value in a is paired with one in b (before and after)?
    TestResult t_test_paired(const std::vector<double>& a, const std::vector<double>& b,
                             Alternative alternative = Alternative::TwoSided);

    // Do two normal populations have the same variance? The statistic is variance(a) / variance(b)
    TestResult f_test_variances(const std::vector<double>& a, const std::vector<double>& b,
                                Alternative alternative = Alternative::TwoSided);

    // Do all the groups have the same mean? (one-way ANOVA)
    TestResult anova(const std::vector<std::vector<double>>& groups);

    // Do the observed counts follow the expected counts? Both must add up to the same total.
    // fitted_parameters is how many parameters were estimated from the data to get the expected counts
    TestResult chi_squared_goodness_of_fit(const std::vector<double>& observed, const std::vector<double>& expected,
                                           int fitted_parameters = 0);

    // Are the rows and columns of a table of counts independent? (without Yates' correction)
    TestResult chi_squared_independence(const std::vector<std::vector<double>>& table);

    // Is the probability of success equal to p? Exact test, the statistic is the observed proportion
    TestResult binomial_test(int successes, int n, double p, Alternative alternative = Alternative::TwoSided);
}

#endif
