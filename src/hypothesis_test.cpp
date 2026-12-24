#include "hypothesis_test.hpp"
#include "binomial.hpp"
#include "descriptive.hpp"
#include "fisher_f.hpp"
#include "special_functions.hpp"
#include "student_t.hpp"
#include "welch.hpp"
#include <algorithm>
#include <cmath>
#include <stdexcept>

// The p-values are never computed as 1 - cdf(x), which would round to 0 when they are very small

namespace {

TestResult t_result(double t, double df, Alternative alternative) {
    StudentT distribution(df);
    double p_value = 0.0;
    switch (alternative) {
        case Alternative::TwoSided: p_value = 2.0 * distribution.cdf(-std::fabs(t)); break;
        case Alternative::Less: p_value = distribution.cdf(t); break;
        case Alternative::Greater: p_value = distribution.cdf(-t); break;
    }
    return {t, p_value, df, 0.0};
}

// P(F > f). If F has an F distribution, 1 / F has one with the degrees of freedom swapped
double f_upper_tail(double f, double df1, double df2) {
    return FisherF(df2, df1).cdf(1.0 / f);
}

TestResult chi_squared_result(double statistic, double df) {
    return {statistic, special::gamma_q(df / 2.0, statistic / 2.0), df, 0.0};
}

} // namespace

namespace hypothesis_test {

TestResult t_test(const std::vector<double>& data, double mean, Alternative alternative) {
    if (!std::isfinite(mean)) {
        throw std::invalid_argument("mean must be finite");
    }
    double variance = descriptive::variance(data);
    if (variance == 0.0) {
        throw std::invalid_argument("Data must contain at least two different values");
    }
    double t = (descriptive::mean(data) - mean) / std::sqrt(variance / data.size());
    return t_result(t, data.size() - 1.0, alternative);
}

TestResult t_test_two_samples(const std::vector<double>& a, const std::vector<double>& b,
                              Alternative alternative, bool equal_variances) {
    Welch welch(a, b);
    if (!equal_variances) {
        return t_result(welch.difference / welch.standard_error, welch.df, alternative);
    }

    double df = a.size() + b.size() - 2.0;
    double pooled = ((a.size() - 1.0) * descriptive::variance(a) + (b.size() - 1.0) * descriptive::variance(b)) / df;
    double standard_error = std::sqrt(pooled * (1.0 / a.size() + 1.0 / b.size()));
    return t_result(welch.difference / standard_error, df, alternative);
}

TestResult t_test_paired(const std::vector<double>& a, const std::vector<double>& b, Alternative alternative) {
    if (a.size() != b.size()) {
        throw std::invalid_argument("Paired samples must have the same size");
    }
    std::vector<double> differences;
    differences.reserve(a.size());
    for (size_t i = 0; i < a.size(); ++i) {
        differences.push_back(a[i] - b[i]);
    }
    return t_test(differences, 0.0, alternative);
}

TestResult f_test_variances(const std::vector<double>& a, const std::vector<double>& b, Alternative alternative) {
    double variance_a = descriptive::variance(a);
    double variance_b = descriptive::variance(b);
    if (variance_a == 0.0 || variance_b == 0.0) {
        throw std::invalid_argument("Each sample must contain at least two different values");
    }
    double f = variance_a / variance_b;
    double df1 = a.size() - 1.0;
    double df2 = b.size() - 1.0;

    double lower = FisherF(df1, df2).cdf(f);
    double upper = f_upper_tail(f, df1, df2);
    double p_value = 0.0;
    switch (alternative) {
        case Alternative::TwoSided: p_value = std::min(1.0, 2.0 * std::min(lower, upper)); break;
        case Alternative::Less: p_value = lower; break;
        case Alternative::Greater: p_value = upper; break;
    }
    return {f, p_value, df1, df2};
}

TestResult anova(const std::vector<std::vector<double>>& groups) {
    if (groups.size() < 2) {
        throw std::invalid_argument("There must be at least two groups");
    }

    std::vector<double> all;
    double within = 0.0; // Sum of squares around the mean of each group
    for (const std::vector<double>& group : groups) {
        if (group.empty()) {
            throw std::invalid_argument("Groups cannot be empty");
        }
        all.insert(all.end(), group.begin(), group.end());
        if (group.size() > 1) {
            within += descriptive::variance(group) * (group.size() - 1.0);
        }
    }
    if (within == 0.0) {
        throw std::invalid_argument("At least one group must contain different values");
    }

    double grand_mean = descriptive::mean(all);
    double between = 0.0; // Sum of squares of the group means around the general mean
    for (const std::vector<double>& group : groups) {
        double distance = descriptive::mean(group) - grand_mean;
        between += group.size() * distance * distance;
    }

    double df1 = groups.size() - 1.0;
    double df2 = static_cast<double>(all.size() - groups.size());
    double f = (between / df1) / (within / df2);
    return {f, f_upper_tail(f, df1, df2), df1, df2};
}

TestResult chi_squared_goodness_of_fit(const std::vector<double>& observed, const std::vector<double>& expected,
                                       int fitted_parameters) {
    if (observed.size() != expected.size()) {
        throw std::invalid_argument("Observed and expected must have the same size");
    }
    if (fitted_parameters < 0) {
        throw std::invalid_argument("fitted_parameters cannot be negative");
    }
    double df = observed.size() - 1.0 - fitted_parameters;
    if (df < 1.0) {
        throw std::invalid_argument("There are not enough categories");
    }

    double statistic = 0.0;
    double total_observed = 0.0;
    double total_expected = 0.0;
    for (size_t i = 0; i < observed.size(); ++i) {
        if (!(observed[i] >= 0.0 && std::isfinite(observed[i]))) {
            throw std::invalid_argument("Observed counts must be non-negative and finite");
        }
        if (!(expected[i] > 0.0 && std::isfinite(expected[i]))) {
            throw std::invalid_argument("Expected counts must be positive and finite");
        }
        double difference = observed[i] - expected[i];
        statistic += difference * difference / expected[i];
        total_observed += observed[i];
        total_expected += expected[i];
    }
    if (std::fabs(total_observed - total_expected) > 1e-6 * total_expected) {
        throw std::invalid_argument("Observed and expected counts must add up to the same total");
    }
    return chi_squared_result(statistic, df);
}

TestResult chi_squared_independence(const std::vector<std::vector<double>>& table) {
    if (table.size() < 2 || table[0].size() < 2) {
        throw std::invalid_argument("The table must have at least two rows and two columns");
    }

    size_t columns = table[0].size();
    std::vector<double> row_totals(table.size(), 0.0);
    std::vector<double> column_totals(columns, 0.0);
    double total = 0.0;
    for (size_t i = 0; i < table.size(); ++i) {
        if (table[i].size() != columns) {
            throw std::invalid_argument("All the rows must have the same size");
        }
        for (size_t j = 0; j < columns; ++j) {
            if (!(table[i][j] >= 0.0 && std::isfinite(table[i][j]))) {
                throw std::invalid_argument("Counts must be non-negative and finite");
            }
            row_totals[i] += table[i][j];
            column_totals[j] += table[i][j];
            total += table[i][j];
        }
    }

    double statistic = 0.0;
    for (size_t i = 0; i < table.size(); ++i) {
        for (size_t j = 0; j < columns; ++j) {
            double expected = row_totals[i] * column_totals[j] / total;
            if (!(expected > 0.0)) {
                throw std::invalid_argument("Every row and column must contain at least one count");
            }
            double difference = table[i][j] - expected;
            statistic += difference * difference / expected;
        }
    }
    return chi_squared_result(statistic, (table.size() - 1.0) * (columns - 1.0));
}

TestResult binomial_test(int successes, int n, double p, Alternative alternative) {
    Binomial distribution(n, p); // Also validates n and p
    if (successes < 0 || successes > n) {
        throw std::invalid_argument("successes must be between 0 and n");
    }

    double p_value = 0.0;
    switch (alternative) {
        case Alternative::Less:
            p_value = distribution.cdf(successes);
            break;
        case Alternative::Greater:
            // At least this many successes is at most n - successes failures
            p_value = Binomial(n, 1.0 - p).cdf(n - successes);
            break;
        case Alternative::TwoSided: {
            // Add up the outcomes that are at most as likely as the observed one.
            // The margin keeps outcomes that are equally likely apart from rounding
            double limit = distribution.pmf(successes) * (1.0 + 1e-7);
            for (int x = 0; x <= n; ++x) {
                double probability = distribution.pmf(x);
                if (probability <= limit) {
                    p_value += probability;
                }
            }
            p_value = std::min(p_value, 1.0);
            break;
        }
    }
    return {static_cast<double>(successes) / n, p_value, 0.0, 0.0};
}

} // namespace hypothesis_test
