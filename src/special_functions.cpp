#include "special_functions.hpp"
#include <cmath>
#include <limits>
#include <stdexcept>

namespace {

const double EPSILON = std::numeric_limits<double>::epsilon();
const double TINY = 1e-300; // Replaces zero denominators in the continued fractions
const int MAX_ITERATIONS = 10000000;

// x^a * exp(-x) / gamma(a)
double gamma_front(double a, double x) {
    return std::exp(a * std::log(x) - x - std::lgamma(a));
}

// Series for P(a, x), converges quickly when x < a + 1
double gamma_p_series(double a, double x) {
    double term = 1.0 / a;
    double sum = term;
    for (int n = 1; n < MAX_ITERATIONS; ++n) {
        term *= x / (a + n);
        sum += term;
        if (term <= sum * EPSILON) {
            return sum * gamma_front(a, x);
        }
    }
    throw std::runtime_error("Incomplete gamma series did not converge");
}

// Continued fraction for Q(a, x), converges quickly when x >= a + 1 (modified Lentz method)
double gamma_q_fraction(double a, double x) {
    double b = x + 1.0 - a;
    double c = 1.0 / TINY;
    double d = 1.0 / b;
    double h = d;
    for (int n = 1; n < MAX_ITERATIONS; ++n) {
        double an = -static_cast<double>(n) * (n - a);
        b += 2.0;
        d = an * d + b;
        if (std::fabs(d) < TINY) d = TINY;
        c = b + an / c;
        if (std::fabs(c) < TINY) c = TINY;
        d = 1.0 / d;
        double delta = d * c;
        h *= delta;
        if (std::fabs(delta - 1.0) <= 4.0 * EPSILON) {
            return h * gamma_front(a, x);
        }
    }
    throw std::runtime_error("Incomplete gamma fraction did not converge");
}

// Continued fraction for I_x(a, b), converges quickly when x < (a + 1) / (a + b + 2)
double beta_fraction(double a, double b, double x) {
    double c = 1.0;
    double d = 1.0 - (a + b) * x / (a + 1.0);
    if (std::fabs(d) < TINY) d = TINY;
    d = 1.0 / d;
    double h = d;
    for (int m = 1; m < MAX_ITERATIONS; ++m) {
        double m2 = 2.0 * m;

        // Even step
        double coefficient = m * (b - m) * x / ((a + m2 - 1.0) * (a + m2));
        d = 1.0 + coefficient * d;
        if (std::fabs(d) < TINY) d = TINY;
        c = 1.0 + coefficient / c;
        if (std::fabs(c) < TINY) c = TINY;
        d = 1.0 / d;
        h *= d * c;

        // Odd step
        coefficient = -(a + m) * (a + b + m) * x / ((a + m2) * (a + m2 + 1.0));
        d = 1.0 + coefficient * d;
        if (std::fabs(d) < TINY) d = TINY;
        c = 1.0 + coefficient / c;
        if (std::fabs(c) < TINY) c = TINY;
        d = 1.0 / d;
        double delta = d * c;
        h *= delta;
        if (std::fabs(delta - 1.0) <= 4.0 * EPSILON) {
            return h;
        }
    }
    throw std::runtime_error("Incomplete beta fraction did not converge");
}

} // namespace

namespace special {

double log_choose(double n, double k) {
    return std::lgamma(n + 1.0) - std::lgamma(k + 1.0) - std::lgamma(n - k + 1.0);
}

double log_beta(double a, double b) {
    return std::lgamma(a) + std::lgamma(b) - std::lgamma(a + b);
}

double gamma_p(double a, double x) {
    if (std::isnan(x)) return x;
    if (x <= 0.0) return 0.0;
    if (std::isinf(x)) return 1.0;
    return x < a + 1.0 ? gamma_p_series(a, x) : 1.0 - gamma_q_fraction(a, x);
}

double gamma_q(double a, double x) {
    if (std::isnan(x)) return x;
    if (x <= 0.0) return 1.0;
    if (std::isinf(x)) return 0.0;
    return x < a + 1.0 ? 1.0 - gamma_p_series(a, x) : gamma_q_fraction(a, x);
}

double beta_inc(double a, double b, double x, double y) {
    if (std::isnan(x) || std::isnan(y)) return std::numeric_limits<double>::quiet_NaN();
    if (x <= 0.0) return 0.0;
    if (y <= 0.0) return 1.0;

    // Take each logarithm from the smaller of x and y, which is the more precise one
    double log_x = x < 0.5 ? std::log(x) : std::log1p(-y);
    double log_y = y < 0.5 ? std::log(y) : std::log1p(-x);
    double front = std::exp(a * log_x + b * log_y - log_beta(a, b));

    if (x < (a + 1.0) / (a + b + 2.0)) {
        return front * beta_fraction(a, b, x) / a;
    }
    return 1.0 - front * beta_fraction(b, a, y) / b;
}

double digamma(double x) {
    // Move x up with digamma(x) = digamma(x + 1) - 1/x, then use the asymptotic series
    double result = 0.0;
    while (x < 10.0) {
        result -= 1.0 / x;
        x += 1.0;
    }
    double r = 1.0 / (x * x);
    double series = r * (1.0 / 12 - r * (1.0 / 120 - r * (1.0 / 252 - r * (1.0 / 240
                  - r * (1.0 / 132 - r * (691.0 / 32760 - r / 12))))));
    return result + std::log(x) - 0.5 / x - series;
}

double trigamma(double x) {
    // Move x up with trigamma(x) = trigamma(x + 1) + 1/x^2, then use the asymptotic series
    double result = 0.0;
    while (x < 10.0) {
        result += 1.0 / (x * x);
        x += 1.0;
    }
    double r = 1.0 / (x * x);
    double series = r * (1.0 / 6 - r * (1.0 / 30 - r * (1.0 / 42 - r * (1.0 / 30
                  - r * (5.0 / 66 - r * (691.0 / 2730 - r * 7.0 / 6))))));
    return result + (1.0 + 0.5 / x + series) / x;
}

} // namespace special
