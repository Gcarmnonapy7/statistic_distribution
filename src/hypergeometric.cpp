#include "hypergeometric.hpp"
#include "quantile_search.hpp"
#include "random_engine.hpp"
#include "special_functions.hpp"
#include <algorithm>
#include <cmath>
#include <random>
#include <stdexcept>

Hypergeometric::Hypergeometric() : population(1), successes(0), draws(1) {}

Hypergeometric::Hypergeometric(int population, int successes, int draws)
    : population(population), successes(successes), draws(draws) {
    if (population < 1) {
        throw std::invalid_argument("population must be at least 1");
    }
    if (successes < 0 || successes > population) {
        throw std::invalid_argument("successes must be between 0 and population");
    }
    if (draws < 0 || draws > population) {
        throw std::invalid_argument("draws must be between 0 and population");
    }
}

double Hypergeometric::pmf(int x) const {
    // Neither more successes nor more failures than the population contains
    if (x < 0 || x > successes || x > draws || draws - x > population - successes) {
        return 0.0;
    }
    return std::exp(special::log_choose(successes, x)
                    + special::log_choose(population - successes, draws - x)
                    - special::log_choose(population, draws));
}

double Hypergeometric::cdf(int x) const {
    int lowest = std::max(0, draws - (population - successes));
    int highest = std::min(draws, successes);
    if (x < lowest) {
        return 0.0;
    }
    if (x >= highest) {
        return 1.0;
    }

    double sum = 0.0;
    for (int i = lowest; i <= x; ++i) {
        sum += pmf(i);
    }
    return std::min(sum, 1.0);
}

int Hypergeometric::quantile(double probability) const {
    quantile_search::check_probability(probability);
    return quantile_search::integer([&](int x) { return cdf(x) >= probability; }, std::max(0, draws - (population - successes)));
}

int Hypergeometric::sample() const {
    std::uniform_real_distribution<double> dis(0.0, 1.0);
    std::mt19937& gen = random_engine();

    // Draw one element at a time, updating what is left in the population
    int count = 0;
    for (int i = 0; i < draws; ++i) {
        if (dis(gen) * (population - i) < successes - count) {
            ++count;
        }
    }
    return count;
}

int Hypergeometric::get_population() const {
    return population;
}

int Hypergeometric::get_successes() const {
    return successes;
}

int Hypergeometric::get_draws() const {
    return draws;
}
