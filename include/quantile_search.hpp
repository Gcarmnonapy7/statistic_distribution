#ifndef QUANTILE_SEARCH_HH
#define QUANTILE_SEARCH_HH
#include <functional>

// Searches used by the quantile() methods that have no closed formula.
// "reached" must be false below some point and true from that point on.
namespace quantile_search {

    // Throws std::invalid_argument unless p is between 0 and 1
    void check_probability(double p);

    // Smallest x > 0 where reached(x) is true. start is any positive first guess
    double positive(const std::function<bool(double)>& reached, double start);

    // Smallest integer x >= lowest where reached(x) is true.
    // Throws std::overflow_error if it does not fit in an int
    int integer(const std::function<bool(int)>& reached, int lowest);
}

#endif
