#ifndef RANDOM_ENGINE_HH
#define RANDOM_ENGINE_HH
#include <random>

// Generator shared by every sample() method (one per thread).
// It starts from a random seed; call random_engine().seed(n) for reproducible samples.
std::mt19937& random_engine();

#endif
