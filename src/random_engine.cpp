#include "random_engine.hpp"

std::mt19937& random_engine() {
    static thread_local std::mt19937 gen(std::random_device{}());
    return gen;
}
