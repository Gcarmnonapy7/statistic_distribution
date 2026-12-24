cmake_minimum_required(VERSION 3.20)

project(statistic_distributions)

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)

file(GLOB SOURCES "src/*.cpp")
add_library(statistic_distributions ${SOURCES})

target_include_directories(statistic_distributions PUBLIC ${CMAKE_CURRENT_SOURCE_DIR}/include)

enable_testing()
add_executable(test_distributions test/test_distributions.cpp)
target_link_libraries(test_distributions PRIVATE statistic_distributions)
add_test(NAME test_distributions COMMAND test_distributions)
