cmake_minimum_required(VERSION 3.20)

project(statistic_distributions)

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)

option(BUILD_PYTHON "Build the Python module instead of the tests (set by pip install .)" OFF)

file(GLOB SOURCES "src/*.cpp")
add_library(statistic_distributions ${SOURCES})

target_include_directories(statistic_distributions PUBLIC ${CMAKE_CURRENT_SOURCE_DIR}/include)

if(BUILD_PYTHON)
    find_package(Python REQUIRED COMPONENTS Interpreter Development.Module)
    find_package(pybind11 CONFIG REQUIRED)

    # The library ends up inside a shared object
    set_target_properties(statistic_distributions PROPERTIES POSITION_INDEPENDENT_CODE ON)

    pybind11_add_module(python_module python/wrapper.cpp)
    set_target_properties(python_module PROPERTIES OUTPUT_NAME statistic_distributions)
    target_link_libraries(python_module PRIVATE statistic_distributions)
    install(TARGETS python_module LIBRARY DESTINATION .)
else()
    enable_testing()
    add_executable(test_distributions test/test_distributions.cpp)
    target_link_libraries(test_distributions PRIVATE statistic_distributions)
    add_test(NAME test_distributions COMMAND test_distributions)
endif()
