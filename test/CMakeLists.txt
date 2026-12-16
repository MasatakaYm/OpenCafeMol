add_executable(test_read_toml_ff_generator test_read_toml_ff_generator.cpp)

target_link_libraries(test_read_toml_ff_generator PRIVATE
    OpenMM::OpenMM
    toml11::toml11
    fmt
    GTest::gtest_main
    opencm
    )
set_target_properties(test_read_toml_ff_generator PROPERTIES
    COMPILE_FLAGS "${OPEN_AICG2PLUS_WARNING_FLAGS} ${OPEN_AICG2PLUS_OPTIMIZATION_FLAGS}")

include(GoogleTest)
gtest_discover_tests(test_read_toml_ff_generator)

# Tests of energies, forces and output files. Built without -Ofast to keep the checks for NaN.
add_executable(test_numerics test_numerics.cpp test_nonbonded_method.cpp test_observer.cpp)
target_link_libraries(test_numerics PRIVATE opencm_evaluation GTest::gtest_main)
target_compile_definitions(test_numerics PRIVATE OPENCM_SOURCE_DIR="${PROJECT_SOURCE_DIR}")
target_compile_options(test_numerics PRIVATE -Wall -O2)

gtest_discover_tests(test_numerics)
