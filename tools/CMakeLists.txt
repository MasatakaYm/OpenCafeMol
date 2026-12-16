# Tools to measure the speed and the numerical accuracy.
#
# They are built without -Ofast, because it lets the compiler assume that NaN
# does not exist and would break the checks for it.

add_library(opencm_evaluation STATIC ModelEvaluation.cpp)
target_compile_options(opencm_evaluation PRIVATE -Wall -O2)
target_link_libraries(opencm_evaluation PUBLIC
    opencm
    OpenMM::OpenMM
    toml11::toml11
    fmt
    )

add_custom_target(opencm_revision
    COMMAND ${CMAKE_COMMAND}
        -DSOURCE_DIR=${PROJECT_SOURCE_DIR}
        -DOUTPUT=${CMAKE_CURRENT_BINARY_DIR}/Revision.hpp
        -P ${PROJECT_SOURCE_DIR}/cmake_modules/WriteRevision.cmake
    BYPRODUCTS ${CMAKE_CURRENT_BINARY_DIR}/Revision.hpp
    )

add_executable(opencm_perf opencm_perf.cpp)
add_dependencies(opencm_perf opencm_revision)
target_include_directories(opencm_perf PRIVATE ${CMAKE_CURRENT_BINARY_DIR})
target_compile_definitions(opencm_perf PRIVATE OPENMM_PLUGIN_DIR=${OPENMM_PLUGIN_DIR})
target_compile_options(opencm_perf PRIVATE -Wall -O2)
target_link_libraries(opencm_perf PRIVATE opencm_evaluation)
