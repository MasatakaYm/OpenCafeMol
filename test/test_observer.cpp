// Format of the output files

#include "src/Observer.hpp"

#include <OpenMM.h>
#include <gtest/gtest.h>

#include <cstdio>
#include <fstream>
#include <optional>
#include <sstream>
#include <string>
#include <vector>

TEST(PDBObserver, Frames)
{
    OpenMM::System system;
    for(int i=0; i<3; ++i) { system.addParticle(1.0); }
    OpenMM::VerletIntegrator integrator(0.001);
    OpenMM::Context context(system, integrator, OpenMM::Platform::getPlatformByName("Reference"));

    const std::string prefix = testing::TempDir() + "opencm_test_observer";
    PDBObserver observer(prefix, 2, {"ALA", std::nullopt, "S"}, false);

    // negative, rounded, and wider than the column
    context.setPositions({{0.0, 1.23456, -0.00001}, {-12.34567, 100.0, 1234.5678}, {0.00625, 0.01875, 9.99996}});
    observer.output(0, context);
    context.setPositions({{1.0, 2.0, 3.0}, {4.0, 5.0, 6.0}, {7.0, 8.0, 9.0}});
    observer.output(1000, context);

    std::ifstream file(prefix + ".pdb");
    std::ostringstream result;
    result << file.rdbuf();
    std::remove((prefix + ".pdb").c_str());

    EXPECT_EQ(result.str(),
        "MODEL     0\n"
        "ATOM      1   CA ALA     1       0.000  12.346  -0.000  1.00  0.00\n"
        "ATOM      2   CA UNK     1    -123.4571000.00012345.678  1.00  0.00\n"
        "ATOM      3   CA   S     1       0.062   0.188 100.000  1.00  0.00\n"
        "ENDMDL\n"
        "MODEL     1000\n"
        "ATOM      1   CA ALA     1      10.000  20.000  30.000  1.00  0.00\n"
        "ATOM      2   CA UNK     1      40.000  50.000  60.000  1.00  0.00\n"
        "ATOM      3   CA   S     1      70.000  80.000  90.000  1.00  0.00\n"
        "ENDMDL\n");
}
