#ifndef OPEN_AICG2_PLUS_NONBONDED_METHOD_HPP
#define OPEN_AICG2_PLUS_NONBONDED_METHOD_HPP

#include <OpenMM.h>

#include <memory>
#include <vector>

// How to find the pairs of particles that interact by CustomNonbondedForces. It
// changes the speed, but not energies and forces.
enum class NonbondedMethod
{
    Direct,       // check the distances of all pairs in each step
    NeighborList  // keep a list of the pairs that are close to each other. OpenMM
                  // makes the list only if there are more than 2000 particles
};

// Rewrite the CustomNonbondedForces in `forces` such that OpenMM uses the method.
// They keep their force groups. Forces can be added to the same groups.
void rewrite_nonbonded_forces(std::vector<std::unique_ptr<OpenMM::Force>>& forces,
                              const NonbondedMethod method);

#endif // OPEN_AICG2_PLUS_NONBONDED_METHOD_HPP
