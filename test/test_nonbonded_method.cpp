// The way to calculate CustomNonbondedForces must not change energies and forces.

#include "src/NonbondedMethod.hpp"

#include <OpenMM.h>
#include <gtest/gtest.h>

#include <algorithm>
#include <cmath>
#include <limits>
#include <memory>
#include <random>
#include <set>
#include <stdexcept>
#include <string>
#include <tuple>
#include <vector>

namespace
{

using OpenMM::CustomNonbondedForce;
using force_list = std::vector<std::unique_ptr<OpenMM::Force>>;

constexpr int    num_particles = 60;
constexpr double box_length    = 4.0; // [nm]
constexpr double nan           = std::numeric_limits<double>::quiet_NaN();

std::vector<OpenMM::Vec3> random_positions()
{
    std::mt19937 rng(1);
    const auto uniform = [&]() { return box_length * (rng() / 4294967296.0); };

    std::vector<OpenMM::Vec3> positions;
    while(positions.size() < num_particles)
    {
        const OpenMM::Vec3 candidate(uniform(), uniform(), uniform());
        const bool overlaps = std::any_of(positions.begin(), positions.end(),
            [&](const OpenMM::Vec3& pos) {
                const OpenMM::Vec3 d = pos - candidate;
                return d.dot(d) < 0.3 * 0.3;
            });
        if( ! overlaps) { positions.push_back(candidate); }
    }
    return positions;
}

std::set<int> range(const int first, const int last)
{
    std::set<int> retval;
    for(int i=first; i<last; ++i) { retval.insert(i); }
    return retval;
}

// a force whose strength depends on both of the particles. Particles that are
// not in `participants` have invalid parameters, as in the force field generators
std::unique_ptr<CustomNonbondedForce> make_force(
    const std::string& id, const int group, const double cutoff, const bool use_periodic,
    const std::set<int>& participants)
{
    auto force = std::make_unique<CustomNonbondedForce>(
            id + "_scale * strength * exp(-r/" + id + "_length) / r;"
            "strength = " + id + "_a1 * " + id + "_a2 + " + id + "_b1 + " + id + "_b2");
    force->addGlobalParameter(id + "_scale", 10.0 + group);
    force->addGlobalParameter(id + "_length", 0.5);
    force->addPerParticleParameter(id + "_a");
    force->addPerParticleParameter(id + "_b");

    for(int i=0; i<num_particles; ++i)
    {
        if(participants.count(i) != 0) { force->addParticle({std::sin(i + group), 0.1 * (i % 5)}); }
        else                           { force->addParticle({nan, nan}); }
    }
    force->setNonbondedMethod(use_periodic ? CustomNonbondedForce::CutoffPeriodic
                                           : CustomNonbondedForce::CutoffNonPeriodic);
    force->setCutoffDistance(cutoff);
    force->setForceGroup(group);
    return force;
}

// All kinds of interaction groups and exclusions
force_list make_forces(const bool use_periodic)
{
    force_list forces;

    // all particles
    auto force = make_force("A", 0, 1.5, use_periodic, range(0, num_particles));
    for(int i=0; i+1<num_particles; ++i) { force->addExclusion(i, i+1); }
    forces.push_back(std::move(force));

    // a part of the particles. Two forces in the same group
    force = make_force("B", 1, 1.0, use_periodic, range(10, 40));
    force->addInteractionGroup(range(10, 40), range(10, 40));
    for(int i=10; i+2<40; ++i) { force->addExclusion(i+2, i); }
    forces.push_back(std::move(force));

    force = make_force("C", 1, 1.0, use_periodic, range(5, 50));
    force->addInteractionGroup(range(5, 20), range(30, 50));
    forces.push_back(std::move(force));

    // sets that overlap, so some pairs are calculated twice
    force = make_force("D", 2, 1.8, use_periodic, range(0, 55));
    force->addInteractionGroup(range( 0, 30), range(20, 55));
    force->addInteractionGroup(range(25, 40), range(10, 50));
    force->addExclusion(27, 28);
    force->addExclusion(29, 3);
    forces.push_back(std::move(force));

    // switching function
    force = make_force("E", 3, 1.2, use_periodic, range(0, num_particles));
    force->setUseSwitchingFunction(true);
    force->setSwitchingDistance(0.4);
    forces.push_back(std::move(force));

    // others are not changed
    auto bond = std::make_unique<OpenMM::HarmonicBondForce>();
    bond->addBond(0, 1, 0.3, 100.0);
    bond->setForceGroup(4);
    bond->setUsesPeriodicBoundaryConditions(use_periodic);
    forces.push_back(std::move(bond));

    return forces;
}

struct Result
{
    std::vector<double>       energies; // of the force groups
    std::vector<OpenMM::Vec3> forces;
};

Result evaluate(force_list forces, const std::vector<OpenMM::Vec3>& positions)
{
    OpenMM::System system;
    for(int i=0; i<num_particles; ++i) { system.addParticle(1.0); }
    system.setDefaultPeriodicBoxVectors(OpenMM::Vec3(box_length, 0, 0),
        OpenMM::Vec3(0, box_length, 0), OpenMM::Vec3(0, 0, box_length));
    for(auto& force : forces) { system.addForce(force.release()); }

    OpenMM::VerletIntegrator integrator(0.001);
    OpenMM::Context context(system, integrator, OpenMM::Platform::getPlatformByName("Reference"));
    context.setPositions(positions);

    Result result;
    for(int group=0; group<5; ++group)
    {
        result.energies.push_back(context.getState(
                OpenMM::State::Energy, false, 1 << group).getPotentialEnergy());
    }
    result.forces = context.getState(OpenMM::State::Forces).getForces();
    return result;
}

int count_forces_with_groups(const force_list& forces)
{
    return std::count_if(forces.begin(), forces.end(), [](const auto& force) {
        const auto* ptr = dynamic_cast<const CustomNonbondedForce*>(force.get());
        return ptr != nullptr && ptr->getNumInteractionGroups() != 0;
    });
}

} // namespace

// ---------------------------------------------------------------------------

class NonbondedMethodTest : public testing::TestWithParam<std::tuple<bool, NonbondedMethod>> {};

TEST_P(NonbondedMethodTest, SameEnergiesAndForces)
{
    constexpr double tolerance = 1.0e-12; // relative

    const auto [use_periodic, method] = GetParam();
    const std::vector<OpenMM::Vec3> positions = random_positions();
    const Result expected = evaluate(make_forces(use_periodic), positions);
    for(const double energy : expected.energies) { EXPECT_GT(std::abs(energy), 1.0); }

    // Two of the five forces are for all particles. They do not have a group.
    force_list forces = make_forces(use_periodic);
    ASSERT_EQ(count_forces_with_groups(forces), 3);
    rewrite_nonbonded_forces(forces, method, "Reference");
    if(method == NonbondedMethod::NeighborList) { EXPECT_EQ(count_forces_with_groups(forces), 0); }
    else if(use_periodic)                       { EXPECT_EQ(count_forces_with_groups(forces), 3); }
    else                                        { EXPECT_EQ(count_forces_with_groups(forces), 5); }
    const Result result = evaluate(std::move(forces), positions);

    for(std::size_t i=0; i<expected.energies.size(); ++i)
    {
        EXPECT_NEAR(result.energies[i], expected.energies[i],
                    tolerance * std::abs(expected.energies[i])) << "force group " << i;
    }
    double max_error = 0.0, max_force = 0.0;
    for(int i=0; i<num_particles; ++i)
    {
        const OpenMM::Vec3 diff = result.forces[i] - expected.forces[i];
        max_error = std::max(max_error, std::sqrt(diff.dot(diff)));
        max_force = std::max(max_force, std::sqrt(expected.forces[i].dot(expected.forces[i])));
    }
    EXPECT_LE(max_error, tolerance * max_force);
}

INSTANTIATE_TEST_SUITE_P(Methods, NonbondedMethodTest, testing::Combine(
        testing::Bool(), testing::Values(NonbondedMethod::Direct, NonbondedMethod::NeighborList)),
    [](const auto& info) {
        return std::string(std::get<0>(info.param) ? "periodic" : "unlimited") +
               (std::get<1>(info.param) == NonbondedMethod::Direct ? "_direct" : "_neighborlist");
    });

TEST(NonbondedMethod, DifferentCutoffsInOneForceGroup)
{
    // OpenMM does not support this without interaction groups.
    force_list forces;
    forces.push_back(make_force("A", 0, 1.5, false, range(0, 30)));
    forces.push_back(make_force("B", 0, 1.0, false, range(0, 30)));
    for(auto& force : forces)
    {
        dynamic_cast<CustomNonbondedForce&>(*force).addInteractionGroup(range(0, 30), range(0, 30));
    }
    rewrite_nonbonded_forces(forces, NonbondedMethod::NeighborList, "Reference");
    EXPECT_EQ(count_forces_with_groups(forces), 2);
    EXPECT_NO_THROW(evaluate(std::move(forces), random_positions()));
}

TEST(NonbondedMethod, ForceWithoutPairs)
{
    // It cannot share a kernel because of its cutoff.
    for(const auto method : {NonbondedMethod::Direct, NonbondedMethod::NeighborList})
    {
        force_list forces;
        forces.push_back(make_force("A", 0, 1.0e-300, false, {}));
        dynamic_cast<CustomNonbondedForce&>(*forces.front()).addInteractionGroup({}, {});
        const OpenMM::Force* original = forces.front().get();

        rewrite_nonbonded_forces(forces, method, "Reference");
        ASSERT_EQ(forces.size(), 1u);
        EXPECT_EQ(forces.front().get(), original);
    }
}

TEST(NonbondedMethod, FromName)
{
    EXPECT_EQ(nonbonded_method_from_name("auto"),         NonbondedMethod::Auto);
    EXPECT_EQ(nonbonded_method_from_name("direct"),       NonbondedMethod::Direct);
    EXPECT_EQ(nonbonded_method_from_name("neighborlist"), NonbondedMethod::NeighborList);
    EXPECT_THROW(nonbonded_method_from_name("cell"), std::runtime_error);
}

// ---------------------------------------------------------------------------

namespace
{

// Choose the method for a force of all particles and one of `num_charged` particles.
// Return the number of forces that have interaction groups after that.
int choose_method(const int num_total, const int num_charged, const bool use_periodic,
                  const std::string& platform_name = "CUDA")
{
    force_list forces;
    for(const int num : {num_total, num_charged})
    {
        auto force = std::make_unique<CustomNonbondedForce>("q1*q2/r");
        force->addPerParticleParameter("q");
        for(int i=0; i<num_total; ++i) { force->addParticle({i < num ? 1.0 : nan}); }
        if(num != num_total) { force->addInteractionGroup(range(0, num), range(0, num)); }
        force->setNonbondedMethod(use_periodic ? CustomNonbondedForce::CutoffPeriodic
                                               : CustomNonbondedForce::CutoffNonPeriodic);
        forces.push_back(std::move(force));
    }
    rewrite_nonbonded_forces(forces, NonbondedMethod::Auto, platform_name);
    EXPECT_EQ(forces.size(), 2u);
    return count_forces_with_groups(forces);
}

} // namespace

TEST(NonbondedMethod, ChooseAutomatically)
{
    // OpenMM before 8.1 makes a neighbor list even for a small system.
    const std::string version = OpenMM::Platform::getOpenMMVersion();
    const bool is_old = version.front() == '7' || version.rfind("8.0", 0) == 0;

    for(const bool use_periodic : {false, true})
    {
        // small: one kernel for both
        EXPECT_EQ(choose_method(2000, 500, use_periodic), ! is_old ? 0 : use_periodic ? 1 : 2);

        // large: neighbor list, but not for a force of few pairs
        EXPECT_EQ(choose_method(15000, 5000, use_periodic), 0);
        EXPECT_EQ(choose_method(15000, 1000, use_periodic), 1);
    }
    // middle: no neighbor list. The box needs one to keep molecules in it
    EXPECT_EQ(choose_method(5000, 3000, false), 2);
    EXPECT_EQ(choose_method(5000, 3000, true),  1);

    // CPUs: always a neighbor list
    EXPECT_EQ(choose_method( 1000,  500, false, "CPU"), 0);
    EXPECT_EQ(choose_method( 5000, 3000, false, "CPU"), 0);
    EXPECT_EQ(choose_method(15000, 1000, true,  "CPU"), 0);
}
