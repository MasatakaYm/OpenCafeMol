#include "NonbondedMethod.hpp"
#include "util/Logger.hpp"

#include <fmt/core.h>

#include <algorithm>
#include <cstdio>
#include <map>
#include <optional>
#include <set>
#include <stdexcept>
#include <utility>

// OpenMM calculates a CustomNonbondedForce in one of two ways.
//
// - A force with interaction groups has its own kernel, which checks all pairs of
//   the groups in each step.
// - All forces without interaction groups share one kernel, which uses a neighbor
//   list. They must have the same exclusions.
//
// To make forces share the kernel, an interaction group is replaced by a factor in
// the energy function, and the exclusions by those of all forces. The pairs that
// the original force does not exclude are calculated by a CustomBondForce.

namespace
{

using OpenMM::CustomNonbondedForce;
using pair_set_type = std::set<std::pair<int, int>>;

// Particles that are in the same sets of the interaction groups form a class.
struct ParticleClasses
{
    std::vector<int>    class_of; // by the index of a particle
    int                 size;     // number of classes
    std::vector<double> weight;   // by i + size * j. How many times a particle of
                                  // class i interacts with one of class j

    double weight_of(const int particle1, const int particle2) const
    {
        return weight[class_of[particle1] + size * class_of[particle2]];
    }
};

ParticleClasses classify_particles(const CustomNonbondedForce& force)
{
    const int num_groups = force.getNumInteractionGroups();
    if(num_groups == 0) // all pairs interact
    {
        return ParticleClasses{std::vector<int>(force.getNumParticles(), 0), 1, {1.0}};
    }

    // membership[2*g] is true if the particle is in the first set of group g, and
    // membership[2*g+1] is true if it is in the second set.
    using membership_type = std::vector<bool>;
    std::vector<membership_type> memberships(
            force.getNumParticles(), membership_type(2 * num_groups, false));
    for(int group=0; group<num_groups; ++group)
    {
        std::set<int> set1, set2;
        force.getInteractionGroupParameters(group, set1, set2);
        for(const int i : set1) { memberships.at(i).at(2*group  ) = true; }
        for(const int i : set2) { memberships.at(i).at(2*group+1) = true; }
    }

    ParticleClasses classes;
    std::map<membership_type, int> ids;
    for(const auto& membership : memberships)
    {
        const int next_id = ids.size();
        classes.class_of.push_back(ids.emplace(membership, next_id).first->second);
    }
    classes.size = ids.size();
    classes.weight.resize(ids.size() * ids.size(), 0.0);
    for(const auto& [member1, id1] : ids)
    {
        for(const auto& [member2, id2] : ids)
        {
            for(int group=0; group<num_groups; ++group)
            {
                // A group calculates a pair once, even if both of the particles are
                // in both of the sets.
                if((member1[2*group] && member2[2*group+1]) ||
                   (member2[2*group] && member1[2*group+1]))
                {
                    classes.weight[id1 + classes.size * id2] += 1.0;
                }
            }
        }
    }
    return classes;
}

pair_set_type get_exclusions(const CustomNonbondedForce& force)
{
    pair_set_type exclusions;
    for(int i=0; i<force.getNumExclusions(); ++i)
    {
        int particle1, particle2;
        force.getExclusionParticles(i, particle1, particle2);
        exclusions.emplace(std::min(particle1, particle2), std::max(particle1, particle2));
    }
    return exclusions;
}

// An energy function consists of the energy and definitions of variables.
struct EnergyFunction
{
    explicit EnergyFunction(const std::string& formula)
        : energy(formula.substr(0, formula.find(';'))),
          definitions(formula.substr(energy.size()))
    {}

    std::string str() const { return energy + definitions; }

    std::string energy;
    std::string definitions; // starts with ; if not empty
};

// The forces that share a kernel must have the same boundary condition, and those
// in the same force group must have the same cutoff.
bool can_share_kernel(const std::vector<CustomNonbondedForce*>& forces)
{
    std::map<int, double> cutoffs; // by the force group
    for(const auto* force : forces)
    {
        if(force->getNonbondedMethod() != forces.front()->getNonbondedMethod()) { return false; }
        if(force->getNonbondedMethod() == CustomNonbondedForce::NoCutoff)       { return false; }

        const double cutoff = force->getCutoffDistance();
        if(cutoffs.emplace(force->getForceGroup(), cutoff).first->second != cutoff) { return false; }

        // No force field uses them. The functions below do not copy them.
        if(force->getNumTabulatedFunctions() != 0 || force->getUseLongRangeCorrection()) { return false; }
    }
    return true;
}

// the same interaction without interaction groups. The pairs in `exclusions` are
// excluded, instead of those that the force excludes.
std::unique_ptr<CustomNonbondedForce> remove_interaction_groups(
    const CustomNonbondedForce& force, const ParticleClasses& classes,
    const pair_set_type& exclusions)
{
    EnergyFunction func(force.getEnergyFunction());
    const bool uses_weight = std::any_of(classes.weight.begin(), classes.weight.end(),
            [](const double weight) { return weight != 1.0; });
    if(uses_weight)
    {
        // Particles that do not interact have NaN as parameters, so multiplying by
        // zero is not enough.
        func.energy      = "select(pair_weight, pair_weight*(" + func.energy + "), 0)";
        func.definitions = "; pair_weight = weight_table(particle_class1, particle_class2)"
                         + func.definitions;
    }

    auto retval = std::make_unique<CustomNonbondedForce>(func.str());
    retval->setForceGroup(force.getForceGroup());
    for(int i=0; i<force.getNumGlobalParameters(); ++i)
    {
        retval->addGlobalParameter(force.getGlobalParameterName(i),
                                   force.getGlobalParameterDefaultValue(i));
    }
    for(int i=0; i<force.getNumPerParticleParameters(); ++i)
    {
        retval->addPerParticleParameter(force.getPerParticleParameterName(i));
    }
    if(uses_weight)
    {
        retval->addPerParticleParameter("particle_class");
        retval->addTabulatedFunction("weight_table",
                new OpenMM::Discrete2DFunction(classes.size, classes.size, classes.weight));
    }
    for(int i=0; i<force.getNumParticles(); ++i)
    {
        std::vector<double> params;
        force.getParticleParameters(i, params);
        if(uses_weight) { params.push_back(classes.class_of[i]); }
        retval->addParticle(params);
    }

    retval->setNonbondedMethod     (force.getNonbondedMethod());
    retval->setCutoffDistance      (force.getCutoffDistance());
    retval->setUseSwitchingFunction(force.getUseSwitchingFunction());
    retval->setSwitchingDistance   (force.getSwitchingDistance());
    for(const auto& [particle1, particle2] : exclusions)
    {
        retval->addExclusion(particle1, particle2);
    }
    return retval;
}

// interaction of the pairs in `exclusions` that the force does not exclude
std::unique_ptr<OpenMM::CustomBondForce> calculate_excluded_pairs(
    const CustomNonbondedForce& force, const ParticleClasses& classes,
    const pair_set_type& exclusions)
{
    // A CustomBondForce has neither a cutoff nor a switching function.
    EnergyFunction func(force.getEnergyFunction());
    const double cutoff = force.getCutoffDistance();
    if(force.getUseSwitchingFunction())
    {
        const double start = force.getSwitchingDistance();
        func.energy      = "(1 - switch_x^3*(10 - 15*switch_x + 6*switch_x^2))*(" + func.energy + ")";
        func.definitions = fmt::format("; switch_x = max(0, (r - {:.17g})/{:.17g})",
                                       start, cutoff - start) + func.definitions;
    }
    func.energy = fmt::format("select(step({:.17g} - r), {}, 0)", cutoff, func.energy);

    auto retval = std::make_unique<OpenMM::CustomBondForce>(func.str());
    retval->setForceGroup(force.getForceGroup());
    retval->setUsesPeriodicBoundaryConditions(force.usesPeriodicBoundaryConditions());
    for(int i=0; i<force.getNumGlobalParameters(); ++i)
    {
        retval->addGlobalParameter(force.getGlobalParameterName(i),
                                   force.getGlobalParameterDefaultValue(i));
    }
    for(const char* suffix : {"1", "2"})
    {
        for(int i=0; i<force.getNumPerParticleParameters(); ++i)
        {
            retval->addPerBondParameter(force.getPerParticleParameterName(i) + suffix);
        }
    }

    const pair_set_type original = get_exclusions(force);
    for(const auto& pair : exclusions)
    {
        if(original.count(pair) != 0) { continue; }

        const auto [particle1, particle2] = pair;
        std::vector<double> params, params2;
        force.getParticleParameters(particle1, params);
        force.getParticleParameters(particle2, params2);
        params.insert(params.end(), params2.begin(), params2.end());
        for(int n=0; n<classes.weight_of(particle1, particle2); ++n)
        {
            retval->addBond(particle1, particle2, params);
        }
    }
    return retval;
}

// Calculate the force by its own kernel.
void separate_kernel(CustomNonbondedForce& force)
{
    if(force.getNumInteractionGroups() != 0) { return; }

    // In a periodic system, OpenMM moves molecules back into the box only if there is
    // a force without interaction groups. Coordinates would lose precision otherwise.
    if(force.usesPeriodicBoundaryConditions()) { return; }

    std::set<int> all;
    for(int i=0; i<force.getNumParticles(); ++i) { all.insert(all.end(), i); }
    force.addInteractionGroup(all, all);
}

// Calculate the forces in `nonbonded`, which `forces` has, by the shared kernel.
void share_kernel(const std::vector<CustomNonbondedForce*>& nonbonded,
                  std::vector<std::unique_ptr<OpenMM::Force>>& forces)
{
    pair_set_type exclusions;
    for(const auto* force : nonbonded) { exclusions.merge(get_exclusions(*force)); }

    for(const auto* original : nonbonded)
    {
        const ParticleClasses classes = classify_particles(*original);
        auto shared   = remove_interaction_groups(*original, classes, exclusions);
        auto excluded = calculate_excluded_pairs (*original, classes, exclusions);

        *std::find_if(forces.begin(), forces.end(), [&](const auto& force) {
            return force.get() == original; }) = std::move(shared);
        if(excluded->getNumBonds() != 0) { forces.push_back(std::move(excluded)); }
    }
}

// number of pairs to check if the force has its own kernel
double count_pairs(const CustomNonbondedForce& force)
{
    const double num_particles = force.getNumParticles();
    if(force.getNumInteractionGroups() == 0)
    {
        return 0.5 * num_particles * (num_particles - 1.0);
    }
    double num_pairs = 0.0;
    for(int group=0; group<force.getNumInteractionGroups(); ++group)
    {
        std::set<int> set1, set2;
        force.getInteractionGroupParameters(group, set1, set2);
        const double num_common = std::count_if(set1.begin(), set1.end(),
                [&](const int i) { return set2.count(i) != 0; });
        num_pairs += static_cast<double>(set1.size()) * static_cast<double>(set2.size())
                   - 0.5 * num_common * (num_common + 1.0);
    }
    return num_pairs;
}

// OpenMM 8.1 and later check all pairs in the shared kernel if the system is small.
bool is_too_small_for_list(const int num_particles)
{
    int major = 0, minor = 0;
    std::sscanf(OpenMM::Platform::getOpenMMVersion().c_str(), "%d.%d", &major, &minor);
    return num_particles <= 2000 && (major > 8 || (major == 8 && minor >= 1));
}

// Choose the method that is expected to be the fastest, or return nullopt to keep
// the forces as they are. The limits are for an RTX 5090, see benchmark/RESULTS.md.
std::optional<NonbondedMethod> choose_method(
    const std::vector<CustomNonbondedForce*>& forces, const std::string& platform_name)
{
    constexpr double min_pairs_for_list = 80.0e6;
    constexpr double min_pairs_to_share = 10.0e6;

    // On CPUs, a neighbor list is faster even for small systems. This platform does not
    // accept forces of different exclusions, either.
    if(platform_name == "CPU") { return NonbondedMethod::NeighborList; }

    if(is_too_small_for_list(forces.front()->getNumParticles()))
    {
        return NonbondedMethod::NeighborList; // only to share the kernel
    }

    double num_pairs           = 0.0;
    double num_pairs_in_groups = 0.0; // of the forces that have interaction groups
    for(const auto* force : forces)
    {
        const double num = count_pairs(*force);
        num_pairs += num;
        if(force->getNumInteractionGroups() != 0) { num_pairs_in_groups += num; }
    }
    if(num_pairs < min_pairs_for_list) { return NonbondedMethod::Direct; }

    // The other forces use a neighbor list. Adding a few pairs to it is slower.
    if(num_pairs_in_groups < min_pairs_to_share) { return std::nullopt; }

    return NonbondedMethod::NeighborList;
}

} // namespace

NonbondedMethod nonbonded_method_from_name(const std::string& name)
{
    if(name == "auto")         { return NonbondedMethod::Auto; }
    if(name == "direct")       { return NonbondedMethod::Direct; }
    if(name == "neighborlist") { return NonbondedMethod::NeighborList; }

    throw std::runtime_error("[error] unknown method \"" + name + "\" for nonbonded forces."
            " \"auto\", \"direct\" or \"neighborlist\" is expected.");
}

void rewrite_nonbonded_forces(std::vector<std::unique_ptr<OpenMM::Force>>& forces,
                              NonbondedMethod method, const std::string& platform_name)
{
    // Keep a force by which no particles interact. Its cutoff can be zero, and that
    // is an error in the shared kernel.
    std::vector<CustomNonbondedForce*> nonbonded;
    for(const auto& force : forces)
    {
        auto* ptr = dynamic_cast<CustomNonbondedForce*>(force.get());
        if(ptr != nullptr && count_pairs(*ptr) != 0.0) { nonbonded.push_back(ptr); }
    }
    if(nonbonded.empty()) { return; }

    if(method == NonbondedMethod::Auto)
    {
        const std::optional<NonbondedMethod> chosen = choose_method(nonbonded, platform_name);
        log_info("    nonbonded method              : {}",
                 ! chosen                             ? "neighborlist, except for forces of few pairs" :
                 *chosen == NonbondedMethod::Direct   ? "direct" : "neighborlist");
        if( ! chosen) { return; }
        method = *chosen;
    }

    if(method == NonbondedMethod::Direct)
    {
        for(auto* force : nonbonded) { separate_kernel(*force); }
    }
    else if(can_share_kernel(nonbonded))
    {
        share_kernel(nonbonded, forces);
    }
    else
    {
        log_warn("nonbonded forces of the same energy term have different cutoffs, so they"
                 " cannot share a neighbor list.");
    }
}
