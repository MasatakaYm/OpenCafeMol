#include "ExcludedVolumeForceFieldGenerator.hpp"
#include "InteractionGroup.hpp"
#include "ForceFieldIDGenerator.hpp"

#include <iostream>
#include <limits>

// The size of the vector representing the per-particle parameters
// (in this case, radii) must match the system size. This must be guaranteed
// inside the read function.
ExcludedVolumeForceFieldGenerator::ExcludedVolumeForceFieldGenerator(
    const double eps, const double cutoff,
    const std::vector<std::optional<double>>& radii,
    const index_pairs_type& ignore_list, const bool use_periodic,
    const std::vector<std::pair<std::string, std::string>> ignore_group_pairs,
    const std::vector<std::optional<std::string>> group_vec)
    : eps_(eps), cutoff_(cutoff), radii_(radii), ignore_list_(ignore_list),
      use_periodic_(use_periodic), ffgen_id_(fmt::format("EXV{}", ffid.gen()))
{
    interaction_groups_ = extract_interaction_group(radii_, ignore_group_pairs, group_vec);
}

std::unique_ptr<OpenMM::Force> ExcludedVolumeForceFieldGenerator::generate() const
{
    double max_radius        = std::numeric_limits<double>::min();
    double second_max_radius = std::numeric_limits<double>::min();
    for(const auto& radius : radii_)
    {
        if( ! radius) { continue; }

        const double radius_val = radius.value();
        if(max_radius < radius_val)
        {
            second_max_radius = max_radius;
            max_radius        = radius_val;
        }
        else if(second_max_radius < radius_val)
        {
            second_max_radius = radius_val;
        }
    }
    const double cutoff_distance   = (max_radius + second_max_radius)*cutoff_;
    // The distance is almost zero if no particle has a radius.
    const double cutoff_correction =
        cutoff_distance > 1.0e-10 ? std::pow(1.0 / cutoff_distance, 12) : 0.0;
    std::cerr << "    ExcludedVolume                : cutoff disntace is "
              << cutoff_distance << " nm" << std::endl;

    // Constants are faster on a GPU than global parameters.
    const std::string potential_formula = fmt::format(
        "{epsilon:.17g} * (sigma_sum)^12 * ((1/r)^12 - {cutoff_correction:.17g});"
        "sigma_sum = {id}_sigma1 + {id}_sigma2",
        fmt::arg("id", ffgen_id_), fmt::arg("epsilon", eps_),
        fmt::arg("cutoff_correction", cutoff_correction));

    auto exv_ff = std::make_unique<OpenMM::CustomNonbondedForce>(potential_formula);

    exv_ff->addPerParticleParameter(fmt::format("{}_sigma", ffgen_id_));
    for(const auto& radius : radii_)
    {
        exv_ff->addParticle({radius.value_or(std::numeric_limits<double>::quiet_NaN())});
    }

    // if interaction_groups size is 0, no interaction group will be added,
    // so all the particle in the system will be considerd as participant
    for(const auto& group_pair : interaction_groups_)
    {
        exv_ff->addInteractionGroup(group_pair.first, group_pair.second);
    }

    // set pbc condition
    if(use_periodic_)
    {
        exv_ff->setNonbondedMethod(OpenMM::CustomNonbondedForce::CutoffPeriodic);
    }
    else
    {
        exv_ff->setNonbondedMethod(OpenMM::CustomNonbondedForce::CutoffNonPeriodic);
    }

    // set cutoff
    exv_ff->setCutoffDistance(cutoff_distance);

    // set exclusion list
    for(const auto& pair : ignore_list_)
    {
        exv_ff->addExclusion(pair.first, pair.second);
    }

    return exv_ff;
}


