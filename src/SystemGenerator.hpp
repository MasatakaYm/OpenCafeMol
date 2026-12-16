#ifndef OPEN_AICG2_PLUS_SYSTEM_HPP
#define OPEN_AICG2_PLUS_SYSTEM_HPP

#include "EnergyTerm.hpp"
#include "NonbondedMethod.hpp"
#include "forcefield/ForceFieldGeneratorBase.hpp"
#include "forcefield/BarostatGeneratorBase.hpp"

#include <OpenMM.h>

#include <array>
#include <map>
#include <memory>
#include <optional>
#include <string>
#include <vector>

class SystemGenerator
{
  public:

    SystemGenerator(std::vector<double> mass_vec)
        : mass_vec_(std::move(mass_vec)),
          edge_lengthes_opt_(std::nullopt),
          barostat_gen_opt_(std::nullopt)
    {}

    void add_ff_generator(std::unique_ptr<ForceFieldGeneratorBase>&& ff_gen_ptr);

    void set_barostat(std::unique_ptr<BarostatGeneratorBase>&& baro_gen)
    {
        barostat_gen_opt_ = std::move(baro_gen);
    }

    void set_pbc(const double xlength, const double ylength, const double zlength)
    {
        edge_lengthes_opt_ = {xlength, ylength, zlength}; // unit of edge length is Nm
    }

    void set_nonbonded_method(const NonbondedMethod method)
    {
        nonbonded_method_ = method;
    }

    // platform_name is the name of the platform that will run the system, as "CUDA". How
    // nonbonded forces are calculated depends on it, but the results do not.
    std::unique_ptr<OpenMM::System> generate(const std::string& platform_name) const;

    // name of the term -> how to calculate it
    const std::map<std::string, EnergyTerm>& energy_terms() const noexcept
    {
        return energy_terms_;
    }

  private:
    std::vector<double>                                   mass_vec_;
    std::vector<std::unique_ptr<ForceFieldGeneratorBase>> ff_gen_ptrs_;

    // for periodic boundary condition
    std::optional<std::array<double, 3>>                  edge_lengthes_opt_;

    // for barostat
    std::optional<std::unique_ptr<BarostatGeneratorBase>> barostat_gen_opt_;

    NonbondedMethod                                       nonbonded_method_ = NonbondedMethod::Auto;

    // for EnergyObserver
    std::map<std::string, EnergyTerm>                     energy_terms_;
    std::size_t                                           num_groups_ = 0;
};

#endif // OPEN_AICG2_PLUS_SYSTEM_HPP
