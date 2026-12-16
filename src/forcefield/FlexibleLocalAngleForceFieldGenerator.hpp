#ifndef OPEN_AICG2_PLUS_FLEXIBLE_LOCAL_ANGLE_FORCE_FIELD_GENERATOR_HPP
#define OPEN_AICG2_PLUS_FLEXIBLE_LOCAL_ANGLE_FORCE_FIELD_GENERATOR_HPP

#include "ForceFieldGeneratorBase.hpp"
#include "ForceFieldIDGenerator.hpp"

#include <OpenMM.h>
#include <fmt/core.h>

#include <array>
#include <memory>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

// One force has the angles of all the amino acid types. The type of an angle is
// a key of Constant::fla_spline_table, like "ALA".
class FlexibleLocalAngleForceFieldGenerator final : public ForceFieldGeneratorBase
{
  public:
    using indices_type = std::array<std::size_t, 3>;

  public:
    FlexibleLocalAngleForceFieldGenerator(
        const std::vector<indices_type>& indices_vec, const std::vector<double>& ks,
        const std::vector<std::string>& aa_types, const bool use_periodic)
        : indices_vec_(indices_vec), ks_(ks), aa_types_(aa_types),
          use_periodic_(use_periodic), ffgen_id_(fmt::format("FLA{}", ffid.gen()))
    {
        if(!(indices_vec.size() == ks.size() && indices_vec.size() == aa_types.size()))
        {
            std::ostringstream oss;
            oss << "[error] FlexibleLocalAngleForceFieldGenerator : "
                   "parameter number of "
                   "indices_vec (" << indices_vec.size() << "), "
                   "k ("           << ks.size()          << ") and "
                   "aa_types ("    << aa_types.size()    << ") is not matched."
                   "The number of these parameters must be same.";
            throw std::runtime_error(oss.str());
        }
    }

    std::unique_ptr<OpenMM::Force> generate() const override;

    const std::vector<indices_type>& indices() const noexcept { return indices_vec_; }

    std::string name() const override { return "FlexibleLocalAngle"; }

  private:
    std::vector<indices_type> indices_vec_;
    std::vector<double>       ks_;
    std::vector<std::string>  aa_types_;
    bool                      use_periodic_;
    std::string               ffgen_id_;
};

#endif // OPEN_AICG2_PLUS_FLEXIBLE_LOCAL_ANGLE_FORCE_FIELD_GENERATOR_HPP
