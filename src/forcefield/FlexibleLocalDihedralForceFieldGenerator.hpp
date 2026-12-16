#ifndef OPEN_AICG2_PLUS_FLEXIBLE_LOCAL_DIHEDRAL_FORCE_FIELD_GENERATOR_HPP
#define OPEN_AICG2_PLUS_FLEXIBLE_LOCAL_DIHEDRAL_FORCE_FIELD_GENERATOR_HPP

#include "ForceFieldGeneratorBase.hpp"
#include "ForceFieldIDGenerator.hpp"

#include <OpenMM.h>
#include <fmt/core.h>

#include <array>
#include <memory>
#include <sstream>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

// One force has the dihedrals of all the types. The type of a dihedral is a key
// of Constant::fld_fourier_table, like {"ALA", "R3"}.
class FlexibleLocalDihedralForceFieldGenerator final : public ForceFieldGeneratorBase
{
  public:
    using indices_type = std::array<std::size_t, 4>;
    using aa_pair_type = std::pair<std::string, std::string>;

  public:
    FlexibleLocalDihedralForceFieldGenerator(
        const std::vector<indices_type>& indices_vec, const std::vector<double>& ks,
        const std::vector<aa_pair_type>& aa_pairs, const bool use_periodic)
        : indices_vec_(indices_vec), ks_(ks), aa_pairs_(aa_pairs),
          use_periodic_(use_periodic), ffgen_id_(fmt::format("FLD{}", ffid.gen()))
    {
        if(!(indices_vec.size() == ks.size() && indices_vec.size() == aa_pairs.size()))
        {
            std::ostringstream oss;
            oss << "[error] FlexibleLocalDihedralForceFieldGenerator : "
                   "parameter number of "
                   "indices_vec (" << indices_vec.size() << "), "
                   "k ("           << ks.size()          << ") and "
                   "aa_pairs ("    << aa_pairs.size()    << ") is not matched."
                   "The number of these parameters must be same.";
            throw std::runtime_error(oss.str());
        }
    }

    std::unique_ptr<OpenMM::Force> generate() const override;

    const std::vector<indices_type>& indices() const noexcept { return indices_vec_; }

    std::string name() const override { return "FlexibleLocalDihedral"; }

  private:
    std::vector<indices_type> indices_vec_;
    std::vector<double>       ks_;
    std::vector<aa_pair_type> aa_pairs_;
    bool                      use_periodic_;
    std::string               ffgen_id_;
};

#endif // OPEN_AICG2_PLUS_FLEXIBLE_LOCAL_DIHEDRAL_FORCE_FIELD_GENERATOR_HPP
