#ifndef OPEN_AICG2_PLUS_3SPN2_BASE_PAIR_CROSS_STACKING_FORCE_FIELD_GENERATOR_HPP
#define OPEN_AICG2_PLUS_3SPN2_BASE_PAIR_CROSS_STACKING_FORCE_FIELD_GENERATOR_HPP

#include "ForceFieldGeneratorBase.hpp"
#include "ForceFieldIDGenerator.hpp"

#include "ThreeSPN2DefaultParameters.hpp"
#include "ThreeSPN2Nucleotide.hpp"

#include <OpenMM.h>
#include <fmt/core.h>

#include <cstddef>
#include <map>
#include <memory>
#include <stdexcept>
#include <string>
#include <vector>

// Base pair and cross stacking of 3SPN2 in one force.
//
// ThreeSPN2BasePairForceFieldGenerator and ThreeSPN2CrossStackingForceFieldGenerator
// make ten forces for the kinds of bases and the two directions. OpenMM calculates
// them one by one, which takes most of the time of a step on a GPU. This force gives
// the same energies, in the same energy terms, at once.
//
// It is restricted to the usual case that base pair and cross stacking
// - are defined for the same nucleotides
// - ignore pairs in the same strand up to the same distance, at least neighbors
class ThreeSPN2BasePairCrossStackingForceFieldGenerator final : public ForceFieldGeneratorBase
{
  public:
    // nucleotides of a strand must be in a row, from 5' to 3'
    ThreeSPN2BasePairCrossStackingForceFieldGenerator(
        const ThreeSPN2BasePairPotentialParameterBase&      bp_para,
        const ThreeSPN2CrossStackingPotentialParameterBase& cs_para,
        const std::vector<ThreeSPN2Nucleotide>& nucleotides,
        const std::size_t ignore_nucleotides_within,
        const bool use_periodic)
        : nucleotides_(nucleotides),
          ignore_nucleotides_within_(ignore_nucleotides_within),
          use_periodic_(use_periodic),
          ffgen_id_  (fmt::format("TSPN2_BPCS{}", ffid.gen())),
          bp_name_   (bp_para.name      ()),
          cs_name_   (cs_para.name      ()),
          cutoff_    (bp_para.cutoff    ()),
          alpha_BP_  (bp_para.alpha_BP  ()),
          alpha_CS_  (cs_para.alpha_CS  ()),
          K_BP_      (bp_para.K_BP      ()),
          K_CS_      (cs_para.K_CS      ()),
          epsilon_BP_(bp_para.epsilon_BP()),
          r0_        (bp_para.r0        ()),
          theta0_1_  (bp_para.theta0_1  ()),
          theta0_2_  (bp_para.theta0_2  ()),
          phi0_      (bp_para.phi0      ()),
          theta3_0_  (cs_para.theta3_0  ()),
          epsilon_CS_(cs_para.epsilon_CS()),
          r0_CS_     (cs_para.r0_CS     ()),
          theta_CS_0_(cs_para.theta_CS_0())
    {
        if(bp_para.cutoff() != cs_para.cutoff() || bp_para.K_BP() != cs_para.K_BP())
        {
            throw std::runtime_error(
                "[error] ThreeSPN2BasePairCrossStackingForceFieldGenerator: "
                "base pair and cross stacking must have the same cutoff and the same K_BP.");
        }
        if(ignore_nucleotides_within == 0)
        {
            throw std::runtime_error(
                "[error] ThreeSPN2BasePairCrossStackingForceFieldGenerator: "
                "interaction between neighboring nucleotides must be ignored.");
        }
    }

    std::unique_ptr<OpenMM::Force> generate() const override;

    std::string name() const override
    {
        return fmt::format("{}BasePair + {}CrossStacking", bp_name_, cs_name_);
    }
    std::vector<std::string> term_names() const override;
    std::string term_selector() const override { return fmt::format("{}_term", ffgen_id_); }

  private:
    // whether the nucleotide has a neighbor in the same strand
    bool has_prev(const std::size_t i) const
    {
        return i != 0 && nucleotides_[i-1].strand == nucleotides_[i].strand;
    }
    bool has_next(const std::size_t i) const
    {
        return i + 1 < nucleotides_.size() && nucleotides_[i+1].strand == nucleotides_[i].strand;
    }

    // order of the nucleotides in the lists of donors and acceptors
    std::vector<std::size_t> order_for_gpu() const;

    std::vector<ThreeSPN2Nucleotide> nucleotides_;
    std::size_t                      ignore_nucleotides_within_;
    bool                             use_periodic_;
    std::string                      ffgen_id_;

    std::string                   bp_name_;
    std::string                   cs_name_;
    double                        cutoff_;
    double                        alpha_BP_;
    double                        alpha_CS_;
    double                        K_BP_;
    double                        K_CS_;
    std::map<std::string, double> epsilon_BP_;
    std::map<std::string, double> r0_;
    std::map<std::string, double> theta0_1_;
    std::map<std::string, double> theta0_2_;
    std::map<std::string, double> phi0_;
    std::map<std::string, double> theta3_0_;
    std::map<std::string, double> epsilon_CS_;
    std::map<std::string, double> r0_CS_;
    std::map<std::string, double> theta_CS_0_;
};

#endif // OPEN_AICG2_PLUS_3SPN2_BASE_PAIR_CROSS_STACKING_FORCE_FIELD_GENERATOR_HPP
