#ifndef OPEN_AICG2_PLUS_ENERGY_TERM_HPP
#define OPEN_AICG2_PLUS_ENERGY_TERM_HPP

#include <OpenMM.h>

#include <cstddef>
#include <string>

// How to calculate one of the energy terms.
struct EnergyTerm
{
    std::size_t group_id;       // force group
    std::string selector;       // global parameter to select one of the terms in
                                // the force group. Empty if there is no other term
    double      selector_value; // that selects this term

    void select(OpenMM::Context& context) const
    {
        if( ! selector.empty()) { context.setParameter(selector, selector_value); }
    }
    void select_all(OpenMM::Context& context) const
    {
        if( ! selector.empty()) { context.setParameter(selector, 0.0); }
    }

    double potential_energy(OpenMM::Context& context) const // [kJ/mol]
    {
        this->select(context);
        const double energy = context.getState(
                OpenMM::State::Energy, false, 1 << group_id).getPotentialEnergy();
        this->select_all(context);
        return energy;
    }
};

#endif // OPEN_AICG2_PLUS_ENERGY_TERM_HPP
