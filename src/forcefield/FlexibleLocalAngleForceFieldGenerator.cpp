#include "FlexibleLocalAngleForceFieldGenerator.hpp"

#include "src/util/Constants.hpp"

#include <algorithm>
#include <cassert>
#include <cmath>
#include <map>

namespace
{

constexpr std::size_t num_knots = 10; // of the spline

double spline_interpolate(const std::array<double, num_knots>& spline_table,
        const std::array<double, num_knots>& spline_second_deriv_table, const double th)
{
    constexpr double one_over_six = double(1.0) / double(6.0);

    static const std::array<double, num_knots> thetas{
        {1.30900, 1.48353, 1.65806, 1.83260, 2.00713,
         2.18166, 2.35619, 2.53073, 2.70526, 2.87979}
    };
    const double min_theta = Constant::fla_spline_min_theta;
    const double max_theta = Constant::fla_spline_max_theta;
    const double dtheta    = (max_theta - min_theta) / 9.0;
    const double rdtheta   = 1.0 / dtheta;

    std::size_t n = std::min<std::size_t>(8, std::floor((th - min_theta) * rdtheta));

    if      (thetas[n+1] < th) { n++; }
    else if (th < thetas[n])   { n--; }
    assert(n <= 9);
    assert(thetas[n] <= th && th <= thetas[n+1]);

    const double a = (thetas[n+1] - th) * rdtheta;
    const double b = (th - thetas[n  ]) * rdtheta;

    const double e1 = a * spline_table[n] + b * spline_table[n+1];
    const double e2 =
    ((a * a * a - a) * spline_second_deriv_table[n] +
     (b * b * b - b) * spline_second_deriv_table[n+1]) *
    dtheta * dtheta * one_over_six;

    return e1 + e2;
}

double find_min_energy(const std::string& aa_type)
{
    const auto& spline_table              = Constant::fla_spline_table.at(aa_type);
    const auto& spline_second_deriv_table = Constant::fla_spline_second_derivative_table.at(aa_type);

    double min_energy = spline_table.front();
    double th         = Constant::fla_spline_min_theta;
    while(th < Constant::fla_spline_max_theta)
    {
        min_energy = std::min(min_energy,
                spline_interpolate(spline_table, spline_second_deriv_table, th));
        th += 1e-4;
    }
    return min_energy;
}

} // namespace

std::unique_ptr<OpenMM::Force> FlexibleLocalAngleForceFieldGenerator::generate() const
{
    // The splines of all the types are the rows of one table. On a row, the
    // function is the same cubic spline as Continuous1DFunction of the row.
    std::vector<double>           spline_tables;
    std::map<std::string, double> row_of_aa_type;
    for(const auto& [aa_type, spline_table] : Constant::fla_spline_table)
    {
        row_of_aa_type.emplace(aa_type, row_of_aa_type.size());
        spline_tables.insert(spline_tables.end(), spline_table.begin(), spline_table.end());
    }
    const std::size_t num_rows = row_of_aa_type.size();
    auto spline_func = std::make_unique<OpenMM::Continuous2DFunction>(
            num_knots, num_rows, spline_tables,
            Constant::fla_spline_min_theta, Constant::fla_spline_max_theta,
            0.0, num_rows - 1.0);

    const std::string potential_formula = fmt::format("{id}_k * ("
            "spline(theta, {id}_aa_type) - {id}_min_energy + "
            "(step({id}_min_theta-theta) * (30 * ({id}_min_theta-theta) + {id}_min_theta_y)) +"
            "(step(theta-{id}_max_theta) * (30 * (theta-{id}_max_theta) + {id}_max_theta_y))"
        "); theta = angle(p1, p2, p3)", fmt::arg("id", ffgen_id_));

    auto angle_ff = std::make_unique<OpenMM::CustomCompoundBondForce>(3, potential_formula);
    angle_ff->setUsesPeriodicBoundaryConditions(use_periodic_);
    angle_ff->addTabulatedFunction("spline", spline_func.release());
    angle_ff->addPerBondParameter(fmt::format("{}_k",           ffgen_id_));
    angle_ff->addPerBondParameter(fmt::format("{}_aa_type",     ffgen_id_));
    angle_ff->addPerBondParameter(fmt::format("{}_min_energy",  ffgen_id_));
    angle_ff->addPerBondParameter(fmt::format("{}_min_theta_y", ffgen_id_));
    angle_ff->addPerBondParameter(fmt::format("{}_max_theta_y", ffgen_id_));
    angle_ff->addGlobalParameter (fmt::format("{}_min_theta",   ffgen_id_),
                                  Constant::fla_spline_min_theta);
    angle_ff->addGlobalParameter (fmt::format("{}_max_theta",   ffgen_id_),
                                  Constant::fla_spline_max_theta);

    std::map<std::string, double> min_energies;
    for(std::size_t idx=0; idx<indices_vec_.size(); ++idx)
    {
        const std::array<std::size_t, 3>& triplet = indices_vec_[idx];
        const std::string&                aa_type = aa_types_[idx];
        const auto& spline_table = Constant::fla_spline_table.at(aa_type);

        auto min_energy = min_energies.find(aa_type);
        if(min_energy == min_energies.end())
        {
            min_energy = min_energies.emplace(aa_type, find_min_energy(aa_type)).first;
        }

        angle_ff->addBond({triplet.begin(), triplet.end()},
                {ks_[idx], row_of_aa_type.at(aa_type), min_energy->second,
                 spline_table.front(), spline_table.back()});
    }

    return angle_ff;
}
