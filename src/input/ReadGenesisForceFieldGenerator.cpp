#include "ReadGenesisForceFieldGenerator.hpp"

#include "src/util/Utility.hpp"
#include "src/util/Constants.hpp"
#include "src/util/Logger.hpp"

#include <algorithm>
#include <iostream>
#include <iomanip>

HarmonicBondForceFieldGenerator
read_genesis_harmonic_bond_ff_generator(
        const std::vector<std::string>& bonds_data, Topology& topology, const bool use_periodic)
{
        std::vector<std::pair<std::size_t, std::size_t>> indices_vec;
        std::vector<double>                              v0s;
        std::vector<double>                              ks;

        for(auto& bonds_line : bonds_data)
        {
            const std::size_t idx_i = std::stoi(bonds_line.substr( 0, 10)) - 1;
            const std::size_t idx_j = std::stoi(bonds_line.substr(10, 10)) - 1;
            const double      v0    = std::stod(bonds_line.substr(25, 42));
            const double      k     = std::stod(bonds_line.substr(43, 60)) * 0.5; // KJ/(mol nm^2)
            indices_vec.push_back(std::make_pair(idx_i, idx_j));
            v0s        .push_back(v0);
            ks         .push_back(k);
        }
        topology.add_edges(indices_vec, "bond");

        std::cerr << "    BondLength    : Harmonic (" <<
                      indices_vec.size() << " found)" << std::endl;
        return HarmonicBondForceFieldGenerator(indices_vec, v0s, ks, use_periodic);
}

GaussianBondForceFieldGenerator
read_genesis_gaussian_bond_ff_generator(
        const std::vector<std::string>& angles_data, const bool use_periodic)
{
    std::vector<std::pair<std::size_t, std::size_t>> indices_vec;
    std::vector<double>                              v0s;
    std::vector<double>                              ks;
    std::vector<double>                              sigmas;

    for(const auto& angles_line : angles_data)
    {
        if(std::stoi(angles_line.substr(30, 5)) == 21) // 21 means AICG-type angle function
        {
            const std::size_t idx_i = std::stoi(angles_line.substr(0,  10)) - 1;
            const std::size_t idx_k = std::stoi(angles_line.substr(20, 10)) - 1;
            const double      v0    = std::stod(angles_line.substr(35, 15)); // nm
            const double      k     = -std::stod(angles_line.substr(50, 15)); // KJ/mol
            const double      sigma = std::stod(angles_line.substr(65, 15)); // nm

            indices_vec.push_back(std::make_pair(idx_i, idx_k));
            v0s        .push_back(v0);
            ks         .push_back(k);
            sigmas     .push_back(sigma);
        }
    }

    std::cerr << "    BondLength    : Gaussian (" << indices_vec.size() << " found)" << std::endl;
    return GaussianBondForceFieldGenerator(
            indices_vec, ks, v0s, sigmas, use_periodic);
}

GoContactForceFieldGenerator
read_genesis_go_contact_ff_generator(
        const std::vector<std::string>& pairs_data, Topology& topology,
        const bool use_periodic)
{
    std::vector<std::pair<std::size_t, std::size_t>> indices_vec;
    std::vector<double>                              ks;
    std::vector<double>                              r0s;

    for(auto& pairs_line : pairs_data)
    {
        const std::size_t idx_i = std::stoi(pairs_line.substr(0,  10)) - 1;
        const std::size_t idx_k = std::stoi(pairs_line.substr(10, 10)) - 1;
        const double      r0    = std::stod(pairs_line.substr(30, 15)); // nm
        const double      k     = std::stod(pairs_line.substr(45, 15)); // KJ/mol

        indices_vec.push_back(std::make_pair(idx_i, idx_k));
        ks         .push_back(k);
        r0s        .push_back(r0);
    }
    topology.add_edges(indices_vec, "contact");

    std::cerr << "    BondLength    : GoContact (" << indices_vec.size() << " found)" << std::endl;
    return GoContactForceFieldGenerator(indices_vec, ks, r0s, use_periodic);
}

FlexibleLocalAngleForceFieldGenerator
read_genesis_flexible_local_angle_ff_generator(
        const std::vector<std::string>& angles_data, const std::vector<std::string>& atoms_data,
        const bool use_periodic)
{
    std::vector<std::string> aa_type_vec;
    for(const auto& atoms_line : atoms_data)
    {
        const std::string atom_type = Utility::erase_space(atoms_line.substr(10, 5));
        aa_type_vec.push_back(atom_type);
    }

    std::vector<std::array<std::size_t, 3>> indices_vec;
    std::vector<std::string>                aa_types;
    for(const auto& angles_line : angles_data)
    {
        if(std::stoi(angles_line.substr(30, 5)) == 22) // 22 means FLP-type angle function
        {
            const std::size_t idx_i = std::stoi(angles_line.substr(0,  10)) - 1;
            const std::size_t idx_j = std::stoi(angles_line.substr(10, 10)) - 1;
            const std::size_t idx_k = std::stoi(angles_line.substr(20, 10)) - 1;

            const std::string& aa_type = aa_type_vec[idx_j];
            if(Constant::fla_spline_table.count(aa_type) == 0)
            {
                log_warn("FlexibleLocalAngle does not have parameters for \"{}\". "
                         "This angle will be ignored.", aa_type);
                continue;
            }

            indices_vec.push_back({idx_i, idx_j, idx_k});
            aa_types   .push_back(aa_type);
        }
    }

    std::cerr << "    BondAngle     : FlexibleLocalAngle ("
              << indices_vec.size() << " found)" << std::endl;

    const std::vector<double> ks(indices_vec.size(), OpenMM::KJPerKcal);
    return FlexibleLocalAngleForceFieldGenerator(indices_vec, ks, aa_types, use_periodic);
}

GaussianDihedralForceFieldGenerator
read_genesis_gaussian_dihedral_ff_generator(
        const std::vector<std::string>& dihedrals_data,
        const bool use_periodic)
{
    std::vector<std::array<std::size_t, 4>> indices_vec;
    std::vector<double>                     ks;
    std::vector<double>                     theta0s;
    std::vector<double>                     sigmas;

    for(const auto& dihedrals_line : dihedrals_data)
    {
        if(std::stoi(dihedrals_line.substr(40, 5)) == 41) // 41 means safe-dihedral for AICG2+
        {
            const std::size_t  idx_i  = std::stoi(dihedrals_line.substr( 0, 10)) - 1;
            const std::size_t  idx_j  = std::stoi(dihedrals_line.substr(10, 10)) - 1;
            const std::size_t  idx_k  = std::stoi(dihedrals_line.substr(20, 10)) - 1;
            const std::size_t  idx_l  = std::stoi(dihedrals_line.substr(30, 10)) - 1;
            const double       theta0 = std::stod(dihedrals_line.substr(45, 15)) / 180.0 * Constant::pi; // radiuns
            const double       k      = -std::stod(dihedrals_line.substr(60, 15)); // KJ/mol
            const double       sigma  = std::stod(dihedrals_line.substr(75, 15)); // radiuns

            indices_vec.push_back({idx_i, idx_j, idx_k, idx_l});
            ks         .push_back(k);
            theta0s    .push_back(theta0);
            sigmas     .push_back(sigma);
        }
    }

    std::cerr << "    DihedralAngle : Gaussian (" << indices_vec.size() << " found)" << std::endl;
    return GaussianDihedralForceFieldGenerator(
            indices_vec, ks, theta0s, sigmas, use_periodic);
}

FlexibleLocalDihedralForceFieldGenerator
read_genesis_flexible_local_dihedral_ff_generator(
        const std::vector<std::string>& dihedrals_data,
        const std::vector<std::string>& atoms_data,
        const bool use_periodic)
{
    std::vector<std::string> aa_type_vec;
    for(const auto& atoms_line : atoms_data)
    {
        aa_type_vec.push_back(Utility::erase_space(atoms_line.substr(10, 5)));
    }

    std::vector<std::array<std::size_t, 4>>          indices_vec;
    std::vector<std::pair<std::string, std::string>> aa_pairs;
    for(const auto& dihedrals_line : dihedrals_data)
    {
        if(std::stoi(dihedrals_line.substr(40, 5)) == 52) // 52 means safe-dihedral for FLP
        {
            const std::size_t idx_i = std::stoi(dihedrals_line.substr( 0, 10)) - 1;
            const std::size_t idx_j = std::stoi(dihedrals_line.substr(10, 10)) - 1;
            const std::size_t idx_k = std::stoi(dihedrals_line.substr(20, 10)) - 1;
            const std::size_t idx_l = std::stoi(dihedrals_line.substr(30, 10)) - 1;
            const std::array<std::size_t, 4> indices{idx_i, idx_j, idx_k, idx_l};

            const std::string& aa_j = aa_type_vec[idx_j];
            const std::string& aa_k = aa_type_vec[idx_k];
            if(aa_k == "GLY")
            {
                indices_vec.push_back(indices);
                aa_pairs   .emplace_back("R1", "GLY");
            }
            else if(aa_k == "PRO")
            {
                indices_vec.push_back(indices);
                aa_pairs   .emplace_back(aa_j == "GLY" ? "GLY" : "R2", "PRO");
            }

            // NOTE: dihedrals with GLY or PRO have this potential, too
            if(Constant::fld_fourier_table.count({aa_j, "R3"}) != 0)
            {
                indices_vec.push_back(indices);
                aa_pairs   .emplace_back(aa_j, "R3");
            }
            else
            {
                log_warn("FlexibleLocalDihedral does not have parameters for \"{}\". "
                         "The potential of this type will be ignored.", aa_j);
            }
        }
    }

    std::cerr << "    DihedralAngle : FlexibleLocalDihedral ("
              << indices_vec.size() << " found)" << std::endl;

    const std::vector<double> ks(indices_vec.size(), OpenMM::KJPerKcal);
    return FlexibleLocalDihedralForceFieldGenerator(indices_vec, ks, aa_pairs, use_periodic);
}

ExcludedVolumeForceFieldGenerator
read_genesis_exv_ff_generator(const std::vector<std::string>& atomtypes_data,
        const std::vector<std::string>& atoms_data, Topology& topology,
        const bool use_periodic,
        const std::size_t ignore_particle_within_bond)
{
    std::map<std::string, double> name_rmin_map;
    std::string                   eps_str;
    for(auto& atomtypes_line : atomtypes_data)
    {
        const std::string name = Utility::erase_space(atomtypes_line.substr(0, 5));
        if(name_rmin_map.find(name) == name_rmin_map.end())
        {
            const double rmin = std::stod(atomtypes_line.substr(30, 10)) * 0.5;
            name_rmin_map.insert(std::make_pair(name, rmin));
        }
        else
        {
            throw std::runtime_error("[error] `" + name + "` key was duplicated in "
                                     "`[ atomtypes ]` section.");
        }

        if(eps_str.empty())
        {
            eps_str = Utility::erase_space(atomtypes_line.substr(41, 9));
        }
        else if(eps_str != Utility::erase_space(atomtypes_line.substr(41, 9)))
        {
            throw std::runtime_error("[error] ExcludedVolumeForceField only support uniform eps for all particle case. Some different value were defined in `[ atomtypes ]` table.");
        }
    }
    const double eps = std::stod(eps_str);

    std::vector<std::optional<double>> radius_vec;
    for(auto& atoms_line : atoms_data)
    {
        const std::string aa_type = Utility::erase_space(atoms_line.substr(10, 5));
        radius_vec.push_back(name_rmin_map.at(aa_type));
    }

    std::cerr << "    Global        : ExcludedVolume (" << radius_vec.size()
              << " found)"                              << std::endl;

    // generate ignore list
    ExcludedVolumeForceFieldGenerator::index_pairs_type ignore_list =
        topology.ignore_list_within_edge(3, "bond");
    ExcludedVolumeForceFieldGenerator::index_pairs_type contact_ignore_list =
        topology.ignore_list_within_edge(1, "contact");
    ignore_list.insert(ignore_list.end(),
          contact_ignore_list.begin(), contact_ignore_list.end());
    std::sort(ignore_list.begin(), ignore_list.end());
    const auto& result = std::unique(ignore_list.begin(), ignore_list.end());
    ignore_list.erase(result, ignore_list.end());

    return ExcludedVolumeForceFieldGenerator(
            eps, 2.0/*cutoff ratio*/, radius_vec, ignore_list, use_periodic);
}

