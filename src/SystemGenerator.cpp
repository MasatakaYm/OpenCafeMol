#include "SystemGenerator.hpp"
#include "util/Logger.hpp"

void SystemGenerator::add_ff_generator(std::unique_ptr<ForceFieldGeneratorBase>&& ff_gen_ptr)
{
    // Forces that have the same terms share a force group.
    const std::vector<std::string> names = ff_gen_ptr->term_names();
    if(energy_terms_.count(names.front()) == 0)
    {
        for(std::size_t i=0; i<names.size(); ++i)
        {
            energy_terms_[names[i]] =
                EnergyTerm{num_groups_, ff_gen_ptr->term_selector(), i + 1.0};
        }
        num_groups_ += 1;
    }

    ff_gen_ptrs_.push_back(std::move(ff_gen_ptr));
}

std::unique_ptr<OpenMM::System> SystemGenerator::generate(const std::string& platform_name) const
{
    std::unique_ptr system_ptr = std::make_unique<OpenMM::System>();

    log_info("generating system with size {}...", mass_vec_.size());
    for(auto& mass : mass_vec_)
    {
        system_ptr->addParticle(mass);
    }

    // set boundary condition
    if(edge_lengthes_opt_)
    {
        const std::array<double, 3>& edge_length = edge_lengthes_opt_.value();
        log_info("    boundary type is periodic cuboid");
        log_info("        the box size is {:7.2f} x {:7.2f} x {:7.2f} nm^3",
                edge_length.at(0), edge_length.at(1), edge_length.at(2));

        system_ptr->setDefaultPeriodicBoxVectors(
                OpenMM::Vec3(edge_length[0],            0.0,            0.0),
                OpenMM::Vec3(           0.0, edge_length[1],            0.0),
                OpenMM::Vec3(           0.0,            0.0, edge_length[2]));
    }
    else
    {
        log_info("    boundary type is unlimited");
    }

    // set forcefields
    log_info("generating forcefields...");
    std::vector<std::unique_ptr<OpenMM::Force>> forces;
    for(auto& ff_gen_ptr : ff_gen_ptrs_)
    {
        forces.push_back(ff_gen_ptr->generate());
        forces.back()->setForceGroup(energy_terms_.at(ff_gen_ptr->term_names().front()).group_id);
    }
    rewrite_nonbonded_forces(forces, nonbonded_method_, platform_name);
    for(auto& force : forces)
    {
        system_ptr->addForce(force.release());
    }

    // set barostat
    if(barostat_gen_opt_)
    {
        log_info("generating barostat...");
        const auto& barostat_gen_ptr = barostat_gen_opt_.value();

        log_assert(edge_lengthes_opt_.has_value(),
            "barostat should be used with periodic boundary condition.");

        log_info("    barostat is {}", barostat_gen_ptr->name());
        const std::size_t frequency = barostat_gen_ptr->frequency();
        log_info("        pressure change frequency : {:14}", frequency);

        const double temperature = barostat_gen_ptr->temperature();
        log_info("        barostat temperature      : {:14f} K", temperature);

        barostat_gen_ptr->dump_info();

        system_ptr->addForce(barostat_gen_ptr->generate().release());
    }

    return system_ptr;
}

