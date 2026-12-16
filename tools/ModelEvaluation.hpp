#ifndef OPEN_CAFEMOL_TOOLS_MODEL_EVALUATION_HPP
#define OPEN_CAFEMOL_TOOLS_MODEL_EVALUATION_HPP

// Helpers shared by the measurement tool (opencm_perf) and the numerical tests.
// They build a system through the same readers and generators as open_cafemol,
// but leave the choice of the OpenMM platform to the caller.

#include "src/EnergyTerm.hpp"
#include "src/IntegratorGenerator.hpp"

#include <OpenMM.h>
#include <toml_fwd.hpp>

#include <map>
#include <memory>
#include <string>
#include <utility>
#include <vector>

struct Model
{
    std::unique_ptr<OpenMM::System>          system;
    std::unique_ptr<IntegratorGeneratorBase> integrator_gen;
    std::vector<OpenMM::Vec3>                positions;    // [nm]
    std::map<std::string, EnergyTerm>        energy_terms; // by the name in .ene file
    bool minimize_energy = false; // open_cafemol minimizes the energy before MD

    // wall clock time spent to make this model [sec]
    double parse_time;    // read the input file
    double read_time;     // make the force field generators
    double generate_time; // make the OpenMM::System
};

// Read .toml or .inp (GENESIS) file. platform_name is the name of the platform that will
// run the model, which can be different from the one in the file.
Model load_model(const std::string& input_file, const std::string& platform_name = "Reference");
// the same, from the contents of a .toml file
Model load_model(toml::value data, const std::string& platform_name = "Reference");

struct Evaluation
{
    std::map<std::string, double> term_energies; // [kJ/mol]
    double                        total_energy;  // [kJ/mol]
    std::vector<OpenMM::Vec3>     forces;        // [kJ/mol/nm]
};

// evaluate the state that the context currently has
Evaluation evaluate(OpenMM::Context& context, const Model& model);

struct Snapshot
{
    std::string               name;
    std::vector<OpenMM::Vec3> positions; // [nm]
};

// Reproducible set of structures to compare energies and forces
// - the initial structure, and randomly perturbed ones
// - one compressed toward its center, in which many more pairs interact
// - one expanded, in which pairs keep their orientation but are far from each
//   other. Not in a periodic system, where the molecules would overlap
std::vector<Snapshot> make_snapshots(const Model& model);

double rms_norm(const std::vector<OpenMM::Vec3>& vecs);

#endif // OPEN_CAFEMOL_TOOLS_MODEL_EVALUATION_HPP
