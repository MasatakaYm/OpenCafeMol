#include "ModelEvaluation.hpp"

#include "src/SystemGenerator.hpp"
#include "src/input/ReadGenesisInput.hpp"
#include "src/input/ReadTOMLInput.hpp"
#include "src/input/Utility.hpp"
#include "src/util/Utility.hpp"

#include <toml.hpp>

#include <chrono>
#include <cmath>
#include <cstdint>
#include <stdexcept>

namespace
{

class Timer
{
  public:
    Timer() : start_(std::chrono::steady_clock::now()) {}

    // return the elapsed time and restart
    double lap()
    {
        const auto now = std::chrono::steady_clock::now();
        const double elapsed = std::chrono::duration<double>(now - start_).count();
        start_ = now;
        return elapsed;
    }

  private:
    std::chrono::steady_clock::time_point start_;
};

Model load_genesis_model(const std::string& input_file, const std::string& platform_name)
{
    Model model;
    Timer timer;

    const std::string path = input_file.substr(0, input_file.rfind("/") + 1);
    const auto inp = read_inp_file(input_file);
    const auto top = parse_grotop_file(inp.at("INPUT").at("grotopfile"), path);
    model.parse_time = timer.lap();

    const bool use_periodic = (inp.at("BOUNDARY").at("type") == "PBC");
    const SystemGenerator system_gen = read_system_from_grotop(top, use_periodic);
    model.positions      = read_genesis_initial_conf(inp.at("INPUT").at("grocrdfile"), path);
    model.integrator_gen = read_genesis_integrator_gen(inp.at("DYNAMICS"), inp.at("ENSEMBLE"));
    model.energy_terms   = system_gen.energy_terms();
    model.read_time = timer.lap();

    model.system = system_gen.generate(platform_name);
    model.generate_time = timer.lap();

    return model;
}

// The distributions in the standard library are implementation-defined.
// Structures must be the same everywhere, so generate the numbers here.
class NormalGenerator
{
  public:
    explicit NormalGenerator(const std::uint64_t seed) : state_(seed) {}

    double operator()()
    {
        const double u1 = (static_cast<double>(next() >> 11) + 1.0) / 9007199254740993.0; // (0, 1)
        const double u2 =  static_cast<double>(next() >> 11)        / 9007199254740992.0; // [0, 1)
        return std::sqrt(-2.0 * std::log(u1)) * std::cos(2.0 * 3.14159265358979323846 * u2);
    }

  private:
    std::uint64_t next() // splitmix64
    {
        state_ += 0x9e3779b97f4a7c15ull;
        std::uint64_t z = state_;
        z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ull;
        z = (z ^ (z >> 27)) * 0x94d049bb133111ebull;
        return z ^ (z >> 31);
    }

    std::uint64_t state_;
};

} // namespace

Model load_model(const std::string& input_file, const std::string& platform_name)
{
    const std::string suffix = Utility::get_file_suffix(input_file);
    if(suffix == ".toml")
    {
        Timer timer;
        toml::value data = toml::parse(input_file);
        const double parse_time = timer.lap();

        Model model = load_model(std::move(data), platform_name);
        model.parse_time += parse_time;
        return model;
    }
    if(suffix == ".inp") { return load_genesis_model(input_file, platform_name); }

    throw std::runtime_error(
            "[error] unknown input file type \"" + input_file + "\". .toml or .inp is expected.");
}

Model load_model(toml::value data, const std::string& platform_name)
{
    Model model;
    Timer timer;

    expand_include(data);
    model.parse_time = timer.lap();

    const SystemGenerator system_gen = read_toml_system(data);
    model.positions      = read_toml_initial_conf(data);
    model.integrator_gen = read_toml_integrator_gen(data);
    model.energy_terms   = system_gen.energy_terms();
    model.minimize_energy =
        toml::find_or<bool>(data, "simulator", "energy_minimization", false);
    model.read_time = timer.lap();

    model.system = system_gen.generate(platform_name);
    model.generate_time = timer.lap();

    return model;
}

Evaluation evaluate(OpenMM::Context& context, const Model& model)
{
    Evaluation retval;
    for(const auto& [name, term] : model.energy_terms)
    {
        retval.term_energies[name] = term.potential_energy(context);
    }
    const OpenMM::State state =
        context.getState(OpenMM::State::Energy | OpenMM::State::Forces);
    retval.total_energy = state.getPotentialEnergy();
    retval.forces       = state.getForces();
    return retval;
}

std::vector<Snapshot> make_snapshots(const Model& model)
{
    const std::vector<OpenMM::Vec3>& initial = model.positions;

    OpenMM::Vec3 center(0.0, 0.0, 0.0);
    for(const auto& pos : initial) { center += pos; }
    center /= static_cast<double>(initial.size());

    std::vector<Snapshot> snapshots;
    snapshots.push_back({"initial", initial});

    const auto add = [&](const std::string& name, const std::uint64_t seed,
                         const double scale, const double sigma)
    {
        NormalGenerator normal(seed);
        std::vector<OpenMM::Vec3> positions;
        positions.reserve(initial.size());
        for(const auto& pos : initial)
        {
            const double dx = normal();
            const double dy = normal();
            const double dz = normal();
            positions.push_back(center + (pos - center) * scale
                                + OpenMM::Vec3(dx, dy, dz) * sigma);
        }
        snapshots.push_back({name, std::move(positions)});
    };
    add("perturbed_0.02nm", 1, 1.0, 0.02);
    add("perturbed_0.05nm", 2, 1.0, 0.05);
    add("compressed_0.9",   3, 0.9, 0.02);
    if(!model.system->usesPeriodicBoundaryConditions())
    {
        add("expanded_2.5", 4, 2.5, 0.0);
    }

    return snapshots;
}

double rms_norm(const std::vector<OpenMM::Vec3>& vecs)
{
    double sum = 0.0;
    for(const auto& vec : vecs) { sum += vec.dot(vec); }
    return vecs.empty() ? 0.0 : std::sqrt(sum / static_cast<double>(vecs.size()));
}
