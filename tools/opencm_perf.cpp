// Measure the speed and check the numerical accuracy of a model.
//
// The model is made from the same input file, and through the same readers and
// generators, as open_cafemol. See `print_usage` for the commands.

#include "ModelEvaluation.hpp"
#include "Revision.hpp"

#include "src/util/Constants.hpp"
#include "src/util/Macro.hpp"

#include <OpenMM.h>
#include <fmt/format.h>

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cxxabi.h>
#include <fstream>
#include <iostream>
#include <limits>
#include <stdexcept>
#include <typeinfo>

namespace
{

void print_usage()
{
    std::cerr <<
        "Usage: opencm_perf <command> <input.toml|input.inp> [options]\n"
        "\n"
        "commands\n"
        "  bench   measure start-up time and time per MD step\n"
        "  eval    evaluate energies of each term and forces, write <out>.toml and <out>.f64\n"
        "  frames  run MD and write structures to <out> (raw double, particle x 3 x frame, nm)\n"
        "  check   run MD and compare the running context with a newly made one, which finds\n"
        "          pairs missed by an outdated neighbor list\n"
        "  nve     run MD without thermostat and measure the drift of the total energy\n"
        "  nvt     run MD with thermostat and measure the mean energy of each term\n"
        "\n"
        "common options\n"
        "  --platform NAME          OpenMM platform (default: CUDA)\n"
        "  --precision MODE         single, mixed or double. only for CUDA and OpenCL\n"
        "  --property KEY=VALUE     other platform property. can be repeated\n"
        "  --seed N                 seed for velocities and thermostat (default: 1)\n"
        "  --warmup N               MD steps before the measurement (default: 2000)\n"
        "  --out PATH               output file. eval and frames need it. The others write JSON,\n"
        "                           to stdout by default\n"
        "  --repeat N               bench: number of measurements. nve, nvt: number of runs, each\n"
        "                           with its own seed (default: 5)\n"
        "\n"
        "options for bench\n"
        "  --seconds X              duration of one measurement (default: 1.0)\n"
        "  --per-term               also measure the time that each energy term adds to a step\n"
        "options for eval\n"
        "  --coords FILE            add structures written by `frames` to the built-in ones\n"
        "  --stride N               write forces of every N-th particle only (default: 1)\n"
        "options for frames, check, nve and nvt\n"
        "  --steps N                MD steps of a run (default: 20000)\n"
        "  --count N                frames, checks or energy samples in a run (default: 10)\n";
}

struct Options
{
    std::string command;
    std::string input;
    std::string platform = "CUDA";
    std::string out;
    std::string coords;
    std::map<std::string, std::string> properties;
    int         seed     = 1;
    int         warmup   = 2000;
    int         repeat   = 5;
    double      seconds  = 1.0;
    bool        per_term = false;
    int         stride   = 1;
    int         steps    = 20000;
    int         count    = 10;
};

Options parse_options(int argc, char** argv)
{
    if(argc < 3)
    {
        print_usage();
        std::exit(1);
    }
    Options opt;
    opt.command = argv[1];
    opt.input   = argv[2];

    for(int i = 3; i < argc; ++i)
    {
        const std::string key = argv[i];
        if(key == "--per-term") { opt.per_term = true; continue; }

        if(i + 1 == argc)
        {
            throw std::runtime_error("[error] option " + key + " is unknown or needs a value");
        }
        const std::string val = argv[++i];
        if     (key == "--platform")  { opt.platform = val; }
        else if(key == "--precision") { opt.properties["Precision"] = val; }
        else if(key == "--property")
        {
            const std::size_t eq = val.find('=');
            if(eq == std::string::npos)
            {
                throw std::runtime_error("[error] --property needs KEY=VALUE, but got " + val);
            }
            opt.properties[val.substr(0, eq)] = val.substr(eq + 1);
        }
        else if(key == "--seed")    { opt.seed    = std::stoi(val); }
        else if(key == "--warmup")  { opt.warmup  = std::stoi(val); }
        else if(key == "--out")     { opt.out     = val; }
        else if(key == "--repeat")  { opt.repeat  = std::stoi(val); }
        else if(key == "--seconds") { opt.seconds = std::stod(val); }
        else if(key == "--coords")  { opt.coords  = val; }
        else if(key == "--stride")  { opt.stride  = std::stoi(val); }
        else if(key == "--steps")   { opt.steps   = std::stoi(val); }
        else if(key == "--count")   { opt.count   = std::stoi(val); }
        else { throw std::runtime_error("[error] unknown option " + key); }
    }
    return opt;
}

// ---------------------------------------------------------------------------
// output

std::string json_number(const double val)
{
    return std::isfinite(val) ? fmt::format("{:.10g}", val) : "null";
}

std::string json_array(const std::vector<double>& vals)
{
    std::string retval = "[";
    for(std::size_t i = 0; i < vals.size(); ++i)
    {
        retval += (i == 0 ? "" : ", ") + json_number(vals[i]);
    }
    return retval + "]";
}

void write_text(const std::string& path, const std::string& text)
{
    if(path.empty())
    {
        std::cout << text << std::flush;
        return;
    }
    std::ofstream ofs(path);
    ofs << text;
    if(!ofs.good()) { throw std::runtime_error("[error] failed to write " + path); }
}

std::map<std::string, int> count_forces(const OpenMM::System& system)
{
    std::map<std::string, int> retval;
    for(int i = 0; i < system.getNumForces(); ++i)
    {
        const OpenMM::Force& force = system.getForce(i);
        int status = 0;
        char* name = abi::__cxa_demangle(typeid(force).name(), nullptr, nullptr, &status);
        std::string key = (status == 0) ? name : typeid(force).name();
        std::free(name);
        key.erase(0, key.rfind(':') == std::string::npos ? 0 : key.rfind(':') + 1);
        retval[key] += 1;
    }
    return retval;
}

// lines that identify what was measured
std::string json_header(const Options& opt, const Model& model, OpenMM::Context& context)
{
    OpenMM::Platform& platform = context.getPlatform();

    std::string properties;
    for(const auto& name : platform.getPropertyNames())
    {
        if(name == "DeviceName" || name == "Precision")
        {
            properties += fmt::format("{}\"{}\": \"{}\"", properties.empty() ? "" : ", ",
                                      name, platform.getPropertyValue(context, name));
        }
    }
    std::string forces;
    for(const auto& [name, num] : count_forces(*model.system))
    {
        forces += fmt::format("{}\"{}\": {}", forces.empty() ? "" : ", ", name, num);
    }

    return fmt::format(
        "  \"command\": \"{}\",\n"
        "  \"input\": \"{}\",\n"
        "  \"revision\": \"{}\",\n"
        "  \"openmm\": \"{}\",\n"
        "  \"platform\": \"{}\",\n"
        "  \"properties\": {{{}}},\n"
        "  \"particles\": {},\n"
        "  \"forces\": {{{}}},\n",
        opt.command, opt.input, OPENCM_GIT_REVISION, OpenMM::Platform::getOpenMMVersion(),
        platform.getName(), properties, model.system->getNumParticles(), forces);
}

// ---------------------------------------------------------------------------
// measurement

class Timer
{
  public:
    Timer() : start_(std::chrono::steady_clock::now()) {}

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

std::unique_ptr<OpenMM::Context> make_context(
        const OpenMM::System& system, OpenMM::Integrator& integrator, const Options& opt)
{
    return std::make_unique<OpenMM::Context>(system, integrator,
            OpenMM::Platform::getPlatformByName(opt.platform), opt.properties);
}

// Kernels run asynchronously. Reading the positions waits for all of them.
void synchronize(const OpenMM::Context& context)
{
    context.getState(OpenMM::State::Positions);
}

// time per step [us]. The number of steps is decided so that it takes `seconds`.
double measure_step_time(OpenMM::Context& context, OpenMM::Integrator& integrator,
                         const double seconds, int& steps)
{
    if(steps == 0) // estimate from a short run
    {
        constexpr int trial = 500;
        synchronize(context);
        Timer timer;
        integrator.step(trial);
        synchronize(context);
        const double per_step = timer.lap() / trial;

        // OpenMM sorts particles every 250 steps. Include it evenly.
        steps = std::max(250, 250 * static_cast<int>(std::ceil(seconds / per_step / 250.0)));
    }
    synchronize(context);
    Timer timer;
    integrator.step(steps);
    synchronize(context);
    return timer.lap() / steps * 1.0e6;
}

double median(std::vector<double> vals)
{
    std::sort(vals.begin(), vals.end());
    const std::size_t n = vals.size();
    return n % 2 == 1 ? vals[n / 2] : 0.5 * (vals[n / 2 - 1] + vals[n / 2]);
}

// When a simulation diverges, energies stay finite but the temperature becomes huge.
void check_temperature(const OpenMM::Context& context, const Model& model)
{
    int degrees_of_freedom = -model.system->getNumConstraints();
    for(int i = 0; i < model.system->getNumParticles(); ++i)
    {
        if(model.system->getParticleMass(i) > 0.0) { degrees_of_freedom += 3; }
    }
    const double kB_kJ_mol  = Constant::kB * Constant::Na * 1.0e-3; // [kJ/mol/K]
    const double kinetic    = context.getState(OpenMM::State::Energy).getKineticEnergy();
    const double instant    = 2.0 * kinetic / (degrees_of_freedom * kB_kJ_mol);
    const double thermostat = model.integrator_gen->temperature();
    if(!(instant < 2.0 * thermostat)) // also if it is NaN
    {
        throw std::runtime_error(fmt::format("[error] the simulation diverged. "
            "the temperature is {:.4g} K instead of {:.4g} K", instant, thermostat));
    }
}

void start_md(OpenMM::Context& context, OpenMM::Integrator& integrator,
              const Model& model, const Options& opt)
{
    context.setPositions(model.positions);
    if(model.minimize_energy) { OpenMM::LocalEnergyMinimizer::minimize(context); }
    context.setVelocitiesToTemperature(model.integrator_gen->temperature(), opt.seed);
    integrator.step(opt.warmup);
    check_temperature(context, model);
}

std::unique_ptr<OpenMM::Integrator> make_integrator(const Model& model, const Options& opt)
{
    auto integrator = model.integrator_gen->generate();
    if(auto* langevin = dynamic_cast<OpenMM::LangevinIntegrator*>(integrator.get()))
    {
        langevin->setRandomNumberSeed(opt.seed);
    }
    return integrator;
}

bool remove_barostats(OpenMM::System& system)
{
    bool removed = false;
    for(int i = system.getNumForces() - 1; i >= 0; --i)
    {
        if(dynamic_cast<const OpenMM::MonteCarloAnisotropicBarostat*>(&system.getForce(i)) ||
           dynamic_cast<const OpenMM::MonteCarloMembraneBarostat*>   (&system.getForce(i)))
        {
            system.removeForce(i);
            removed = true;
        }
    }
    return removed;
}

// Time that each energy term adds to a step, as lines of JSON. Leave one term out
// and see how much faster a step becomes.
std::string measure_terms(OpenMM::Context& context, OpenMM::Integrator& integrator,
                          const Model& model)
{
    // Particles must stay where they are because the system is unstable without
    // some of the terms.
    integrator.setStepSize(1.0e-9);

    const auto measure_groups = [&](const int groups)
    {
        integrator.setIntegrationForceGroups(groups);
        integrator.step(200); // compile kernels for this combination
        int steps = 0;
        std::vector<double> times;
        for(int i = 0; i < 5; ++i)
        {
            times.push_back(measure_step_time(context, integrator, 0.1, steps));
        }
        return median(times);
    };

    // Terms calculated by one force cannot be separated.
    int all_groups = 0;
    std::map<std::size_t, std::string> names; // of the terms in each force group
    for(const auto& [name, term] : model.energy_terms)
    {
        all_groups |= 1 << term.group_id;
        std::string& joined = names[term.group_id];
        joined += (joined.empty() ? "" : " + ") + name;
    }
    const double all  = measure_groups(all_groups);
    const double none = measure_groups(0);

    std::string terms;
    for(const auto& [groupid, name] : names)
    {
        const double without = measure_groups(all_groups & ~(1 << groupid));
        terms += fmt::format("{}    \"{}\": {}", terms.empty() ? "" : ",\n",
                             name, json_number(all - without));
    }
    return fmt::format("  \"static_us_per_step\": {{\"all\": {}, \"none\": {}}},\n"
                       "  \"term_us_per_step\": {{\n{}\n  }},\n",
                       json_number(all), json_number(none), terms);
}

void run_bench(const Options& opt)
{
    const Model model = load_model(opt.input, opt.platform);

    Timer timer;
    auto integrator = make_integrator(model, opt);
    auto context    = make_context(*model.system, *integrator, opt);
    const double context_time = timer.lap();

    context->setPositions(model.positions);
    context->getState(OpenMM::State::Energy | OpenMM::State::Forces);
    const double first_evaluation_time = timer.lap(); // includes compilation of kernels

    start_md(*context, *integrator, model, opt);

    int steps = 0;
    std::vector<double> step_times;
    for(int i = 0; i < opt.repeat; ++i)
    {
        step_times.push_back(measure_step_time(*context, *integrator, opt.seconds, steps));
        std::cerr << fmt::format("    {:3d}: {:10.2f} us/step\n", i + 1, step_times.back());
    }
    check_temperature(*context, model);

    const double total_time = model.parse_time + model.read_time + model.generate_time
                            + context_time + first_evaluation_time;
    std::string out = "{\n" + json_header(opt, model, *context);
    out += fmt::format(
        "  \"startup_sec\": {{\"parse\": {}, \"read\": {}, \"generate\": {}, "
        "\"context\": {}, \"first_evaluation\": {}, \"total\": {}}},\n",
        json_number(model.parse_time), json_number(model.read_time),
        json_number(model.generate_time), json_number(context_time),
        json_number(first_evaluation_time), json_number(total_time));
    if(opt.per_term)
    {
        // A barostat would make the box wrong when some of the terms are left out.
        const OpenMM::State state =
            context->getState(OpenMM::State::Positions | OpenMM::State::Velocities);
        if(remove_barostats(*model.system))
        {
            context.reset();
            integrator = make_integrator(model, opt);
            context    = make_context(*model.system, *integrator, opt);
            context->setState(state);
        }
        out += measure_terms(*context, *integrator, model);
    }
    out += fmt::format("  \"minimized\": {},\n  \"warmup_steps\": {},\n"
                       "  \"steps_per_measurement\": {},\n",
                       model.minimize_energy, opt.warmup, steps);
    out += "  \"us_per_step\": " + json_array(step_times) + ",\n";
    out += "  \"median_us_per_step\": " + json_number(median(step_times)) + "\n}\n";
    write_text(opt.out, out);
}

// ---------------------------------------------------------------------------
// energies and forces

void append_frames(std::vector<Snapshot>& snapshots,
                   const std::string& path, const std::size_t num_particles)
{
    std::ifstream ifs(path, std::ios::binary);
    if(!ifs.good()) { throw std::runtime_error("[error] failed to open " + path); }

    std::vector<double> buffer(num_particles * 3);
    const auto size = static_cast<std::streamsize>(buffer.size() * sizeof(double));
    int num_frames = 0;
    while(ifs.read(reinterpret_cast<char*>(buffer.data()), size))
    {
        Snapshot snapshot;
        snapshot.name = "frame_" + std::to_string(num_frames++);
        for(std::size_t i = 0; i < num_particles; ++i)
        {
            snapshot.positions.emplace_back(buffer[3*i], buffer[3*i+1], buffer[3*i+2]);
        }
        snapshots.push_back(std::move(snapshot));
    }
    if(num_frames == 0 || ifs.gcount() != 0)
    {
        throw std::runtime_error("[error] " + path + " does not fit the number of particles");
    }
}

void write_vecs(std::ofstream& ofs, const std::vector<OpenMM::Vec3>& vecs, const int stride)
{
    for(std::size_t i = 0; i < vecs.size(); i += static_cast<std::size_t>(stride))
    {
        const double xyz[3] = {vecs[i][0], vecs[i][1], vecs[i][2]};
        ofs.write(reinterpret_cast<const char*>(xyz), sizeof(xyz));
    }
}

void run_eval(const Options& opt)
{
    if(opt.out.empty()) { throw std::runtime_error("[error] eval needs --out"); }

    const Model model = load_model(opt.input, opt.platform);
    OpenMM::VerletIntegrator integrator(0.001);
    auto context = make_context(*model.system, integrator, opt);

    std::vector<Snapshot> snapshots = make_snapshots(model);
    if(!opt.coords.empty()) { append_frames(snapshots, opt.coords, model.positions.size()); }

    std::string text = fmt::format(
        "# energies in kJ/mol. forces in kJ/mol/nm are in the .f64 file (raw double).\n"
        "input        = \"{}\"\n"
        "revision     = \"{}\"\n"
        "openmm       = \"{}\"\n"
        "platform     = \"{}\"\n"
        "particles    = {}\n"
        "force_stride = {}\n",
        opt.input, OPENCM_GIT_REVISION, OpenMM::Platform::getOpenMMVersion(),
        opt.platform, model.positions.size(), opt.stride);

    std::ofstream ofs(opt.out + ".f64", std::ios::binary);
    for(const auto& snapshot : snapshots)
    {
        context->setPositions(snapshot.positions);
        const Evaluation result = evaluate(*context, model);

        // integers are not floating point numbers in TOML, so always write an exponent
        text += fmt::format("\n[[snapshots]]\nname      = \"{}\"\ntotal     = {:.16e}\n"
                            "force_rms = {:.16e}\n[snapshots.terms]\n",
                            snapshot.name, result.total_energy, rms_norm(result.forces));
        for(const auto& [name, energy] : result.term_energies)
        {
            text += fmt::format("{:32s} = {:.16e}\n", "\"" + name + "\"", energy);
        }
        write_vecs(ofs, result.forces, opt.stride);
    }
    if(!ofs.good()) { throw std::runtime_error("[error] failed to write " + opt.out + ".f64"); }
    write_text(opt.out + ".toml", text);
}

void run_frames(const Options& opt)
{
    if(opt.out.empty()) { throw std::runtime_error("[error] frames needs --out"); }

    const Model model = load_model(opt.input, opt.platform);
    auto integrator = make_integrator(model, opt);
    auto context    = make_context(*model.system, *integrator, opt);
    start_md(*context, *integrator, model, opt);

    std::ofstream ofs(opt.out, std::ios::binary);
    for(int i = 0; i < opt.count; ++i)
    {
        integrator->step(opt.steps / opt.count);
        write_vecs(ofs, context->getState(OpenMM::State::Positions).getPositions(), 1);
    }
    check_temperature(*context, model);
    if(!ofs.good()) { throw std::runtime_error("[error] failed to write " + opt.out); }
}

void run_check(const Options& opt)
{
    const Model model = load_model(opt.input, opt.platform);
    auto integrator = make_integrator(model, opt);
    auto context    = make_context(*model.system, *integrator, opt);
    start_md(*context, *integrator, model, opt);

    std::vector<double>           max_force_errors, rms_force_errors;
    std::map<std::string, double> max_energy_errors;
    const std::string             header = json_header(opt, model, *context);
    for(int i = 0; i < opt.count; ++i)
    {
        integrator->step(opt.steps / opt.count);
        const Evaluation running = evaluate(*context, model);

        // The running context moves molecules into the periodic box. Do the same, because
        // coordinates far from the box have larger rounding errors.
        const OpenMM::State state = context->getState(
                OpenMM::State::Positions, model.system->usesPeriodicBoundaryConditions());
        OpenMM::Vec3 a, b, c;
        state.getPeriodicBoxVectors(a, b, c);

        OpenMM::VerletIntegrator fresh_integrator(0.001);
        auto fresh_context = make_context(*model.system, fresh_integrator, opt);
        fresh_context->setPeriodicBoxVectors(a, b, c);
        fresh_context->setPositions(state.getPositions());
        const Evaluation fresh = evaluate(*fresh_context, model);

        double max_diff = 0.0;
        std::vector<OpenMM::Vec3> diffs;
        for(std::size_t j = 0; j < fresh.forces.size(); ++j)
        {
            diffs.push_back(running.forces[j] - fresh.forces[j]);
            max_diff = std::max(max_diff, std::sqrt(diffs.back().dot(diffs.back())));
        }
        const double rms = rms_norm(fresh.forces);
        max_force_errors.push_back(max_diff / rms);
        rms_force_errors.push_back(rms_norm(diffs) / rms);
        for(const auto& [name, energy] : fresh.term_energies)
        {
            max_energy_errors[name] = std::max(max_energy_errors[name],
                                               std::abs(running.term_energies.at(name) - energy));
        }
        std::cerr << fmt::format("    {:3d}: force error relative to RMS force: max {:.2e}, rms {:.2e}\n",
                                 i + 1, max_force_errors.back(), rms_force_errors.back());
    }

    std::string out = "{\n" + header;
    out += "  \"max_force_error\": " + json_array(max_force_errors) + ",\n";
    out += "  \"rms_force_error\": " + json_array(rms_force_errors) + ",\n";
    out += "  \"max_energy_error_kJ_per_mol\": {";
    std::size_t num = 0;
    for(const auto& [name, error] : max_energy_errors)
    {
        out += fmt::format("{}\"{}\": {}", num++ == 0 ? "" : ", ", name, json_number(error));
    }
    write_text(opt.out, out + "}\n}\n");
}

// slope of the line fitted to (x, y), and the root mean square distance from the line
std::pair<double, double> fit_line(const std::vector<double>& xs, const std::vector<double>& ys)
{
    const double n = static_cast<double>(xs.size());
    double mean_x = 0.0, mean_y = 0.0;
    for(std::size_t i = 0; i < xs.size(); ++i) { mean_x += xs[i] / n; mean_y += ys[i] / n; }

    double sxx = 0.0, sxy = 0.0;
    for(std::size_t i = 0; i < xs.size(); ++i)
    {
        sxx += (xs[i] - mean_x) * (xs[i] - mean_x);
        sxy += (xs[i] - mean_x) * (ys[i] - mean_y);
    }
    const double slope = sxy / sxx;

    double residual = 0.0;
    for(std::size_t i = 0; i < xs.size(); ++i)
    {
        const double diff = ys[i] - mean_y - slope * (xs[i] - mean_x);
        residual += diff * diff / n;
    }
    return {slope, std::sqrt(residual)};
}

void run_nve(const Options& opt)
{
    const Model model = load_model(opt.input, opt.platform);
    const double num_particles = static_cast<double>(model.system->getNumParticles());

    std::string         header;
    std::vector<double> drifts, fluctuations;
    for(int run = 0; run < opt.repeat; ++run)
    {
        Options run_opt = opt;
        run_opt.seed += run;

        auto thermostat = make_integrator(model, run_opt);
        auto nvt        = make_context(*model.system, *thermostat, run_opt);
        start_md(*nvt, *thermostat, model, run_opt);
        const OpenMM::State start =
            nvt->getState(OpenMM::State::Positions | OpenMM::State::Velocities);

        OpenMM::VerletIntegrator integrator(thermostat->getStepSize());
        auto nve = make_context(*model.system, integrator, run_opt);
        nve->setPositions (start.getPositions());
        nve->setVelocities(start.getVelocities());
        header = json_header(opt, model, *nve);

        std::vector<double> times, energies; // [ns], [kJ/mol]
        for(int i = 0; i <= opt.count; ++i)
        {
            const OpenMM::State state = nve->getState(OpenMM::State::Energy);
            times   .push_back(state.getTime() * 1.0e-3);
            energies.push_back(state.getPotentialEnergy() + state.getKineticEnergy());
            if(i != opt.count) { integrator.step(opt.steps / opt.count); }
        }
        const auto [slope, residual] = fit_line(times, energies);
        drifts      .push_back(slope / num_particles);
        fluctuations.push_back(residual);
        std::cerr << fmt::format("    {:3d}: drift {:.3e} kJ/mol/ns/particle, fluctuation {:.3e} kJ/mol\n",
                                 run + 1, drifts.back(), fluctuations.back());
    }
    write_text(opt.out, "{\n" + header +
        "  \"drift_kJ_per_mol_ns_particle\": " + json_array(drifts) + ",\n"
        "  \"fluctuation_kJ_per_mol\": " + json_array(fluctuations) + "\n}\n");
}

void run_nvt(const Options& opt)
{
    const Model model = load_model(opt.input, opt.platform);

    std::string header;
    std::map<std::string, std::vector<double>> means; // of each run
    for(int run = 0; run < opt.repeat; ++run)
    {
        Options run_opt = opt;
        run_opt.seed += run;

        auto integrator = make_integrator(model, run_opt);
        auto context    = make_context(*model.system, *integrator, run_opt);
        header = json_header(opt, model, *context);
        start_md(*context, *integrator, model, run_opt);

        for(const auto& term : model.energy_terms) { means[term.first].push_back(0.0); }
        for(int i = 0; i < opt.count; ++i)
        {
            integrator->step(opt.steps / opt.count);
            for(const auto& [name, energy] : evaluate(*context, model).term_energies)
            {
                means.at(name).back() += energy / opt.count;
            }
        }
        std::cerr << fmt::format("    {:3d}: done\n", run + 1);
    }

    std::string terms;
    for(const auto& [name, energies] : means)
    {
        terms += fmt::format("{}    \"{}\": {}", terms.empty() ? "" : ",\n", name, json_array(energies));
    }
    write_text(opt.out, "{\n" + header + "  \"mean_energy_kJ_per_mol\": {\n" + terms + "\n  }\n}\n");
}

} // namespace

int main(int argc, char** argv)
{
    try
    {
        const Options opt = parse_options(argc, argv);

        OpenMM::Platform::loadPluginsFromDirectory(
                OPENAICG2PLUS_EXPAND_OPTION_STR(OPENMM_PLUGIN_DIR));

        if     (opt.command == "bench")  { run_bench (opt); }
        else if(opt.command == "eval")   { run_eval  (opt); }
        else if(opt.command == "frames") { run_frames(opt); }
        else if(opt.command == "check")  { run_check (opt); }
        else if(opt.command == "nve")    { run_nve   (opt); }
        else if(opt.command == "nvt")    { run_nvt   (opt); }
        else
        {
            print_usage();
            return 1;
        }
        return 0;
    }
    catch(const std::exception& e)
    {
        std::cerr << e.what() << std::endl;
        return 1;
    }
}
