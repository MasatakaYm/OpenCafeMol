// Check energies and forces of whole models on the Reference platform, which
// uses double precision.
//
// The expected values in test/golden were written before the force fields were
// optimized, by
//
//     opencm_perf eval <input> --platform Reference --out test/golden/<name>
//
// Write them again only if a change is meant to change energies or forces.

#include "tools/ModelEvaluation.hpp"

#include <OpenMM.h>
#include <gtest/gtest.h>
#include <toml.hpp>

#include <algorithm>
#include <cmath>
#include <fstream>
#include <map>
#include <string>
#include <tuple>
#include <vector>

namespace
{

const std::string source_dir = OPENCM_SOURCE_DIR;

double norm(const OpenMM::Vec3& v) { return std::sqrt(v.dot(v)); }

std::vector<OpenMM::Vec3> read_forces(std::ifstream& ifs, const std::size_t num)
{
    std::vector<OpenMM::Vec3> forces;
    for(std::size_t i = 0; i < num; ++i)
    {
        double xyz[3];
        ifs.read(reinterpret_cast<char*>(xyz), sizeof(xyz));
        forces.emplace_back(xyz[0], xyz[1], xyz[2]);
    }
    return forces;
}

// name of a test from the path of its input file
std::string test_name(const std::string& path)
{
    std::string name = path.substr(path.rfind('/') + 1);
    name = name.substr(0, name.rfind('.'));
    std::replace_if(name.begin(), name.end(), [](char c) { return !std::isalnum(c); }, '_');
    return name;
}

} // namespace

// ---------------------------------------------------------------------------

// name of the files in test/golden, and the value of `nonbonded` in the input file.
// The key is not written if the value is empty.
class GoldenTest : public testing::TestWithParam<std::tuple<std::string, std::string>> {};

TEST_P(GoldenTest, EnergiesAndForces)
{
    constexpr double tolerance = 1.0e-8; // relative

    const auto [name, nonbonded] = GetParam();
    const std::string path   = source_dir + "/test/golden/" + name;
    const toml::value golden = toml::parse(path + ".toml");
    const auto&       frames = toml::find<toml::array>(golden, "snapshots");
    const std::size_t stride = toml::find<std::size_t>(golden, "force_stride");
    std::ifstream force_file(path + ".f64", std::ios::binary);

    const std::string input = source_dir + "/" + toml::find<std::string>(golden, "input");
    const Model model = nonbonded.empty() ? load_model(input) : [&, &nonbonded = nonbonded]() {
        toml::value data = toml::parse(input);
        data.at("simulator")["nonbonded"] = nonbonded;
        return load_model(data);
    }();
    const std::vector<Snapshot> snapshots = make_snapshots(model);
    ASSERT_EQ(frames.size(), snapshots.size());

    OpenMM::VerletIntegrator integrator(0.001);
    OpenMM::Context context(*model.system, integrator,
                            OpenMM::Platform::getPlatformByName("Reference"));

    for(std::size_t i = 0; i < snapshots.size(); ++i)
    {
        SCOPED_TRACE("structure " + snapshots[i].name);
        ASSERT_EQ(toml::find<std::string>(frames[i], "name"), snapshots[i].name);

        context.setPositions(snapshots[i].positions);
        const Evaluation result = evaluate(context, model);

        const auto expected = toml::find<std::map<std::string, double>>(frames[i], "terms");
        ASSERT_EQ(result.term_energies.size(), expected.size());
        for(const auto& [name, energy] : expected)
        {
            ASSERT_EQ(result.term_energies.count(name), 1u) << "no energy term " << name;
            EXPECT_NEAR(result.term_energies.at(name), energy,
                        tolerance * std::max(std::abs(energy), 1.0)) << name;
        }

        const std::size_t num_forces = (result.forces.size() + stride - 1) / stride;
        const std::vector<OpenMM::Vec3> expected_forces = read_forces(force_file, num_forces);
        ASSERT_TRUE(force_file.good());

        // show only the worst particle
        double      max_error = 0.0;
        std::size_t worst     = 0;
        for(std::size_t j = 0; j < num_forces; ++j)
        {
            const double error = norm(result.forces[j * stride] - expected_forces[j]);
            if(!(error <= max_error)) { max_error = error; worst = j * stride; } // true for NaN
        }
        const double force_rms = toml::find<double>(frames[i], "force_rms");
        EXPECT_LE(max_error, tolerance * std::max(force_rms, 1.0)) << "force on particle " << worst;
    }
}

const auto golden_test_name = [](const auto& info)
{
    const auto& [name, nonbonded] = info.param;
    return nonbonded.empty() ? name : name + "_" + nonbonded;
};

INSTANTIATE_TEST_SUITE_P(Models, GoldenTest, testing::Combine(
        testing::Values(
            "sh3_AICG2plus", "flexible_local_all_types",
            "dna_3SPN2", "dna_3SPN2C", "dna_3SPN2_localize", "dna_3SPN2C_localize",
            "nucleosome_1kx5", "POPC_flat_membrane_128", "FUS_100_HPS"),
        testing::Values("", "direct", "neighborlist")),
    golden_test_name);

INSTANTIATE_TEST_SUITE_P(GenesisModels, GoldenTest, testing::Combine(
        testing::Values("1SRL_genesis"), testing::Values("")),
    golden_test_name);

// ---------------------------------------------------------------------------

toml::value& find_global_ff(toml::value& data, const std::string& interaction)
{
    for(auto& ff : data.at("forcefields").at(0).at("global").as_array())
    {
        if(toml::find<std::string>(ff, "interaction") == interaction) { return ff; }
    }
    throw std::runtime_error("no " + interaction);
}

TEST(ExcludedVolume, WithoutParticles)
{
    toml::value data = toml::parse(source_dir + "/sample/toml_input/sh3_AICG2+.toml");
    toml::value& exv = find_global_ff(data, "Pair");
    ASSERT_EQ(toml::find<std::string>(exv, "potential"), "ExcludedVolume");
    exv.at("parameters") = toml::array{};

    const Model model = load_model(data);
    OpenMM::VerletIntegrator integrator(0.001);
    OpenMM::Context context(*model.system, integrator,
                            OpenMM::Platform::getPlatformByName("Reference"));
    context.setPositions(model.positions);
    EXPECT_EQ(evaluate(context, model).term_energies.at("ExcludedVolume"), 0.0);
}

// ---------------------------------------------------------------------------

// Base pair and cross stacking of 3SPN2 are usually calculated by one force. Other
// inputs need ten forces.

int count_hbond_forces(const OpenMM::System& system)
{
    int num = 0;
    for(int i = 0; i < system.getNumForces(); ++i)
    {
        num += dynamic_cast<const OpenMM::CustomHbondForce*>(&system.getForce(i)) != nullptr;
    }
    return num;
}

class BasePairCrossStackingTest : public testing::TestWithParam<const char*> {};

TEST_P(BasePairCrossStackingTest, OneForceIsSameAsTenForces)
{
    constexpr double tolerance = 1.0e-10; // relative

    toml::value data = toml::parse(source_dir + "/" + GetParam());
    const Model merged = load_model(data);

    // Define an empty base pair in addition, which cannot be merged.
    toml::value empty = find_global_ff(data, "3SPN2BasePair");
    empty.at("parameters") = toml::array{};
    data.at("forcefields").at(0).at("global").push_back(empty);
    const Model separate = load_model(data);

    // The empty ones are for two kinds of pairs.
    ASSERT_EQ(count_hbond_forces(*separate.system), count_hbond_forces(*merged.system) + 9 + 2);

    OpenMM::Platform& platform = OpenMM::Platform::getPlatformByName("Reference");
    OpenMM::VerletIntegrator integrator1(0.001), integrator2(0.001);
    OpenMM::Context context1(*merged  .system, integrator1, platform);
    OpenMM::Context context2(*separate.system, integrator2, platform);
    for(const auto& snapshot : make_snapshots(merged))
    {
        SCOPED_TRACE("structure " + snapshot.name);
        context1.setPositions(snapshot.positions);
        context2.setPositions(snapshot.positions);
        const Evaluation result   = evaluate(context1, merged);
        const Evaluation expected = evaluate(context2, separate);

        ASSERT_EQ(result.term_energies.size(), expected.term_energies.size());
        for(const auto& [name, energy] : expected.term_energies)
        {
            EXPECT_NEAR(result.term_energies.at(name), energy,
                        tolerance * std::max(std::abs(energy), 1.0)) << name;
        }
        double max_error = 0.0;
        for(std::size_t i = 0; i < expected.forces.size(); ++i)
        {
            max_error = std::max(max_error, norm(result.forces[i] - expected.forces[i]));
        }
        EXPECT_LE(max_error, tolerance * std::max(rms_norm(expected.forces), 1.0));
    }
}

INSTANTIATE_TEST_SUITE_P(Models, BasePairCrossStackingTest, testing::Values(
        "sample/toml_input/dna_3SPN2.toml",
        "sample/toml_input/dna_3SPN2C.toml",
        "sample/toml_input/nucleosome_1kx5.toml"),
    [](const auto& info) { return test_name(info.param); });

TEST(BasePairCrossStacking, MergedOnlyIfPossible)
{
    const toml::value data = toml::parse(source_dir + "/sample/toml_input/dna_3SPN2.toml");
    EXPECT_EQ(count_hbond_forces(*load_model(data).system), 1);

    // ignored pairs are different
    toml::value changed = data;
    find_global_ff(changed, "3SPN2BasePair").at("ignore").at("particles_within").at("nucleotide") = 2;
    EXPECT_EQ(count_hbond_forces(*load_model(changed).system), 10);

    // nucleotides are different
    changed = data;
    find_global_ff(changed, "3SPN2CrossStacking").at("parameters").as_array().pop_back();
    EXPECT_EQ(count_hbond_forces(*load_model(changed).system), 10);

    // no cross stacking
    changed = data;
    auto& ffs = changed.at("forcefields").at(0).at("global").as_array();
    ffs.erase(std::find_if(ffs.begin(), ffs.end(), [](const toml::value& ff) {
        return toml::find<std::string>(ff, "interaction") == "3SPN2CrossStacking"; }));
    EXPECT_EQ(count_hbond_forces(*load_model(changed).system), 2);
}

// ---------------------------------------------------------------------------

class GradientTest : public testing::TestWithParam<const char*> {};

// The force of each term must be the gradient of its energy. Compare the slope
// of the energy along a random direction.
TEST_P(GradientTest, ForceIsGradientOfEnergy)
{
    constexpr double tolerance = 1.0e-5; // relative to the force
    constexpr double step      = 1.0e-5; // [nm]

    const Model model = load_model(source_dir + "/" + GetParam());
    const std::vector<Snapshot> snapshots = make_snapshots(model);

    OpenMM::VerletIntegrator integrator(0.001);
    OpenMM::Context context(*model.system, integrator,
                            OpenMM::Platform::getPlatformByName("Reference"));

    // random displacements of the perturbed structure
    std::vector<OpenMM::Vec3> direction;
    double length = 0.0;
    for(std::size_t i = 0; i < model.positions.size(); ++i)
    {
        direction.push_back(snapshots.at(2).positions[i] - snapshots.at(0).positions[i]);
        length += direction.back().dot(direction.back());
    }
    for(auto& d : direction) { d /= std::sqrt(length); }

    const auto energy_at = [&](const Snapshot& snapshot, const double shift, const int groups)
    {
        std::vector<OpenMM::Vec3> positions = snapshot.positions;
        for(std::size_t i = 0; i < positions.size(); ++i) { positions[i] += direction[i] * shift; }
        context.setPositions(positions);
        return context.getState(OpenMM::State::Energy, false, groups).getPotentialEnergy();
    };

    for(const std::size_t i : {1, 3}) // perturbed and compressed
    {
        SCOPED_TRACE("structure " + snapshots.at(i).name);
        for(const auto& [name, term] : model.energy_terms)
        {
            const int groups = 1 << term.group_id;
            term.select(context);
            context.setPositions(snapshots[i].positions);
            const auto forces = context.getState(OpenMM::State::Forces, false, groups).getForces();

            double slope = 0.0, scale = 0.0;
            for(std::size_t j = 0; j < forces.size(); ++j)
            {
                slope -= forces[j].dot(direction[j]);
                scale += forces[j].dot(forces[j]);
            }
            const double numerical = (energy_at(snapshots[i],  step, groups) -
                                      energy_at(snapshots[i], -step, groups)) / (2.0 * step);
            EXPECT_NEAR(numerical, slope, tolerance * std::max(std::sqrt(scale), 1.0)) << name;
            term.select_all(context);
        }
    }
}

INSTANTIATE_TEST_SUITE_P(Models, GradientTest, testing::Values(
        "sample/toml_input/sh3_AICG2+.toml",
        "sample/toml_input/dna_3SPN2.toml",
        "sample/toml_input/dna_3SPN2C.toml",
        "sample/toml_input/dna_3SPN2_localize.toml",
        "sample/toml_input/nucleosome_1kx5.toml",
        "sample/toml_input/POPC_flat_membrane_128.toml",
        "test/input/flexible_local_all_types.toml",
        "test/input/dna_3SPN2C_localize.toml"),
    [](const auto& info) { return test_name(info.param); });
