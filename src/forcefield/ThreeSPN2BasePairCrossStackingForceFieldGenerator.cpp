#include "ThreeSPN2BasePairCrossStackingForceFieldGenerator.hpp"

#include <algorithm>
#include <utility>

namespace
{

// terms of the energy. One base pair term has both the donors A and T, or G and C.
const std::vector<std::pair<std::string, std::string>> bp_terms = {{"A", "T"}, {"G", "C"}};
const std::vector<std::pair<std::string, std::string>> cs_terms =
    {{"A", "T"}, {"T", "A"}, {"G", "C"}, {"C", "G"}};

// index of the term that has the base as the first one, starting from 1
double find_term(const std::vector<std::pair<std::string, std::string>>& terms,
                 const std::string& base)
{
    const auto found = std::find_if(terms.begin(), terms.end(),
            [&](const auto& term) { return term.first == base; });
    return found == terms.end() ? 0.0 : 1.0 + std::distance(terms.begin(), found);
}

std::string complement(const std::string& base)
{
    if     (base == "A") { return "T"; }
    else if(base == "T") { return "A"; }
    else if(base == "G") { return "C"; }
    else                 { return "G"; }
}

// The sum is zero only if the bases are complementary.
double base_code(const std::string& base)
{
    if     (base == "A") { return  1.0; }
    else if(base == "T") { return -1.0; }
    else if(base == "G") { return  2.0; }
    else                 { return -2.0; }
}

// Modulating function: 1 in |x| < pi/2, 1 - cos^2(x) in |x| < pi, and 0 outside
std::string modulation(const std::string& name, const std::string& x)
{
    return fmt::format(
        "{name} = max((1 - cos({x})^2) * step(pi + {x}) * step(pi - {x}),"
        "             step(pi/2 + {x}) * step(pi/2 - {x}));",
        fmt::arg("name", name), fmt::arg("x", x));
}

} // namespace

std::vector<std::string> ThreeSPN2BasePairCrossStackingForceFieldGenerator::term_names() const
{
    std::vector<std::string> names;
    for(const auto& [base, pair] : bp_terms)
    {
        names.push_back(fmt::format("{}BasePair ({}-{})", bp_name_, base, pair));
    }
    for(const auto& [base, pair] : cs_terms)
    {
        names.push_back(fmt::format("{}CrossStacking ({}-{})", cs_name_, base, pair));
    }
    return names;
}

// OpenMM divides donors and acceptors into blocks of 32. In two blocks, it calculates the
// pairs of the i-th donor and the (i + n)-th acceptor for all i at once, and skips n if all
// of these pairs are farther than the cutoff. If both strands of a duplex are in the same
// direction, the close pairs have similar n, and more of the others are skipped. So reverse
// every second strand.
std::vector<std::size_t> ThreeSPN2BasePairCrossStackingForceFieldGenerator::order_for_gpu() const
{
    std::vector<std::size_t> order;
    bool is_reversed = false;
    for(std::size_t first=0; first<nucleotides_.size(); )
    {
        std::size_t last = first + 1; // the beginning of the next strand
        while(last < nucleotides_.size() && has_prev(last)) { ++last; }

        for(std::size_t i=first; i<last; ++i) { order.push_back(i); }
        if(is_reversed) { std::reverse(order.begin() + first, order.end()); }

        is_reversed = !is_reversed;
        first       = last;
    }
    return order;
}

std::unique_ptr<OpenMM::Force> ThreeSPN2BasePairCrossStackingForceFieldGenerator::generate() const
{
    // Hinckley et al., J. Chem. Phys. (2013)
    //
    // Every nucleotide is both a donor and an acceptor.
    //
    //      donor            acceptor
    //    5'                        3'
    //    ^    /               \    |
    //    |    \    d1   a1    /    |     d1, a1: base
    //    |  d2 o -- o===o -- o a2  |     d2, a2: sugar
    //    |    /      \ /     \     |     d3    : base of the next nucleotide
    //    |   o        X       o    |     a3    : base of the previous nucleotide
    //    |    \      / \     /     |
    //    |     o -- o===o -- o     |     cross stacking is
    //    |    /    d3   a3   \     |       d1-a3 (sense) and a1-d3 (antisense)
    //    3'                        5'
    //
    const std::string potential_formula = fmt::format(
        "is_pair * (select({id}_term, delta({id}_term - {id}_bp_term), 1) * bp +"
        "           select({id}_term, delta({id}_term - {id}_cs_term), 1) * cs);"

        // complementary bases that are not close to each other in the same strand
        "is_pair  = delta({id}_dbase + {id}_abase) *"
        "           step(abs({id}_dindex - {id}_aindex) - {ignore_within} - 0.5);"

        // base pair, Eq. (9)
        "bp       = rep + 1/2*(1 + cos(phi - {id}_phi0))*fdt1*fdt2*attr;"
        "rep      = {id}_epsilon_BP * morse_BP * (1 - step(dr_BP));"
        "attr     = {id}_epsilon_BP * morse_BP * step(dr_BP) - {id}_epsilon_BP;"
        "morse_BP = (1 - exp(-{alpha_BP}*dr_BP))^2;"

        // cross stacking, Eq. (10). Both of the nucleotides need the neighbor
        "cs       = {id}_has_next * {id}_has_prev * fdt3 * (fdtS*attrS + fdtA*attrA)/2;"
        "attrS    = {id}_epsilon_S * (1 - exp(-{alpha_CS}*dr_S))^2 * step(dr_S) - {id}_epsilon_S;"
        "attrA    = {id}_epsilon_A * (1 - exp(-{alpha_CS}*dr_A))^2 * step(dr_A) - {id}_epsilon_A;"

        "{modulations}"
        "dt1      = {K_BP} * (t1 - {id}_t01);"
        "dt2      = {K_BP} * (t2 - {id}_t02);"
        "dt3      = {K_BP} * (t3 - {id}_t03);"
        "dtS      = {K_CS} * (angle(d2, d1, a3) - {id}_t0S);"
        "dtA      = {K_CS} * (angle(a2, a1, d3) - {id}_t0A);"
        "t3       = acos(min(max(cost3, -0.99), 0.99));"
        "cost3    = sin(t1)*sin(t2)*cos(phi) - cos(t1)*cos(t2);"
        "t1       = angle(d2, d1, a1);"
        "t2       = angle(a2, a1, d1);"
        "phi      = dihedral(d2, d1, a1, a2);"
        "dr_BP    = distance(d1, a1) - {id}_r0;"
        "dr_S     = distance(d1, a3) - {id}_r0S;"
        "dr_A     = distance(a1, d3) - {id}_r0A;"
        "pi       = 3.1415926535897932385;",
        fmt::arg("modulations",
            modulation("fdt1", "dt1") + modulation("fdt2", "dt2") + modulation("fdt3", "dt3") +
            modulation("fdtS", "dtS") + modulation("fdtA", "dtA")),
        fmt::arg("ignore_within", ignore_nucleotides_within_),
        fmt::arg("alpha_BP", alpha_BP_), fmt::arg("K_BP", K_BP_),
        fmt::arg("alpha_CS", alpha_CS_), fmt::arg("K_CS", K_CS_),
        fmt::arg("id", ffgen_id_));

    auto chbond_ff = std::make_unique<OpenMM::CustomHbondForce>(potential_formula);

    // set cutoff
    if(use_periodic_)
    {
        chbond_ff->setNonbondedMethod(OpenMM::CustomHbondForce::CutoffPeriodic);
    }
    else
    {
        chbond_ff->setNonbondedMethod(OpenMM::CustomHbondForce::CutoffNonPeriodic);
    }
    chbond_ff->setCutoffDistance(cutoff_);

    chbond_ff->addGlobalParameter(this->term_selector(), 0.0);

    for(const char* name : {"dbase", "dindex", "bp_term", "cs_term", "has_next",
                            "epsilon_BP", "r0", "t01", "t02", "phi0", "t03",
                            "epsilon_A", "r0A", "t0A"})
    {
        chbond_ff->addPerDonorParameter(fmt::format("{}_{}", ffgen_id_, name));
    }
    for(const char* name : {"abase", "aindex", "has_prev", "epsilon_S", "r0S", "t0S"})
    {
        chbond_ff->addPerAcceptorParameter(fmt::format("{}_{}", ffgen_id_, name));
    }

    // The difference of the numbers is the distance in the strand. It is larger
    // than ignore_nucleotides_within_ between different strands.
    std::vector<double> numbers;
    for(std::size_t i=0; i<nucleotides_.size(); ++i)
    {
        numbers.push_back((i == 0) ? 0.0 :
            numbers.back() + (has_prev(i) ? 1.0 : ignore_nucleotides_within_ + 1.0));
    }

    const std::vector<std::size_t> order = this->order_for_gpu();
    for(const std::size_t i : order)
    {
        const ThreeSPN2Nucleotide& nuc = nucleotides_[i];
        const std::string pair  = complement(nuc.base);
        const std::string bp    = nuc.base + pair;
        const double bp_term    = find_term(bp_terms, nuc.base); // 0 if the base is only an acceptor
        const double epsilon_BP = (bp_term != 0.0) ? epsilon_BP_.at(bp) : 0.0;

        // The sugar is a substitute for the neighbor. It is not used in the energy.
        std::vector<double> donor = {
            base_code(nuc.base), numbers[i], bp_term,
            find_term(cs_terms, nuc.base) + bp_terms.size(), (has_next(i) ? 1.0 : 0.0),
            epsilon_BP, r0_.at(bp), theta0_1_.at(bp), theta0_2_.at(bp), phi0_.at(bp),
            theta3_0_.at(bp)
        };
        std::vector<double> acceptor = {base_code(nuc.base), numbers[i], (has_prev(i) ? 1.0 : 0.0)};

        const auto add_cs = [this](std::vector<double>& params, const std::string& key)
        {
            params.insert(params.end(),
                {epsilon_CS_.at(key), r0_CS_.at(key), theta_CS_0_.at(key)});
        };
        add_cs(donor,    pair + (has_next(i) ? nucleotides_[i+1].base : nuc.base) + "3");
        add_cs(acceptor, pair + (has_prev(i) ? nucleotides_[i-1].base : nuc.base) + "5");

        chbond_ff->addDonor   (nuc.B, nuc.S, (has_next(i) ? nucleotides_[i+1].B : nuc.S), donor);
        chbond_ff->addAcceptor(nuc.B, nuc.S, (has_prev(i) ? nucleotides_[i-1].B : nuc.S), acceptor);
    }

    // Angles and distances are not defined in these pairs because they have the
    // same particle. The other ignored pairs are in the formula.
    std::vector<int> position(order.size()); // of the nucleotide in the lists
    for(std::size_t k=0; k<order.size(); ++k)
    {
        position[order[k]] = k;
    }
    for(std::size_t i=0; i<nucleotides_.size(); ++i)
    {
        chbond_ff->addExclusion(position[i], position[i]);
        if(has_next(i))
        {
            chbond_ff->addExclusion(position[i], position[i+1]);
        }
    }

    return chbond_ff;
}
