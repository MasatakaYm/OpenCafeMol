#ifndef OPEN_AICG2_PLUS_3SPN2_NUCLEOTIDE_HPP
#define OPEN_AICG2_PLUS_3SPN2_NUCLEOTIDE_HPP

#include <cstddef>
#include <string>

struct ThreeSPN2Nucleotide
{
    std::size_t strand;
    std::size_t S, B; // indices of the sugar and the base
    std::string base; // "A", "T", "G" or "C"
};

inline bool operator==(const ThreeSPN2Nucleotide& lhs, const ThreeSPN2Nucleotide& rhs)
{
    return lhs.strand == rhs.strand && lhs.S == rhs.S && lhs.B == rhs.B && lhs.base == rhs.base;
}

#endif // OPEN_AICG2_PLUS_3SPN2_NUCLEOTIDE_HPP
