#ifndef OPEN_AICG2_PLUS_FORCE_FIELD_GENERATOR_BASE_HPP
#define OPEN_AICG2_PLUS_FORCE_FIELD_GENERATOR_BASE_HPP

#include <OpenMM.h>

#include <memory>
#include <string>
#include <vector>

class ForceFieldGeneratorBase
{
  public:
    virtual ~ForceFieldGeneratorBase() = default;

    virtual std::unique_ptr<OpenMM::Force> generate() const = 0;
    virtual std::string                    name()     const = 0;

    // Names of the energy terms, which are written to the energy file. One force
    // can have several terms if it has a global parameter `term_selector` to
    // calculate only one of them: 1 means the first one, 2 the second one, and so
    // on. Its default must be 0, which means all of them.
    virtual std::vector<std::string> term_names()    const { return {this->name()}; }
    virtual std::string              term_selector() const { return ""; }
};

#endif // OPEN_AICG2_PLUS_FORCE_FIELD_GENERATOR_BASE_HPP
