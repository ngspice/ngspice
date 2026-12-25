// subckt.h - subcircuit expansion with hierarchical parameter scoping.
//
// Turns the flattened cards into the flat, resolved deck for ngspice: X instances
// are expanded recursively, .if blocks evaluated, internal nodes renamed to
// `path.node`, local models to `path:model`, and {..}/'..' expressions folded to
// numbers.  What depends on the simulation (v(), i(), temper, time) or is a
// statistical draw (agauss(), ..) stays symbolic.
#ifndef NGPARSE_SUBCKT_H
#define NGPARSE_SUBCKT_H

#include "config.h"
#include "reader.h"

#include <string>
#include <vector>

namespace ngparse {

struct Expanded {
    std::vector<std::string> cards; // without the title
    // Parameters dropped because their expression cannot be resolved.  The device
    // or model then uses a default, so the result may be silently wrong.
    std::vector<std::string> drops;
};

Expanded expand_subckts(std::vector<LogicalLine> lines, const Config &cfg = {});

} // namespace ngparse

#endif
