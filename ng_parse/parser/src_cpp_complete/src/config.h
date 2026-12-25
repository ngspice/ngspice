// config.h - run configuration: the core count and the compatibility dialect.
#ifndef NGPARSE_CONFIG_H
#define NGPARSE_CONFIG_H

#include <cstddef>

namespace ngparse {

// Which input dialect to emulate when emitting the flat deck.
//
// ngparse replaces ngspice's expansion front end, so ngspice's own pspice_compat
// pass (inpcompat.c), which runs per included file, never sees our output.  In
// Pspice mode we apply those conversions ourselves.  The mode is not visible in
// the deck (it is `ngbehavior`, set in spinit), so the C glue passes it in.
enum class Compat { Default, Pspice };

struct Config {
    // Worker threads for subcircuit expansion.  The output does not depend on it.
    std::size_t cores = 1;
    Compat compat = Compat::Default;
    // Remove dangling two-terminal R/C (see reduce_dangling_passives).
    bool topo_reduce = false;

    bool is_pspice() const { return compat == Compat::Pspice; }
};

} // namespace ngparse

#endif
