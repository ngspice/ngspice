// cards.h - the parts of subcircuit expansion that need no parameter scope:
// tokenizing cards, node counts per device, renaming, and whole-deck rewrites.
#ifndef NGPARSE_CARDS_H
#define NGPARSE_CARDS_H

#include "params.h"
#include "reader.h"

#include <cstddef>
#include <map>
#include <optional>
#include <string>
#include <string_view>
#include <unordered_map>
#include <unordered_set>
#include <utility>
#include <vector>

namespace ngparse {

using StrSet = std::unordered_set<std::string>;
using StrMap = std::unordered_map<std::string, std::string>;
using Cards = std::vector<std::string>;

// --- tokens -----------------------------------------------------------------

// Tokens before the first `name=value`, and the text from that name on.
std::pair<Cards, std::string_view> split_positional(std::string_view rest);
// Split at whitespace, keeping '..', ".." and {..} together.
Cards split_ws_keep_exprs(std::string_view s);
// A single identifier or quoted string, as opposed to an expression.
bool is_bare_word(std::string_view s);
// XSPICE tokenizer, as MIFgettok (xspice/mif/mifutil.c).
Cards mif_tokens(std::string_view s);
// Lowercased identifiers in an expression.
std::vector<std::string> ident_tokens(std::string_view s);
// `r=<value> rest` -> (value, rest)
std::optional<std::pair<std::string, std::string_view>> r_assignment(std::string_view assigns);

// --- device cards -----------------------------------------------------------

struct Role {
    enum Kind {
        Node, // node name, renamed prefix.node
        Inst, // controlling device, renamed v.prefix.vsen
        Poly, // POLY(dim) group, re-emitted in ngspice's spelling
        Drop, // nothing emitted
    } kind;
    std::size_t dim = 0; // Poly
};
// What the leading positional tokens of a device card are.  The rest is value,
// model name, flags.
std::vector<Role> dev_roles(char first, const Cards &positional);

std::string rename_inst(std::string_view name, std::string_view prefix);
std::string map_node(std::string_view n, const StrMap &ports, std::string_view prefix,
                     const StrSet &globals);
// Rename the nodes in every v(..) of an .ic/.nodeset card.
std::string rename_vnode_args(std::string_view line, const StrMap &ports,
                              std::string_view prefix, const StrSet &globals);
// Power of a subckt's `scale` that a geometry parameter takes, 0 if none.
int geo_power(std::string_view name);

// --- subckt definitions, conditionals, binning ------------------------------

struct SubcktDef {
    Cards ports;
    std::vector<std::pair<std::string, std::string>> defaults;
    Cards body;
    bool declares(std::string_view param) const;
};
// Scoped name (`outer/inner`) -> definition.  Ordered, so that walking all
// definitions is reproducible.
using DefMap = std::map<std::string, SubcktDef>;

// Remove PSpice's `PARAMS:` keyword (inpcom.c::inp_fix_params, every dialect).
std::string strip_params_kw(std::string_view line);

// Move every .subckt block of `cards`, nested ones too, into `defs`; returns the
// remaining cards.
Cards extract_subckts(Cards cards, const std::string &path, DefMap &defs);

// Cards of the active .if/.elseif/.else branches.  A condition that cannot be
// evaluated is false.
std::vector<std::string_view> resolve_conditionals(const Cards &body, const Env &env);
// A lone `=` in a condition is a comparison.
std::string normalize_eq(std::string_view cond);

// Names of all .model cards, for `nch.1` also the base name `nch`.
StrSet collect_models(const std::vector<std::string_view> &cards);

struct BinDef {
    std::string name;
    double lmin, lmax, wmin, wmax;
};
const BinDef *select_bin(const std::vector<BinDef> &bins, double l, double w, double nf,
                         double scale);
// Binned models not matching the instance geometry.  A set without a matching
// bin is left complete.
StrSet bins_to_drop(const std::vector<std::string_view> &cards, const Env &env, double l,
                    double w, double nf, double scale);

// Value of `scale` on an .option card.
std::optional<std::string> scale_option(const Cards &cards);

// --- deck rewrites ----------------------------------------------------------

// Before expansion: behavioral E/G sources, every dialect.
void split_behavioral_eg(std::vector<LogicalLine> &lines);
// Before expansion, PSpice: AKO models, positional area of D and Q.
void pspice_line_rewrites(std::vector<LogicalLine> &lines);
// On the flat deck, PSpice: TABLE(), VSWITCH, thermal model parameters.
Cards pspice_rewrites(Cards cards);
// On the flat deck: opt-in removal of dangling R/C.
Cards reduce_dangling_passives(Cards cards, const StrSet &globals);
// On the flat deck: remove models no device refers to; returns their names.
StrSet prune_unused_models(Cards &cards);

} // namespace ngparse

#endif
