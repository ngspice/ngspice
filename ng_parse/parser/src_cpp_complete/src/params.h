// params.h - .param/.func parsing, a global parameter table, and substitution of
// {..}/'..' expressions.  The subcircuit expander uses the two parse functions;
// the table serves the CLI commands `resolve` and `getp`.
#ifndef NGPARSE_PARAMS_H
#define NGPARSE_PARAMS_H

#include "expr.h"
#include "reader.h"

#include <optional>
#include <string>
#include <string_view>
#include <unordered_map>
#include <unordered_set>
#include <vector>

namespace ngparse {

// One `name = rhs` or `name(args) = rhs`; rhs without its quotes or braces.
struct Assign {
    std::string name;
    std::optional<std::vector<std::string>> args;
    std::string rhs;
};

// All assignments in the text after `.param`, a model type, a device's nodes...
std::vector<Assign> parse_assignments(std::string_view text);

// The text after `.func`: `name(args) [=] body`.  args is always set.
std::optional<Assign> parse_func_def(std::string_view text);

struct UserFunc {
    std::vector<std::string> args; // lowercased
    ExprPtr body;
};
using FuncMap = std::unordered_map<std::string, UserFunc>;

// End of a {..} or '..' span opened at s[open]: the position of the closing
// delimiter, or s.size() if there is none.  Braces nest.
std::size_t span_end(std::string_view s, std::size_t open);

class ParamTable : public Env {
public:
    void collect(const std::vector<LogicalLine> &lines);
    std::size_t param_count() const { return raw_.size(); }
    Result<double> eval_str(std::string_view s) const;

    Result<double> var(const std::string &name) const override;
    std::optional<Result<double>> call_user(const std::string &name,
                                            const std::vector<double> &args) const override;

private:
    std::unordered_map<std::string, std::string> raw_; // the last definition wins
    FuncMap funcs_;
    mutable std::unordered_map<std::string, double> values_;
    mutable std::unordered_set<std::string> resolving_; // cycle guard
};

struct SubstStats {
    std::size_t total = 0, failed = 0;
};

// Replace every {expr} and 'expr' by its value.  One that cannot be evaluated is
// kept, for ngspice to deal with (v(), i(), ...).
std::string substitute_line(const Env &env, std::string_view line, SubstStats &stats);

} // namespace ngparse

#endif
