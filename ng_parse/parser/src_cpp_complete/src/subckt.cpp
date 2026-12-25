// subckt.cpp - subcircuit expansion, see subckt.h.
#include "subckt.h"
#include "cards.h"
#include "util.h"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <deque>
#include <exception>
#include <thread>

namespace ngparse {

namespace {

// Partial evaluation result: a number, or an expression with everything folded
// that can be.
struct Part {
    bool is_const;
    double v;
    std::string s;
    static Part num(double v) { return {true, v, {}}; }
    static Part sym(std::string s) { return {false, 0.0, std::move(s)}; }
    bool is(double x) const { return is_const && v == x; }
    std::string str() const { return is_const ? fmt_num(v) : s; }
};
using PartMap = std::unordered_map<std::string, Part>;
using NumMap = std::unordered_map<std::string, double>;

const PartMap kNoArgs;
constexpr int kMaxDepth = 60;       // parameter/function inlining
constexpr int kMaxNesting = 100;    // subckt instances
constexpr sv kMcTag = "ngpmc__";    // starts the names of frozen draws

// --- scopes -------------------------------------------------------------------

std::optional<Result<double>> call_func(const FuncMap &funcs, const Env &caller,
                                        const std::string &name, const std::vector<double> &args);

// Arguments of a user function, in front of the caller's scope.
class ArgEnv : public Env {
public:
    ArgEnv(const Env &caller, const FuncMap &funcs, NumMap args)
        : caller_(caller), funcs_(funcs), args_(std::move(args)) {}
    Result<double> var(const std::string &name) const override {
        auto it = args_.find(key(name));
        return it != args_.end() ? Result<double>(it->second) : caller_.var(name);
    }
    std::optional<Result<double>> call_user(const std::string &name,
                                            const std::vector<double> &args) const override {
        return call_func(funcs_, *this, name, args);
    }

private:
    const Env &caller_;
    const FuncMap &funcs_;
    NumMap args_;
};

std::optional<Result<double>> call_func(const FuncMap &funcs, const Env &caller,
                                        const std::string &name,
                                        const std::vector<double> &args) {
    auto it = funcs.find(key(name));
    if (it == funcs.end())
        return std::nullopt;
    const UserFunc &f = it->second;
    if (f.args.size() != args.size())
        return Result<double>::fail("function `" + name + "` called with " +
                                    std::to_string(args.size()) + " args");
    NumMap bound;
    for (std::size_t i = 0; i < args.size(); i++)
        bound[f.args[i]] = args[i];
    return eval(*f.body, ArgEnv(caller, funcs, std::move(bound)));
}

// The parameters of one subckt instance (or the global ones, if parent is null).
// Definitions are evaluated on demand, in the scope that contains them.  All keys
// are lowercase.  Used by one thread only; a parent outlives its children.
class Scope : public Env {
public:
    Scope(const FuncMap &funcs, const Scope *parent, std::string path, NumMap bound)
        : funcs(funcs), parent(parent), path(std::move(path)), bound(std::move(bound)) {}

    void define(sv name, std::string rhs) { raw_[key(name)] = {std::move(rhs), {}, false}; }

    Result<double> var(const std::string &name) const override {
        const std::string k = key(name);
        for (const Scope *s = this; s; s = s->parent) {
            if (auto b = s->bound.find(k); b != s->bound.end())
                return b->second;
            if (auto d = s->raw_.find(k); d != s->raw_.end())
                return s->eval_def(k, d->second);
        }
        return Result<double>::fail("unknown parameter `" + name + "`");
    }
    std::optional<Result<double>> call_user(const std::string &name,
                                            const std::vector<double> &args) const override {
        return call_func(funcs, *this, name, args);
    }

    // The innermost definition of k as an expression, nullptr if there is none or
    // it does not parse.  Numbers bound by an instance are not considered.
    ExprPtr definition(const std::string &k) const {
        for (const Scope *s = this; s; s = s->parent)
            if (auto d = s->raw_.find(k); d != s->raw_.end())
                return d->second.parsed();
        return nullptr;
    }
    // The scope defining k; nullptr if k is a number bound by an instance.
    const Scope *owner_of(const std::string &k) const {
        for (const Scope *s = this; s; s = s->parent) {
            if (s->bound.count(k))
                return nullptr;
            if (s->raw_.count(k))
                return s;
        }
        return nullptr;
    }

    const FuncMap &funcs;
    const Scope *const parent;
    const std::string path; // of the instance
    const NumMap bound;     // instance parameters, evaluated in the parent scope

    // Partial evaluation results.  Without this cache deep parameter chains take
    // exponential time.  Valid because a scope has exactly one node map and prefix.
    mutable PartMap partial_cache;
    // Statistical parameters of this instance -> name of the .param card with
    // its draw.
    mutable StrMap frozen;

private:
    struct Def {
        std::string text;
        mutable ExprPtr ast;
        mutable bool tried;
        ExprPtr parsed() const {
            if (!tried) {
                tried = true;
                if (auto e = parse(text))
                    ast = *e;
            }
            return ast;
        }
    };
    Result<double> eval_def(const std::string &k, const Def &d) const {
        if (auto v = values_.find(k); v != values_.end())
            return v->second;
        ExprPtr e = d.parsed();
        if (!e)
            return Result<double>::fail("parameter `" + k + "` is not an expression");
        if (!resolving_.insert(k).second)
            return Result<double>::fail("cyclic parameter `" + k + "`");
        auto r = eval(*e, *this);
        resolving_.erase(k);
        if (r)
            values_.emplace(k, *r);
        return r;
    }

    std::unordered_map<std::string, Def> raw_;
    mutable NumMap values_;
    mutable StrSet resolving_; // cycle guard
};

// --- statistical and runtime expressions ----------------------------------------

bool is_draw(sv func) {
    return func == "agauss" || func == "gauss" || func == "aunif" || func == "unif" ||
           func == "limit";
}

// Does the text contain a statistical function call?
bool has_draw(const std::string &low) {
    return contains(low, "gauss(") || contains(low, "unif(") || contains(low, "limit(");
}
bool rhs_has_draw(sv s) { return has_draw(to_lower(s)); }

// Must the simulator evaluate this expression?  Otherwise a remaining name is
// just an unresolved parameter.
bool has_runtime(sv s) {
    const std::string low = to_lower(s);
    for (sv w : {"v(", "i(", "temper", "time", "hertz", "ddt(", "sdt(", "pwl("})
        if (contains(low, w))
            return true;
    return has_draw(low);
}

// Does it depend on a simulation quantity other than a draw?  Then it cannot
// become a top-level .param.
bool has_sim_runtime(sv s) {
    static const StrSet words = {"temper", "time", "hertz", "v", "i", "ddt", "sdt", "pwl"};
    for (const auto &id : ident_tokens(s))
        if (words.count(id))
            return true;
    return false;
}

// Identifies one instance's draw of a parameter.  The path is hashed (FNV-1a) to
// give a plain identifier that cannot spell a keyword such as `time`.
std::string mc_name(sv path, sv name) {
    std::uint64_t h = 0xcbf29ce484222325u;
    for (char c : path) {
        h ^= static_cast<unsigned char>(c);
        h *= 0x100000001b3u;
    }
    char hex[17];
    std::snprintf(hex, sizeof hex, "%016llx", static_cast<unsigned long long>(h));
    return cat({kMcTag, hex, "_", name});
}

// Global parameters that are (transitively) a statistical draw and are used by
// another global parameter: the shared process variation of all devices.
StrSet compute_global_shared(const StrMap &raw) {
    std::unordered_map<std::string, std::vector<std::string>> ids;
    StrSet stat, used;
    for (const auto &[n, rhs] : raw) {
        auto &v = ids[n] = ident_tokens(rhs);
        if (rhs_has_draw(rhs))
            stat.insert(n);
        for (const auto &id : v)
            if (id != n)
                used.insert(id);
    }
    for (bool added = true; added;) {
        added = false;
        for (const auto &[n, v] : ids)
            if (!stat.count(n) && std::any_of(v.begin(), v.end(), [&](const std::string &id) {
                    return stat.count(id) != 0;
                }))
                added = stat.insert(n).second;
    }
    StrSet out;
    for (const auto &n : stat)
        if (used.count(n))
            out.insert(n);
    return out;
}

const char *op_text(BinOp op) {
    switch (op) {
    case BinOp::Add: return "+";
    case BinOp::Sub: return "-";
    case BinOp::Mul: return "*";
    case BinOp::Div: return "/";
    case BinOp::Rem: return "%";
    case BinOp::Pow: return "**";
    case BinOp::Eq: return "==";
    case BinOp::Ne: return "!=";
    case BinOp::Lt: return "<";
    case BinOp::Gt: return ">";
    case BinOp::Le: return "<=";
    case BinOp::Ge: return ">=";
    case BinOp::And: return "&&";
    case BinOp::Or: return "||";
    }
    return "";
}

// Tail of a behavioral resistor, as ngspice's transformation uses it.
struct ResistorTail {
    std::string tc, m;
    bool noisy = false;
};
ResistorTail split_resistor_params(sv assigns) {
    std::string tc1, tc2;
    ResistorTail r;
    for (sv tok : split_ws(assigns)) {
        std::size_t eq = tok.find('=');
        if (eq == npos)
            continue;
        std::string k = key(tok.substr(0, eq));
        sv v = tok.substr(eq + 1);
        if (k == "tc1")
            tc1 = cat({" tc1=", v});
        else if (k == "tc2")
            tc2 = cat({" tc2=", v});
        else if (k == "m")
            r.m = cat({" m=", v});
        else if (k == "noisy" || k == "noise")
            r.noisy = parse_f64(v).value_or(0.0) != 0.0;
    }
    if (!tc1.empty())
        r.tc = tc1 + tc2;
    return r;
}

// --- expander -------------------------------------------------------------------

// Everything the workers share; constant during expansion.
struct Shared {
    Config cfg;
    Cards top; // cards outside of any .subckt
    DefMap defs;
    FuncMap funcs;
    StrSet globals; // .global nodes
    StrMap global_raw; // global parameters
    // Shared process draws, see compute_global_shared.  They are emitted once as
    // .param cards and referred to by name, so that ngspice draws each once for
    // all devices.  Inlining them would give every device its own draw.
    StrSet global_shared;
    std::vector<std::pair<std::string, std::string>> global_shared_defs; // in deck order
    // `.option scale`, used in model binning.  Not to be confused with a subckt
    // parameter `scale`, which scales the geometry in that subckt.
    double option_scale = 1.0;

    Shared(std::vector<LogicalLine> lines, const Config &cfg);
    void define_globals(Scope &root) const {
        for (const auto &[n, rhs] : global_raw)
            root.define(n, rhs);
    }
};

Shared::Shared(std::vector<LogicalLine> lines, const Config &config) : cfg(config) {
    if (cfg.is_pspice())
        pspice_line_rewrites(lines);
    split_behavioral_eg(lines);
    Cards cards;
    cards.reserve(lines.size());
    for (auto &l : lines)
        cards.push_back(std::move(l.text));
    top = extract_subckts(std::move(cards), "", defs);

    std::vector<std::pair<std::string, std::string>> params;
    auto collect = [&](const Cards &from, bool global) {
        auto add_func = [&](const Assign &f) {
            auto body = parse(f.rhs);
            if (!body || (!global && funcs.count(key(f.name))))
                return;
            UserFunc u{{}, *body};
            for (const auto &a : *f.args)
                u.args.push_back(key(a));
            funcs[key(f.name)] = std::move(u);
        };
        for (const auto &line : from) {
            std::string k = kw(line);
            if (k == ".param") {
                for (auto &a : parse_assignments(trim_start(line).substr(6))) {
                    if (a.args)
                        add_func(a);
                    else if (global)
                        params.emplace_back(std::move(a.name), std::move(a.rhs));
                }
            } else if (k == ".func") {
                if (auto f = parse_func_def(trim_start(line).substr(5)))
                    add_func(*f);
            } else if (k == ".global" && global) {
                auto toks = split_ws(line);
                for (std::size_t i = 1; i < toks.size(); i++)
                    globals.insert(key(toks[i]));
            }
        }
    };
    collect(top, true);
    // Functions defined in subckts are visible everywhere, after the global ones.
    for (const auto &d : defs)
        collect(d.second.body, false);

    // Predefined parameters; the deck may override them.  PDK stress expressions
    // refer to `scale`; the others are those of ngspice's pspice_compat.
    global_raw["scale"] = scale_option(top).value_or("1");
    if (cfg.is_pspice()) {
        global_raw["temp"] = "temper";
        global_raw["vt"] = "(temper + 273.15) * 8.6173303e-5";
        global_raw["gmin"] = "1e-12";
    }
    for (const auto &[n, rhs] : params)
        global_raw[key(n)] = rhs;

    global_shared = compute_global_shared(global_raw);
    for (const auto &p : params)
        if (global_shared.count(key(p.first)))
            global_shared_defs.push_back(p);

    Scope root(funcs, nullptr, "", {});
    define_globals(root);
    option_scale = root.var("scale").value_or(1.0);
}

struct Drop {
    std::string context; // device or model
    std::string message;
};

// Where a card is expanded.
struct Ctx {
    const Scope &scope;
    const StrMap &ports; // subckt port -> node of the caller
    const std::string &prefix; // instance path, empty at top level
};

// Properties of the subckt instance being expanded.
struct Frame {
    StrSet models;     // defined in this body
    StrSet drop_bins;  // binned models not matching the geometry
    double mult = 1.0; // accumulated instance multiplicity
    double geo_scale = 1.0; // the subckt's `scale` parameter
    std::string def_path;
};

class Expansion {
public:
    Expansion(const Expansion &) = delete;
    explicit Expansion(const Shared &shared)
        : sh_(shared), root_(shared.funcs, nullptr, "", {}) {
        sh_.define_globals(root_);
    }

    void run(const sv *cards, std::size_t n, const StrSet &models);
    Cards global_shared_cards() const;

    Cards out;
    std::vector<Drop> drops;
    // Frozen draws (name, rhs) in order of dependency.  HSPICE evaluates a subckt
    // parameter once per instance, so if it is a draw, all expressions in the
    // instance must see the same value.  Inlining `agauss()` at each use would
    // destroy that correlation, so it becomes a .param card of its own.
    // mutable: partial() leaves the deck alone but registers draws.
    mutable std::vector<std::pair<std::string, std::string>> mc_cards;

private:
    void card(sv line, const Ctx &cx, const Frame &fr);
    void expand_x(sv line, const Ctx &cx, const Frame &fr);
    void device(sv line, const Ctx &cx, const Frame &fr);
    bool behavioral_resistor(sv inst, sv rest, const Ctx &cx);
    std::string a_device(sv inst, sv rest, const Ctx &cx, const Frame &fr) const;
    std::string model(sv line, const Ctx &cx);
    const SubcktDef *find_def(sv name, std::string path, std::string &full) const;

    Part partial(const Expr &e, const Ctx &cx, const PartMap &args, int depth) const;
    Part partial_var(const std::string &name, const Ctx &cx, const PartMap &args,
                     int depth) const;
    Part partial_call(const Expr &e, const Ctx &cx, const PartMap &args, int depth) const;
    bool keeps(const std::string &s) const;
    std::string subst_exprs(sv line, const Ctx &cx) const;
    std::string assignments(sv text, const Ctx &cx, double mult, double geo_scale,
                            const std::string &context);
    std::string node(sv n, const Ctx &cx) const {
        return map_node(n, cx.ports, cx.prefix, sh_.globals);
    }

    const Shared &sh_;
    Scope root_;
    int nesting_ = 0;
};

void Expansion::run(const sv *cards, std::size_t n, const StrSet &models) {
    const StrMap ports;
    const std::string prefix;
    const Ctx cx{root_, ports, prefix};
    Frame fr;
    fr.models = models;
    bool in_control = false; // a command script, passed on verbatim
    for (std::size_t i = 0; i < n; i++) {
        std::string k = kw(cards[i]);
        if (k == ".control")
            in_control = true;
        if (in_control || k == ".endc")
            out.emplace_back(cards[i]);
        else
            card(cards[i], cx, fr);
        if (k == ".endc")
            in_control = false;
    }
}

void Expansion::card(sv line, const Ctx &cx, const Frame &fr) {
    if (line.empty())
        return;
    const std::string k = kw(line);
    if (k == ".param") {
        // Subckt parameters are folded into the devices.  Global ones are kept for
        // .control scripts and numparam.
        if (cx.prefix.empty())
            out.emplace_back(line);
        return;
    }
    if (k == ".ends" || k == ".eom" || k == ".subckt")
        return;
    if (k == ".model") {
        if (!fr.drop_bins.count(key(nth_token(line, 1))))
            out.push_back(model(line, cx));
        return;
    }
    for (sv w : {".if", ".elseif", ".else", ".endif"})
        if (starts_with(k, w))
            return; // done by resolve_conditionals
    if (k == ".ic" || k == ".nodeset") {
        out.push_back(
            subst_exprs(rename_vnode_args(line, cx.ports, cx.prefix, sh_.globals), cx));
        return;
    }
    if (starts_with(k, ".")) {
        out.push_back(subst_exprs(line, cx));
        return;
    }
    if (lower(line[0]) == 'x')
        expand_x(line, cx, fr);
    else
        device(line, cx, fr);
}

// Lexical lookup: the definition in the innermost enclosing subckt wins.
const SubcktDef *Expansion::find_def(sv name, std::string path, std::string &full) const {
    const std::string n = key(name);
    for (;;) {
        full = path.empty() ? n : path + "/" + n;
        if (auto it = sh_.defs.find(full); it != sh_.defs.end())
            return &it->second;
        if (path.empty())
            return nullptr;
        std::size_t p = path.rfind('/');
        path.resize(p == npos ? 0 : p);
    }
}

void Expansion::expand_x(sv line, const Ctx &cx, const Frame &fr) {
    if (nesting_ > kMaxNesting) {
        out.push_back(cat({"* ngparse: recursion limit at ", line}));
        return;
    }
    // `params:` is dropped, see inpcom.c::inp_fix_params
    const std::string card = strip_params_kw(line);
    auto [inst, rest] = split_once_ws(card);
    auto [positional, assigns] = split_positional(rest);
    if (positional.empty())
        return;
    Frame sub;
    const SubcktDef *def = find_def(positional.back(), fr.def_path, sub.def_path);
    if (!def) {
        out.push_back(subst_exprs(line, cx));
        return;
    }
    positional.pop_back();

    // Instance parameters are evaluated in the caller's scope.
    NumMap bound;
    std::vector<std::pair<std::string, std::string>> unresolved;
    for (auto &a : parse_assignments(assigns)) {
        auto e = parse(a.rhs);
        auto v = e ? eval(**e, cx.scope) : Result<double>(0.0);
        if (v)
            bound[key(a.name)] = *v;
        else
            unresolved.emplace_back(std::move(a.name), std::move(a.rhs));
    }
    auto number = [&](const char *n) -> std::optional<double> {
        auto it = bound.find(n);
        return it == bound.end() ? std::nullopt : std::optional<double>(it->second);
    };
    const auto l = number("l"), w = number("w");
    const double nf = number("nf").value_or(1.0);
    // If the subckt declares `m` it is an ordinary parameter.  Otherwise it is the
    // multiplicity of the instance, which applies to all devices inside.
    sub.mult = fr.mult;
    if (!def->declares("m")) {
        sub.mult *= number("m").value_or(1.0);
        bound.erase("m");
    }

    const std::string prefix =
        cx.prefix.empty() ? std::string(inst) : cat({cx.prefix, ".", inst});
    Scope scope(sh_.funcs, &cx.scope, prefix, std::move(bound));
    for (const auto &[n, rhs] : def->defaults)
        scope.define(n, rhs);
    for (auto &[n, rhs] : unresolved)
        scope.define(n, std::move(rhs));
    for (const auto &c : def->body) // before use, for forward references
        if (kw(c) == ".param")
            for (auto &a : parse_assignments(trim_start(c).substr(6)))
                if (!a.args)
                    scope.define(a.name, std::move(a.rhs));

    StrMap ports;
    for (std::size_t i = 0; i < def->ports.size() && i < positional.size(); i++)
        ports[key(def->ports[i])] = node(positional[i], cx);

    // HSPICE element scale.  Applies to this body only, not to nested subckts.
    if (def->declares("scale"))
        sub.geo_scale = scope.var("scale").value_or(1.0);
    const auto active = resolve_conditionals(def->body, scope);
    sub.models = collect_models(active);
    if (l && w)
        sub.drop_bins = bins_to_drop(active, scope, *l, *w, nf, sh_.option_scale);
    const Ctx inner{scope, ports, prefix};
    nesting_++;
    for (sv c : active)
        this->card(c, inner, sub);
    nesting_--;
}

std::string Expansion::model(sv line, const Ctx &cx) {
    auto [name, r1] = split_first(trim_start(line).substr(6));
    // The type ends at whitespace or `(`: `d(is=1)` is `d (is=1)`.
    sv rest = trim_start(r1);
    std::size_t te = std::min({find_ws(rest), rest.find('('), rest.size()});
    sv type = rest.substr(0, te), params = trim(rest.substr(te));
    auto inner = strip_pair(params, '(', ')');
    sv body = trim(inner.value_or(params));
    const std::string newname =
        cx.prefix.empty() ? std::string(name) : cat({cx.prefix, ":", name});
    // Leading keywords without `=` are flags and must survive: dropping `nchan`
    // in `.model M VDMOS nchan ..` would flip the polarity.
    std::size_t split = body.size();
    if (std::size_t eq = body.find('='); eq != npos) {
        sv head = trim_end(body.substr(0, eq)); // ends with the parameter's name
        split = 0;
        for (std::size_t i = 0; i < head.size(); i++)
            if (std::size_t n = ws_at(head, i))
                split = i + n;
    }
    std::string text(trim_end(body.substr(0, split)));
    // A model has no connections, so v(port) in it is not mapped to a node.
    static const StrMap no_ports;
    const Ctx mx{cx.scope, no_ports, cx.prefix};
    std::string resolved = assignments(body.substr(split), mx, 1.0, 1.0, newname);
    if (!text.empty() && !resolved.empty())
        text += ' ';
    text += resolved;
    return cat({".model ", newname, " ", type, " ", inner ? "(" : "", text, inner ? ")" : ""});
}

void Expansion::device(sv line, const Ctx &cx, const Frame &fr) {
    auto [inst, rest] = split_once_ws(line);
    const char first = inst.empty() ? '?' : inst[0];
    const char f = lower(first);
    if (f == 'a') {
        out.push_back(a_device(inst, rest, cx, fr));
        return;
    }
    if (f == 'r' && behavioral_resistor(inst, rest, cx))
        return;
    if (f == 'e' || f == 'g') {
        // `E n+ n- TABLE {ctrl} = (x0,y0) ..`: neither nodes nor assignments follow.
        auto t = split_ws(rest);
        if (t.size() > 2 && ieq(t[2], "table")) {
            std::size_t tail = to_lower(rest).find("table") + 5;
            out.push_back(cat({rename_inst(inst, cx.prefix), " ", node(t[0], cx), " ",
                               node(t[1], cx), " TABLE", subst_exprs(rest.substr(tail), cx)}));
            return;
        }
    }
    auto [positional, assigns] = split_positional(rest);
    const auto roles = dev_roles(first, positional);

    Cards toks;
    if (cx.prefix.empty()) {
        toks.emplace_back(inst);
    } else {
        std::string letter;
        push_latin1(letter, first);
        toks.push_back(cat({letter, ".", cx.prefix, ".", inst}));
    }
    for (std::size_t i = 0; i < roles.size(); i++) {
        switch (roles[i].kind) {
        case Role::Node: toks.push_back(node(positional[i], cx)); break;
        case Role::Inst: toks.push_back(rename_inst(positional[i], cx.prefix)); break;
        // the spelling subckt.c writes and ENHtranslate_poly reads
        case Role::Poly: toks.push_back("POLY( " + std::to_string(roles[i].dim) + " )"); break;
        case Role::Drop: break;
        }
    }
    for (std::size_t i = roles.size(); i < positional.size(); i++) {
        std::string &t = positional[i];
        if (fr.models.count(key(t))) {
            // First of all a model name: `1n4002` is not the number 1e-9.
            toks.push_back(cx.prefix.empty() ? t : cat({cx.prefix, ":", t}));
            continue;
        }
        if (t.find_first_of("{}'\"") == npos) {
            if (auto e = parse(t)) {
                Part p = partial(**e, cx, kNoArgs, 0);
                if (p.is_const)
                    t = fmt_num(p.v);
            }
        }
        toks.push_back(std::move(t)); // expressions are left for subst_exprs
    }
    std::string card = subst_exprs(join(toks, " "), cx);
    std::string tail = assignments(assigns, cx, fr.mult, fr.geo_scale, toks[0]);
    if (!tail.empty())
        card += " " + tail;
    out.push_back(std::move(card));
}

// `R n1 n2 {eq}` or `R n1 n2 R={eq}` with a runtime equation becomes a B source,
// with `noisy=1` also a noise B/R/V triple, like in ngspice's inpcom.c.  ngspice
// does that before the expansion, so the new devices derive their names from the
// local one (b.x1.br1, node x1.r1_3).  Leaving it to ngspice would give other
// names, another matrix order and, in sensitive circuits, another solution.
bool Expansion::behavioral_resistor(sv inst, sv rest, const Ctx &cx) {
    auto [positional, assigns] = split_positional(rest);
    if (positional.size() < 2)
        return false;
    std::string value;
    if (positional.size() > 2) {
        value = positional[2];
    } else if (auto r = r_assignment(assigns)) {
        value = r->first;
        assigns = r->second;
    }
    if (value.find_first_of("{'\"") == npos)
        return false;
    const std::string resolved = subst_exprs(value, cx);
    sv eq = trim(resolved);
    if (auto a = strip_pair(eq, '\'', '\''))
        eq = *a;
    else if (auto b = strip_pair(eq, '{', '}'))
        eq = *b;
    eq = trim(eq);
    if (!has_runtime(eq))
        return false;

    const std::string n1 = node(positional[0], cx), n2 = node(positional[1], cx);
    const ResistorTail t =
        split_resistor_params(assignments(assigns, cx, 1.0, 1.0, std::string(inst)));
    auto dev = [&](sv letter, sv suffix) {
        std::string name = cat({letter, inst, suffix});
        return cx.prefix.empty() ? name : cat({letter, ".", cx.prefix, ".", name});
    };
    out.push_back(cat({dev("b", ""), " ", n1, " ", n2, " i=v(", n1, ",", n2, ")/(", eq, ")", t.tc,
                       t.m, " reciproctc=1 reciprocm=0"}));
    if (t.noisy) {
        const std::string sense = dev("v", "_3");
        const std::string n3 = cat({cx.prefix, cx.prefix.empty() ? "" : ".", inst, "_3"});
        out.push_back(cat({dev("b", "_1"), " ", n1, " ", n2, " i=i(", sense, ")/sqrt(", eq, ")"}));
        out.push_back(cat({dev("r", "_2"), " ", n3, " 0 1.0", t.tc}));
        out.push_back(cat({sense, " ", n3, " 0 0"}));
    }
    return true;
}

// XSPICE code model.  As in subckt.c the last token is the model name, all others
// are connections; expressions are not substituted.
std::string Expansion::a_device(sv inst, sv rest, const Ctx &cx, const Frame &fr) const {
    const Cards toks = mif_tokens(rest);
    Cards res{rename_inst(inst, cx.prefix)};
    bool vnam = false;
    std::size_t i = 0;
    while (i + 1 < toks.size()) {
        const std::string &t = toks[i++];
        if (t == "[" || t == "]" || t == "~") {
            res.push_back(t);
        } else if (t == "%") { // port type; %vnam names a V source
            const std::string &type = toks[i++];
            vnam = ieq(type, "vnam");
            res.push_back("%" + type);
        } else { // only one token after %vnam is a source, as in ngspice
            res.push_back(vnam ? rename_inst(t, cx.prefix) : node(t, cx));
            vnam = false;
        }
    }
    if (!toks.empty()) {
        const std::string &m = toks.back();
        res.push_back(fr.models.count(key(m)) && !cx.prefix.empty() ? cat({cx.prefix, ":", m})
                                                                    : m);
    }
    return join(res, " ");
}

// Must a symbolic result be kept?  If it is evaluated by ngspice, or refers to a
// draw by name.
bool Expansion::keeps(const std::string &s) const {
    if (has_runtime(s) || contains(s, kMcTag))
        return true;
    if (sh_.global_shared.empty())
        return false;
    for (const auto &id : ident_tokens(s))
        if (sh_.global_shared.count(id))
            return true;
    return false;
}

Part Expansion::partial_var(const std::string &name, const Ctx &cx, const PartMap &args,
                            int depth) const {
    const std::string k = key(name);
    if (auto a = args.find(k); a != args.end())
        return a->second;
    if (sh_.global_shared.count(k))
        return Part::sym(name);
    // With function arguments around, the result may depend on them.
    const bool cacheable = args.empty();
    if (cacheable)
        if (auto c = cx.scope.partial_cache.find(k); c != cx.scope.partial_cache.end())
            return c->second;

    // A parameter with a value may still depend on a draw, directly or through
    // other parameters; its value is then only the nominal one.  And one without a
    // value usually depends on temper or v().  Look at the definition for both.
    const auto value = cx.scope.var(name);
    Part res = value ? Part::num(*value) : Part::sym(name);
    if (depth < kMaxDepth) {
        if (ExprPtr def = cx.scope.definition(k)) {
            Part p = partial(*def, cx, args, depth + 1);
            if (!value || (!p.is_const && keeps(p.s)))
                res = std::move(p);
        }
    }
    // A draw in a subckt parameter happens once per instance, see mc_cards.  A
    // global one is drawn at each reference, as in HSPICE.
    if (!res.is_const && rhs_has_draw(res.s) && !has_sim_runtime(res.s)) {
        const Scope *owner = cx.scope.owner_of(k);
        if (owner && owner->parent) {
            auto [it, isnew] = owner->frozen.try_emplace(k);
            if (isnew) {
                it->second = mc_name(owner->path, k);
                mc_cards.emplace_back(it->second, res.s);
            }
            res = Part::sym(it->second);
        }
    }
    if (cacheable)
        cx.scope.partial_cache.insert_or_assign(k, res);
    return res;
}

Part Expansion::partial_call(const Expr &e, const Ctx &cx, const PartMap &args,
                             int depth) const {
    const std::string name = key(e.name);
    if (name == "v" || name == "i") {
        // v() has nodes, i() devices.  `v(1)` is the node "1", not a number.
        Cards names;
        for (const auto &a : e.args) {
            if (a->kind == Expr::Kind::Var)
                names.push_back(name == "i" ? rename_inst(a->name, cx.prefix)
                                            : node(a->name, cx));
            else if (a->kind == Expr::Kind::Num && std::isfinite(a->num) && a->num >= 0.0 &&
                     a->num == std::trunc(a->num))
                names.push_back(node(std::to_string(to_i64(a->num)), cx));
            else
                names.push_back(partial(*a, cx, args, depth).str());
        }
        return Part::sym(cat({name, "(", join(names, ","), ")"}));
    }

    std::vector<Part> parts;
    bool all_const = true;
    for (const auto &a : e.args) {
        parts.push_back(partial(*a, cx, args, depth));
        all_const = all_const && parts.back().is_const;
    }
    const std::size_t n = parts.size();
    if (depth < kMaxDepth) { // inline user functions
        auto f = sh_.funcs.find(name);
        if (f != sh_.funcs.end() && f->second.args.size() == n) {
            PartMap bound;
            for (std::size_t i = 0; i < n; i++)
                bound.insert_or_assign(f->second.args[i], parts[i]);
            return partial(*f->second.body, cx, bound, depth + 1);
        }
    }
    const bool ps = sh_.cfg.is_pspice();
    const bool clamp = ps && name == "limit" && n == 3; // PSpice, not a draw
    if (all_const && (clamp || !is_draw(name))) {
        std::vector<double> vals;
        for (const auto &p : parts)
            vals.push_back(p.v);
        if (auto r = eval_builtin(name, vals); r && *r)
            return Part::num(**r);
    }
    Cards s;
    for (const auto &p : parts)
        s.push_back(p.str());
    // Functions unknown to ngspice's B source are replaced by native ones, as in
    // inpcompat.c.
    if (clamp)
        return Part::sym(cat({"ternary_fcn(", s[1], ">", s[2], ",max(min(", s[0], ",", s[1], "),",
                              s[2], "),max(min(", s[0], ",", s[2], "),", s[1], "))"}));
    if (name == "if" && n == 3)
        return Part::sym("ternary_fcn(" + join(s, ",") + ")");
    if (ps && name == "pwr" && n == 2)
        return Part::sym(cat({"pow(", s[0], ",", s[1], ")"}));
    if (ps && name == "pwrs" && n == 2)
        return Part::sym(cat({"(sgn(", s[0], ")*pow(", s[0], ",", s[1], "))"}));
    if (ps && name == "stp" && n == 1)
        return Part::sym(cat({"u(", s[0], ")"}));
    if (ps && name == "int" && n == 1)
        return Part::sym(cat({"(sgn(", s[0], ")*floor(abs(", s[0], ")))"}));
    return Part::sym(cat({name, "(", join(s, ","), ")"}));
}

// Fold parameters and constants, inline user functions, rename the nodes in v()
// and i(), and keep everything else.  `args` are bound function arguments.
Part Expansion::partial(const Expr &e, const Ctx &cx, const PartMap &args, int depth) const {
    switch (e.kind) {
    case Expr::Kind::Num:
        return Part::num(e.num);
    case Expr::Kind::Str:
        return Part::sym(cat({"\"", e.name, "\""}));
    case Expr::Kind::Var:
        return partial_var(e.name, cx, args, depth);
    case Expr::Kind::Call:
        return partial_call(e, cx, args, depth);
    case Expr::Kind::Unary: {
        Part x = partial(*e.args[0], cx, args, depth);
        if (x.is_const)
            return Part::num(e.un == UnOp::Neg ? -x.v : e.un == UnOp::Pos ? x.v : x.v == 0.0);
        const char *op = e.un == UnOp::Neg ? "-" : e.un == UnOp::Pos ? "+" : "!";
        return Part::sym(cat({op, "(", x.s, ")"}));
    }
    case Expr::Kind::Binary: {
        Part a = partial(*e.args[0], cx, args, depth);
        Part b = partial(*e.args[1], cx, args, depth);
        if (a.is_const && b.is_const)
            return Part::num(eval_binop(e.bin, a.v, b.v));
        // A term switched off by a literal 0 (mismatch flags) is gone, including
        // its draw, which would otherwise advance ngspice's random sequence.
        if (e.bin == BinOp::Mul && (a.is(0.0) || b.is(0.0)))
            return Part::num(0.0);
        // numparam does not accept a sign after an operator: `a+(-b)`
        std::string rhs = b.str();
        if (rhs[0] == '-' || rhs[0] == '+')
            rhs = "(" + rhs + ")";
        return Part::sym(cat({"(", a.str(), op_text(e.bin), rhs, ")"}));
    }
    case Expr::Kind::Ternary: {
        Part c = partial(*e.args[0], cx, args, depth);
        if (c.is_const)
            return partial(*e.args[c.v != 0.0 ? 1 : 2], cx, args, depth);
        std::string t = partial(*e.args[1], cx, args, depth).str();
        std::string f = partial(*e.args[2], cx, args, depth).str();
        return Part::sym(cat({"((", c.s, ") ? (", t, ") : (", f, "))"}));
    }
    }
    return Part::num(0.0);
}

// Partially evaluate every {..} and '..' in a line.
std::string Expansion::subst_exprs(sv line, const Ctx &cx) const {
    std::string res;
    res.reserve(line.size());
    for (std::size_t i = 0; i < line.size(); i++) {
        const char c = line[i];
        if (c != '{' && c != '\'') {
            push_latin1(res, c);
            continue;
        }
        const std::size_t e = span_end(line, i);
        std::string text(line.substr(i + 1, e - i - 1));
        i = e;
        if (auto ast = parse(text)) {
            Part p = partial(**ast, cx, kNoArgs, 0);
            if (p.is_const) {
                res += fmt_num(p.v);
                continue;
            }
            text = std::move(p.s);
        }
        res += c;
        res += text;
        res += c == '{' ? '}' : c;
    }
    return res;
}

// Evaluate `name=value` parameters of a device or model.
std::string Expansion::assignments(sv text, const Ctx &cx, double mult, double geo_scale,
                                   const std::string &context) {
    Cards res;
    bool saw_m = false;
    for (const auto &a : parse_assignments(text)) {
        const std::string k = key(a.name);
        auto e = parse(a.rhs);
        if (!e) { // a literal such as version=3.3.0
            res.push_back(a.name + "=" + a.rhs);
            continue;
        }
        // `m` takes the instance multiplicity, geometry the subckt's scale.
        double factor = 1.0;
        bool scaled = false;
        if (k == "m") {
            saw_m = true;
            factor = mult;
            scaled = mult != 1.0;
        } else if (int p = geo_power(k)) {
            factor = powi(geo_scale, p);
            scaled = geo_scale != 1.0;
        }
        Part p = partial(**e, cx, kNoArgs, 0);
        if (p.is_const) {
            res.push_back(a.name + "=" + fmt_num(p.v * factor));
        } else if (keeps(p.s)) {
            if (scaled)
                p.s = cat({"(", p.s, ")*", fmt_num(factor)});
            res.push_back(cat({a.name, "={", p.s, "}"}));
        } else if (is_bare_word(p.s)) {
            // A keyword or string value (mfg=acme).  If it is a misspelled
            // parameter, ngspice will complain.
            res.push_back(a.name + "=" + a.rhs);
        } else {
            // Dropping it leaves the default in place: never do that silently.
            sv where = cx.prefix.empty() ? sv("<top>") : sv(cx.prefix);
            drops.push_back({context, cat({where, " ", context, ": ", a.name, "=",
                                           debug_str(a.rhs), " (unresolved: ", debug_str(p.s),
                                           ")"})});
            if (std::getenv("NGPARSE_DEBUG_DROP"))
                std::fprintf(stderr, "ngparse DROP: prefix=%s %s=%s -> unresolved %s\n",
                             debug_str(cx.prefix).c_str(), a.name.c_str(),
                             debug_str(a.rhs).c_str(), debug_str(p.s).c_str());
        }
    }
    if (!saw_m && mult != 1.0)
        res.push_back("m=" + fmt_num(mult));
    return join(res, " ");
}

// The .param cards of the shared process draws.
Cards Expansion::global_shared_cards() const {
    const StrMap ports;
    const std::string prefix;
    const Ctx cx{root_, ports, prefix};
    Cards res;
    for (const auto &[name, rhs] : sh_.global_shared_defs) {
        auto e = parse(rhs);
        res.push_back(
            cat({".param ", name, "=", e ? partial(**e, cx, kNoArgs, 0).str() : rhs}));
    }
    return res;
}

// The .param cards of those frozen draws that the deck still refers to.
Cards mc_param_cards(const std::vector<std::pair<std::string, std::string>> &mc,
                     const Cards &cards) {
    Cards res;
    if (mc.empty())
        return res;
    StrSet used;
    auto mark = [&](const std::string &text) {
        if (contains(text, kMcTag))
            for (auto &t : ident_tokens(text))
                if (starts_with(t, kMcTag))
                    used.insert(std::move(t));
    };
    for (const auto &c : cards)
        mark(c);
    for (std::size_t i = mc.size(); i-- > 0;) // later draws may use earlier ones
        if (used.count(mc[i].first))
            mark(mc[i].second);
    // Two cards each: ngspice turns a .param containing a draw into a function,
    // drawing at every reference, but evaluates one that refers to it only once.
    for (const auto &[name, rhs] : mc) {
        if (!used.count(name))
            continue;
        res.push_back(cat({".param ", name, "_d=", rhs}));
        res.push_back(cat({".param ", name, "=", name, "_d"}));
    }
    return res;
}

// Up to `parts` consecutive ranges of cards.  Never cuts a .control block.
std::vector<std::pair<std::size_t, std::size_t>> partition(const std::vector<sv> &cards,
                                                           std::size_t parts) {
    std::vector<std::pair<std::size_t, std::size_t>> res;
    const std::size_t target = (cards.size() + parts - 1) / parts;
    std::size_t start = 0;
    bool in_control = false;
    for (std::size_t i = 0; i < cards.size(); i++) {
        std::string k = kw(cards[i]);
        if (k == ".control")
            in_control = true;
        if (k == ".endc")
            in_control = false;
        if (!in_control && i + 1 - start >= target && res.size() + 1 < parts) {
            res.emplace_back(start, i + 1);
            start = i + 1;
        }
    }
    if (start < cards.size())
        res.emplace_back(start, cards.size());
    return res;
}

} // namespace

Expanded expand_subckts(std::vector<LogicalLine> lines, const Config &cfg) {
    const Shared shared(std::move(lines), cfg);
    Expansion main(shared);
    {
        Scope root(shared.funcs, nullptr, "", {});
        shared.define_globals(root);
        const auto active = resolve_conditionals(shared.top, root);
        const StrSet models = collect_models(active);
        const std::size_t cores = std::max<std::size_t>(cfg.cores, 1);
        if (cores == 1 || shared.top.size() / 2 < cores) {
            main.run(active.data(), active.size(), models);
        } else {
            // Top-level cards expand independently, so give every thread a range
            // of them and concatenate the results in order.
            const auto ranges = partition(active, cores);
            std::deque<Expansion> work; // not movable
            for (std::size_t i = 0; i < ranges.size(); i++)
                work.emplace_back(shared);
            std::vector<std::exception_ptr> errors(ranges.size());
            std::vector<std::thread> threads;
            auto job = [&](std::size_t i) {
                try {
                    work[i].run(active.data() + ranges[i].first,
                                ranges[i].second - ranges[i].first, models);
                } catch (...) {
                    errors[i] = std::current_exception();
                }
            };
            for (std::size_t i = 0; i < ranges.size(); i++) {
                try {
                    threads.emplace_back(job, i);
                } catch (const std::exception &) {
                    job(i); // no more threads available
                }
            }
            for (auto &t : threads)
                t.join();
            for (auto &e : errors)
                if (e)
                    std::rethrow_exception(e);
            auto append = [](auto &to, auto &from) {
                to.insert(to.end(), std::make_move_iterator(from.begin()),
                          std::make_move_iterator(from.end()));
            };
            for (auto &w : work) {
                append(main.out, w.out);
                append(main.drops, w.drops);
                append(main.mc_cards, w.mc_cards);
            }
        }
    }

    Cards cards = std::move(main.out);
    if (cfg.topo_reduce) // first, as it may leave models unused
        cards = reduce_dangling_passives(std::move(cards), shared.globals);
    const StrSet pruned = prune_unused_models(cards);
    if (cfg.is_pspice())
        cards = pspice_rewrites(std::move(cards));

    // New cards go to the very front (the title is not in the list): any later
    // position may be inside of a .control block.
    Expanded res;
    res.cards = main.global_shared_cards();
    for (auto &c : mc_param_cards(main.mc_cards, cards))
        res.cards.push_back(std::move(c));
    if (cfg.is_pspice()) // the definitions pspice_compat would add
        res.cards.insert(
            res.cards.end(),
            {".param temp = 'temper'", ".param vt = '(temper + 273.15) * 8.6173303e-5'",
             ".param gmin = 1e-12",
             ".func limit(x, a, b) { ternary_fcn(a > b, max(min(x, a), b), max(min(x, b), a)) }",
             ".func pwr(x, a) { pow(x, a) }", ".func pwrs(x, a) { sgn(x) * pow(x, a) }",
             ".func stp(x) { u(x) }", ".func if(a, b, c) {ternary_fcn( a , b , c )}",
             ".func int(x) { sgn(x)*floor(abs(x)) }"});
    res.cards.insert(res.cards.end(), std::make_move_iterator(cards.begin()),
                     std::make_move_iterator(cards.end()));
    for (auto &d : main.drops)
        if (!pruned.count(key(d.context)))
            res.drops.push_back(std::move(d.message));
    return res;
}

} // namespace ngparse
