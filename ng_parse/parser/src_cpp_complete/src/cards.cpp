// cards.cpp - scope-free card handling, see cards.h.
#include "cards.h"
#include "util.h"

#include <algorithm>

namespace ngparse {

// --- tokens -----------------------------------------------------------------

std::pair<Cards, sv> split_positional(sv rest) {
    int depth = 0;
    char q = 0;
    std::size_t split = rest.size();
    for (std::size_t i = 0; i < rest.size(); i++) {
        char c = rest[i];
        if (q) {
            if (c == q)
                q = 0;
        } else if (c == '\'' || c == '"') {
            q = c;
        } else if (c == '(' || c == '{') {
            depth++;
        } else if (c == ')' || c == '}') {
            depth--;
        } else if (c == '=' && depth == 0) {
            // back up over the parameter's name
            while (i > 0 && is_byte_ws(rest[i - 1]))
                i--;
            while (i > 0 && is_ident(rest[i - 1]))
                i--;
            split = i;
            break;
        }
    }
    return {split_ws_keep_exprs(rest.substr(0, split)), rest.substr(split)};
}

Cards split_ws_keep_exprs(sv s) {
    Cards toks;
    const std::size_t n = s.size();
    std::size_t i = 0;
    for (;;) {
        while (i < n && is_byte_ws(s[i]))
            i++;
        if (i >= n)
            return toks;
        const std::size_t start = i;
        char q = 0;
        int brace = 0;
        for (; i < n; i++) {
            char c = s[i];
            if (q) {
                if (c == q)
                    q = 0;
            } else if (c == '\'' || c == '"') {
                q = c;
            } else if (c == '{') {
                brace++;
            } else if (c == '}') {
                if (brace > 0)
                    brace--;
            } else if (brace == 0 && is_byte_ws(c)) {
                break;
            }
        }
        toks.emplace_back(s.substr(start, i - start));
    }
}

bool is_bare_word(sv s) {
    s = trim(s);
    if (s.size() >= 2 && s.front() == '"' && s.back() == '"')
        return true;
    if (s.empty() || !(is_alpha(s[0]) || s[0] == '_'))
        return false;
    return std::all_of(s.begin(), s.end(), [](char c) { return is_ident(c) || c == '.'; });
}

Cards mif_tokens(sv s) {
    // delimiters are dropped, `< > [ ] ~ %` are tokens of their own
    auto delim = [&](std::size_t i) -> std::size_t {
        return sv("=(),").find(s[i]) != npos ? 1 : ws_at(s, i);
    };
    auto single = [&](std::size_t i) { return sv("<>[]~%").find(s[i]) != npos; };
    Cards out;
    std::size_t i = 0;
    while (i < s.size()) {
        if (std::size_t d = delim(i)) {
            i += d;
        } else if (single(i)) {
            out.emplace_back(1, s[i++]);
        } else if (s[i] == '"') {
            std::size_t e = std::min(s.find('"', i + 1), s.size());
            out.emplace_back(s.substr(i + 1, e - i - 1));
            i = e + 1;
        } else {
            std::size_t st = i;
            while (i < s.size() && !delim(i) && !single(i) && s[i] != '"')
                i++;
            out.emplace_back(s.substr(st, i - st));
        }
    }
    return out;
}

std::vector<std::string> ident_tokens(sv s) {
    std::vector<std::string> out;
    for (std::size_t i = 0; i < s.size();) {
        if (!is_alpha(s[i]) && s[i] != '_') {
            i++;
            continue;
        }
        std::size_t st = i;
        while (i < s.size() && is_ident(s[i]))
            i++;
        out.push_back(key(s.substr(st, i - st)));
    }
    return out;
}

std::optional<std::pair<std::string, sv>> r_assignment(sv assigns) {
    sv v = trim_start(assigns);
    if (v.empty() || lower(v[0]) != 'r')
        return std::nullopt;
    v = trim_start(v.substr(1));
    if (!starts_with(v, "="))
        return std::nullopt;
    v = trim_start(v.substr(1));
    Cards toks = split_ws_keep_exprs(v);
    if (toks.empty() || !starts_with(v, toks[0]))
        return std::nullopt;
    return std::make_pair(toks[0], v.substr(toks[0].size()));
}

// Type token of a model card: ends at whitespace or `(`.
static std::pair<sv, sv> split_type(sv s) {
    s = trim_start(s);
    std::size_t e = std::min({find_ws(s), s.find('('), s.size()});
    return {s.substr(0, e), s.substr(e)};
}

// --- device cards -----------------------------------------------------------

// Recognize a POLY(dim) group at toks[at]: dimension and number of tokens, in any
// of the spellings `POLY(2)`, `POLY( 2 )`, `POLY (2)`.  Case-sensitive on
// POLY/poly, as both readers in ngspice are (subckt.c, enhtrans.c).
static std::optional<std::pair<std::size_t, std::size_t>> parse_poly(const Cards &toks,
                                                                     std::size_t at) {
    if (at >= toks.size())
        return std::nullopt;
    sv word = sv(toks[at]).substr(0, toks[at].find('('));
    if (word != "POLY" && word != "poly")
        return std::nullopt;
    std::string text;
    for (std::size_t n = 0; n < 4 && at + n < toks.size(); n++) {
        text += toks[at + n];
        std::size_t o = text.find('('), c = text.find(')');
        if (o == npos || c == npos)
            continue;
        if (c < o)
            return std::nullopt;
        if (auto dim = parse_usize(trim(sv(text).substr(o + 1, c - o - 1))))
            return std::make_pair(*dim, n + 1);
        return std::nullopt;
    }
    return std::nullopt;
}

// Index of the model name: the last positional token that is not a number, a
// flag or an expression.  Everything before it is a node.  (ngspice walks the
// tokens until one is a known model; "contains no letter" as its test for a
// value fails for `1e-6`, so parse the token instead.)
static std::optional<std::size_t> model_pos(const Cards &positional) {
    for (std::size_t i = positional.size(); i-- > 0;) {
        const std::string &t = positional[i];
        if (ieq(t, "off") || ieq(t, "thermal") || ieq(t, "tnodeout"))
            continue;
        if (!t.empty() && sv("{'\"(").find(t[0]) != npos)
            continue;
        auto e = parse(t);
        if (e && (*e)->kind == Expr::Kind::Num)
            continue;
        return i;
    }
    return std::nullopt;
}

// Node count and number of controlling devices, mirroring ngspice's
// subckt.c::numnodes()/numdevs() and inpcom.c::get_number_terminals().
//
// A node missed here keeps its subckt-internal name, so that all instances of
// the subckt are shorted together on it, without any error.
static std::pair<std::size_t, std::size_t> dev_shape(char f, const Cards &positional) {
    const std::size_t p = positional.size();
    std::size_t nodes = 0, ctrl = 0;
    switch (f) {
    case 'r': case 'c': case 'l': case 'v': case 'i': case 'b':
        nodes = 2;
        break;
    case 'f': case 'h': case 'w': // sense one V source
        nodes = 2;
        ctrl = 1;
        break;
    case 'k': // two inductors
        ctrl = 2;
        break;
    case 'j': case 'u': case 'z':
        nodes = 3;
        break;
    case 't': case 'o': case 's': case 'y':
        nodes = 4;
        break;
    // Variable: the nodes run up to the model name.
    case 'd': case 'm': case 'q': case 'n': case 'p': {
        std::size_t lo = 1, hi = p;    // OSDI, coupled lines
        if (f == 'd') lo = 2, hi = 3;  // thermal node
        if (f == 'm') lo = 3, hi = 7;  // VDMOS .. B4SOI
        if (f == 'q') lo = 3, hi = 5;  // substrate, thermal
        lo = std::min(lo, p);
        hi = std::min(hi, p);
        nodes = std::clamp(model_pos(positional).value_or(lo), lo, hi);
        break;
    }
    default:
        break;
    }
    nodes = std::min(nodes, p);
    return {nodes, std::min(ctrl, p - nodes)};
}

std::vector<Role> dev_roles(char first, const Cards &positional) {
    const char f = lower(first);
    std::vector<Role> roles;
    if (f != 'e' && f != 'f' && f != 'g' && f != 'h') {
        auto [nodes, ctrl] = dev_shape(f, positional);
        roles.assign(nodes, {Role::Node});
        roles.resize(nodes + ctrl, {Role::Inst});
        return roles;
    }
    // Controlled sources, as in subckt.c: two output nodes, an optional HSPICE
    // type marker (redundant, dropped), an optional POLY(dim), then per dimension
    // two nodes (E/G) or one source name (F/H).  The rest are coefficients.
    roles.assign(2, {Role::Node});
    const char *marker = f == 'e' ? "vcvs" : f == 'g' ? "vccs" : f == 'f' ? "cccs" : "ccvs";
    if (positional.size() > 2 && ieq(positional[2], marker))
        roles.push_back({Role::Drop});
    std::size_t dim = 1;
    if (auto poly = parse_poly(positional, roles.size())) {
        dim = std::min(poly->first, positional.size()); // roles are cut below anyway
        roles.push_back({Role::Poly, poly->first});
        roles.resize(roles.size() + poly->second - 1, {Role::Drop});
    }
    if (f == 'e' || f == 'g')
        roles.resize(roles.size() + 2 * dim, {Role::Node});
    else
        roles.resize(roles.size() + dim, {Role::Inst});
    if (roles.size() > positional.size())
        roles.resize(positional.size(), {Role::Drop});
    return roles;
}

// ngspice names an expanded device `<letter>.<path>.<name>`: rs2 in x1 is
// r.x1.rs2, so that the card still starts with its type letter.
std::string rename_inst(sv name, sv prefix) {
    if (prefix.empty())
        return std::string(name);
    sv letter = name.empty() ? sv("?") : first_char(name);
    return cat({letter, ".", prefix, ".", name});
}

std::string map_node(sv n, const StrMap &ports, sv prefix, const StrSet &globals) {
    // `0`, `null` (an unconnected XSPICE port) and .global nodes are never renamed.
    std::string k = key(n);
    if (n == "0" || k == "null" || globals.count(k))
        return std::string(n);
    if (auto it = ports.find(k); it != ports.end())
        return it->second;
    return prefix.empty() ? std::string(n) : cat({prefix, ".", n});
}

std::string rename_vnode_args(sv line, const StrMap &ports, sv prefix, const StrSet &globals) {
    std::string out;
    out.reserve(line.size());
    for (std::size_t i = 0; i < line.size(); i++) {
        bool is_v = lower(line[i]) == 'v' && i + 1 < line.size() && line[i + 1] == '(' &&
                    (i == 0 || !is_ident(line[i - 1]));
        if (!is_v) {
            push_latin1(out, line[i]);
            continue;
        }
        std::size_t close = line.find(')', i + 2);
        if (close == npos) {
            out += line.substr(i);
            break;
        }
        Cards args;
        for (sv n : split_char(line.substr(i + 2, close - i - 2), ','))
            args.push_back(map_node(trim(n), ports, prefix, globals));
        out += line[i];
        out += '(';
        out += join(args, ",");
        out += ')';
        i = close;
    }
    return out;
}

int geo_power(sv name) {
    // subckt.c::inp_apply_subckt_scale; m, nf, nrd, nrs, sca.. are never scaled
    for (sv n : {"w", "l", "pd", "ps", "sa", "sb", "sc", "sd"})
        if (name == n)
            return 1;
    return name == "ad" || name == "as" ? 2 : 0;
}

// --- subckt definitions, conditionals, binning ------------------------------

bool SubcktDef::declares(sv param) const {
    return std::any_of(defaults.begin(), defaults.end(),
                       [&](const auto &d) { return ieq(d.first, param); });
}

std::string strip_params_kw(sv line) {
    const sv word = "params:";
    std::string out;
    int depth = 0;
    char q = 0;
    for (std::size_t i = 0; i < line.size(); i++) {
        char c = line[i];
        if (q) {
            if (c == q)
                q = 0;
        } else {
            if (c == '\'' || c == '"')
                q = c;
            else if (c == '(' || c == '{')
                depth++;
            else if (c == ')' || c == '}')
                depth--;
            if (depth == 0 && !q && istarts_with(line.substr(i), word) &&
                (i == 0 || !is_ident(line[i - 1]))) {
                i += word.size() - 1;
                continue;
            }
        }
        out += c;
    }
    return out;
}

Cards extract_subckts(Cards cards, const std::string &path, DefMap &defs) {
    Cards out;
    for (std::size_t i = 0; i < cards.size(); i++) {
        if (kw(cards[i]) != ".subckt") {
            out.push_back(std::move(cards[i]));
            continue;
        }
        SubcktDef def;
        std::string header = strip_params_kw(cards[i]);
        auto [names, assigns] = split_positional(trim_start(header).substr(7));
        std::string name = names.empty() ? "" : key(names[0]);
        if (!names.empty())
            def.ports.assign(names.begin() + 1, names.end());
        for (auto &a : parse_assignments(assigns))
            def.defaults.emplace_back(std::move(a.name), std::move(a.rhs));

        Cards body;
        int depth = 1;
        for (i++; i < cards.size(); i++) {
            std::string k = kw(cards[i]);
            if (k == ".subckt")
                depth++;
            else if ((k == ".ends" || k == ".eom") && --depth == 0)
                break;
            body.push_back(std::move(cards[i]));
        }
        // ngspice scopes a definition to the enclosing subckt: two parents may
        // each have their own `sub`.
        std::string full = path.empty() ? name : path + "/" + name;
        def.body = extract_subckts(std::move(body), full, defs);
        defs[full] = std::move(def);
    }
    return out;
}

std::string normalize_eq(sv cond) {
    std::string out;
    for (std::size_t i = 0; i < cond.size(); i++) {
        if (cond[i] != '=') {
            push_latin1(out, cond[i]);
        } else if (i + 1 < cond.size() && cond[i + 1] == '=') {
            out += "==";
            i++;
        } else if (i > 0 && sv("!<>").find(cond[i - 1]) != npos) {
            out += '=';
        } else {
            out += "==";
        }
    }
    return out;
}

static bool eval_cond(sv line, const Env &env) {
    std::size_t open = line.find('('), close = line.rfind(')');
    if (open == npos || close == npos || close <= open)
        return false;
    auto e = parse(normalize_eq(line.substr(open + 1, close - open - 1)));
    return e && eval(**e, env).value_or(0.0) != 0.0;
}

std::vector<sv> resolve_conditionals(const Cards &body, const Env &env) {
    struct Frame {
        bool active, taken, parent;
    };
    std::vector<Frame> stack;
    std::vector<sv> out;
    for (const auto &line : body) {
        const bool active = stack.empty() || stack.back().active;
        std::string k = kw(line);
        // the parenthesis may be attached: `.if(sel == 1)`
        if (k == ".if" || starts_with(k, ".if(")) {
            bool c = active && eval_cond(line, env);
            stack.push_back({c, c, active});
        } else if (k == ".elseif" || starts_with(k, ".elseif(")) {
            if (!stack.empty()) {
                Frame &f = stack.back();
                f.active = !f.taken && f.parent && eval_cond(line, env);
                f.taken = f.taken || f.active;
            }
        } else if (k == ".else") {
            if (!stack.empty()) {
                Frame &f = stack.back();
                f.active = f.parent && !f.taken;
                f.taken = true;
            }
        } else if (k == ".endif") {
            if (!stack.empty())
                stack.pop_back();
        } else if (active) {
            out.push_back(line);
        }
    }
    return out;
}

// `nch.1` -> `nch`; empty if the name has no numeric bin suffix.
static std::string bin_base(const std::string &name) {
    std::size_t d = name.rfind('.');
    if (d == npos || d == 0 || !std::all_of(name.begin() + d + 1, name.end(), is_digit))
        return {};
    return name.substr(0, d);
}

StrSet collect_models(const std::vector<sv> &cards) {
    StrSet out;
    for (sv line : cards) {
        if (kw(line) != ".model")
            continue;
        sv name = nth_token(line, 1);
        if (name.empty())
            continue;
        std::string k = key(name), base = bin_base(k);
        if (!base.empty())
            out.insert(std::move(base));
        out.insert(std::move(k));
    }
    return out;
}

const BinDef *select_bin(const std::vector<BinDef> &bins, double l, double w, double nf,
                         double scale) {
    // subckt.c: csl = scale*l, csw = scale*w/nf, upper bounds exclusive
    double csl = scale * l, csw = nf != 0.0 ? scale * w / nf : scale * w;
    for (const auto &b : bins)
        if (csl >= b.lmin && csl < b.lmax && csw >= b.wmin && csw < b.wmax)
            return &b;
    return nullptr;
}

StrSet bins_to_drop(const std::vector<sv> &cards, const Env &env, double l, double w, double nf,
                    double scale) {
    std::unordered_map<std::string, std::vector<BinDef>> sets;
    for (sv line : cards) {
        if (kw(line) != ".model")
            continue;
        std::string name = key(nth_token(line, 1)), base = bin_base(name);
        if (base.empty())
            continue;
        sv params = split_first(split_first(trim_start(line).substr(6)).second).second;
        params = trim(params);
        params.remove_prefix(std::min(params.find_first_not_of('('), params.size()));
        params = params.substr(0, params.find_last_not_of(')') + 1);
        auto assigns = parse_assignments(params);
        double bound[4];
        int found = 0;
        for (sv want : {"lmin", "lmax", "wmin", "wmax"}) {
            for (const auto &a : assigns) {
                if (!ieq(a.name, want))
                    continue;
                if (auto e = parse(a.rhs))
                    if (auto v = eval(**e, env))
                        bound[found++] = *v;
                break;
            }
        }
        if (found == 4)
            sets[base].push_back({name, bound[0], bound[1], bound[2], bound[3]});
    }
    StrSet drop;
    for (const auto &[base, bins] : sets)
        if (const BinDef *sel = select_bin(bins, l, w, nf, scale))
            for (const auto &b : bins)
                if (b.name != sel->name)
                    drop.insert(b.name);
    return drop;
}

std::optional<std::string> scale_option(const Cards &cards) {
    for (const auto &line : cards) {
        std::string k = kw(line);
        if (k == ".option" || k == ".options")
            for (const auto &a : parse_assignments(split_first(line).second))
                if (ieq(a.name, "scale"))
                    return a.rhs;
    }
    return std::nullopt;
}

// --- behavioral E/G sources ---------------------------------------------------

// E/G .. VALUE|VOL|CUR = {expr}, as ngspice's inp_compat converts it:
//
//   Exxx n1 n2 VALUE = {expr}       ->  Exxx n1 n2 Exxx_int1 0 1
//                                       bExxx Exxx_int1 0 v = {expr}
//   Gxxx n1 n2 CUR = {expr} [m=X]   ->  gain X instead of 1
//
// inp_compat would do it on our output too, but on the flat names, giving other
// internal names than ngspice's own expansion.  That reorders the matrix, which
// decides whether marginal decks converge.  Hence here, before expansion.
static std::optional<Cards> split_eg_value(char first, sv name, sv n1, sv n2, sv rest) {
    sv after;
    for (sv word : {sv("value"), first == 'e' ? sv("vol") : sv("cur")})
        if (after.empty() && istarts_with(rest, word))
            after = trim_start(rest.substr(word.size()));
    std::size_t open = rest.find('{');
    if (!starts_with(after, "=") || open == npos)
        return std::nullopt;
    sv equation = trim(rest.substr(open));
    if (icontains(equation, "table(")) // converted elsewhere
        return std::nullopt;
    sv gain = "1";
    if (first == 'g') {
        std::size_t mp = to_lower(equation).rfind(" m=");
        if (mp != npos) {
            gain = trim(equation.substr(mp + 3));
            equation = trim_end(equation.substr(0, mp));
        }
    }
    return Cards{cat({name, " ", n1, " ", n2, " ", name, "_int1 0 ", gain}),
                 cat({"b", name, " ", name, "_int1 0 v = ", equation})};
}

// E/G .. TABLE {expr} = (x0,y0) (x1,y1) .. -> inp_compat's XSPICE pwl form.
static std::optional<Cards> split_eg_table(sv name, sv n1, sv n2, sv rest) {
    if (!istarts_with(rest, "table"))
        return std::nullopt;
    sv t = trim_start(rest.substr(5));
    if (starts_with(t, "="))
        t = trim_start(t.substr(1));
    if (!starts_with(t, "{"))
        return std::nullopt;
    std::size_t close = span_end(t, 0);
    if (close == t.size())
        return std::nullopt;
    std::string points(t.substr(close + 1));
    for (char &c : points)
        if (c == '(' || c == ')' || c == ',' || c == '=')
            c = ' ';
    auto xy = split_ws(points);
    if (xy.size() < 4 || xy.size() % 2)
        return std::nullopt;
    std::vector<sv> v[2];
    for (std::size_t i = 0; i < xy.size(); i++)
        v[i % 2].push_back(xy[i]);
    // limit=TRUE: clamp beyond the end points instead of extrapolating
    return Cards{
        cat({name, " ", n1, " ", n2, " ", name, "_int1 0 1"}),
        cat({"b", name, " ", name, "_int2 0 v={", trim(t.substr(1, close - 1)), "}"}),
        cat({"a", name, " %v(", name, "_int2) %v(", name, "_int1) xfer_", name}),
        cat({".model xfer_", name, " pwl(x_array=[", join(v[0], " "), "] y_array=[",
             join(v[1], " "), "] input_domain=0.1 fraction=TRUE limit=TRUE)"})};
}

void split_behavioral_eg(std::vector<LogicalLine> &lines) {
    std::vector<LogicalLine> out;
    out.reserve(lines.size());
    bool in_control = false;
    for (auto &l : lines) {
        std::string k = kw(l.text);
        if (k == ".control")
            in_control = true;
        const bool skip = in_control;
        if (k == ".endc")
            in_control = false;
        char first = k.empty() ? '\0' : k[0];
        if (!skip && (first == 'e' || first == 'g')) {
            auto [name, r1] = split_first(l.text);
            auto [n1, r2] = split_first(r1);
            auto [n2, r3] = split_first(r2);
            sv rest = trim_start(r3);
            auto cards = split_eg_value(first, name, n1, n2, rest);
            if (!cards)
                cards = split_eg_table(name, n1, n2, rest);
            if (cards) {
                for (auto &c : *cards)
                    out.push_back({std::move(c), l.file, l.line_no});
                continue;
            }
        }
        out.push_back(std::move(l));
    }
    lines = std::move(out);
}

// --- PSpice, before expansion -------------------------------------------------

// `d1 a b dmod 7`, `q2 c b e [sub] bmod 1.35`: the bare number is the area, which
// ngspice would take for the model name.  Also strips the substrate brackets.
static std::optional<std::string> pspice_dq_area(sv line) {
    char first = lower(line.empty() ? '\0' : line[0]);
    if (first != 'd' && first != 'q')
        return std::nullopt;
    auto toks = split_ws(line);
    auto strip = [&](std::size_t i, bool end) {
        toks[i].remove_prefix(std::min(toks[i].find_first_not_of('['), toks[i].size()));
        if (end)
            toks[i] = toks[i].substr(0, toks[i].find_last_not_of(']') + 1);
    };
    std::size_t i = first == 'd' ? 3 : 4; // name and nodes
    if (first == 'q' && i < toks.size()) {
        if (toks[i][0] == '[') { // may be spaced: `[ sub ]`
            while (i < toks.size() && !ends_with(toks[i], "]"))
                strip(i++, false);
            if (i < toks.size())
                strip(i++, true);
        } else if (std::all_of(toks[i].begin(), toks[i].end(), is_digit)) {
            i++; // numeric substrate node
        }
    }
    i++; // model name
    if (i >= toks.size())
        return std::nullopt;
    if (parse_f64(toks[i]).value_or(0.0) > 0.0 || starts_with(toks[i], "{")) {
        std::string area = cat({"area=", toks[i]});
        toks[i] = area;
        return join(toks, " ");
    }
    return std::nullopt;
}

static sv strip_outer_parens(sv s) {
    s = trim(s);
    if (auto in = strip_pair(s, '(', ')'))
        return trim(*in);
    return s;
}

// `.model <new> AKO:<base> <type>(<overrides>)` -> base parameters followed by the
// overrides (the last one wins).  The base is searched in the same subckt, then
// at top level.  An unknown base is left for ngspice to report.
static void ako_rewrite(std::vector<LogicalLine> &lines) {
    constexpr std::size_t top = npos;
    std::vector<std::size_t> scopes; // line of the enclosing .subckt
    std::vector<std::size_t> stack;
    for (std::size_t i = 0; i < lines.size(); i++) {
        std::string k = kw(lines[i].text);
        if (k == ".subckt")
            stack.push_back(i);
        scopes.push_back(stack.empty() ? top : stack.back());
        if ((k == ".ends" || k == ".eom") && !stack.empty())
            stack.pop_back();
    }
    struct Model {
        std::string type, body;
    };
    std::map<std::pair<std::string, std::size_t>, Model> models;
    auto add = [&](sv card, std::size_t scope) {
        auto [name, rest] = split_first(trim_start(card).substr(6));
        auto [type, body] = split_type(rest);
        if (!name.empty() && !type.empty())
            models.emplace(std::make_pair(key(name), scope),
                           Model{std::string(type), std::string(strip_outer_parens(body))});
    };
    for (std::size_t i = 0; i < lines.size(); i++)
        if (kw(lines[i].text) == ".model" && !icontains(lines[i].text, "ako:"))
            add(lines[i].text, scopes[i]);
    for (std::size_t i = 0; i < lines.size(); i++) {
        if (kw(lines[i].text) != ".model")
            continue;
        auto [name, rest] = split_first(trim_start(lines[i].text).substr(6));
        auto [ako, over] = split_first(rest);
        if (!istarts_with(ako, "ako:"))
            continue;
        auto [type, overrides] = split_type(over);
        std::string base = key(ako.substr(4));
        auto it = models.find({base, scopes[i]});
        if (it == models.end())
            it = models.find({base, top});
        if (it == models.end() || !ieq(it->second.type, type))
            continue;
        std::string merged = cat({".model ", name, " ", type, " (", it->second.body, " ",
                                  strip_outer_parens(overrides), ")"});
        lines[i].text = std::move(merged);
        add(lines[i].text, scopes[i]); // may be a base itself
    }
}

void pspice_line_rewrites(std::vector<LogicalLine> &lines) {
    if (std::any_of(lines.begin(), lines.end(),
                    [](const LogicalLine &l) { return icontains(l.text, "ako:"); }))
        ako_rewrite(lines);
    bool in_control = false;
    for (auto &l : lines) {
        std::string k = kw(l.text);
        if (k == ".control")
            in_control = true;
        else if (k == ".endc")
            in_control = false;
        else if (!in_control)
            if (auto nl = pspice_dq_area(l.text))
                l.text = std::move(*nl);
    }
}

// --- PSpice, on the flat deck -------------------------------------------------

// E/G source with a TABLE(ctrl, x1,y1, ..) function (inpcompat.c::replace_table):
//   e1 a b value={.. v(table_new_0) ..}
//   btable_new_0 table_new_0 0 v=pwl(ctrl, x1,y1, ..)
static Cards replace_table_fn(Cards cards) {
    Cards out;
    out.reserve(cards.size());
    std::size_t n = 0;
    for (auto &line : cards) {
        Cards sources;
        sv t = trim_start(line);
        char first = t.empty() ? '\0' : lower(t[0]);
        while (first == 'e' || first == 'g') {
            std::size_t pos = to_lower(line).find("table(");
            if (pos == npos)
                break;
            const std::size_t open = pos + 5;
            std::size_t close = open;
            for (int depth = 0; close < line.size(); close++) {
                if (line[close] == '(')
                    depth++;
                else if (line[close] == ')' && --depth == 0)
                    break;
            }
            if (close == line.size())
                break; // unbalanced
            std::string id = "table_new_" + std::to_string(n++);
            sources.push_back(cat({"b", id, " ", id, " 0 v=pwl",
                                   sv(line).substr(open, close - open + 1)}));
            line = cat({sv(line).substr(0, pos), "v(", id, ")", sv(line).substr(close + 1)});
        }
        out.push_back(std::move(line));
        for (auto &s : sources)
            out.push_back(std::move(s));
    }
    return out;
}

// Body of a converted switch model: the mapped parameters, filled with PSpice's
// defaults, then all others, then `extra`.
struct SwitchParam {
    const char *pspice, *native, *deflt;
};
static std::string switch_params(const std::vector<Assign> &assigns,
                                 const std::vector<SwitchParam> &map, const char *extra) {
    Cards parts;
    for (const auto &m : map) {
        sv val = m.deflt;
        for (const auto &a : assigns) {
            if (ieq(a.name, m.pspice)) {
                val = a.rhs;
                break;
            }
        }
        parts.push_back(cat({m.native, "=", val}));
    }
    for (const auto &a : assigns)
        if (std::none_of(map.begin(), map.end(),
                         [&](const SwitchParam &m) { return ieq(a.name, m.pspice); }))
            parts.push_back(a.name + "=" + a.rhs);
    if (*extra)
        parts.push_back(extra);
    return join(parts, " ");
}

// PSpice VSWITCH models (inpcompat.c):
//   vt/vh form     -> `.model M sw(..)`, instances unchanged
//   von/voff form  -> `.model aM pswitch(.. log=TRUE)`, and every S instance of it
//                     becomes `aS.. %gd(nc+ nc-) %gd(n+ n-) aM`
static void replace_vswitch(Cards &cards) {
    StrSet pswitch;
    for (auto &card : cards) {
        if (kw(card) != ".model")
            continue;
        auto [name, rest] = split_first(trim_start(card).substr(6));
        auto [type, body] = split_type(rest);
        if (!ieq(type, "vswitch"))
            continue;
        sv params = trim(body);
        if (starts_with(params, "(")) {
            params.remove_prefix(1);
            if (ends_with(params, ")"))
                params.remove_suffix(1);
        }
        auto assigns = parse_assignments(params);
        auto has = [&](sv n) {
            return std::any_of(assigns.begin(), assigns.end(),
                               [&](const Assign &a) { return ieq(a.name, n); });
        };
        if (has("vt") || has("vh")) {
            card = cat({".model ", name, " sw (",
                        switch_params(assigns,
                                      {{"ron", "ron", "1.0"},
                                       {"roff", "roff", "1.0e12"},
                                       {"vt", "vt", "0"},
                                       {"vh", "vh", "0"}},
                                      ""),
                        ")"});
        } else if (has("von") || has("voff")) {
            pswitch.insert(key(name));
            card = cat({".model a", name, " pswitch(",
                        switch_params(assigns,
                                      {{"ron", "r_on", "1.0"},
                                       {"roff", "r_off", "1.0e6"},
                                       {"von", "cntl_on", "1"},
                                       {"voff", "cntl_off", "0"}},
                                      "log=TRUE"),
                        ")"});
        }
    }
    if (pswitch.empty())
        return;
    for (auto &card : cards) {
        auto t = split_ws(card); // inst n+ n- nc+ nc- model [on|off]
        if (t.size() >= 6 && lower(t[0][0]) == 's' && pswitch.count(key(t[5])))
            card = cat({"a", t[0], " %gd(", t[3], " ", t[4], ") %gd(", t[1], " ", t[2], ") a",
                        t[5]});
    }
}

// Replace the identifier `from` (lowercase), in any case, by `to`.
static std::string replace_word_ci(sv s, sv from, sv to) {
    std::string out, low = to_lower(s);
    std::size_t i = 0, p;
    while ((p = low.find(from, i)) != npos) {
        std::size_t e = p + from.size();
        bool word = (p == 0 || !is_ident(low[p - 1])) && (e == low.size() || !is_ident(low[e]));
        out += s.substr(i, p - i);
        out += word ? to : s.substr(p, from.size());
        i = e;
    }
    out += s.substr(i);
    return out;
}

Cards pspice_rewrites(Cards cards) {
    cards = replace_table_fn(std::move(cards));
    replace_vswitch(cards);
    // Thermal model parameters.  Left alone, ngspice ignores them with a warning
    // and a noiseless resistor (t_abs=-273.15) becomes a noisy one.
    static const std::pair<const char *, const char *> temps[] = {
        {"t_abs", "temp"}, {"t_rel_global", "dtemp"}, {"t_measured", "tnom"}};
    for (auto &card : cards)
        if (kw(card) == ".model")
            for (const auto &[from, to] : temps)
                if (icontains(card, from))
                    card = replace_word_ci(card, from, to);
    return cards;
}

// --- deck reductions ----------------------------------------------------------

static constexpr sv kTokenDelims = "{}'\"(),=";

// Every name a card can refer to: its tokens, and all runs of node-name
// characters within expressions, so `v(a,b)` yields `a` and `b`.
static StrSet card_refs(const std::string &card) {
    StrSet s;
    for (sv tok : split_ws(card)) {
        tok = trim_chars(tok, kTokenDelims);
        if (!tok.empty())
            s.insert(key(tok));
    }
    auto in_name = [](char c) { return is_ident(c) || c == '.' || c == '+' || c == '-'; };
    for (std::size_t i = 0; i < card.size();) {
        std::size_t st = i;
        while (i < card.size() && in_name(card[i]))
            i++;
        if (i > st)
            s.insert(key(sv(card).substr(st, i - st)));
        else
            i++;
    }
    return s;
}

// Remove a two-terminal R/C if no other card refers to it and one of its nodes
// (not ground, null or .global) occurs on no other card.  Repeated until nothing
// changes, so that dead-end chains disappear.  References are counted
// generously: a device may be kept needlessly, never removed wrongly.
Cards reduce_dangling_passives(Cards cards, const StrSet &globals) {
    std::vector<StrSet> refs;
    std::unordered_map<std::string, std::size_t> count; // cards referring to a name
    std::vector<bool> fixed;                            // .control script lines
    bool in_control = false;
    for (const auto &c : cards) {
        refs.push_back(card_refs(c));
        for (const auto &r : refs.back())
            count[r]++;
        std::string k = kw(c);
        in_control = in_control || k == ".control";
        fixed.push_back(in_control);
        in_control = in_control && k != ".endc";
    }
    auto uses = [&](const std::string &n) {
        auto it = count.find(n);
        return it == count.end() ? 0 : it->second;
    };
    std::vector<bool> removed(cards.size(), false);
    std::vector<std::string> names;
    for (bool changed = true; changed;) {
        changed = false;
        for (std::size_t i = 0; i < cards.size(); i++) {
            const std::string &c = cards[i];
            char first = c.empty() ? '\0' : lower(c[0]);
            if (removed[i] || fixed[i] || (first != 'r' && first != 'c') ||
                c.find_first_of("{'") != npos) // behavioral or symbolic
                continue;
            auto toks = split_ws(c);
            if (toks.size() < 4 || uses(key(toks[0])) > 1)
                continue;
            bool dangling = false;
            for (int t = 1; t <= 2; t++) {
                std::string n = key(toks[t]);
                dangling = dangling ||
                           (n != "0" && n != "null" && !globals.count(n) && uses(n) <= 1);
            }
            if (!dangling)
                continue;
            removed[i] = changed = true;
            names.emplace_back(toks[0]);
            for (const auto &r : refs[i])
                count[r]--;
        }
    }
    if (names.empty())
        return cards;
    std::string note = "* ngparse: topo-reduce removed " + std::to_string(names.size()) +
                       " dangling passive(s): ";
    std::size_t total = names.size();
    names.resize(std::min<std::size_t>(total, 10));
    note += join(names, " ");
    if (total > 10)
        note += " (+" + std::to_string(total - 10) + " more)";
    Cards out;
    out.reserve(cards.size());
    for (std::size_t i = 0; i < cards.size(); i++) {
        if (!removed[i])
            out.push_back(std::move(cards[i]));
        if (i == 0)
            out.push_back(note);
    }
    return out;
}

// A PDK library brings thousands of models of which a deck uses a few.  By now
// every use is a reference by name on some card, so the rest can go.
StrSet prune_unused_models(Cards &cards) {
    StrSet unused;
    std::unordered_map<std::string, std::vector<std::string>> bins; // base -> members
    std::vector<std::string> model_of(cards.size());                // name if a .model card
    for (std::size_t i = 0; i < cards.size(); i++) {
        if (kw(cards[i]) != ".model")
            continue;
        std::string k = key(nth_token(cards[i], 1)), base = bin_base(k);
        if (k.empty())
            k = ".model"; // nameless: neither a user of models nor removable
        else
            unused.insert(k);
        if (!base.empty())
            bins[base].push_back(k);
        model_of[i] = std::move(k);
    }
    if (unused.empty())
        return unused;
    for (std::size_t i = 0; i < cards.size(); i++) {
        if (!model_of[i].empty())
            continue;
        for (sv tok : split_ws(cards[i])) {
            std::string t = key(trim_chars(tok, kTokenDelims));
            unused.erase(t);
            // the base name of a binned set keeps all of its bins
            if (auto it = bins.find(t); it != bins.end())
                for (const auto &m : it->second)
                    unused.erase(m);
        }
    }
    if (!unused.empty()) {
        std::size_t n = 0;
        for (std::size_t i = 0; i < cards.size(); i++) {
            if (unused.count(model_of[i]))
                continue;
            if (n != i)
                cards[n] = std::move(cards[i]);
            n++;
        }
        cards.resize(n);
    }
    return unused;
}

} // namespace ngparse
