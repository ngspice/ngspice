// params.cpp - parameter parsing and the global parameter table, see params.h.
#include "params.h"
#include "util.h"

namespace ngparse {

static std::vector<std::string> split_args(sv list) {
    std::vector<std::string> out;
    for (sv a : split_char(list, ','))
        if (!(a = trim(a)).empty())
            out.emplace_back(a);
    return out;
}

std::optional<Assign> parse_func_def(sv text) {
    sv s = trim(text);
    std::size_t open = s.find('(');
    std::size_t close = open == npos ? npos : s.find(')', open);
    if (close == npos)
        return std::nullopt;
    Assign f;
    f.name = std::string(trim(s.substr(0, open)));
    f.args = split_args(s.substr(open + 1, close - open - 1));
    sv body = trim(s.substr(close + 1));
    if (starts_with(body, "="))
        body = trim(body.substr(1));
    if (auto b = strip_pair(body, '\'', '\''))
        body = *b;
    else if (auto c = strip_pair(body, '{', '}'))
        body = *c;
    f.rhs = std::string(trim(body));
    if (f.name.empty() || f.rhs.empty())
        return std::nullopt;
    return f;
}

std::size_t span_end(sv s, std::size_t open) {
    const char o = s[open], close = o == '{' ? '}' : o;
    int depth = 1;
    for (std::size_t k = open + 1; k < s.size(); k++) {
        if (s[k] == close) {
            if (--depth == 0)
                return k;
        } else if (s[k] == o) {
            depth++;
        }
    }
    return s.size();
}

// End of an unquoted value starting at b[i].
//
// A `,` outside of parentheses ends it, as in ngspice's INPgetTok.  Whitespace
// does too, unless the value visibly goes on:
//   * an operator on either side of the gap: `i = -2m*v(a) + 1m*v(a)`;
//   * a number follows, as in vector-valued model parameters: `r=0.2 0 0.2`.
// The name of a following assignment starts with neither.
static std::size_t bare_value_end(sv b, std::size_t i) {
    auto is_op = [](char c) { return sv("+-*/^?:<>&|%").find(c) != npos; };
    const std::size_t start = i, n = b.size();
    int depth = 0;
    while (i < n) {
        char c = b[i];
        if (c == '(') {
            depth++;
        } else if (c == ')') {
            depth--;
        } else if (c == ',' && depth == 0) {
            break;
        } else if (is_byte_ws(c) && depth == 0) {
            std::size_t next = i;
            while (next < n && is_byte_ws(b[next]))
                next++;
            if (next >= n || i == start)
                break;
            char before = b[i - 1], after = b[next], after2 = next + 1 < n ? b[next + 1] : '\0';
            bool goes_on = is_op(before) || before == '=' || before == '!' || is_op(after) ||
                           is_digit(after) || (after == '.' && is_digit(after2)) ||
                           ((after == '=' || after == '!') && after2 == '=');
            if (!goes_on)
                break;
            i = next;
            continue;
        }
        i++;
    }
    return i;
}

std::vector<Assign> parse_assignments(sv b) {
    std::vector<Assign> out;
    const std::size_t n = b.size();
    std::size_t i = 0;
    auto skip_ws = [&](std::size_t p) {
        while (p < n && is_byte_ws(b[p]))
            p++;
        return p;
    };
    while ((i = skip_ws(i)) < n) {
        std::size_t st = i;
        while (i < n && is_ident(b[i]))
            i++;
        if (i == st) {
            i++; // stray character
            continue;
        }
        Assign a;
        a.name = std::string(b.substr(st, i - st));

        std::size_t j = skip_ws(i);
        if (j < n && b[j] == '(') {
            int depth = 0;
            std::size_t k = j;
            for (; k < n; k++) {
                if (b[k] == '(')
                    depth++;
                else if (b[k] == ')' && --depth == 0)
                    break;
            }
            a.args = split_args(b.substr(j + 1, k - j - 1));
            i = k < n ? k + 1 : n;
        }

        i = skip_ws(i);
        if (i >= n || b[i] != '=')
            break; // malformed
        i = skip_ws(i + 1);
        if (i >= n)
            break;

        if (b[i] == '\'' || b[i] == '{') {
            std::size_t e = span_end(b, i);
            a.rhs = std::string(b.substr(i + 1, e - i - 1));
            i = e < n ? e + 1 : n;
        } else if (b[i] == '[') {
            // XSPICE array, one value including its spaces: [-2 -1 1 2]
            int depth = 0;
            st = i;
            while (i < n) {
                char c = b[i++];
                if (c == '[')
                    depth++;
                else if (c == ']' && --depth == 0)
                    break;
            }
            a.rhs = std::string(b.substr(st, i - st));
        } else {
            st = i;
            i = bare_value_end(b, i);
            a.rhs = std::string(trim_end(b.substr(st, i - st)));
        }
        out.push_back(std::move(a));
    }
    return out;
}

// --- parameter table --------------------------------------------------------

namespace {

// The global table plus the arguments of the function being evaluated.
class ArgScope : public Env {
public:
    ArgScope(const ParamTable &t, std::unordered_map<std::string, double> args)
        : table_(t), args_(std::move(args)) {}
    Result<double> var(const std::string &name) const override {
        auto it = args_.find(key(name));
        return it != args_.end() ? Result<double>(it->second) : table_.var(name);
    }
    std::optional<Result<double>> call_user(const std::string &name,
                                            const std::vector<double> &args) const override {
        return table_.call_user(name, args);
    }

private:
    const ParamTable &table_;
    std::unordered_map<std::string, double> args_;
};

} // namespace

void ParamTable::collect(const std::vector<LogicalLine> &lines) {
    auto add_func = [&](const Assign &f) {
        if (auto body = parse(f.rhs)) {
            UserFunc u{{}, *body};
            for (const auto &a : *f.args)
                u.args.push_back(key(a));
            funcs_[key(f.name)] = std::move(u);
        }
    };
    for (const auto &l : lines) {
        sv t = trim_start(l.text);
        if (istarts_with(t, ".param")) {
            for (auto &a : parse_assignments(t.substr(6))) {
                if (a.args)
                    add_func(a);
                else
                    raw_[key(a.name)] = std::move(a.rhs);
            }
        } else if (istarts_with(t, ".func")) {
            if (auto f = parse_func_def(t.substr(5)))
                add_func(*f);
        }
    }
}

Result<double> ParamTable::var(const std::string &name) const {
    const std::string k = key(name);
    if (auto it = values_.find(k); it != values_.end())
        return it->second;
    auto raw = raw_.find(k);
    if (raw == raw_.end())
        return Result<double>::fail("unknown parameter `" + name + "`");
    if (!resolving_.insert(k).second)
        return Result<double>::fail("cyclic parameter `" + k + "`");
    auto r = eval_str(raw->second);
    resolving_.erase(k);
    if (r)
        values_.emplace(k, *r);
    return r;
}

std::optional<Result<double>> ParamTable::call_user(const std::string &name,
                                                    const std::vector<double> &args) const {
    auto it = funcs_.find(key(name));
    if (it == funcs_.end())
        return std::nullopt;
    const UserFunc &f = it->second;
    if (f.args.size() != args.size())
        return Result<double>::fail("function `" + name + "` called with " +
                                    std::to_string(args.size()) + " args");
    std::unordered_map<std::string, double> locals;
    for (std::size_t i = 0; i < args.size(); i++)
        locals[f.args[i]] = args[i];
    return eval(*f.body, ArgScope(*this, std::move(locals)));
}

Result<double> ParamTable::eval_str(sv s) const {
    auto e = parse(s);
    if (!e)
        return Result<double>::fail(e.error());
    return eval(**e, *this);
}

std::string substitute_line(const Env &env, sv line, SubstStats &stats) {
    std::string out;
    out.reserve(line.size());
    for (std::size_t i = 0; i < line.size(); i++) {
        char c = line[i];
        if (c != '{' && c != '\'') {
            push_latin1(out, c);
            continue;
        }
        std::size_t e = span_end(line, i);
        sv inner = line.substr(i + 1, e - i - 1);
        stats.total++;
        auto ast = parse(inner);
        auto v = ast ? eval(**ast, env) : Result<double>::fail(ast.error());
        if (v) {
            out += fmt_num(*v);
        } else {
            stats.failed++;
            out += c;
            out += inner;
            out += c == '{' ? '}' : c;
        }
        i = e;
    }
    return out;
}

} // namespace ngparse
