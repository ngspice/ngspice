// expr.cpp - expression engine, see expr.h.
#include "expr.h"
#include "table.h"
#include "util.h"

#include <cmath>

namespace ngparse {

// --- numbers ----------------------------------------------------------------

std::optional<std::pair<double, std::size_t>> parse_number(sv s) {
    const std::size_t n = s.size();
    std::size_t i = 0, digits = 0;
    if (i < n && (s[i] == '+' || s[i] == '-'))
        i++;
    while (i < n && is_digit(s[i]))
        i++, digits++;
    if (i < n && s[i] == '.') {
        i++;
        while (i < n && is_digit(s[i]))
            i++, digits++;
    }
    if (!digits)
        return std::nullopt;
    bool has_exp = false;
    if (i < n && lower(s[i]) == 'e') {
        std::size_t j = i + 1;
        if (j < n && (s[j] == '+' || s[j] == '-'))
            j++;
        std::size_t st = j;
        while (j < n && is_digit(s[j]))
            j++;
        if (j > st) {
            i = j;
            has_exp = true;
        }
    }
    sv mant = s.substr(0, i);
    auto m = parse_f64(mant);
    if (!m)
        return std::nullopt;
    double v = *m;

    sv rest = s.substr(i);
    int p = 0;
    std::size_t len = 1;
    if (starts_with(rest, "\xC2\xB5") || starts_with(rest, "\xCE\xBC")) { // µ, μ
        p = -6;
        len = 2;
    } else if (istarts_with(rest, "meg")) {
        p = 6;
        len = 3;
    } else if (istarts_with(rest, "mil")) {
        v *= 25.4e-6;
        len = 3;
    } else {
        switch (rest.empty() ? '\0' : lower(rest[0])) {
        case 't': p = 12; break;
        case 'g': p = 9; break;
        case 'k': p = 3; break;
        case 'm': p = -3; break;
        case 'u': p = -6; break;
        case 'n': p = -9; break;
        case 'p': p = -12; break;
        case 'f': p = -15; break;
        case 'a': p = -18; break;
        default: len = 0;
        }
    }
    // Fold the power of ten into the decimal text: `14n` must be the same double
    // as `0.014e-6`, which `14 * 1e-9` is not, and models test for equality.
    if (p) {
        std::optional<double> folded;
        if (!has_exp)
            folded = parse_f64(cat({mant, "e", std::to_string(p)}));
        v = folded ? *folded : v * powi(10.0, p);
    }
    i += len;
    while (i < n && is_ident(s[i]))
        i++;
    return std::make_pair(v, i);
}

// --- lexer ------------------------------------------------------------------

namespace {

enum class T { Num, Ident, Str, Op, LParen, RParen, Comma, Question, Colon };

struct Tok {
    T t;
    double num = 0.0;
    std::string text;
};

} // namespace

static std::string show(const Tok *t) {
    if (!t)
        return "end of expression";
    switch (t->t) {
    case T::Num: return "number " + fmt_shortest(t->num);
    case T::Str: return "string " + debug_str(t->text);
    default: return "`" + t->text + "`";
    }
}

static Result<std::vector<Tok>> lex(sv in) {
    using R = Result<std::vector<Tok>>;
    std::vector<Tok> toks;
    const std::size_t n = in.size();
    std::size_t i = 0, depth = 0;
    std::size_t vi_depth = 0; // paren depth of an open v(..)/i(..) list, 0 = none
    while (i < n) {
        const char c = in[i];
        if (c == ' ' || c == '\t' || c == '\n' || c == '\f' || c == '\r') {
            i++;
            continue;
        }
        // Arguments of v()/i() are node names, not expressions: `v(vin+,vin-)`.
        if (vi_depth && vi_depth == depth) {
            if (c == ')') {
                vi_depth = 0;
                depth--;
                toks.push_back({T::RParen, 0.0, ")"});
                i++;
            } else if (c == ',') {
                toks.push_back({T::Comma, 0.0, ","});
                i++;
            } else if (c == '(') {
                // The Rust lexer loops forever here.
                return R::fail("`(` in a node name");
            } else {
                std::size_t st = i;
                while (i < n && in[i] != ' ' && in[i] != '\t' && in[i] != '\n' &&
                       in[i] != '\f' && in[i] != '\r' && in[i] != ',' && in[i] != ')' &&
                       in[i] != '(')
                    i++;
                toks.push_back({T::Ident, 0.0, std::string(in.substr(st, i - st))});
            }
            continue;
        }
        // Nested expression delimiters are transparent:
        // agauss('1-mc_sw',1,3), {TABLE(v(a),2,{64e-6-iee})}.
        if (c == '\'' || c == '{' || c == '}') {
            i++;
            continue;
        }
        if (is_digit(c) || (c == '.' && i + 1 < n && is_digit(in[i + 1]))) {
            if (auto num = parse_number(in.substr(i))) {
                toks.push_back({T::Num, num->first, {}});
                i += num->second;
                continue;
            }
        }
        if (is_alpha(c) || c == '_') {
            std::size_t st = i;
            while (i < n && is_ident(in[i]))
                i++;
            toks.push_back({T::Ident, 0.0, std::string(in.substr(st, i - st))});
            continue;
        }
        sv two = in.substr(i, 2);
        if (two == "**" || two == "==" || two == "!=" || two == "<=" || two == ">=" ||
            two == "&&" || two == "||") {
            toks.push_back({T::Op, 0.0, std::string(two)});
            i += 2;
            continue;
        }
        switch (c) {
        case '(':
            depth++;
            if (!toks.empty() && toks.back().t == T::Ident &&
                (ieq(toks.back().text, "v") || ieq(toks.back().text, "i")))
                vi_depth = depth;
            toks.push_back({T::LParen, 0.0, "("});
            break;
        case ')':
            if (depth)
                depth--;
            toks.push_back({T::RParen, 0.0, ")"});
            break;
        case ',': toks.push_back({T::Comma, 0.0, ","}); break;
        case '?': toks.push_back({T::Question, 0.0, "?"}); break;
        case ':': toks.push_back({T::Colon, 0.0, ":"}); break;
        case '+': case '-': case '*': case '/': case '%': case '^':
        case '<': case '>': case '!':
            toks.push_back({T::Op, 0.0, std::string(1, c)});
            break;
        // A single `|` or `&` is logical too (PSpice).
        case '|': toks.push_back({T::Op, 0.0, "||"}); break;
        case '&': toks.push_back({T::Op, 0.0, "&&"}); break;
        case '"': {
            std::size_t e = in.find('"', i + 1);
            if (e == npos)
                return R::fail("unterminated string literal");
            toks.push_back({T::Str, 0.0, std::string(in.substr(i + 1, e - i - 1))});
            i = e;
            break;
        }
        default:
            return R::fail(cat({"unexpected character `", first_char(in.substr(i)), "`"}));
        }
        i++;
    }
    return toks;
}

// --- parser -----------------------------------------------------------------

namespace {

struct OpInfo {
    const char *text;
    int bp; // binding power, higher binds tighter
    BinOp op;
};

const OpInfo kOps[] = {
    {"||", 1, BinOp::Or},  {"&&", 2, BinOp::And}, {"==", 3, BinOp::Eq}, {"!=", 3, BinOp::Ne},
    {"<", 4, BinOp::Lt},   {">", 4, BinOp::Gt},   {"<=", 4, BinOp::Le}, {">=", 4, BinOp::Ge},
    {"+", 5, BinOp::Add},  {"-", 5, BinOp::Sub},  {"*", 6, BinOp::Mul}, {"/", 6, BinOp::Div},
    {"%", 6, BinOp::Rem},  {"**", 8, BinOp::Pow}, {"^", 8, BinOp::Pow},
};

// Prefix operators: looser than `**`, tighter than `*`, so -2**2 == -(2**2).
constexpr int kPrefixBp = 7;

class Parser {
public:
    explicit Parser(std::vector<Tok> toks) : toks_(std::move(toks)) {}

    Result<ExprPtr> parse_all() {
        ExprPtr e = expr(0);
        if (e && pos_ != toks_.size())
            return Result<ExprPtr>::fail("unexpected " + show(peek()) + " after the expression");
        if (!e)
            return Result<ExprPtr>::fail(err_);
        return e;
    }

private:
    // The parse functions return nullptr after setting err_.
    const Tok *peek() const { return pos_ < toks_.size() ? &toks_[pos_] : nullptr; }
    bool at(T t) const { return peek() && peek()->t == t; }
    bool eat(T t, const char *what) {
        if (at(t)) {
            pos_++;
            return true;
        }
        err_ = std::string("expected ") + what + ", found " + show(peek());
        return false;
    }

    ExprPtr expr(int min_bp) {
        ExprPtr lhs;
        const Tok *t = peek();
        if (t && t->t == T::Op && (t->text == "-" || t->text == "+" || t->text == "!")) {
            auto e = std::make_shared<Expr>();
            e->kind = Expr::Kind::Unary;
            e->un = t->text == "-" ? UnOp::Neg : t->text == "+" ? UnOp::Pos : UnOp::Not;
            pos_++;
            ExprPtr x = expr(kPrefixBp);
            if (!x)
                return nullptr;
            e->args = {std::move(x)};
            lhs = std::move(e);
        } else if (!(lhs = atom())) {
            return nullptr;
        }
        while (at(T::Op)) {
            const OpInfo *op = nullptr;
            for (const auto &o : kOps)
                if (peek()->text == o.text)
                    op = &o;
            if (!op || op->bp < min_bp)
                break;
            pos_++;
            ExprPtr rhs = expr(op->op == BinOp::Pow ? op->bp : op->bp + 1); // ** is right-assoc.
            if (!rhs)
                return nullptr;
            auto e = std::make_shared<Expr>();
            e->kind = Expr::Kind::Binary;
            e->bin = op->op;
            e->args = {std::move(lhs), std::move(rhs)};
            lhs = std::move(e);
        }
        if (min_bp == 0 && at(T::Question)) {
            pos_++;
            ExprPtr a = expr(0);
            if (!a || !eat(T::Colon, "`:`"))
                return nullptr;
            ExprPtr b = expr(0);
            if (!b)
                return nullptr;
            auto e = std::make_shared<Expr>();
            e->kind = Expr::Kind::Ternary;
            e->args = {std::move(lhs), std::move(a), std::move(b)};
            lhs = std::move(e);
        }
        return lhs;
    }

    ExprPtr atom() {
        const Tok *t = peek();
        auto e = std::make_shared<Expr>();
        if (t) {
            pos_++;
            switch (t->t) {
            case T::Num:
                e->num = t->num;
                return e;
            case T::Str:
                e->kind = Expr::Kind::Str;
                e->name = t->text;
                return e;
            case T::LParen: {
                ExprPtr x = expr(0);
                return x && eat(T::RParen, "`)`") ? x : nullptr;
            }
            case T::Ident:
                e->name = t->text;
                e->kind = Expr::Kind::Var;
                if (!at(T::LParen))
                    return e;
                e->kind = Expr::Kind::Call;
                pos_++;
                if (!at(T::RParen)) {
                    for (;;) {
                        ExprPtr a = expr(0);
                        if (!a)
                            return nullptr;
                        e->args.push_back(std::move(a));
                        if (!at(T::Comma))
                            break;
                        pos_++;
                    }
                }
                return eat(T::RParen, "`)`") ? ExprPtr(e) : nullptr;
            default:
                break;
            }
        }
        err_ = "unexpected " + show(t);
        return nullptr;
    }

    std::vector<Tok> toks_;
    std::size_t pos_ = 0;
    std::string err_;
};

} // namespace

Result<ExprPtr> parse(sv input) {
    auto toks = lex(input);
    if (!toks)
        return Result<ExprPtr>::fail("expression parse error: " + toks.error());
    auto e = Parser(*toks).parse_all();
    if (!e)
        return Result<ExprPtr>::fail("expression parse error: " + e.error());
    return e;
}

// --- evaluation -------------------------------------------------------------

// pow(x,y) and x**y.  As in HSPICE a negative base takes the exponent rounded to
// an integer rather than giving NaN.
static double pow_hs(double x, double y) { return std::pow(x, x < 0.0 ? std::round(y) : y); }

double eval_binop(BinOp op, double a, double b) {
    switch (op) {
    case BinOp::Add: return a + b;
    case BinOp::Sub: return a - b;
    case BinOp::Mul: return a * b;
    case BinOp::Div: return a / b;
    case BinOp::Rem: return std::fmod(a, b);
    case BinOp::Pow: return pow_hs(a, b);
    case BinOp::Eq: return a == b;
    case BinOp::Ne: return a != b;
    case BinOp::Lt: return a < b;
    case BinOp::Gt: return a > b;
    case BinOp::Le: return a <= b;
    case BinOp::Ge: return a >= b;
    case BinOp::And: return a != 0.0 && b != 0.0;
    case BinOp::Or: return a != 0.0 || b != 0.0;
    }
    return 0.0;
}

std::optional<Result<double>> eval_builtin(sv name, const std::vector<double> &a) {
    using F1 = double (*)(double);
    struct Fn1 {
        const char *name;
        F1 f;
    };
    // The step/ramp/compare helpers follow ngspice ptfuncs.c (PTustep, ...).
    static const Fn1 fn1[] = {
        {"sqrt", [](double x) { return std::sqrt(x); }},
        {"exp", [](double x) { return std::exp(x); }},
        {"ln", [](double x) { return std::log(x); }},
        {"log", [](double x) { return std::log(x); }},
        {"log10", [](double x) { return std::log10(x); }},
        {"abs", [](double x) { return std::fabs(x); }},
        {"sin", [](double x) { return std::sin(x); }},
        {"cos", [](double x) { return std::cos(x); }},
        {"tan", [](double x) { return std::tan(x); }},
        {"asin", [](double x) { return std::asin(x); }},
        {"acos", [](double x) { return std::acos(x); }},
        {"atan", [](double x) { return std::atan(x); }},
        {"sinh", [](double x) { return std::sinh(x); }},
        {"cosh", [](double x) { return std::cosh(x); }},
        {"tanh", [](double x) { return std::tanh(x); }},
        {"asinh", [](double x) { return std::asinh(x); }},
        {"acosh", [](double x) { return std::acosh(x); }},
        {"atanh", [](double x) { return std::atanh(x); }},
        {"u", [](double x) { return x < 0.0 ? 0.0 : x > 0.0 ? 1.0 : 0.5; }},
        {"u2", [](double x) { return x <= 0.0 ? 0.0 : x <= 1.0 ? x : 1.0; }},
        {"uramp", [](double x) { return x < 0.0 ? 0.0 : x; }},
        {"eq0", [](double x) { return x == 0.0 ? 1.0 : 0.0; }},
        {"ne0", [](double x) { return x != 0.0 ? 1.0 : 0.0; }},
        {"gt0", [](double x) { return x > 0.0 ? 1.0 : 0.0; }},
        {"lt0", [](double x) { return x < 0.0 ? 1.0 : 0.0; }},
        {"ge0", [](double x) { return x >= 0.0 ? 1.0 : 0.0; }},
        {"le0", [](double x) { return x <= 0.0 ? 1.0 : 0.0; }},
        {"int", [](double x) { return std::trunc(x); }},
        {"nint", [](double x) { return std::nearbyint(x); }}, // half to even
        {"ceil", [](double x) { return std::ceil(x); }},
        {"floor", [](double x) { return std::floor(x); }},
        {"sgn", [](double x) { return x > 0.0 ? 1.0 : x < 0.0 ? -1.0 : 0.0; }},
        {"sign", [](double x) { return x > 0.0 ? 1.0 : x < 0.0 ? -1.0 : 0.0; }},
    };
    const std::string n = to_lower(name);
    auto arity = [&] {
        return Result<double>::fail("function `" + n + "` called with " +
                                    std::to_string(a.size()) + " args");
    };
    for (const auto &f : fn1)
        if (n == f.name)
            return a.size() == 1 ? Result<double>(f.f(a[0])) : arity();

    if (n == "pow" || n == "pwr" || n == "min" || n == "max") {
        if (a.size() != 2)
            return arity();
        if (n == "pow")
            return Result<double>(pow_hs(a[0], a[1]));
        if (n == "pwr") // sign(x)*|x|^y; a plain x^y is NaN for noise below zero
            return Result<double>(std::isnan(a[0]) ? a[0]
                                                   : std::copysign(1.0, a[0]) *
                                                         std::pow(std::fabs(a[0]), a[1]));
        return Result<double>(n == "min" ? std::fmin(a[0], a[1]) : std::fmax(a[0], a[1]));
    }
    // Statistical functions evaluate to their nominal value, the first argument.
    // limit(nom,var) is one of them; limit(x,lo,hi) is PSpice's clamp.
    if (n == "agauss" || n == "gauss" || n == "aunif" || n == "unif" || n == "limit") {
        if (a.empty())
            return arity();
        if (n == "limit" && a.size() == 3)
            return Result<double>(
                std::fmin(std::fmax(a[0], std::fmin(a[1], a[2])), std::fmax(a[1], a[2])));
        return Result<double>(a[0]);
    }
    if (n == "if")
        return a.size() == 3 ? Result<double>(a[0] != 0.0 ? a[1] : a[2]) : arity();
    return std::nullopt;
}

const std::string *str_arg(const Expr &e) {
    if (e.kind == Expr::Kind::Str)
        return &e.name;
    if (e.kind == Expr::Kind::Call && ieq(e.name, "str") && e.args.size() == 1)
        return str_arg(*e.args[0]);
    return nullptr;
}

// table_param(file, N_int, ints.., N_real, reals.., output_col)
static Result<double> eval_table_param(const std::vector<ExprPtr> &args, const Env &env) {
    auto bad = [](const std::string &m) { return Result<double>::fail("table_param: " + m); };
    const std::string *path = args.empty() ? nullptr : str_arg(*args[0]);
    if (!path)
        return bad("first argument must be a file name");
    std::size_t i = 1;
    auto next = [&](const char *missing) {
        return i < args.size() ? eval(*args[i++], env) : bad(missing);
    };
    std::vector<double> keys[2]; // integer keys, real keys
    for (auto &k : keys) {
        auto count = next("missing key count");
        if (!count)
            return count;
        if (*count < 0.0 || *count - std::trunc(*count) != 0.0)
            return bad("key count must be a non-negative integer");
        for (double c = 0; c < *count; c++) {
            auto v = next("too few keys");
            if (!v)
                return v;
            k.push_back(*v);
        }
    }
    auto col = next("missing output column");
    if (!col)
        return col;
    if (i != args.size())
        return bad("too many arguments");
    if (auto v = table_lookup(*path, keys[0], keys[1], to_i64(*col)))
        return *v;
    return bad("lookup failed in " + debug_str(*path));
}

Result<double> eval(const Expr &e, const Env &env) {
    switch (e.kind) {
    case Expr::Kind::Num:
        return e.num;
    case Expr::Kind::Var:
        return env.var(e.name);
    case Expr::Kind::Str:
        return Result<double>::fail("string literal used where a number is required");
    case Expr::Kind::Unary: {
        auto v = eval(*e.args[0], env);
        if (!v || e.un == UnOp::Pos)
            return v;
        return e.un == UnOp::Neg ? -*v : double(*v == 0.0);
    }
    case Expr::Kind::Binary: {
        auto a = eval(*e.args[0], env);
        if (!a)
            return a;
        auto b = eval(*e.args[1], env);
        if (!b)
            return b;
        return eval_binop(e.bin, *a, *b);
    }
    case Expr::Kind::Ternary: {
        auto c = eval(*e.args[0], env);
        if (!c)
            return c;
        return eval(*e.args[*c != 0.0 ? 1 : 2], env);
    }
    case Expr::Kind::Call: {
        if (ieq(e.name, "table_param"))
            return eval_table_param(e.args, env);
        std::vector<double> vals;
        vals.reserve(e.args.size());
        for (const auto &a : e.args) {
            auto v = eval(*a, env);
            if (!v)
                return v;
            vals.push_back(*v);
        }
        if (auto r = env.call_user(e.name, vals)) // user functions win
            return *r;
        if (auto r = eval_builtin(e.name, vals))
            return *r;
        return Result<double>::fail("unknown function `" + e.name + "`");
    }
    }
    return 0.0;
}

} // namespace ngparse
