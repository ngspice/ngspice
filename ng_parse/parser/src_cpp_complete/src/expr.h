// expr.h - SPICE/HSPICE numeric expressions: numbers, parser, evaluator.
//
// Grammar, loosest to tightest binding:
//   ?:   ||   &&   == !=   < > <= >=   + -   * / %   unary - + !   ** ^
// Comparisons and logical operators yield 1 or 0.
#ifndef NGPARSE_EXPR_H
#define NGPARSE_EXPR_H

#include <cstddef>
#include <memory>
#include <optional>
#include <string>
#include <string_view>
#include <utility>
#include <vector>

namespace ngparse {

// A value or an error message.  Failing to evaluate is an everyday event here
// (every expression with v(), temper, ... does), too frequent for exceptions.
template <class T> class Result {
public:
    Result(T v) : val_(std::move(v)) {}
    static Result fail(std::string msg) { return Result(std::move(msg), 0); }
    explicit operator bool() const { return val_.has_value(); }
    const T &operator*() const { return *val_; }
    const T *operator->() const { return &*val_; }
    const std::string &error() const { return err_; }
    T value_or(T d) const { return val_ ? *val_ : d; }

private:
    Result(std::string msg, int) : err_(std::move(msg)) {}
    std::optional<T> val_;
    std::string err_;
};

enum class UnOp { Neg, Pos, Not };
enum class BinOp { Add, Sub, Mul, Div, Rem, Pow, Eq, Ne, Lt, Gt, Le, Ge, And, Or };

struct Expr;
using ExprPtr = std::shared_ptr<const Expr>; // immutable, shared between threads

struct Expr {
    // Str is the file name of table_param(str("file"), ..); it has no value.
    enum class Kind { Num, Var, Unary, Binary, Ternary, Call, Str };
    Kind kind = Kind::Num;
    double num = 0.0;          // Num
    std::string name;          // Var, Call: name; Str: the text
    UnOp un = UnOp::Neg;       // Unary
    BinOp bin = BinOp::Add;    // Binary
    std::vector<ExprPtr> args; // operands or call arguments
};

// Source of parameter values and user functions for the evaluator.
class Env {
public:
    virtual ~Env() = default;
    virtual Result<double> var(const std::string &name) const = 0;
    // nullopt: no such user function (a built-in may still exist).
    virtual std::optional<Result<double>> call_user(const std::string &name,
                                                    const std::vector<double> &args) const = 0;
};

// SPICE number at the start of s: value and bytes consumed.  Engineering
// suffixes incl. meg, mil and the micro sign; trailing unit letters are skipped.
std::optional<std::pair<double, std::size_t>> parse_number(std::string_view s);

Result<ExprPtr> parse(std::string_view input);
Result<double> eval(const Expr &e, const Env &env);
double eval_binop(BinOp op, double a, double b);
// nullopt if there is no such built-in.
std::optional<Result<double>> eval_builtin(std::string_view name, const std::vector<double> &a);
// The text of "..." or str("..."), otherwise nullptr.
const std::string *str_arg(const Expr &e);

} // namespace ngparse

#endif
