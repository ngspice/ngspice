// util.h - text and number helpers shared by all stages.
//
// Text is UTF-8 in std::string.  Two notions of whitespace occur, and both are
// needed to reproduce the reference parser: functions working on text honour
// Unicode whitespace (ws_at, trim, split_ws), byte scanners only the Latin-1
// range (is_byte_ws).
#ifndef NGPARSE_UTIL_H
#define NGPARSE_UTIL_H

#include <cstddef>
#include <filesystem>
#include <initializer_list>
#include <optional>
#include <string>
#include <string_view>
#include <utility>
#include <vector>

namespace ngparse {

using sv = std::string_view;
constexpr std::size_t npos = std::string_view::npos;

// Locale-independent ASCII classification (the <cctype> functions depend on the
// locale and are undefined for negative char values).
inline bool is_digit(char c) { return c >= '0' && c <= '9'; }
inline bool is_alpha(char c) { return (c >= 'a' && c <= 'z') || (c >= 'A' && c <= 'Z'); }
inline bool is_alnum(char c) { return is_digit(c) || is_alpha(c); }
inline bool is_ident(char c) { return is_alnum(c) || c == '_'; }
inline char lower(char c) { return c >= 'A' && c <= 'Z' ? char(c + 32) : c; }

// A single byte read as a Latin-1 character: is it whitespace?
inline bool is_byte_ws(char ch) {
    unsigned char c = static_cast<unsigned char>(ch);
    return (c >= 9 && c <= 13) || c == 32 || c == 0x85 || c == 0xA0;
}

// Length in bytes of the whitespace character at s[i], 0 if there is none.
std::size_t ws_at(sv s, std::size_t i);

// Position of the first whitespace character, npos if there is none.
std::size_t find_ws(sv s);
sv trim_start(sv s);
sv trim_end(sv s);
inline sv trim(sv s) { return trim_end(trim_start(s)); }
// Strip any of the (ASCII) characters in `set` from both ends.
sv trim_chars(sv s, sv set);

std::vector<sv> split_ws(sv s);
// The n-th whitespace-separated token, empty if there are fewer.
sv nth_token(sv s, std::size_t n);
// First token and everything after it (leading whitespace skipped first).
std::pair<sv, sv> split_first(sv s);
// Split at the first whitespace character, which is dropped.
std::pair<sv, sv> split_once_ws(sv s);
std::vector<sv> split_char(sv s, char c);
std::vector<sv> split_lines(sv s);

std::string to_lower(sv s);
// Case-insensitive key of a parameter, node, model or subckt name.
inline std::string key(sv s) { return to_lower(s); }
// Lowercased first token of a card.
inline std::string kw(sv line) { return to_lower(nth_token(line, 0)); }

bool ieq(sv a, sv b);
inline bool starts_with(sv s, sv p) { return s.substr(0, p.size()) == p; }
inline bool ends_with(sv s, sv p) {
    return s.size() >= p.size() && s.substr(s.size() - p.size()) == p;
}
inline bool istarts_with(sv s, sv p) { return ieq(s.substr(0, p.size()), p); }
inline bool contains(sv s, sv p) { return s.find(p) != npos; }
bool icontains(sv s, sv p);

// s without a leading `open` and trailing `close`, or nullopt if either is absent.
std::optional<sv> strip_pair(sv s, char open, char close);

template <class V> std::string join(const V &v, sv sep) {
    std::string out;
    bool first = true;
    for (const auto &x : v) {
        if (!first)
            out += sep;
        first = false;
        out += x;
    }
    return out;
}

// Concatenate string-like pieces.
inline std::string cat(std::initializer_list<sv> parts) {
    std::size_t n = 0;
    for (sv p : parts)
        n += p.size();
    std::string out;
    out.reserve(n);
    for (sv p : parts)
        out += p;
    return out;
}

// Append one byte as the Latin-1 character it denotes, encoded in UTF-8.
//
// NOTE: applied to the bytes of a multi-byte character this encodes it twice
// (`µ` -> `Âµ`).  The Rust parser does exactly that for text outside of `{..}`
// and `'..'` spans, and the port keeps it so that both outputs stay comparable.
// Replacing the body by `out.push_back(c)` corrects it everywhere.
inline void push_latin1(std::string &out, char ch) {
    unsigned char c = static_cast<unsigned char>(ch);
    if (c < 0x80) {
        out.push_back(ch);
    } else {
        out.push_back(char(0xC0 | (c >> 6)));
        out.push_back(char(0x80 | (c & 0x3F)));
    }
}

// The first (possibly multi-byte) character of s.
sv first_char(sv s);

bool is_utf8(sv s);
// Copy of s in which malformed UTF-8 sequences are replaced by U+FFFD.
std::string utf8_lossy(std::string s);

// Contents of a file; nullopt and a message in `err` on failure.
std::optional<std::string> read_file(const std::filesystem::path &p, std::string &err);

// Parse all of s as a decimal floating point number (no SPICE suffixes).
std::optional<double> parse_f64(sv s);
// Parse all of s as a non-negative integer.
std::optional<std::size_t> parse_usize(sv s);
// Format a resolved value: 15 fraction digits, exponent without padding (1.0..e-6).
std::string fmt_num(double v);
// Shortest decimal text that reads back as v.
std::string fmt_shortest(double v);
double powi(double a, int n);
long long to_i64(double v); // saturating, NaN -> 0

// s in double quotes, with escapes, for messages.
std::string debug_str(sv s);

} // namespace ngparse

#endif
