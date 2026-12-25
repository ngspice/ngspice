// util.cpp - text and number helpers, see util.h.
#include "util.h"

#include <cerrno>
#include <charconv>
#include <climits>
#include <clocale>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <iterator>
#include <system_error>
#if __has_include(<version>)
#include <version>
#endif

#ifdef _WIN32
#ifndef NOMINMAX
#define NOMINMAX
#endif
#ifndef WIN32_LEAN_AND_MEAN
#define WIN32_LEAN_AND_MEAN
#endif
#include <windows.h>
#endif

namespace ngparse {

static unsigned char ub(sv s, std::size_t i) { return static_cast<unsigned char>(s[i]); }

std::size_t ws_at(sv s, std::size_t i) {
    unsigned char c = ub(s, i);
    if (c < 0x80)
        return (c >= 9 && c <= 13) || c == 32 ? 1 : 0;
    std::size_t left = s.size() - i;
    if (c == 0xC2)
        return left >= 2 && (ub(s, i + 1) == 0x85 || ub(s, i + 1) == 0xA0) ? 2 : 0;
    if (left < 3)
        return 0;
    unsigned char d = ub(s, i + 1), e = ub(s, i + 2);
    if (c == 0xE1)
        return d == 0x9A && e == 0x80 ? 3 : 0; // U+1680
    if (c == 0xE2) {
        if (d == 0x80) // U+2000..200A, 2028, 2029, 202F
            return (e >= 0x80 && e <= 0x8A) || e == 0xA8 || e == 0xA9 || e == 0xAF ? 3 : 0;
        return d == 0x81 && e == 0x9F ? 3 : 0; // U+205F
    }
    if (c == 0xE3)
        return d == 0x80 && e == 0x80 ? 3 : 0; // U+3000
    return 0;
}

std::size_t find_ws(sv s) {
    for (std::size_t i = 0; i < s.size(); i++)
        if (ws_at(s, i))
            return i;
    return npos;
}

sv trim_start(sv s) {
    while (!s.empty()) {
        std::size_t n = ws_at(s, 0);
        if (!n)
            break;
        s.remove_prefix(n);
    }
    return s;
}

sv trim_end(sv s) {
    while (!s.empty()) {
        std::size_t i = s.size() - 1;
        while (i > 0 && (ub(s, i) & 0xC0) == 0x80)
            i--;
        std::size_t n = ws_at(s, i);
        if (!n || i + n != s.size())
            break;
        s.remove_suffix(n);
    }
    return s;
}

sv trim_chars(sv s, sv set) {
    std::size_t a = s.find_first_not_of(set);
    if (a == npos)
        return {};
    return s.substr(a, s.find_last_not_of(set) - a + 1);
}

std::vector<sv> split_ws(sv s) {
    std::vector<sv> out;
    for (;;) {
        s = trim_start(s);
        if (s.empty())
            return out;
        std::size_t e = find_ws(s);
        out.push_back(s.substr(0, e));
        if (e == npos)
            return out;
        s.remove_prefix(e);
    }
}

sv nth_token(sv s, std::size_t n) {
    for (;; n--) {
        s = trim_start(s);
        std::size_t e = find_ws(s);
        if (n == 0)
            return s.substr(0, e);
        if (e == npos)
            return {};
        s.remove_prefix(e);
    }
}

std::pair<sv, sv> split_first(sv s) {
    s = trim_start(s);
    std::size_t e = find_ws(s);
    if (e == npos)
        return {s, {}};
    return {s.substr(0, e), s.substr(e)};
}

std::pair<sv, sv> split_once_ws(sv s) {
    std::size_t e = find_ws(s);
    if (e == npos)
        return {s, {}};
    return {s.substr(0, e), s.substr(e + ws_at(s, e))};
}

std::vector<sv> split_char(sv s, char c) {
    std::vector<sv> out;
    for (;;) {
        std::size_t e = s.find(c);
        out.push_back(s.substr(0, e));
        if (e == npos)
            return out;
        s.remove_prefix(e + 1);
    }
}

std::vector<sv> split_lines(sv s) {
    std::vector<sv> out;
    while (!s.empty()) {
        std::size_t e = s.find('\n');
        if (e == npos) {
            out.push_back(s); // a lone CR at the very end is kept
            break;
        }
        sv l = s.substr(0, e);
        if (!l.empty() && l.back() == '\r')
            l.remove_suffix(1);
        out.push_back(l);
        s.remove_prefix(e + 1);
    }
    return out;
}

std::string to_lower(sv s) {
    std::string out(s);
    for (char &c : out)
        c = lower(c);
    return out;
}

bool ieq(sv a, sv b) {
    if (a.size() != b.size())
        return false;
    for (std::size_t i = 0; i < a.size(); i++)
        if (lower(a[i]) != lower(b[i]))
            return false;
    return true;
}

bool icontains(sv s, sv p) {
    for (std::size_t i = 0; i + p.size() <= s.size(); i++)
        if (ieq(s.substr(i, p.size()), p))
            return true;
    return false;
}

std::optional<sv> strip_pair(sv s, char open, char close) {
    if (s.size() < 2 || s.front() != open || s.back() != close)
        return std::nullopt;
    return s.substr(1, s.size() - 2);
}

sv first_char(sv s) {
    std::size_t n = s.empty() ? 0 : 1;
    while (n < s.size() && (ub(s, n) & 0xC0) == 0x80)
        n++;
    return s.substr(0, n);
}

// Length of the UTF-8 sequence at s[i].  Malformed: ok = false and the length of
// the part that one replacement character stands for.
static std::size_t utf8_seq(sv s, std::size_t i, bool &ok) {
    unsigned char c = ub(s, i);
    ok = true;
    if (c < 0x80)
        return 1;
    std::size_t n;
    unsigned char lo = 0x80, hi = 0xBF; // range of the second byte
    if (c >= 0xC2 && c <= 0xDF) {
        n = 2;
    } else if (c >= 0xE0 && c <= 0xEF) {
        n = 3;
        if (c == 0xE0)
            lo = 0xA0;
        if (c == 0xED)
            hi = 0x9F;
    } else if (c >= 0xF0 && c <= 0xF4) {
        n = 4;
        if (c == 0xF0)
            lo = 0x90;
        if (c == 0xF4)
            hi = 0x8F;
    } else {
        ok = false;
        return 1;
    }
    for (std::size_t k = 1; k < n; k++) {
        if (i + k >= s.size() || ub(s, i + k) < lo || ub(s, i + k) > hi) {
            ok = false;
            return k;
        }
        lo = 0x80;
        hi = 0xBF;
    }
    return n;
}

bool is_utf8(sv s) {
    bool ok = true;
    for (std::size_t i = 0; i < s.size() && ok;)
        i += utf8_seq(s, i, ok);
    return ok;
}

#ifdef _WIN32

// Not std::ifstream: ngspice may hand us its own temporary file, opened to be
// deleted on close.  Windows opens that a second time only with FILE_SHARE_DELETE.
std::optional<std::string> read_file(const std::filesystem::path &p, std::string &err) {
    HANDLE h = CreateFileW(p.c_str(), GENERIC_READ,
                           FILE_SHARE_READ | FILE_SHARE_WRITE | FILE_SHARE_DELETE, nullptr,
                           OPEN_EXISTING, FILE_ATTRIBUTE_NORMAL, nullptr);
    DWORD code = 0;
    std::string s;
    if (h == INVALID_HANDLE_VALUE) {
        code = GetLastError();
    } else {
        std::vector<char> buf(1 << 16);
        DWORD n = 0;
        do {
            if (!ReadFile(h, buf.data(), DWORD(buf.size()), &n, nullptr)) {
                code = GetLastError();
                break;
            }
            s.append(buf.data(), n);
        } while (n > 0);
        CloseHandle(h);
    }
    if (!code)
        return s;
    err = std::error_code(int(code), std::system_category()).message();
    return std::nullopt;
}

#else

std::optional<std::string> read_file(const std::filesystem::path &p, std::string &err) {
    std::error_code ec;
    if (std::filesystem::is_directory(p, ec)) {
        err = "is a directory";
        return std::nullopt;
    }
    errno = 0;
    std::ifstream f(p, std::ios::binary);
    if (f) {
        std::string s((std::istreambuf_iterator<char>(f)), std::istreambuf_iterator<char>());
        if (!f.bad())
            return s;
    }
    err = errno ? std::strerror(errno) : "read error";
    return std::nullopt;
}

#endif

std::string utf8_lossy(std::string s) {
    if (is_utf8(s))
        return s;
    std::string out;
    out.reserve(s.size() + 16);
    for (std::size_t i = 0; i < s.size();) {
        bool ok;
        std::size_t n = utf8_seq(s, i, ok);
        if (ok)
            out.append(s, i, n);
        else
            out += "\xEF\xBF\xBD";
        i += n;
    }
    return out;
}

// strtod on text known to be a number; honours a non-"C" LC_NUMERIC.
static double via_strtod(std::string s) {
    const char *dp = std::localeconv()->decimal_point;
    std::size_t p = s.find('.');
    if (p != std::string::npos && dp && *dp && !(dp[0] == '.' && !dp[1]))
        s.replace(p, 1, dp);
    return std::strtod(s.c_str(), nullptr);
}

std::optional<double> parse_f64(sv s) {
    sv t = s;
    bool neg = false;
    if (!t.empty() && (t[0] == '+' || t[0] == '-')) {
        neg = t[0] == '-';
        t.remove_prefix(1);
    }
    if (ieq(t, "inf") || ieq(t, "infinity"))
        return neg ? -HUGE_VAL : HUGE_VAL;
    if (ieq(t, "nan"))
        return std::nan("");
    std::size_t i = 0, digits = 0;
    while (i < t.size() && is_digit(t[i]))
        i++, digits++;
    if (i < t.size() && t[i] == '.') {
        i++;
        while (i < t.size() && is_digit(t[i]))
            i++, digits++;
    }
    if (!digits)
        return std::nullopt;
    if (i < t.size() && (t[i] == 'e' || t[i] == 'E')) {
        i++;
        if (i < t.size() && (t[i] == '+' || t[i] == '-'))
            i++;
        std::size_t st = i;
        while (i < t.size() && is_digit(t[i]))
            i++;
        if (i == st)
            return std::nullopt;
    }
    if (i != t.size())
        return std::nullopt;
    double v;
#ifdef __cpp_lib_to_chars
    auto r = std::from_chars(t.data(), t.data() + t.size(), v);
    if (r.ec != std::errc()) // out of range: strtod gives HUGE_VAL or 0
        v = via_strtod(std::string(t));
#else
    v = via_strtod(std::string(t));
#endif
    return neg ? -v : v;
}

std::optional<std::size_t> parse_usize(sv s) {
    if (!s.empty() && s[0] == '+')
        s.remove_prefix(1);
    std::size_t v = 0;
    auto r = std::from_chars(s.data(), s.data() + s.size(), v);
    if (s.empty() || r.ec != std::errc() || r.ptr != s.data() + s.size())
        return std::nullopt;
    return v;
}

std::string fmt_num(double v) {
    if (std::isnan(v))
        return "NaN";
    if (std::isinf(v))
        return v < 0 ? "-inf" : "inf";
    char buf[64];
#ifdef __cpp_lib_to_chars
    auto r = std::to_chars(buf, buf + sizeof buf, v, std::chars_format::scientific, 15);
    std::string s(buf, r.ptr);
#else
    std::snprintf(buf, sizeof buf, "%.15e", v);
    std::string s(buf);
    if (std::size_t c = s.find(','); c != std::string::npos)
        s[c] = '.';
#endif
    // e+03 -> e3, e-06 -> e-6
    std::size_t e = s.find('e');
    std::string out = s.substr(0, e + 1);
    std::size_t i = e + 1;
    if (s[i] == '-')
        out += '-';
    if (s[i] == '-' || s[i] == '+')
        i++;
    while (i + 1 < s.size() && s[i] == '0')
        i++;
    return out + s.substr(i);
}

std::string fmt_shortest(double v) {
    char buf[400];
#ifdef __cpp_lib_to_chars
    auto r = std::to_chars(buf, buf + sizeof buf, v, std::chars_format::fixed);
    return std::string(buf, r.ptr);
#else
    std::snprintf(buf, sizeof buf, "%.17g", v);
    return buf;
#endif
}

double powi(double a, int n) {
    unsigned k = n < 0 ? 0u - unsigned(n) : unsigned(n);
    double r = 1.0;
    for (;;) {
        if (k & 1)
            r *= a;
        k >>= 1;
        if (!k)
            break;
        a *= a;
    }
    return n < 0 ? 1.0 / r : r;
}

long long to_i64(double v) {
    if (std::isnan(v))
        return 0;
    if (v >= 9223372036854775808.0)
        return LLONG_MAX;
    if (v < -9223372036854775808.0)
        return LLONG_MIN;
    return static_cast<long long>(v);
}

std::string debug_str(sv s) {
    std::string out = "\"";
    for (char ch : s) {
        unsigned char c = static_cast<unsigned char>(ch);
        if (ch == '"' || ch == '\\') {
            out += '\\';
            out += ch;
        } else if (ch == '\t') {
            out += "\\t";
        } else if (ch == '\n') {
            out += "\\n";
        } else if (ch == '\r') {
            out += "\\r";
        } else if (c < 0x20 || c == 0x7F) {
            char b[12];
            std::snprintf(b, sizeof b, "\\u{%x}", c);
            out += b;
        } else {
            out += ch;
        }
    }
    return out + '"';
}

} // namespace ngparse
