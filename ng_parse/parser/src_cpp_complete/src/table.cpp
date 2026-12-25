// table.cpp - table_param() lookup, see table.h.
#include "table.h"
#include "util.h"

#include <algorithm>
#include <cmath>
#include <filesystem>
#include <memory>
#include <mutex>
#include <unordered_map>

namespace ngparse {

namespace {

struct Table {
    std::size_t n_cols = 0;
    std::vector<double> rows;
    std::size_t n_rows() const { return rows.size() / n_cols; }
    double at(std::size_t r, std::size_t c) const { return rows[r * n_cols + c]; }
};

} // namespace

// The first non-blank line must be the `#` header; its token count fixes the
// number of columns.  Rows of a different width are skipped.
static std::shared_ptr<const Table> load(const std::string &path) {
    std::string err;
    auto raw = read_file(std::filesystem::u8path(path), err);
    if (!raw)
        return nullptr;
    const std::string text = utf8_lossy(std::move(*raw));
    auto t = std::make_shared<Table>();
    for (sv l : split_lines(text)) {
        l = trim_start(l);
        if (l.empty())
            continue;
        if (!t->n_cols) {
            if (l[0] != '#')
                return nullptr;
            t->n_cols = split_ws(l.substr(1)).size();
            if (!t->n_cols)
                return nullptr;
            continue;
        }
        if (l[0] == '*' || l[0] == '#')
            continue;
        std::vector<double> vals;
        for (sv tok : split_ws(l))
            if (auto v = parse_f64(tok))
                vals.push_back(*v);
        if (vals.size() == t->n_cols)
            t->rows.insert(t->rows.end(), vals.begin(), vals.end());
    }
    if (t->rows.empty())
        return nullptr;
    return t;
}

// Decks reference one table file hundreds of times: cache for the process
// lifetime, as ngspice does (failures too).
static std::shared_ptr<const Table> get(const std::string &path) {
    static std::mutex mutex;
    static std::unordered_map<std::string, std::shared_ptr<const Table>> cache;
    std::lock_guard<std::mutex> lock(mutex);
    auto it = cache.find(path);
    if (it == cache.end())
        it = cache.emplace(path, load(path)).first;
    return it->second;
}

std::optional<double> table_lookup(const std::string &path, const std::vector<double> &ints,
                                   const std::vector<double> &reals, long long output_col) {
    auto tp = get(path);
    if (!tp || output_col < 1)
        return std::nullopt;
    const Table &t = *tp;
    const std::size_t ni = ints.size(), nr = reals.size();
    if (ni + nr >= t.n_cols || std::size_t(output_col) > t.n_cols - ni - nr)
        return std::nullopt;
    const std::size_t col = ni + nr + std::size_t(output_col) - 1;

    std::vector<std::size_t> rows; // those matching the integer keys
    for (std::size_t r = 0; r < t.n_rows(); r++) {
        bool ok = true;
        for (std::size_t i = 0; i < ni && ok; i++)
            ok = std::fabs(t.at(r, i) - ints[i]) <= 0.5;
        if (ok)
            rows.push_back(r);
    }
    if (rows.empty())
        return std::nullopt;
    if (!nr)
        return t.at(rows[0], col);

    // Bracketing grid values and interpolation weight per real key.
    std::vector<double> lo(nr), hi(nr), w(nr);
    for (std::size_t d = 0; d < nr; d++) {
        double target = reals[d], best_lo = -HUGE_VAL, best_hi = HUGE_VAL;
        bool have_lo = false, have_hi = false;
        for (std::size_t r : rows) {
            double v = t.at(r, ni + d);
            if (v <= target && v > best_lo)
                best_lo = v, have_lo = true;
            if (v >= target && v < best_hi)
                best_hi = v, have_hi = true;
        }
        if (!have_lo && !have_hi)
            return std::nullopt;
        if (!have_lo)
            best_lo = best_hi;
        if (!have_hi)
            best_hi = best_lo;
        lo[d] = best_lo;
        hi[d] = best_hi;
        w[d] = best_hi == best_lo
                   ? 0.0
                   : std::clamp((target - best_lo) / (best_hi - best_lo), 0.0, 1.0);
    }

    // Sum over the 2^nr corners of the bracketing box.
    double sum = 0.0, wsum = 0.0;
    for (std::size_t c = 0; c < (std::size_t(1) << nr); c++) {
        double weight = 1.0;
        std::vector<double> want(nr);
        for (std::size_t d = 0; d < nr; d++) {
            bool upper = c & (std::size_t(1) << d);
            want[d] = upper ? hi[d] : lo[d];
            weight *= upper ? w[d] : 1.0 - w[d];
        }
        if (weight == 0.0)
            continue;
        for (std::size_t r : rows) {
            bool hit = true;
            for (std::size_t d = 0; d < nr && hit; d++)
                hit = std::fabs(t.at(r, ni + d) - want[d]) <=
                      1e-12 * (std::fabs(want[d]) + 1e-30);
            if (hit) {
                sum += weight * t.at(r, col);
                wsum += weight;
                break;
            }
        }
    }
    if (wsum == 0.0)
        return std::nullopt;
    return sum;
}

} // namespace ngparse
