// preprocess.cpp - .inc/.lib expansion, see preprocess.h.
#include "preprocess.h"
#include "util.h"

#include <algorithm>

namespace fs = std::filesystem;

namespace ngparse {

static std::string show(const fs::path &p) {
    auto u = p.u8string(); // std::string in C++17, std::u8string later
    return std::string(u.begin(), u.end());
}

static std::string read(const fs::path &p) {
    std::string err;
    if (auto s = read_file(p, err))
        return std::move(*s);
    throw ExpandError("cannot read " + show(p) + ": " + err);
}

// Whitespace-separated tokens; quotes group and are removed.
static std::vector<std::string> split_tokens(sv s) {
    std::vector<std::string> out;
    std::string cur;
    char quote = 0;
    bool has = false;
    for (std::size_t i = 0; i < s.size();) {
        std::size_t n = 1;
        if (quote) {
            if (s[i] == quote)
                quote = 0;
            else
                cur += s[i];
        } else if (s[i] == '\'' || s[i] == '"') {
            quote = s[i];
            has = true;
        } else if ((n = ws_at(s, i)) != 0) {
            if (has)
                out.push_back(std::move(cur));
            cur.clear();
            has = false;
        } else {
            cur += s[i];
            has = true;
            n = 1;
        }
        i += n;
    }
    if (has)
        out.push_back(std::move(cur));
    return out;
}

static bool is_kw(sv line, sv word) {
    line = trim_start(line);
    return istarts_with(line, word) &&
           (line.size() == word.size() || line[word.size()] == ' ' || line[word.size()] == '\t');
}

// Canonical SPICE spelling for HSPICE forms (inp_fix_macro_param_func_paren_io):
//   .macro name ...      ->  .subckt name ...
//   .eom [name]          ->  .ends [name]
//   .subckt name (a b c) ->  .subckt name a b c
//   x1 (a b c) sub       ->  x1 a b c sub
static void normalize_hspice(std::string &text) {
    sv t = trim_start(text);
    if (is_kw(t, ".macro"))
        text = cat({".subckt", t.substr(6)});
    else if (is_kw(t, ".eom"))
        text = cat({".ends", t.substr(4)});

    t = trim_start(text);
    bool is_sub = is_kw(t, ".subckt");
    if (!is_sub && (t.empty() || lower(t[0]) != 'x'))
        return;
    sv rest = split_first(t).second;
    if (is_sub)
        rest = split_first(rest).second; // the subckt's name
    // Only a port list directly after the name(s); any other `(` belongs to an
    // expression.
    std::size_t open = rest.find('('), close = rest.find(')');
    if (open == npos || close == npos || close < open || !trim(rest.substr(0, open)).empty())
        return;
    std::size_t head = text.size() - rest.size();
    text[head + open] = ' ';
    text[head + close] = ' ';
}

// Make the relative file names of table_param(str("./x.table"), ..) absolute.
// They are relative to the file containing the call, which only this stage
// knows.  A name that does not resolve is left as written.
static void rewrite_table_paths(LogicalLine &l) {
    if (!icontains(l.text, "table_param"))
        return;
    fs::path dir = fs::u8path(*l.file).parent_path();
    std::string out;
    sv rest = l.text;
    for (;;) {
        std::size_t open = rest.find('"');
        std::size_t close = open == npos ? npos : rest.find('"', open + 1);
        if (close == npos)
            break;
        sv name = rest.substr(open + 1, close - open - 1);
        out += rest.substr(0, open + 1);
        fs::path p = fs::u8path(std::string(name));
        std::error_code ec;
        fs::path abs = p.is_absolute() ? p : fs::canonical(dir / p, ec);
        if (p.is_absolute() || ec)
            out += name;
        else
            out += show(abs);
        out += '"';
        rest = rest.substr(close + 1);
    }
    out += rest;
    l.text = std::move(out);
}

std::vector<LogicalLine> Expander::expand_file(const std::string &entry) {
    fs::path path = fs::u8path(entry);
    std::vector<LogicalLine> out;
    auto file = load(path);

    // The reader has dropped a title that is a comment: take it from the source.
    std::string src = utf8_lossy(read(path));
    sv first = sv(src).substr(0, src.find('\n'));
    title_ = std::string(trim_end(first));
    if (trim(title_).empty())
        title_ = "*";

    walk(file->lines, 1, path.parent_path(), out);
    for (auto &l : out) {
        normalize_hspice(l.text);
        rewrite_table_paths(l);
    }
    return out;
}

fs::path Expander::resolve(const std::string &token, const Path &base) const {
    std::error_code ec;
    fs::path p = fs::canonical(base / fs::u8path(token), ec);
    if (ec)
        throw ExpandError("cannot resolve include/library path " + debug_str(token) +
                          " relative to " + show(base));
    return p;
}

std::shared_ptr<const Expander::LoadedFile> Expander::load(const Path &path) {
    std::error_code ec;
    fs::path k = fs::canonical(path, ec);
    if (ec)
        k = path;
    if (auto it = cache_.find(k); it != cache_.end())
        return it->second;
    // Model files are often Latin-1; SPICE syntax is ASCII, so replacing stray
    // bytes only affects comments.
    std::string src = utf8_lossy(read(k));
    auto f = std::make_shared<LoadedFile>();
    f->lines = logical_lines(src, std::make_shared<const std::string>(show(k)));
    for (std::size_t i = 0; i < f->lines.size(); i++) {
        if (!is_kw(f->lines[i].text, ".lib"))
            continue;
        auto toks = split_tokens(f->lines[i].text);
        if (toks.size() == 2)
            f->sections.emplace(to_lower(toks[1]), i); // the first definition wins
    }
    cache_.emplace(k, f);
    return f;
}

bool Expander::expand_reference(const std::string &text, const Path &dir,
                                std::vector<LogicalLine> &out) {
    std::string k = kw(text);
    if (k == ".inc" || k == ".include") {
        auto toks = split_tokens(text);
        if (toks.size() > 1)
            include(resolve(toks[1], dir), out);
        return true;
    }
    if (k == ".lib") {
        auto toks = split_tokens(text);
        if (toks.size() < 3)
            return false;
        expand_section(resolve(toks[1], dir), toks[2], out);
        return true;
    }
    return false;
}

void Expander::walk(const std::vector<LogicalLine> &lines, std::size_t skip_line,
                    const Path &dir, std::vector<LogicalLine> &out) {
    for (const auto &l : lines) {
        if (l.line_no == skip_line || expand_reference(l.text, dir, out))
            continue;
        std::string k = kw(l.text);
        if (k != ".lib" && k != ".endl") // section boundaries at deck level
            out.push_back(l);
    }
}

void Expander::include(const Path &path, std::vector<LogicalLine> &out) {
    std::pair<Path, std::string> me{path, ""};
    if (std::find(active_.begin(), active_.end(), me) != active_.end())
        throw ExpandError("include/library recursion detected at " + show(path));
    auto file = load(path);
    active_.push_back(me);
    walk(file->lines, 0, path.parent_path(), out);
    active_.pop_back();
}

void Expander::expand_section(const Path &path, const std::string &section,
                              std::vector<LogicalLine> &out) {
    auto file = load(path);
    std::pair<Path, std::string> me{path, to_lower(section)};
    auto it = file->sections.find(me.second);
    if (it == file->sections.end())
        throw ExpandError("library file " + show(path) + ": section .lib " + section +
                          " not found");
    if (std::find(active_.begin(), active_.end(), me) != active_.end())
        throw ExpandError("include/library recursion detected at " + show(path));
    active_.push_back(me);
    fs::path dir = path.parent_path();
    for (std::size_t i = it->second + 1; i < file->lines.size(); i++) {
        const auto &l = file->lines[i];
        if (kw(l.text) == ".endl") {
            active_.pop_back();
            return;
        }
        // A nested one-token `.lib <name>` stays in the text, as in ngspice.
        if (!expand_reference(l.text, dir, out))
            out.push_back(l);
    }
    throw ExpandError("library file " + show(path) + ": section .lib " + section +
                      " has no matching .endl");
}

} // namespace ngparse
