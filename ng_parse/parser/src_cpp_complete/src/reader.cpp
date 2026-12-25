// reader.cpp - logical-line reader, see reader.h.
#include "reader.h"
#include "util.h"

namespace ngparse {

// Start of an inline comment, npos if there is none.  Mirrors ngspice
// inpcom.c::inp_stripcomments_line in HSPICE mode:
//   * quoted strings are skipped, `;` and `//` always start a comment;
//   * outside `.control`, `$` starts one whatever precedes it (foundry decks
//     write `l=10u$ comment`);
//   * inside `.control` only `$ ` does, so `$&x` and `$var` survive.
static std::size_t inline_comment_start(sv s, bool in_control) {
    std::size_t i = 0;
    while (i < s.size()) {
        char c = s[i];
        if (c == '"' || c == '\'') {
            i++;
            while (i < s.size() && !(s[i] == c && s[i - 1] != '\\'))
                i++;
            i++;
            continue;
        }
        if (c == ';' || (c == '/' && i + 1 < s.size() && s[i + 1] == '/'))
            return i;
        if (c == '$' && (!in_control || (i + 1 < s.size() && s[i + 1] == ' ')))
            return i;
        i++;
    }
    return npos;
}

// HSPICE `\\` at the end of a line continues it on the next one.  As in ngspice
// (chk_for_line_continuation) the `\\` is dropped and the next line gets a
// leading `+`.  The number of lines does not change.
static std::string splice_shell_continuations(sv src) {
    std::string out;
    out.reserve(src.size() + 16);
    bool continued = false;
    for (sv raw : split_lines(src)) {
        std::string line = continued ? cat({"+", raw}) : std::string(raw);
        continued = false;
        sv end = trim_end(line);
        sv start = trim_start(end);
        char first = start.empty() ? '\0' : start[0];
        if (first != '*' && first != '$' && ends_with(end, "\\\\")) {
            continued = true;
            out += end.substr(0, end.size() - 2);
        } else {
            out += line;
        }
        out += '\n';
    }
    return out;
}

std::vector<LogicalLine> logical_lines(sv src, std::shared_ptr<const std::string> file) {
    std::vector<LogicalLine> out;
    std::string spliced = splice_shell_continuations(src);
    bool in_control = false;
    std::size_t line_no = 0;
    for (sv raw : split_lines(spliced)) {
        line_no++;
        // A comment line between a card and its `+` line does not end the card.
        sv t = trim_start(raw);
        if (!t.empty() && (t[0] == '*' || t[0] == '#'))
            continue;

        sv first = nth_token(raw, 0);
        if (ieq(first, ".control"))
            in_control = true;
        else if (ieq(first, ".endc"))
            in_control = false;

        sv text = trim(raw.substr(0, inline_comment_start(raw, in_control)));
        if (text.empty())
            continue;
        if (text[0] == '+') {
            text = trim_start(text.substr(1));
            if (!out.empty()) {
                out.back().text += ' ';
                out.back().text += text;
                continue;
            }
        }
        out.push_back({std::string(text), file, line_no});
    }
    return out;
}

} // namespace ngparse
