// preprocess.h - .inc/.include/.lib expansion (HSPICE semantics).
//
//   .inc <file>             include the whole file
//   .lib <file> <section>   splice the body of that section
//   .lib <section>          section definition, ends at the first .endl
//
// Paths are relative to the file containing the reference.  Every file is read
// and indexed once.  Not handled: .alter, .title, .hdl, .del, $ENV in paths,
// one-token `.lib <file>` includes (lt/ps modes).
#ifndef NGPARSE_PREPROCESS_H
#define NGPARSE_PREPROCESS_H

#include "reader.h"

#include <filesystem>
#include <map>
#include <memory>
#include <stdexcept>
#include <string>
#include <unordered_map>
#include <vector>

namespace ngparse {

struct ExpandError : std::runtime_error {
    using std::runtime_error::runtime_error;
};

class Expander {
public:
    // Flatten the deck at `entry` (UTF-8 path).  Throws ExpandError.
    std::vector<LogicalLine> expand_file(const std::string &entry);

    // First physical line of the top deck.  SPICE always takes it as the title,
    // even if it looks like a card, so it is never part of the expanded cards.
    // Included files have no title.  Never empty: "*" stands for a blank one, as
    // whoever reads the emitted deck will consume its first line regardless.
    const std::string &title() const { return title_; }

private:
    using Path = std::filesystem::path;
    struct LoadedFile {
        std::vector<LogicalLine> lines;
        // lowercased section name -> index of its `.lib <name>` line
        std::unordered_map<std::string, std::size_t> sections;
    };

    Path resolve(const std::string &token, const Path &base) const;
    std::shared_ptr<const LoadedFile> load(const Path &path);
    // Handles .inc and .lib references; false if `l` is an ordinary card.
    bool expand_reference(const std::string &text, const Path &dir,
                          std::vector<LogicalLine> &out);
    void walk(const std::vector<LogicalLine> &lines, std::size_t skip_line, const Path &dir,
              std::vector<LogicalLine> &out);
    void include(const Path &path, std::vector<LogicalLine> &out);
    void expand_section(const Path &path, const std::string &section,
                        std::vector<LogicalLine> &out);

    std::map<Path, std::shared_ptr<const LoadedFile>> cache_;
    std::vector<std::pair<Path, std::string>> active_; // recursion guard
    std::string title_;
};

} // namespace ngparse

#endif
