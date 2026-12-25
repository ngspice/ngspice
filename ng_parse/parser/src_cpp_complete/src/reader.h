// reader.h - turns raw deck text into logical lines with their origin.
//
// Full-line comments (`*`, `#`), inline comments and blank lines are dropped,
// continuations (`+`, trailing `\\`) are joined.  Case is preserved.
#ifndef NGPARSE_READER_H
#define NGPARSE_READER_H

#include <cstddef>
#include <memory>
#include <string>
#include <string_view>
#include <vector>

namespace ngparse {

struct LogicalLine {
    std::string text;                        // joined, comment-stripped, trimmed
    std::shared_ptr<const std::string> file; // source file
    std::size_t line_no = 0;                 // 1-based number of its first physical line
};

std::vector<LogicalLine> logical_lines(std::string_view src,
                                       std::shared_ptr<const std::string> file);

} // namespace ngparse

#endif
