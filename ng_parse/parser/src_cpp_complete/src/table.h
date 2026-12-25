// table.h - HSPICE table_param(): parameter lookup in a table file.
//
//   table_param(file, N_int, int_1.., N_real, real_1.., output_col)
//
// Integer keys match exactly, real keys are interpolated multilinearly (clamped,
// never extrapolated), output_col counts the value columns from 1.  Mirrors
// ngspice src/frontend/numparam/table_param.c.
#ifndef NGPARSE_TABLE_H
#define NGPARSE_TABLE_H

#include <optional>
#include <string>
#include <vector>

namespace ngparse {

// nullopt on any failure (no file, no matching row, column out of range); the
// caller then reports the parameter rather than inventing a value.
std::optional<double> table_lookup(const std::string &path, const std::vector<double> &ints,
                                   const std::vector<double> &reals, long long output_col);

} // namespace ngparse

#endif
