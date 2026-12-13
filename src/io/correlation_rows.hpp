#pragma once
// Internal to arise_io: turning a numeric table row into an HSQC cross peak, shared by the CSV
// reader (correlation_csv.cpp) and the paste reader (pasted_peaks.cpp), so both apply the same
// value checks. Row layout: 1H shift (column 0), 13C shift (column 1), optional intensity
// (column 2).

#include "arise/io/correlation_csv.hpp"
#include "csv_table.hpp"

#include <string_view>

namespace arise::io::detail {

/// How messages name the two shifts, and what to suggest when a shift is outside its window
/// (most likely the two were exchanged).
struct CorrelationNames {
    std::string_view proton;
    std::string_view carbon;
    std::string_view swap_hint;
};

/// The cross peak of `row`: OutOfRange for a 1H or 13C shift outside its window, or a zero
/// intensity (`nonzero_intensity`, an edited HSQC's phase).
[[nodiscard]] core::Result<CorrelationPeak> to_correlation_peak(const TableRow& row,
                                                                const CorrelationNames& names,
                                                                bool nonzero_intensity);

}  // namespace arise::io::detail
