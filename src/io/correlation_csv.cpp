#include "arise/io/correlation_csv.hpp"

#include "arise/io/carbon_csv.hpp"
#include "arise/io/peak_csv.hpp"
#include "correlation_rows.hpp"
#include "csv_table.hpp"

#include <array>
#include <cstddef>
#include <utility>

namespace arise::io {
namespace {

using detail::CorrelationNames;

// Indices into kColumns.
constexpr std::size_t kProton = 0;
constexpr std::size_t kCarbon = 1;
constexpr std::size_t kIntensity = 2;

constexpr std::array kColumns{
    detail::ColumnSpec{.name = "h_ppm", .required = true},
    detail::ColumnSpec{.name = "c_ppm", .required = true},
    detail::ColumnSpec{.name = "intensity", .required = false},
};

constexpr CorrelationNames kCsvNames{
    .proton = "h_ppm",
    .carbon = "c_ppm",
    .swap_hint = "are the h_ppm and c_ppm columns swapped?",
};

}  // namespace

namespace detail {

core::Result<CorrelationPeak> to_correlation_peak(const TableRow& row,
                                                  const CorrelationNames& names,
                                                  bool nonzero_intensity) {
    const ShiftWindow proton_window{
        .nucleus = "1H",
        .min = kMinProtonShift,
        .max = kMaxProtonShift,
        .hint = names.swap_hint,
    };
    const ShiftWindow carbon_window{
        .nucleus = "13C",
        .min = kMinCarbonShift,
        .max = kMaxCarbonShift,
        .hint = names.swap_hint,
    };
    auto proton = shift_in_window(row, kProton, names.proton, proton_window);
    if (!proton.ok()) {
        return std::move(proton).error();
    }
    auto carbon = shift_in_window(row, kCarbon, names.carbon, carbon_window);
    if (!carbon.ok()) {
        return std::move(carbon).error();
    }
    if (nonzero_intensity && row.values[kIntensity] == 0.0) {
        return error_at(core::ErrorCode::OutOfRange, row.line,
                        "intensity must be nonzero (its sign is the HSQC edit phase)");
    }
    return CorrelationPeak{
        .proton = proton.value(),
        .carbon = carbon.value(),
        .intensity = row.values[kIntensity],
    };
}

}  // namespace detail

core::Result<std::vector<CorrelationPeak>> parse_hsqc_csv(std::string_view text) {
    return detail::convert_rows<CorrelationPeak>(
        detail::read_numeric_table(text, kColumns), [](const detail::TableRow& row) {
            return detail::to_correlation_peak(row, kCsvNames, true);
        });
}

core::Result<std::vector<CorrelationPeak>> parse_hmbc_csv(std::string_view text) {
    return detail::convert_rows<CorrelationPeak>(
        detail::read_numeric_table(text, kColumns), [](const detail::TableRow& row) {
            return detail::to_correlation_peak(row, kCsvNames, false);
        });
}

}  // namespace arise::io
