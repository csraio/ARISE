#include "arise/io/pasted_peaks.hpp"

#include "arise/io/number.hpp"
#include "carbon_rows.hpp"
#include "correlation_rows.hpp"
#include "csv_table.hpp"
#include "proton_rows.hpp"
#include "text_lines.hpp"

#include <algorithm>
#include <cstddef>
#include <optional>
#include <string>
#include <string_view>
#include <utility>
#include <vector>

namespace arise::io {
namespace {

// Lines with content, numbered from 1. Unlike detail::content_lines, a lone CR also ends a
// line: pasted text can come from software that writes old Mac line ends.
std::vector<detail::Line> pasted_lines(std::string_view text) {
    constexpr std::string_view kByteOrderMark = "\xEF\xBB\xBF";
    if (text.starts_with(kByteOrderMark)) {
        text.remove_prefix(kByteOrderMark.size());
    }
    std::vector<detail::Line> lines;
    std::size_t number = 0;
    while (!text.empty()) {
        ++number;
        const auto end = text.find_first_of("\r\n");
        const auto raw = text.substr(0, end);
        if (end == std::string_view::npos) {
            text = {};
        } else {
            const bool crlf = text[end] == '\r' && end + 1 < text.size() && text[end + 1] == '\n';
            text.remove_prefix(end + (crlf ? 2 : 1));
        }
        const auto content = detail::trim(raw);
        if (!content.empty() && content.front() != '#') {
            lines.push_back({.number = number, .text = content});
        }
    }
    return lines;
}

// The fields of a line: runs of anything but tabs, semicolons and spaces.
std::vector<std::string_view> fields_of(std::string_view line) {
    constexpr std::string_view kSeparators = " \t;";
    std::vector<std::string_view> fields;
    std::size_t start = line.find_first_not_of(kSeparators);
    while (start != std::string_view::npos) {
        const auto end = line.find_first_of(kSeparators, start);
        fields.push_back(line.substr(start, end - start));
        start = end == std::string_view::npos ? end : line.find_first_not_of(kSeparators, end);
    }
    return fields;
}

// Whether `field` starts like a number: a digit, sign or decimal point ("29,5" does).
bool starts_like_a_number(std::string_view field) {
    const char c = field.front();  // fields are never empty
    return (c >= '0' && c <= '9') || c == '+' || c == '-' || c == '.';
}

bool is_letter(char c) {
    return (c >= 'a' && c <= 'z') || (c >= 'A' && c <= 'Z');
}

// Whether `line`, the first with content, is a header: it has a letter and no field starts
// like a number, so a mistyped first peak ("29,5") is an error, never skipped.
bool is_header(std::string_view line) {
    const auto fields = fields_of(line);
    return std::any_of(line.begin(), line.end(), is_letter) &&
           std::none_of(fields.begin(), fields.end(), starts_like_a_number);
}

// What a data line holds: the names of its fields in order, how many are required (the
// rest are optional), and how to say so in an error.
struct Layout {
    std::vector<std::string_view> names;
    std::size_t least = 1;
    std::string_view expected;
};

const Layout& shift_then_optional_intensity() {
    static const Layout layout{
        .names = {"shift", "intensity"},
        .least = 1,
        .expected = "a shift, optionally followed by an intensity",
    };
    return layout;
}

const Layout& shift_and_intensity() {
    static const Layout layout{
        .names = {"shift", "intensity"},
        .least = 2,
        .expected = "a shift and an intensity",
    };
    return layout;
}

const Layout& hsqc_layout() {
    static const Layout layout{
        .names = {"1H shift", "13C shift", "intensity"},
        .least = 2,
        .expected = "a 1H shift and a 13C shift, optionally followed by an intensity",
    };
    return layout;
}

// The table row of one data line, as `layout` describes it.
core::Result<detail::TableRow> read_row(const detail::Line& line, const Layout& layout) {
    const auto fields = fields_of(line.text);
    if (fields.size() < layout.least || fields.size() > layout.names.size()) {
        return detail::error_at(core::ErrorCode::ParseError, line.number,
                                "expected " + std::string{layout.expected} + ", found " +
                                    std::to_string(fields.size()) + " fields in '" +
                                    std::string{line.text} + "'");
    }
    detail::TableRow row{
        .line = line.number,
        .values = std::vector<std::optional<double>>(layout.names.size()),
        .texts = std::vector<std::string_view>(layout.names.size()),
    };
    for (std::size_t i = 0; i < fields.size(); ++i) {
        auto value = parse_decimal(fields[i]);
        if (!value.ok()) {
            return detail::error_at(core::ErrorCode::ParseError, line.number,
                                    std::string{layout.names[i]} + ": " + value.error().message);
        }
        row.values[i] = value.value();
        row.texts[i] = fields[i];
    }
    return row;
}

// Reads every data line of `text` into a peak with `convert`; the first line is skipped when
// `header` says it is one.
template <typename Peak, typename Header, typename Convert>
core::Result<std::vector<Peak>> read_pasted(std::string_view text, const Layout& layout,
                                            Header header, Convert convert) {
    auto lines = pasted_lines(text);
    if (!lines.empty() && header(lines.front().text)) {
        lines.erase(lines.begin());
    }
    std::vector<detail::TableRow> rows;
    rows.reserve(lines.size());
    for (const auto& line : lines) {
        auto row = read_row(line, layout);
        if (!row.ok()) {
            return std::move(row).error();
        }
        rows.push_back(std::move(row).value());
    }
    return detail::convert_rows<Peak>(std::move(rows), convert);
}

// Whether `line`, the first with content, is an HSQC header: every field has a letter. A
// nucleus name starts with a digit ("1H", "13C"), so is_header's rule would read it as data;
// a field without a letter ("7,28") still makes the line data, so a mistyped first peak is
// an error, never skipped.
bool is_hsqc_header(std::string_view line) {
    const auto fields = fields_of(line);
    return std::all_of(fields.begin(), fields.end(), [](std::string_view field) {
        return std::any_of(field.begin(), field.end(), is_letter);
    });
}

constexpr detail::CorrelationNames kPastedHsqcNames{
    .proton = "1H shift",
    .carbon = "13C shift",
    .swap_hint = "paste the 1H shift first, then the 13C shift",
};

}  // namespace

core::Result<std::vector<CarbonPeak>> parse_pasted_carbon(std::string_view text) {
    auto peaks = read_pasted<CarbonPeak>(text, shift_then_optional_intensity(), is_header,
                                         detail::to_carbon_peak);
    if (peaks.ok() && peaks.value().empty()) {
        return core::Error{
            .code = core::ErrorCode::ParseError,
            .message = "no 13C peaks: paste one shift per line",
        };
    }
    return peaks;
}

core::Result<std::vector<ObservedPeak>> parse_pasted_protons(std::string_view text) {
    auto peaks = read_pasted<ObservedPeak>(text, shift_then_optional_intensity(), is_header,
                                           detail::to_proton_peak);
    if (peaks.ok() && peaks.value().empty()) {
        return core::Error{
            .code = core::ErrorCode::ParseError,
            .message = "no 1H peaks: paste one shift per line",
        };
    }
    return peaks;
}

core::Result<std::vector<DeptPeak>> parse_pasted_dept(std::string_view text) {
    return read_pasted<DeptPeak>(text, shift_and_intensity(), is_header, detail::to_dept_peak);
}

core::Result<std::vector<CorrelationPeak>> parse_pasted_hsqc(std::string_view text) {
    auto peaks = read_pasted<CorrelationPeak>(
        text, hsqc_layout(), is_hsqc_header, [](const detail::TableRow& row) {
            return detail::to_correlation_peak(row, kPastedHsqcNames, true);
        });
    if (peaks.ok() && peaks.value().empty()) {
        return core::Error{
            .code = core::ErrorCode::ParseError,
            .message = "no HSQC cross peaks: paste one 1H shift and one 13C shift per line",
        };
    }
    return peaks;
}

core::Result<std::vector<CorrelationPeak>> parse_pasted_hmbc(std::string_view text) {
    auto peaks = read_pasted<CorrelationPeak>(
        text, hsqc_layout(), is_hsqc_header, [](const detail::TableRow& row) {
            return detail::to_correlation_peak(row, kPastedHsqcNames, false);
        });
    if (peaks.ok() && peaks.value().empty()) {
        return core::Error{
            .code = core::ErrorCode::ParseError,
            .message = "no HMBC cross peaks: paste one 1H shift and one 13C shift per line",
        };
    }
    return peaks;
}

}  // namespace arise::io
