#include "arise/predict/shift_table.hpp"

#include "arise/chem/perception.hpp"

#include <algorithm>
#include <array>
#include <bit>
#include <cmath>
#include <map>
#include <string>
#include <utility>

namespace arise::predict {
namespace {

// The written layout (all integers little-endian):
//   "ARST" | version u32 = 1 | max radius u32 |
//   per radius 0..max: entry count u32, then per entry (codes strictly ascending)
//     code u64 | median i32 (0.001 ppm) | spread u32 (0.001 ppm) | molecules u32 (>= 1)
constexpr std::array<std::byte, 4> kMagic = {
    std::byte{'A'},
    std::byte{'R'},
    std::byte{'S'},
    std::byte{'T'},
};
constexpr std::uint32_t kVersion = 1;
constexpr double kUnitsPerPpm = 1000.0;

std::int32_t to_units(double ppm) noexcept {
    return static_cast<std::int32_t>(std::lround(ppm * kUnitsPerPpm));
}

// The median of `values` (sorted in place): the middle one, or the mean of the middle two.
double median_of(std::vector<double>& values) {
    std::sort(values.begin(), values.end());
    const std::size_t n = values.size();
    return n % 2 == 1 ? values[n / 2] : (values[(n / 2) - 1] + values[n / 2]) / 2.0;
}

ShiftTable::Entry entry_of(std::uint64_t code, std::vector<double>& values) {
    const double median = median_of(values);
    std::vector<double> deviations;
    deviations.reserve(values.size());
    for (const double value : values) {
        deviations.push_back(std::abs(value - median));
    }
    return {
        .code = code,
        .median = to_units(median),
        .spread = static_cast<std::uint32_t>(to_units(median_of(deviations))),
        .molecules = static_cast<std::uint32_t>(values.size()),
    };
}

// Adds one molecule's values to `by_code`: per code of its carbons with a shift at
// `radius`, the median of those carbons' shifts.
void add_example(const ShiftExample& example, const chem::SphereCodes& codes, int radius,
                 std::map<std::uint64_t, std::vector<double>>& by_code) {
    std::map<std::uint64_t, std::vector<double>> mine;
    for (std::size_t atom = 0; atom < codes.atoms(); ++atom) {
        const auto& shift = example.shifts[atom];
        if (example.molecule->atoms()[atom].element == chem::Element::C && shift.has_value()) {
            mine[codes.code(atom, radius)].push_back(shift->value());
        }
    }
    for (auto& [code, values] : mine) {
        by_code[code].push_back(median_of(values));
    }
}

void put_u32(std::vector<std::byte>& out, std::uint32_t value) {
    for (unsigned shift = 0; shift < 32; shift += 8) {
        out.push_back(static_cast<std::byte>((value >> shift) & 0xFFU));
    }
}

void put_u64(std::vector<std::byte>& out, std::uint64_t value) {
    put_u32(out, static_cast<std::uint32_t>(value & 0xFFFFFFFFU));
    put_u32(out, static_cast<std::uint32_t>(value >> 32U));
}

// Reads fixed-width little-endian fields from a byte span, failing once past its end.
class Reader {
public:
    explicit Reader(std::span<const std::byte> bytes) noexcept : bytes_(bytes) {}

    std::optional<std::uint32_t> u32() noexcept {
        if (at_ > bytes_.size() || bytes_.size() - at_ < 4) {
            return std::nullopt;
        }
        std::uint32_t value = 0;
        for (unsigned i = 0; i < 4; ++i) {
            value |= static_cast<std::uint32_t>(std::to_integer<std::uint8_t>(bytes_[at_ + i]))
                     << (8U * i);
        }
        at_ += 4;
        return value;
    }
    std::optional<std::uint64_t> u64() noexcept {
        const auto low = u32();
        const auto high = u32();
        if (!low || !high) {
            return std::nullopt;
        }
        return static_cast<std::uint64_t>(*low) | (static_cast<std::uint64_t>(*high) << 32U);
    }
    [[nodiscard]] bool magic() noexcept {
        if (bytes_.size() < kMagic.size() ||
            !std::equal(kMagic.begin(), kMagic.end(), bytes_.begin())) {
            return false;
        }
        at_ = kMagic.size();
        return true;
    }
    [[nodiscard]] bool at_end() const noexcept { return at_ == bytes_.size(); }

private:
    std::span<const std::byte> bytes_;
    std::size_t at_ = 0;
};

core::Error parse_error(const std::string& message) {
    return {.code = core::ErrorCode::ParseError, .message = "shift table: " + message};
}

// The entries of one radius, or an error.
core::Result<std::vector<ShiftTable::Entry>> read_radius(Reader& reader, std::uint32_t radius) {
    const auto count = reader.u32();
    if (!count) {
        return parse_error("truncated at radius " + std::to_string(radius));
    }
    std::vector<ShiftTable::Entry> entries;
    for (std::uint32_t i = 0; i < *count; ++i) {
        const auto code = reader.u64();
        const auto median = reader.u32();
        const auto spread = reader.u32();
        const auto molecules = reader.u32();
        if (!code || !median || !spread || !molecules) {
            return parse_error("truncated at radius " + std::to_string(radius));
        }
        if (!entries.empty() && *code <= entries.back().code) {
            return parse_error("codes not strictly ascending at radius " + std::to_string(radius));
        }
        if (static_cast<std::int32_t>(*spread) < 0) {
            return parse_error("negative spread at radius " + std::to_string(radius));
        }
        if (*molecules == 0) {
            return parse_error("an entry seen by no molecule at radius " + std::to_string(radius));
        }
        entries.push_back({
            .code = *code,
            .median = static_cast<std::int32_t>(*median),
            .spread = *spread,
            .molecules = *molecules,
        });
    }
    return entries;
}

}  // namespace

ShiftTable ShiftTable::build(std::span<const ShiftExample> examples, int max_radius) {
    const int top = std::max(max_radius, 0);
    std::vector<std::map<std::uint64_t, std::vector<double>>> by_code(
        static_cast<std::size_t>(top) + 1);
    for (const auto& example : examples) {
        if (example.molecule == nullptr ||
            example.shifts.size() != example.molecule->atoms().size()) {
            continue;
        }
        const auto codes = chem::sphere_codes(*example.molecule, top);
        for (int radius = 0; radius <= top; ++radius) {
            add_example(example, codes, radius, by_code[static_cast<std::size_t>(radius)]);
        }
    }
    ShiftTable table;
    table.radii_.resize(by_code.size());
    for (std::size_t radius = 0; radius < by_code.size(); ++radius) {
        auto& entries = table.radii_[radius];
        entries.reserve(by_code[radius].size());
        for (auto& [code, values] : by_code[radius]) {
            entries.push_back(entry_of(code, values));  // std::map: codes come ascending
        }
    }
    table.index();
    return table;
}

core::Result<ShiftTable> ShiftTable::read(std::span<const std::byte> bytes) {
    Reader reader{bytes};
    if (!reader.magic()) {
        return parse_error("not a shift table (wrong magic bytes)");
    }
    const auto version = reader.u32();
    if (!version || *version != kVersion) {
        return parse_error("unknown format version");
    }
    const auto max_radius = reader.u32();
    if (!max_radius || *max_radius > 64) {
        return parse_error("bad maximum radius");
    }
    ShiftTable table;
    for (std::uint32_t radius = 0; radius <= *max_radius; ++radius) {
        auto entries = read_radius(reader, radius);
        if (!entries) {
            return entries.error();
        }
        table.radii_.push_back(std::move(entries).value());
    }
    if (!reader.at_end()) {
        return parse_error("bytes after the last radius");
    }
    table.index();
    return table;
}

std::vector<std::byte> ShiftTable::write() const {
    std::vector<std::byte> out(kMagic.begin(), kMagic.end());
    put_u32(out, kVersion);
    put_u32(out, static_cast<std::uint32_t>(max_radius()));
    for (const auto& entries : radii_) {
        put_u32(out, static_cast<std::uint32_t>(entries.size()));
        for (const auto& entry : entries) {
            put_u64(out, entry.code);
            put_u32(out, static_cast<std::uint32_t>(entry.median));
            put_u32(out, entry.spread);
            put_u32(out, entry.molecules);
        }
    }
    return out;
}

ShiftTable ShiftTable::filled_from(const ShiftTable& other) const {
    ShiftTable filled = *this;
    for (std::size_t radius = 0; radius < filled.radii_.size() && radius < other.radii_.size();
         ++radius) {
        auto& mine = filled.radii_[radius];
        std::vector<Entry> merged;
        merged.reserve(mine.size() + other.radii_[radius].size());
        // Both are sorted by code: a merge keeps them so; on equal codes this table wins.
        auto a = mine.begin();
        auto b = other.radii_[radius].begin();
        const auto b_end = other.radii_[radius].end();
        while (a != mine.end() || b != b_end) {
            if (b == b_end || (a != mine.end() && a->code <= b->code)) {
                if (b != b_end && a->code == b->code) {
                    ++b;
                }
                merged.push_back(*a++);
            } else {
                merged.push_back(*b++);
            }
        }
        mine = std::move(merged);
    }
    filled.index();
    return filled;
}

int ShiftTable::max_radius() const noexcept {
    return radii_.empty() ? 0 : static_cast<int>(radii_.size()) - 1;
}

std::size_t ShiftTable::entries(int radius) const noexcept {
    return radius < 0 || static_cast<std::size_t>(radius) >= radii_.size()
               ? 0
               : radii_[static_cast<std::size_t>(radius)].size();
}

namespace {

// Bits of a code that pick its bucket: about 8 entries per bucket (codes are hashes spread
// evenly over 64 bits), so a lookup reads one start and a few entries instead of searching
// the whole radius; exact for any spread, since a crowded bucket is binary-searched.
constexpr unsigned kEntriesPerBucket = 8;
constexpr unsigned kMaxBucketBits = 24;

unsigned bucket_bits(std::size_t entries) noexcept {
    return std::min(static_cast<unsigned>(std::bit_width(entries / kEntriesPerBucket)),
                    kMaxBucketBits);
}

std::size_t bucket_of(std::uint64_t code, unsigned bits) noexcept {
    return bits == 0 ? 0 : static_cast<std::size_t>(code >> (64U - bits));
}

}  // namespace

void ShiftTable::index() {
    buckets_.assign(radii_.size(), {});
    for (std::size_t radius = 0; radius < radii_.size(); ++radius) {
        const auto& entries = radii_[radius];
        const unsigned bits = bucket_bits(entries.size());
        auto& starts = buckets_[radius];
        starts.assign((std::size_t{1} << bits) + 1, 0);
        // starts[b] = the first entry whose bucket is b or later.
        std::size_t at = 0;
        for (std::size_t bucket = 0; bucket + 1 < starts.size(); ++bucket) {
            while (at < entries.size() && bucket_of(entries[at].code, bits) < bucket) {
                ++at;
            }
            starts[bucket] = static_cast<std::uint32_t>(at);
        }
        starts.back() = static_cast<std::uint32_t>(entries.size());
    }
}

std::optional<CodeStats> ShiftTable::find(int radius, std::uint64_t code) const {
    if (radius < 0 || static_cast<std::size_t>(radius) >= radii_.size()) {
        return std::nullopt;
    }
    const auto& entries = radii_[static_cast<std::size_t>(radius)];
    const auto& starts = buckets_[static_cast<std::size_t>(radius)];
    // starts has 2^bits + 1 values, so its size gives the bucket bits back.
    const auto bits = static_cast<unsigned>(std::bit_width(starts.size() - 1) - 1);
    const std::size_t bucket = bucket_of(code, bits);
    const auto first = entries.begin() + static_cast<std::ptrdiff_t>(starts[bucket]);
    const auto last = entries.begin() + static_cast<std::ptrdiff_t>(starts[bucket + 1]);
    const auto found = std::lower_bound(
        first, last, code,
        [](const ShiftTable::Entry& entry, std::uint64_t wanted) { return entry.code < wanted; });
    if (found == last || found->code != code) {
        return std::nullopt;
    }
    return CodeStats{
        .median = core::Ppm{static_cast<double>(found->median) / kUnitsPerPpm},
        .spread = core::Ppm{static_cast<double>(found->spread) / kUnitsPerPpm},
        .molecules = found->molecules,
    };
}

std::vector<ShiftPrediction> predict_carbon_shifts(const chem::Molecule& molecule,
                                                   const ShiftTable& table,
                                                   PredictOptions options) {
    return predict_carbon_shifts(molecule, chem::Perception{molecule}, table, options);
}

std::vector<ShiftPrediction> predict_carbon_shifts(const chem::Molecule& molecule,
                                                   const chem::Perception& perception,
                                                   const ShiftTable& table,
                                                   PredictOptions options) {
    const int top = std::clamp(options.max_radius, 0, table.max_radius());
    const auto codes = chem::sphere_codes(molecule, perception, top);
    std::vector<ShiftPrediction> predictions(molecule.atoms().size());
    for (std::size_t atom = 0; atom < predictions.size(); ++atom) {
        if (molecule.atoms()[atom].element != chem::Element::C) {
            continue;
        }
        for (int radius = top; radius >= 0; --radius) {
            const auto stats = table.find(radius, codes.code(atom, radius));
            if (stats && stats->molecules >= options.min_molecules) {
                predictions[atom] = {
                    .shift = stats->median,
                    .radius = radius,
                    .spread = stats->spread,
                    .molecules = stats->molecules,
                };
                break;
            }
        }
    }
    return predictions;
}

}  // namespace arise::predict
