#include "arise/pipeline/json.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <optional>
#include <string>

namespace arise::pipeline {
namespace {

// A shift as the engine's messages write it: fixed-point, six decimals at most, trailing
// zeros dropped; "-0" becomes "0".
// `value` with at most six decimals, trailing zeros dropped.
std::string decimal(double value) {
    std::string text = std::to_string(value);
    text.erase(text.find_last_not_of('0') + 1);
    if (text.back() == '.') {
        text.pop_back();
    }
    return text == "-0" ? "0" : text;
}

std::string number(core::Ppm shift) {
    return decimal(shift.value());
}

std::string number(std::size_t value) {
    return std::to_string(value);
}

std::string number(int value) {
    return std::to_string(value);
}

// A JSON array of `items`, each written by `write`.
template <typename Items, typename Write>
std::string array(const Items& items, Write write) {
    std::string text = "[";
    bool first = true;
    for (const auto& item : items) {
        text += first ? "" : ",";
        first = false;
        text += write(item);
    }
    return text + "]";
}

std::string types(nmr1d::CarbonTypeSet set) {
    constexpr std::array kTypes{
        nmr1d::CarbonType::C,
        nmr1d::CarbonType::CH,
        nmr1d::CarbonType::CH2,
        nmr1d::CarbonType::CH3,
    };
    std::string text = "[";
    for (const auto type : kTypes) {
        if (set.contains(type)) {
            text += (text.size() > 1 ? "," : "") + json_string(nmr1d::to_string(type));
        }
    }
    return text + "]";
}

std::string_view source_name(filter::WindowSource source) {
    switch (source) {
        case filter::WindowSource::Percentiles:
            return "percentiles";
        case filter::WindowSource::MeasuredRange:
            return "measured range";
        case filter::WindowSource::Lab:
            return "lab";
    }
    return "";
}

// A rate with at most three decimals, trailing zeros dropped (0.719, 0.14, 1).
std::string rate(double value) {
    std::string text = std::to_string(std::round(value * 1000.0) / 1000.0);
    text.erase(text.find_last_not_of('0') + 1);
    if (text.back() == '.') {
        text.pop_back();
    }
    return text == "-0" ? "0" : text;
}

std::string optional_count(std::optional<int> value) {
    return value.has_value() ? std::to_string(*value) : "null";
}

std::string evidence(const filter::PeakEvidence& e) {
    return R"({"spectrum":"13C","peak":)" + number(e.peak) + ",\"shift\":" + number(e.shift) +
           ",\"hallmark\":" + json_string(e.window.hallmark) +
           ",\"types\":" + types(e.window.types) + ",\"low\":" + number(e.window.low) +
           ",\"high\":" + number(e.window.high) + ",\"n\":" + number(e.window.n) +
           ",\"molecules\":" + number(e.window.molecules) +
           ",\"source\":" + json_string(source_name(e.window.source)) + "}";
}

std::string proton_evidence(const filter::ProtonEvidence& e) {
    return R"({"spectrum":"1H","peak":)" + number(e.peak) + ",\"shift\":" + number(e.shift) +
           ",\"protons\":" + optional_count(e.protons) +
           ",\"hallmark\":" + json_string(e.window.hallmark) +
           ",\"h_count\":" + json_string(nmr1d::to_string(e.window.type)) +
           ",\"low\":" + number(e.window.low) + ",\"high\":" + number(e.window.high) +
           ",\"n\":" + number(e.window.n) + ",\"molecules\":" + number(e.window.molecules) +
           ",\"precision\":" + rate(e.window.precision) +
           ",\"base_rate\":" + rate(e.window.base_rate) + "}";
}

std::string strings(const std::vector<std::string>& items) {
    return array(items, [](const std::string& item) { return json_string(item); });
}

std::string pairing(const predict::GroupPairing& g) {
    return "{\"atoms\":" + array(g.atoms, [](std::size_t atom) { return number(atom); }) +
           ",\"predicted\":" + (g.predicted ? number(*g.predicted) : std::string{"null"}) +
           ",\"radius\":" + number(g.radius) + ",\"peak\":" + number(g.peak) +
           ",\"cost\":" + rate(g.cost) + ",\"overlap\":" + (g.overlap ? "true" : "false") + "}";
}

std::string prediction(const std::optional<predict::CarbonScore>& p) {
    if (!p) {
        return "null";
    }
    return "{\"score\":" + rate(p->score) + ",\"unexplained\":" + number(p->unexplained) +
           ",\"overlaps\":" + number(p->overlaps) + ",\"groups\":" + array(p->groups, pairing) +
           "}";
}

std::string optional_shift(const std::optional<core::Ppm>& shift) {
    return shift ? number(*shift) : std::string{"null"};
}

std::string slot(const predict::HsqcSlot& s) {
    return "{\"atoms\":" + array(s.atoms, [](std::size_t atom) { return number(atom); }) +
           ",\"carbon\":" + optional_shift(s.carbon) + ",\"proton\":" + optional_shift(s.proton) +
           ",\"carbon_radius\":" + number(s.carbon_radius) +
           ",\"proton_radius\":" + number(s.proton_radius) +
           ",\"second\":" + (s.second ? "true" : "false") + ",\"peak\":" + number(s.peak) +
           ",\"cost\":" + rate(s.cost) + ",\"overlap\":" + (s.overlap ? "true" : "false") + "}";
}

std::string hsqc(const std::optional<predict::HsqcScore>& h) {
    if (!h) {
        return "null";
    }
    return "{\"score\":" + rate(h->score) + ",\"unexplained\":" + number(h->unexplained) +
           ",\"overlaps\":" + number(h->overlaps) +
           ",\"carbon_offset\":" + number(h->carbon_offset) +
           ",\"slots\":" + array(h->slots, slot) + "}";
}

std::string_view verdict_name(predict::HmbcVerdict verdict) {
    switch (verdict) {
        case predict::HmbcVerdict::Explained:
            return "explained";
        case predict::HmbcVerdict::FourBond:
            return "four-bond";
        case predict::HmbcVerdict::Unexplained:
            return "unexplained";
        case predict::HmbcVerdict::Unknown:
            return "unknown";
    }
    return "unknown";
}

std::string hmbc_peak(const predict::HmbcPeakResult& p) {
    return "{\"verdict\":" + json_string(verdict_name(p.verdict)) +
           ",\"bonds\":" + (p.bonds ? number(*p.bonds) : std::string{"null"}) + "}";
}

std::string hmbc(const std::optional<predict::HmbcScore>& h) {
    if (!h) {
        return "null";
    }
    return "{\"score\":" + (h->score ? rate(*h->score) : std::string{"null"}) +
           ",\"explained\":" + number(h->explained) + ",\"four_bond\":" + number(h->four_bond) +
           ",\"unexplained\":" + number(h->unexplained) + ",\"unknown\":" + number(h->unknown) +
           ",\"peaks\":" + array(h->peaks, hmbc_peak) + "}";
}

std::string candidate(const RankedCandidate& c) {
    return "{\"cid\":" + std::to_string(c.cid) + ",\"smiles\":" + json_string(c.smiles) +
           ",\"tier\":" + json_string(filter::to_string(c.verdict.tier)) +
           ",\"reasons\":" + strings(c.verdict.reasons) + ",\"notes\":" + strings(c.notes) +
           ",\"assumed_overlaps\":" + number(c.assumed_overlaps) +
           ",\"environments_fewest\":" + number(c.environments_fewest) +
           ",\"environments_most\":" + number(c.environments_most) +
           ",\"prediction\":" + prediction(c.prediction) + ",\"hsqc\":" + hsqc(c.hsqc) +
           ",\"hmbc\":" + hmbc(c.hmbc) +
           ",\"combined\":" + (c.combined ? rate(*c.combined) : std::string{"null"}) + "}";
}

// The evidence of `group` from both spectra, 13C first, comma-separated ("" if none).
std::string group_evidence(const Suggestions& suggestions, chem::Group group) {
    std::string items;
    const auto add = [&items](const std::string& item) {
        items += (items.empty() ? "" : ",") + item;
    };
    for (const auto& s : suggestions.carbon) {
        if (s.group == group) {
            std::for_each(s.evidence.begin(), s.evidence.end(),
                          [&](const auto& e) { add(evidence(e)); });
        }
    }
    for (const auto& s : suggestions.proton) {
        if (s.group == group) {
            std::for_each(s.evidence.begin(), s.evidence.end(),
                          [&](const auto& e) { add(proton_evidence(e)); });
        }
    }
    return items;
}

}  // namespace

std::string json_string(std::string_view text) {
    constexpr std::string_view kHex = "0123456789abcdef";
    std::string quoted = "\"";
    for (const char c : text) {
        switch (c) {
            case '"':
                quoted += "\\\"";
                break;
            case '\\':
                quoted += "\\\\";
                break;
            case '\n':
                quoted += "\\n";
                break;
            case '\r':
                quoted += "\\r";
                break;
            case '\t':
                quoted += "\\t";
                break;
            default: {
                const auto byte = static_cast<unsigned char>(c);
                if (byte < 0x20) {
                    quoted += "\\u00";
                    quoted += kHex[byte >> 4U];
                    quoted += kHex[byte & 0xFU];
                } else {
                    quoted += c;
                }
            }
        }
    }
    return quoted + "\"";
}

std::string to_json(const core::Error& error) {
    return R"({"error":{"code":)" + json_string(core::to_string(error.code)) +
           ",\"message\":" + json_string(error.message) + "}}";
}

std::string groups_json() {
    return array(chem::kAllGroups,
                 [](chem::Group group) { return json_string(chem::to_string(group)); });
}

std::string structure_json(const chem::Molecule& molecule) {
    return "{\"atoms\":" +
           array(molecule.atoms(),
                 [](const chem::Atom& atom) { return json_string(chem::symbol(atom.element)); }) +
           ",\"bonds\":" +
           array(molecule.bonds(),
                 [](const chem::Bond& bond) {
                     return "[" + number(bond.first) + "," + number(bond.second) + "," +
                            number(static_cast<int>(bond.order)) + "]";
                 }) +
           "}";
}

std::string url_json(std::string_view url) {
    return "{\"url\":" + json_string(url) + "}";
}

std::string to_json(std::span<const nmr1d::CarbonAssignment> peaks) {
    return array(peaks, [](const nmr1d::CarbonAssignment& peak) {
        return "{\"shift\":" + number(peak.shift) + ",\"types\":" + types(peak.possible) + "}";
    });
}

std::string to_json(const Suggestions& suggestions) {
    std::string text = "[";
    for (const auto group : chem::kAllGroups) {
        const auto items = group_evidence(suggestions, group);
        if (!items.empty()) {
            text += (text.size() > 1 ? "," : "") + std::string{R"({"group":)"} +
                    json_string(chem::to_string(group)) + R"(,"evidence":[)" + items + "]}";
        }
    }
    return text + "]";
}

std::string to_json(std::span<const io::ObservedPeak> peaks) {
    return array(peaks, [](const io::ObservedPeak& peak) {
        return "{\"shift\":" + number(peak.shift) +
               ",\"protons\":" + optional_count(filter::proton_count(peak)) + "}";
    });
}

std::string protons_json(const std::optional<std::vector<io::ObservedPeak>>& peaks) {
    return peaks.has_value() ? to_json(std::span<const io::ObservedPeak>{*peaks}) : "null";
}

std::string hsqc_json(const std::optional<std::vector<io::CorrelationPeak>>& peaks) {
    if (!peaks.has_value()) {
        return "null";
    }
    return array(*peaks, [](const io::CorrelationPeak& p) {
        return "{\"proton\":" + number(p.proton) + ",\"carbon\":" + number(p.carbon) +
               ",\"intensity\":" + (p.intensity ? decimal(*p.intensity) : std::string{"null"}) +
               "}";
    });
}

std::string hmbc_json(const std::optional<std::vector<io::CorrelationPeak>>& peaks) {
    return hsqc_json(peaks);
}

std::string to_json(const Ranking& ranking) {
    const auto removal = [](const io::Removal& r) {
        return "{\"cid\":" + std::to_string(r.cid) + ",\"smiles\":" + json_string(r.smiles) +
               ",\"reason\":" + json_string(io::to_string(r.reason)) + "}";
    };
    return "{\"formula\":" + json_string(ranking.formula) + ",\"rows\":" + number(ranking.rows) +
           ",\"removed\":" + array(ranking.removed, removal) +
           ",\"candidates\":" + array(ranking.candidates, candidate) + "}";
}

}  // namespace arise::pipeline
