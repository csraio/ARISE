#pragma once
// The core loop of the web client (plan "web client", 2026-11-22), as stateless calls:
// every call takes all its input as text or plain values and returns a value, so the same
// input gives the same output, natively and in WebAssembly. The page keeps the state.
//
//   formula -> search_url -> (the page fetches PubChem) -> rank
//   spectra -> read_spectra / suggest -> (the chemist confirms groups) -> rank

#include "arise/chem/perception.hpp"
#include "arise/core/result.hpp"
#include "arise/filter/groups.hpp"
#include "arise/filter/proton_groups.hpp"
#include "arise/io/correlation_csv.hpp"
#include "arise/io/peak_csv.hpp"
#include "arise/io/pubchem.hpp"
#include "arise/nmr1d/dept.hpp"
#include "arise/predict/hmbc_score.hpp"
#include "arise/predict/hsqc_score.hpp"
#include "arise/predict/score.hpp"
#include "arise/predict/shift_table.hpp"

#include <cstdint>
#include <optional>
#include <string>
#include <string_view>
#include <vector>

namespace arise::pipeline {

/// How a spectrum's text is laid out: ARISE's peak-list CSV (an uploaded file, or the
/// page's table written out as CSV; io::parse_carbon_csv, io::parse_dept_csv) or a list
/// pasted by the chemist (io::parse_pasted_carbon, io::parse_pasted_dept).
enum class TextFormat : std::uint8_t { Csv, Pasted };

/// "csv" or "pasted".
[[nodiscard]] std::string_view to_string(TextFormat format) noexcept;

/// The format whose to_string is `name`, if any.
[[nodiscard]] std::optional<TextFormat> text_format_named(std::string_view name);

struct SpectrumText {
    TextFormat format = TextFormat::Pasted;
    std::string text;
};

/// The spectra as the chemist entered them: a 13C list, and DEPT-135 and DEPT-90 when
/// recorded. An absent DEPT spectrum differs from one without peaks.
struct SpectraText {
    SpectrumText carbon;
    std::optional<SpectrumText> dept135;
    std::optional<SpectrumText> dept90;
    /// The 1H list (shift, optional integral as a proton count), when entered; only group
    /// suggestions use it (the 1H plan, 2026-11-22).
    std::optional<SpectrumText> proton = std::nullopt;
    /// The HSQC cross peaks (1H shift, 13C shift, optional intensity), when entered; used
    /// only by the rank overload that takes a 1H table.
    std::optional<SpectrumText> hsqc = std::nullopt;
    /// The HMBC cross peaks (1H shift, 13C shift, optional intensity), when entered; used only
    /// with an HSQC, by the rank overload that takes a 1H table.
    std::optional<SpectrumText> hmbc = std::nullopt;
};

/// The PubChem address listing every compound with `formula` (io::pubchem_formula_search_url).
/// ParseError when the formula does not read.
[[nodiscard]] core::Result<std::string> search_url(std::string_view formula);

/// Reads the spectra and classifies each 13C peak by its DEPT phases
/// (nmr1d::classify_carbons; every type is possible without DEPT). Errors keep their code
/// and name the spectrum: "13C spectrum: line 3: ...", "DEPT-135 spectrum: ...",
/// "DEPT-90 spectrum: ...".
[[nodiscard]] core::Result<std::vector<nmr1d::CarbonAssignment>> read_spectra(
    const SpectraText& spectra);

/// The 1H peaks (io::parse_peak_csv or io::parse_pasted_protons), or none when no 1H spectrum
/// was entered. Errors keep their code and name the spectrum: "1H spectrum: line 3: ...".
[[nodiscard]] core::Result<std::optional<std::vector<io::ObservedPeak>>> read_protons(
    const SpectraText& spectra);

/// The HSQC cross peaks (io::parse_hsqc_csv or io::parse_pasted_hsqc), or none when no HSQC
/// was entered. Errors keep their code and name the spectrum: "HSQC spectrum: line 3: ...".
[[nodiscard]] core::Result<std::optional<std::vector<io::CorrelationPeak>>> read_hsqc(
    const SpectraText& spectra);

/// The HMBC cross peaks (io::parse_hmbc_csv or io::parse_pasted_hmbc), or none when no HMBC
/// was entered. Errors keep their code and name the spectrum: "HMBC spectrum: line 3: ...".
[[nodiscard]] core::Result<std::optional<std::vector<io::CorrelationPeak>>> read_hmbc(
    const SpectraText& spectra);

/// How the HSQC score joins the 13C score: 13C score + kHsqcWeight x HSQC score, with
/// hsqc_options(). Chosen on the BMRB tuning half in P4 part C (docs/results.md; method in
/// docs/methods/p4_hsqc.md): w = 2, variant B2 (a per-sample 13C offset).
inline constexpr double kHsqcWeight = 2.0;

/// predict::HsqcScoreOptions at their defaults, with fit_carbon_offset (variant B2).
[[nodiscard]] predict::HsqcScoreOptions hsqc_options();

/// How the HMBC score joins them: 13C + kHsqcWeight x HSQC + kHmbcWeight x HMBC, with
/// hmbc_options(). Chosen in P5 part C (docs/results.md; method in docs/methods/p5_hmbc.md):
/// the HMBC helped on both BMRB and nmrshiftdb2, and the method takes BMRB's choice, v = 0.5.
inline constexpr double kHmbcWeight = 0.5;

/// predict::HmbcScoreOptions with a four-bond cross peak costing half the cap (P5 part C's
/// BMRB choice, lambda = 0.5).
[[nodiscard]] predict::HmbcScoreOptions hmbc_options();

/// The groups each spectrum suggests, from ARISE's built-in measured windows.
struct Suggestions {
    /// filter::suggest_groups with filter::measured_hallmark_windows.
    std::vector<filter::GroupSuggestion> carbon;
    /// filter::suggest_groups_from_protons with filter::measured_proton_windows (round 1);
    /// empty without a 1H spectrum.
    std::vector<filter::ProtonSuggestion> proton;

    friend bool operator==(const Suggestions&, const Suggestions&) = default;
};

/// The groups the spectra suggest. Suggestions are never eliminations; the chemist confirms
/// (a group from 1H evidence only as likely, filter::ConfirmedGroups::likely_present).
[[nodiscard]] core::Result<Suggestions> suggest(const SpectraText& spectra,
                                                filter::SuggestOptions options,
                                                filter::ProtonOptions proton_options);

/// The group whose chem::to_string is `name` ("ketone"), if any.
[[nodiscard]] std::optional<chem::Group> group_named(std::string_view name);

/// One candidate's place in the ranking.
struct RankedCandidate {
    std::uint64_t cid = 0;
    std::string smiles;
    /// Tier and reasons: Eliminated when the SMILES does not read or a confirmed group is
    /// violated (filter::check_confirmed_groups); otherwise the carbon fit's verdict
    /// (filter::check_carbon_fit), at least BackBurner when a group confirmed only as likely
    /// (from 1H) is missing, that group's reasons first.
    filter::Verdict verdict;
    /// From the carbon fit; zero for a candidate eliminated before it.
    int assumed_overlaps = 0;
    int environments_fewest = 0;
    int environments_most = 0;
    std::vector<std::string> notes;
    /// How well the candidate's predicted 13C shifts explain the peaks (predict::score_carbons;
    /// ADR 0004), when ranked with a shift table; none for an eliminated candidate.
    std::optional<predict::CarbonScore> prediction;
    /// How well the candidate's predicted HSQC explains the cross peaks (predict::score_hsqc
    /// with hsqc_options()), when ranked with an HSQC and both tables; none otherwise.
    std::optional<predict::HsqcScore> hsqc;
    /// How well the candidate's bonds explain the HMBC cross peaks (predict::score_hmbc with
    /// hmbc_options(), on the 13C and HSQC pairings above), when ranked with an HSQC, an HMBC
    /// and both tables; none otherwise.
    std::optional<predict::HmbcScore> hmbc;
    /// prediction's score + kHsqcWeight x hsqc's score, when both exist, + kHmbcWeight x hmbc's
    /// score when it has one (no counted cross peak adds nothing): the ranking's key.
    std::optional<double> combined;

    friend bool operator==(const RankedCandidate&, const RankedCandidate&) = default;
};

/// The cleaned PubChem list, ranked against the spectra and the confirmed groups.
struct Ranking {
    /// The formula searched, in Hill order.
    std::string formula;
    /// PubChem rows read, and the records cleaning removed (io::import_pubchem_csv).
    std::size_t rows = 0;
    std::vector<io::Removal> removed;
    /// Every cleaned candidate, best first (filter::order_by_fit: tier, then assumed
    /// overlaps, then number of reasons; ties keep ascending CID).
    std::vector<RankedCandidate> candidates;

    friend bool operator==(const Ranking&, const Ranking&) = default;
};

/// Cleans `pubchem_csv` (PubChem's CID,ConnectivitySMILES answer for `formula`) and ranks
/// every candidate: confirmed groups first, then the carbon fit against the 13C peaks and
/// their DEPT types. Nothing is deleted; every candidate keeps its reasons.
/// Errors: ParseError for a formula, CSV or spectrum that does not read; InvalidArgument
/// for a group confirmed both present and absent.
[[nodiscard]] core::Result<Ranking> rank(std::string_view formula, std::string_view pubchem_csv,
                                         const SpectraText& spectra,
                                         const filter::ConfirmedGroups& confirmed,
                                         filter::SuggestOptions options);

/// rank, then every candidate not eliminated is scored by its predicted 13C shifts
/// (predict::score_carbons with `table`; ADR 0004), and candidates are ordered by tier, then
/// score (lower is better), then their cleaned order. Prediction only reorders: tiers and
/// reasons are rank's. The same errors as rank.
[[nodiscard]] core::Result<Ranking> rank(std::string_view formula, std::string_view pubchem_csv,
                                         const SpectraText& spectra,
                                         const filter::ConfirmedGroups& confirmed,
                                         filter::SuggestOptions options,
                                         const predict::ShiftTable& table);

/// rank with `carbon_table`; when the spectra hold an HSQC, every candidate not eliminated is
/// also scored against it (predict::score_hsqc with both tables and hsqc_options()), and
/// candidates are ordered by tier, then combined score (lower is better), then their cleaned
/// order. Without an HSQC, the same ranking as the overload without `proton_table`.
/// When the spectra also hold an HMBC, its cross peaks are matched to the 13C and HSQC peaks
/// (hmbc::find_partners) and each such candidate is scored by predict::score_hmbc on its own
/// 13C and HSQC pairings; an HMBC without an HSQC is not used (nor read).
/// The same errors as rank, and the HSQC's (read_hsqc) and HMBC's (read_hmbc).
[[nodiscard]] core::Result<Ranking> rank(std::string_view formula, std::string_view pubchem_csv,
                                         const SpectraText& spectra,
                                         const filter::ConfirmedGroups& confirmed,
                                         filter::SuggestOptions options,
                                         const predict::ShiftTable& carbon_table,
                                         const predict::ShiftTable& proton_table);

}  // namespace arise::pipeline
