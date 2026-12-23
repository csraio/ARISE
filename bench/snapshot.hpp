#pragma once

#include "prune_pipeline.hpp"

#include <string>
#include <string_view>
#include <utility>
#include <vector>

// Development-only: the results the speed work of plan 3d must not change. For every
// committed PubChem search, each cleaned candidate's chem::nmr_equivalence (fewest and
// most); for the benchmark case's search, also its carbon fit in every scenario. The
// committed snapshot keeps one fingerprint per candidate, to stay small.
namespace arise::bench {

/// One recorded PubChem search: its formula and CSV text.
using Search = std::pair<std::string, std::string_view>;

/// Splits text of "## <formula>" lines, each followed by that search's CSV (the test
/// fixtures' kPubchemSearchesChunks), into searches in the order given; the views point into
/// `all`. Text before the first "## " line is ignored.
[[nodiscard]] std::vector<Search> split_searches(std::string_view all);

/// The provenance header of tests/golden/equivalence_snapshot.tsv (comment lines).
[[nodiscard]] std::string_view snapshot_header();

/// Every candidate's full result line, per search (in the order given): per cleaned
/// candidate (import order) its SMILES, fewest and most classes (space-separated); for the
/// search whose formula is the case's, one more field per scenario: tier, assumed overlaps
/// and reasons joined by " | ". ParseError if a search does not import, or as evidence_for.
struct SearchResults {
    std::string formula;
    std::vector<std::string> lines;
};
[[nodiscard]] core::Result<std::vector<SearchResults>> results(const std::vector<Search>& searches,
                                                               const BenchmarkCase& benchmark_case);

/// 64-bit FNV-1a of `text`, as 16 lowercase hex digits: a fingerprint of one result line.
[[nodiscard]] std::string fingerprint(std::string_view text);

/// The snapshot body: per search a "## <formula> <candidates>" line, then one fingerprint
/// per candidate's result line.
[[nodiscard]] std::string snapshot(const std::vector<SearchResults>& all);

/// What the scoring snapshot scores with: the 13C and 1H tables and the benchmark case's
/// derived HSQC and HMBC.
struct ScoringInputs {
    predict::ShiftTable carbon;
    predict::ShiftTable proton;
    DerivedCorrelations correlations;
};

/// The benchmark's scoring inputs: the 13C table (benchmark_table over `carbon_extract`),
/// the 1H table (benchmark_table over `proton_extract`, the 1H extract's format) and the
/// case record's correlations (derive_correlations), as arise_bench uses them by default.
/// derive_correlations' errors.
[[nodiscard]] core::Result<ScoringInputs> scoring_inputs(const BenchmarkCase& benchmark_case,
                                                         std::string_view carbon_extract,
                                                         std::string_view proton_extract);

/// The provenance header of tests/golden/scoring_snapshot.tsv (comment lines).
[[nodiscard]] std::string_view scoring_header();

/// A double written exactly: its 64 IEEE-754 bits as 16 lowercase hex digits.
[[nodiscard]] std::string exact(double value);

/// One line per candidate of the benchmark case's search (`pubchem_csv`), per scenario
/// (worst, typical, no-dept; "<formula> <scenario>" as each SearchResults' formula): its
/// SMILES, then its 13C, HSQC and HMBC scores (score, prune, score_hsqc and score_hmbc, as
/// arise_bench times them) written out in full, doubles exactly, "-" for a candidate not
/// scored. ParseError if the search does not import; the stages' own errors otherwise.
[[nodiscard]] core::Result<std::vector<SearchResults>> scoring_results(
    std::string_view pubchem_csv, const BenchmarkCase& benchmark_case, const ScoringInputs& inputs);

/// The whole scoring snapshot: scoring_results for the pruning case (`pruning_csv`, its
/// correlations derived by scoring_inputs), then for the real case (`real_csv`, its measured
/// correlations), both with the tables built from `carbon_extract` and `proton_extract`.
/// scoring_inputs' and scoring_results' errors.
[[nodiscard]] core::Result<std::vector<SearchResults>> scoring_snapshot_results(
    const BenchmarkCase& pruning_case, std::string_view pruning_csv, const RealCase& real,
    std::string_view real_csv, std::string_view carbon_extract, std::string_view proton_extract);

}  // namespace arise::bench
