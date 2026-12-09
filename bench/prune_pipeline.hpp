#pragma once

#include "arise/chem/molecule.hpp"
#include "arise/chem/perception.hpp"
#include "arise/core/result.hpp"
#include "arise/filter/carbon_fit.hpp"
#include "arise/filter/exchangeable.hpp"
#include "arise/filter/groups.hpp"
#include "arise/filter/hybridization.hpp"
#include "arise/io/pubchem.hpp"
#include "arise/nmr1d/dept.hpp"
#include "arise/predict/score.hpp"
#include "arise/predict/shift_table.hpp"

#include <cstddef>
#include <cstdint>
#include <optional>
#include <span>
#include <string>
#include <string_view>
#include <vector>

// Development-only (never part of the engine): the cleaning and pruning chain a chemist's
// run takes (plan 3d), split into stages so bench/arise_bench can time each. It becomes the
// pipeline module later.
namespace arise::bench {

/// The benchmark case (tests/data/reference/benchmark_spectrum.tsv): a real nmrshiftdb2
/// record whose formula's PubChem search has 10,000+ rows.
struct BenchmarkCase {
    std::string formula;
    long long record = 0;
    std::string structure;                       // the true candidate's PubChem SMILES
    std::vector<nmr1d::CarbonAssignment> peaks;  // with the DEPT types of their carbons
};

/// Reads benchmark_spectrum.tsv: '#' comments, then tab-separated lines "formula F",
/// "record N", "structure SMILES" (once each) and "peak SHIFT TYPES" (TYPES: C, CH, CH2,
/// CH3 separated by spaces). ParseError, citing the line, for an unknown line kind, a
/// missing or repeated field, a bad number or type, or no peaks.
[[nodiscard]] core::Result<BenchmarkCase> parse_benchmark_case(std::string_view text);

/// What the chemist has confirmed, per benchmark scenario.
enum class Scenario : std::uint8_t {
    Worst,    // DEPT types, nothing else confirmed: every candidate reaches the carbon fit
              // (named for the evidence; the NoDept chain does more work per candidate)
    Typical,  // DEPT types, the true structure's groups confirmed present, exact OH/NH count
    NoDept,   // peaks without DEPT types, the accepted sp2/sp3 suggestions (typed sp count)
};

/// "worst", "typical", "no-dept".
[[nodiscard]] std::string_view to_string(Scenario scenario) noexcept;

/// The chemist's evidence for one scenario.
struct Evidence {
    std::vector<nmr1d::CarbonAssignment> peaks;
    filter::ConfirmedGroups groups;
    std::optional<filter::ConfirmedExchangeable> exchangeable;
    std::optional<filter::ConfirmedCarbonCounts> counts;
};

/// The evidence a chemist would give for `scenario`, derived from the case's true structure
/// with ARISE's own functions (inputs to time, not expected values). NoDept accepts
/// filter::suggest_hybridization's minimums with the measured windows, typing the true
/// structure's number of sp carbon environments. ParseError if the structure does not read.
[[nodiscard]] core::Result<Evidence> evidence_for(Scenario scenario, const BenchmarkCase& c);

/// Stage 1: io::import_pubchem_csv.
[[nodiscard]] core::Result<io::PubChemImport> clean(std::string_view pubchem_csv);

/// Stage 2: the candidates read as molecules, in import order; a candidate the reader
/// rejects is left out and counted in `unreadable`.
struct Parsed {
    std::vector<chem::Molecule> molecules;
    std::vector<std::string> smiles;  // of each molecule
    std::size_t unreadable = 0;
};
[[nodiscard]] Parsed parse(const io::PubChemImport& imported);

/// Stage 3: hard checks first (confirmed groups, then the confirmed exchangeable count);
/// a candidate they eliminate gets that verdict, and the carbon fit runs only on the rest
/// (check_carbon_fit with the confirmed counts when given). One fit per molecule.
[[nodiscard]] core::Result<std::vector<filter::CarbonFit>> prune(
    std::span<const chem::Molecule> molecules, const Evidence& evidence);

/// prune, also leaving in `perceptions` each candidate's chem::Perception, which the carbon
/// fit worked out and scoring reuses (as pipeline::rank does); none for a candidate the hard
/// checks eliminate.
[[nodiscard]] core::Result<std::vector<filter::CarbonFit>> prune(
    std::span<const chem::Molecule> molecules, const Evidence& evidence,
    std::vector<std::optional<chem::Perception>>& perceptions);

/// Stage 4: filter::order_by_fit.
[[nodiscard]] std::vector<std::size_t> rank(std::span<const filter::CarbonFit> fits);

/// The 13C shift table the scoring stage uses: predict::ShiftTable::build (radius 4) over
/// every readable record of `extract_text` (the nmrshiftdb2 13C extract's format). Setup,
/// not timed. The shipped table is this one with its gaps filled from NMRexp, which only
/// adds surroundings, so lookups here cost about what they cost there.
[[nodiscard]] predict::ShiftTable benchmark_table(std::string_view extract_text);

/// Stage 5 (the engine-2 plan, P2): predict::score_carbons with default options on every
/// candidate the hard checks and the carbon fit did not eliminate, reusing the fit's
/// classes and the perception pruning kept (worked out afresh where none was kept); none
/// for an eliminated one. InvalidArgument when `fits` or `perceptions` does not hold one
/// entry per molecule.
[[nodiscard]] core::Result<std::vector<std::optional<predict::CarbonScore>>> score(
    std::span<const chem::Molecule> molecules, std::span<const filter::CarbonFit> fits,
    std::span<const std::optional<chem::Perception>> perceptions,
    std::span<const nmr1d::CarbonAssignment> peaks, const predict::ShiftTable& table);

/// Timing statistics of repeated runs, in milliseconds.
struct Summary {
    double min = 0;
    double median = 0;  // the mean of the middle two for an even count
    double max = 0;
};

/// InvalidArgument for no samples or a sample that is negative or not finite.
[[nodiscard]] core::Result<Summary> summarize(std::vector<double> samples_ms);

/// arise_bench's options: "--runs N" (N >= 1, default 15), "--budget-ms X" (X > 0; none by
/// default; for the slowest scenario's median pruning total), "--score-budget-ms X" (X > 0;
/// none by default; for the slowest scenario's median scoring time) and "--table FILE" (a
/// predict::ShiftTable file to score with instead of the one built from the compiled-in extract,
/// such as the shipped table; read natively only). InvalidArgument for anything else.
struct Options {
    std::size_t runs = 15;
    std::optional<double> budget_ms;
    std::optional<double> score_budget_ms;
    std::optional<std::string> table_path;
};
[[nodiscard]] core::Result<Options> parse_options(std::span<const std::string_view> args);

/// 0 when there is no budget or `median_ms` is within it, else 1.
[[nodiscard]] int exit_code(double median_ms, std::optional<double> budget_ms) noexcept;

}  // namespace arise::bench
