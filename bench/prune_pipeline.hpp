#pragma once

#include "arise/chem/molecule.hpp"
#include "arise/chem/perception.hpp"
#include "arise/core/result.hpp"
#include "arise/filter/carbon_fit.hpp"
#include "arise/filter/exchangeable.hpp"
#include "arise/filter/groups.hpp"
#include "arise/filter/hybridization.hpp"
#include "arise/hmbc/partners.hpp"
#include "arise/io/correlation_csv.hpp"
#include "arise/io/pubchem.hpp"
#include "arise/nmr1d/dept.hpp"
#include "arise/predict/hmbc_score.hpp"
#include "arise/predict/hsqc_score.hpp"
#include "arise/predict/proton_score.hpp"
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

/// score, also leaving in `predictions` each scored candidate's 13C predictions, which the
/// HSQC stage reuses (as pipeline::rank does); an empty list for a candidate not scored.
[[nodiscard]] core::Result<std::vector<std::optional<predict::CarbonScore>>> score(
    std::span<const chem::Molecule> molecules, std::span<const filter::CarbonFit> fits,
    std::span<const std::optional<chem::Perception>> perceptions,
    std::span<const nmr1d::CarbonAssignment> peaks, const predict::ShiftTable& table,
    std::vector<std::vector<predict::ShiftPrediction>>& predictions);

/// An HSQC and an HMBC for timing the correlation scores, derived from ARISE itself because
/// the benchmark's record has neither in nmrshiftdb2 (a trial, the chemist's decision
/// 2026-12-20; docs/methods/benchmark_full_scoring.md). They are inputs to time, not data.
struct DerivedCorrelations {
    std::vector<io::CorrelationPeak> hsqc;
    std::vector<io::CorrelationPeak> hmbc;
};

/// The correlations of nmrshiftdb2 record `record`, read from `carbon_extract` (the 13C
/// extract's format: its structure and each atom's assigned 13C shift). A carbon takes part
/// when it carries hydrogens, has an assigned 13C shift and `proton_table` predicts the 1H
/// shift on it (predict_carbon_shifts with default options):
/// - HSQC: one cross peak per such carbon, (its predicted 1H, its assigned 13C);
/// - HMBC: for each such carbon `a` and each carbon `b` with an assigned 13C shift one or
///   two bonds from `a` (so two or three bonds from a's hydrogens), the cross peak
///   (a's predicted 1H, b's assigned 13C).
/// Both are in atom order (`a`, then `b`), without intensities; a cross peak equal to an
/// earlier one (equivalent atoms) is kept once. NotFound when the record is not in the
/// extract; ParseError when its structure does not read or its shifts do not match its
/// atoms; InvalidArgument when no HSQC or no HMBC cross peak results.
[[nodiscard]] core::Result<DerivedCorrelations> derive_correlations(
    long long record, std::string_view carbon_extract, const predict::ShiftTable& proton_table);

/// Stage 6 (P4): predict::score_hsqc with pipeline::hsqc_options() on every candidate stage 5
/// scored (a non-empty list in `carbon_predictions`), reusing its 13C predictions, the fit's
/// classes and the kept perception (worked out afresh where none was kept) and predicting 1H
/// on `proton_table`, as pipeline::rank does; none for the others. InvalidArgument when
/// `fits`, `perceptions` or `carbon_predictions` does not hold one entry per molecule;
/// score_hsqc's own errors otherwise.
[[nodiscard]] core::Result<std::vector<std::optional<predict::HsqcScore>>> score_hsqc(
    std::span<const chem::Molecule> molecules, std::span<const filter::CarbonFit> fits,
    std::span<const std::optional<chem::Perception>> perceptions,
    std::span<const std::vector<predict::ShiftPrediction>> carbon_predictions,
    std::span<const io::CorrelationPeak> hsqc, const predict::ShiftTable& proton_table);

/// Stage 7 (P5): hmbc::find_partners once for the spectra, then predict::score_hmbc with
/// pipeline::hmbc_options() on every candidate with a 13C and an HSQC score, as
/// pipeline::rank does; none for the others. InvalidArgument when `molecules`,
/// `carbon_scores` and `hsqc_scores` differ in length; find_partners' and score_hmbc's own
/// errors otherwise.
[[nodiscard]] core::Result<std::vector<std::optional<predict::HmbcScore>>> score_hmbc(
    std::span<const chem::Molecule> molecules,
    std::span<const std::optional<predict::CarbonScore>> carbon_scores,
    std::span<const std::optional<predict::HsqcScore>> hsqc_scores,
    std::span<const io::CorrelationPeak> hmbc, std::span<const io::CorrelationPeak> hsqc,
    std::span<const nmr1d::CarbonAssignment> peaks);

/// The 1D 1H score's options in the benchmark: p1h_scoring.md's choice, integrals used (I2)
/// and no fitted offset (O1); otherwise predict::ProtonScoreOptions' defaults.
[[nodiscard]] predict::ProtonScoreOptions proton_options();

/// Stage 8 (docs/methods/p1h_full_key.md, section 6): predict::score_protons with
/// proton_options() on every candidate stage 5 scored (a non-empty list in
/// `carbon_predictions`), with the fit's classes and the kept perception (worked out afresh
/// where none was kept), predicting 1H on `proton_table`; none for the others. InvalidArgument
/// when `fits`, `perceptions` or `carbon_predictions` does not hold one entry per molecule;
/// score_protons' own errors otherwise.
[[nodiscard]] core::Result<std::vector<std::optional<predict::ProtonScore>>> score_protons(
    std::span<const chem::Molecule> molecules, std::span<const filter::CarbonFit> fits,
    std::span<const std::optional<chem::Perception>> perceptions,
    std::span<const std::vector<predict::ShiftPrediction>> carbon_predictions,
    std::span<const io::ObservedPeak> protons, const predict::ShiftTable& proton_table);

/// The real case the walk over BMRB took (tests/data/benchmark_case/walked.tsv;
/// docs/methods/benchmark_real_case.md).
struct TakenCase {
    std::string entry;
    std::string sample;
    std::string formula;
    std::size_t rows = 0;  // of its PubChem search
};

/// Reads walked.tsv: '#' comments, then tab-separated lines of position, entry, sample,
/// assigned HMBC cross peaks, formula, PubChem rows ('-' when not searched) and verdict. The
/// one line whose verdict is "taken". NotFound when no line is; ParseError for a line without
/// seven fields, a taken line without a row count, or two taken lines.
[[nodiscard]] core::Result<TakenCase> taken_case(std::string_view walked);

/// A real benchmark case: BMRB's structure and measured lists for one sample.
struct RealCase {
    TakenCase taken;
    /// Formula and structure (BMRB's SMILES) for evidence_for; record 0; the 13C peaks typed by
    /// nmr1d::classify_carbons from the sample's 13C, DEPT-135 and DEPT-90 lists.
    BenchmarkCase spectrum;
    /// The sample's HSQC and HMBC cross peaks with both shifts, in file order, without
    /// intensities (measured, not derived).
    DerivedCorrelations correlations;
    /// The sample's 1D 1H peaks, in file order, each with its listed integral (none for "-");
    /// empty when the sample has no 1D 1H list.
    std::vector<io::ObservedPeak> protons;
};

/// The case `taken` from the BMRB extract's texts (bmrb_cases.tsv, bmrb_peaks.tsv and
/// bmrb_hmbc.tsv; '#' comments). DEPT-135 peaks are read as phased ("positive" +1,
/// "negative" -1); DEPT-90 lists no phase and its peaks are read as positive. NotFound when
/// the case is not in bmrb_cases.tsv; ParseError for a line of the case with a missing or bad
/// field (a 1D 1H peak needs a 1H shift, and its integral is "-" or a finite decimal);
/// InvalidArgument when one of the 13C, DEPT-135, DEPT-90, HSQC or HMBC lists is empty;
/// classify_carbons' errors otherwise.
[[nodiscard]] core::Result<RealCase> read_real_case(const TakenCase& taken,
                                                    std::string_view cases_text,
                                                    std::string_view peaks_text,
                                                    std::string_view hmbc_text);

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
/// none by default; for the slowest scenario's median 13C scoring time),
/// "--full-score-budget-ms X" (X > 0; none by default; for the slowest scenario's median full
/// scoring time: 13C, HSQC and HMBC together) and "--table FILE" (a
/// predict::ShiftTable file to score with instead of the one built from the compiled-in extract,
/// such as the shipped table; read natively only). InvalidArgument for anything else.
struct Options {
    std::size_t runs = 15;
    std::optional<double> budget_ms;
    std::optional<double> score_budget_ms;
    std::optional<double> full_score_budget_ms;
    std::optional<std::string> table_path;
};
[[nodiscard]] core::Result<Options> parse_options(std::span<const std::string_view> args);

/// 0 when there is no budget or `median_ms` is within it, else 1.
[[nodiscard]] int exit_code(double median_ms, std::optional<double> budget_ms) noexcept;

}  // namespace arise::bench
