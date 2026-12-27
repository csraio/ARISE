// Development-only: times ARISE's cleaning and pruning (plan 3d; ADR 0002 target: 10,000
// PubChem rows in under 100 ms, native and wasm), and the scoring of every surviving
// candidate (ADR 0004 budget: 0.3 s) by predicted 13C shifts, then against an HSQC and an
// HMBC as the page scores them, reported apart from the pruning total. Two cases are run:
// - the pruning case (nmrshiftdb2 record 2337, C15H20O3), whose HSQC and HMBC are derived from
//   ARISE (derive_correlations; docs/methods/benchmark_full_scoring.md);
// - the real case, a BMRB sample with measured 13C, DEPT, HSQC, HMBC and 1D 1H
//   (docs/methods/benchmark_real_case.md); its 1H score is timed apart and not guarded
//   (docs/methods/p1h_full_key.md, section 6).
// --budget-ms and --score-budget-ms judge the pruning case, as they always have;
// --full-score-budget-ms judges the real case. The data are compiled in, so the same program
// runs natively and under Node.
//   usage: arise_bench [--runs N] [--budget-ms X] [--score-budget-ms Y]
//                      [--full-score-budget-ms Z] [--table FILE]
// Exits 1 when the pruning case's slowest scenario's median pruning total exceeds X
// (--budget-ms) or its median 13C scoring time exceeds Y (--score-budget-ms), or when the
// real case's slowest median full scoring time (13C + HSQC + HMBC) exceeds Z
// (--full-score-budget-ms); 2 on errors.
#include "prune_pipeline.hpp"
#include "reference_fixtures.hpp"

#include <algorithm>
#include <array>
#include <chrono>
#include <cstddef>
#include <exception>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <iterator>
#include <optional>
#include <span>
#include <string>
#include <string_view>
#include <tuple>
#include <utility>
#include <vector>

namespace {

using Clock = std::chrono::steady_clock;
using arise::bench::Scenario;

constexpr std::array kScenarios{Scenario::Worst, Scenario::Typical, Scenario::NoDept};
constexpr int kErrorExit = 2;

double since(Clock::time_point start) {
    return std::chrono::duration<double, std::milli>(Clock::now() - start).count();
}

// Milliseconds per run: clean, parse, then prune and rank per scenario.
struct Samples {
    std::vector<double> clean;
    std::vector<double> parse;
    std::array<std::vector<double>, kScenarios.size()> prune;
    std::array<std::vector<double>, kScenarios.size()> rank;
    std::array<std::vector<double>, kScenarios.size()> total;
    std::array<std::vector<double>, kScenarios.size()> score;
    std::array<std::vector<double>, kScenarios.size()> hsqc;
    std::array<std::vector<double>, kScenarios.size()> hmbc;
    std::array<std::vector<double>, kScenarios.size()> full;         // score + hsqc + hmbc, per run
    std::array<std::vector<double>, kScenarios.size()> proton;       // only with a 1H list
    std::array<std::vector<double>, kScenarios.size()> with_proton;  // full + proton, per run
    std::array<std::size_t, kScenarios.size()> scored{};
    std::size_t rows = 0;
    std::size_t candidates = 0;
};

using AllEvidence = std::array<arise::bench::Evidence, kScenarios.size()>;

arise::core::Result<AllEvidence> all_evidence(const arise::bench::BenchmarkCase& c) {
    AllEvidence evidence;
    for (std::size_t s = 0; s < kScenarios.size(); ++s) {
        auto e = arise::bench::evidence_for(kScenarios[s], c);
        if (!e) {
            return e.error();
        }
        evidence[s] = std::move(e).value();
    }
    return evidence;
}

// The shift tables the scoring stages predict with, shared by both cases.
struct Tables {
    arise::predict::ShiftTable carbon;
    arise::predict::ShiftTable proton;
};

// One case to time: its PubChem search, the evidence per scenario, its HSQC and HMBC, and
// how the report names it.
struct BenchCase {
    std::string title;       // e.g. "C15H20O3, nmrshiftdb2 record 2337"
    std::string correlated;  // e.g. "derived from ARISE" or "measured"
    std::string csv;
    AllEvidence evidence;
    arise::bench::DerivedCorrelations correlations;
    std::vector<arise::io::ObservedPeak> protons;  // its 1D 1H list; empty when none
};

// The scoring stages' times for one scenario, in milliseconds.
struct ScoreTimes {
    double carbon = 0;
    double hsqc = 0;
    double hmbc = 0;
    double proton = 0;
    std::size_t scored = 0;
};

// Times the scoring stages for one scenario: 13C, then HSQC, then HMBC, then the 1D 1H
// (docs/methods/p1h_full_key.md, section 6) when the case has a 1H list.
arise::core::Result<ScoreTimes> score_once(
    const arise::bench::Parsed& parsed, const std::vector<arise::filter::CarbonFit>& fits,
    const std::vector<std::optional<arise::chem::Perception>>& perceptions,
    const arise::bench::Evidence& evidence, const Tables& tables,
    const arise::bench::DerivedCorrelations& correlations,
    const std::vector<arise::io::ObservedPeak>& protons) {
    ScoreTimes times;
    auto start = Clock::now();
    std::vector<std::vector<arise::predict::ShiftPrediction>> predictions;
    const auto carbon = arise::bench::score(parsed.molecules, fits, perceptions, evidence.peaks,
                                            tables.carbon, predictions);
    times.carbon = since(start);
    if (!carbon) {
        return carbon.error();
    }
    start = Clock::now();
    const auto hsqc = arise::bench::score_hsqc(parsed.molecules, fits, perceptions, predictions,
                                               correlations.hsqc, tables.proton);
    times.hsqc = since(start);
    if (!hsqc) {
        return hsqc.error();
    }
    start = Clock::now();
    const auto hmbc =
        arise::bench::score_hmbc(parsed.molecules, carbon.value(), hsqc.value(), correlations.hmbc,
                                 correlations.hsqc, evidence.peaks);
    times.hmbc = since(start);
    if (!hmbc) {
        return hmbc.error();
    }
    if (!protons.empty()) {
        start = Clock::now();
        const auto proton = arise::bench::score_protons(parsed.molecules, fits, perceptions,
                                                        predictions, protons, tables.proton);
        times.proton = since(start);
        if (!proton) {
            return proton.error();
        }
    }
    times.scored =
        static_cast<std::size_t>(std::count_if(carbon.value().begin(), carbon.value().end(),
                                               [](const auto& one) { return one.has_value(); }));
    return times;
}

// One run of every stage; samples are kept unless `warm_up`.
std::optional<std::string> run_once(const BenchCase& bench_case, const Tables& tables, bool warm_up,
                                    Samples& samples) {
    const auto& evidence = bench_case.evidence;
    auto start = Clock::now();
    const auto imported = arise::bench::clean(bench_case.csv);
    const double clean_ms = since(start);
    if (!imported) {
        return imported.error().message;
    }
    start = Clock::now();
    const auto parsed = arise::bench::parse(imported.value());
    const double parse_ms = since(start);
    samples.rows = imported.value().rows;
    samples.candidates = parsed.molecules.size();
    if (!warm_up) {
        samples.clean.push_back(clean_ms);
        samples.parse.push_back(parse_ms);
    }
    for (std::size_t s = 0; s < kScenarios.size(); ++s) {
        start = Clock::now();
        std::vector<std::optional<arise::chem::Perception>> perceptions;
        const auto fits = arise::bench::prune(parsed.molecules, evidence[s], perceptions);
        const double prune_ms = since(start);
        if (!fits) {
            return fits.error().message;
        }
        start = Clock::now();
        const auto order = arise::bench::rank(fits.value());
        const double rank_ms = since(start);
        if (order.size() != samples.candidates) {
            return "the ranking lost candidates";
        }
        const auto times = score_once(parsed, fits.value(), perceptions, evidence[s], tables,
                                      bench_case.correlations, bench_case.protons);
        if (!times) {
            return times.error().message;
        }
        samples.scored[s] = times.value().scored;
        if (!warm_up) {
            const auto& t = times.value();
            samples.prune[s].push_back(prune_ms);
            samples.rank[s].push_back(rank_ms);
            samples.total[s].push_back(clean_ms + parse_ms + prune_ms + rank_ms);
            samples.score[s].push_back(t.carbon);
            samples.hsqc[s].push_back(t.hsqc);
            samples.hmbc[s].push_back(t.hmbc);
            samples.full[s].push_back(t.carbon + t.hsqc + t.hmbc);
            if (!bench_case.protons.empty()) {
                samples.proton[s].push_back(t.proton);
                samples.with_proton[s].push_back(t.carbon + t.hsqc + t.hmbc + t.proton);
            }
        }
    }
    return std::nullopt;
}

void print_row(std::string_view label, const std::vector<double>& samples) {
    const auto summary = arise::bench::summarize(samples);
    if (!summary) {
        std::cerr << label << ": " << summary.error().message << "\n";
        return;
    }
    std::cout << "  " << std::left << std::setw(22) << label << std::right << std::fixed
              << std::setprecision(1) << std::setw(9) << summary.value().min << std::setw(9)
              << summary.value().median << std::setw(9) << summary.value().max << "\n";
}

void print_report(const BenchCase& bench_case, const Samples& samples, std::size_t runs) {
    const auto& correlations = bench_case.correlations;
    std::cout << "ARISE benchmark: " << bench_case.title << "; " << samples.rows
              << " PubChem rows, " << samples.candidates << " candidates; " << runs
              << " runs after one warm-up\n"
              << "  " << std::left << std::setw(22) << "stage (ms)" << std::right << std::setw(9)
              << "min" << std::setw(9) << "median" << std::setw(9) << "max" << "\n";
    print_row("clean", samples.clean);
    print_row("parse", samples.parse);
    for (std::size_t s = 0; s < kScenarios.size(); ++s) {
        const std::string name{arise::bench::to_string(kScenarios[s])};
        print_row("prune " + name, samples.prune[s]);
        print_row("rank " + name, samples.rank[s]);
        print_row("TOTAL " + name, samples.total[s]);
    }
    std::cout << "  scoring (apart from the total; candidates scored), against "
              << correlations.hsqc.size() << " HSQC and " << correlations.hmbc.size()
              << " HMBC cross peaks " << bench_case.correlated;
    if (!bench_case.protons.empty()) {
        std::cout << ", and " << bench_case.protons.size() << " 1D 1H peaks (I2 O1)";
    }
    std::cout << ":\n";
    for (std::size_t s = 0; s < kScenarios.size(); ++s) {
        const std::string name{arise::bench::to_string(kScenarios[s])};
        print_row("13C " + name + " (" + std::to_string(samples.scored[s]) + ")", samples.score[s]);
        print_row("HSQC " + name, samples.hsqc[s]);
        print_row("HMBC " + name, samples.hmbc[s]);
        print_row("SCORING " + name, samples.full[s]);
        if (!bench_case.protons.empty()) {
            print_row("1H " + name, samples.proton[s]);
            print_row("SCORING+1H " + name, samples.with_proton[s]);
        }
    }
}

// The largest median over the scenarios' samples.
arise::core::Result<double> slowest_median(std::span<const std::vector<double>> per_scenario) {
    double slowest = 0;
    for (const auto& times : per_scenario) {
        const auto summary = arise::bench::summarize(times);
        if (!summary) {
            return summary.error();
        }
        slowest = std::max(slowest, summary.value().median);
    }
    return slowest;
}

// Prints how `slowest_ms` compares with `budget_ms`, if there is one; the exit code it earns.
int report_budget(std::string_view what, double slowest_ms, std::optional<double> budget_ms) {
    const auto code = arise::bench::exit_code(slowest_ms, budget_ms);
    if (budget_ms) {
        std::cout << "budget " << *budget_ms << " ms for the slowest median " << what << " ("
                  << slowest_ms << " ms): " << (code == 0 ? "within" : "OVER") << "\n";
    }
    return code;
}

// The table to score with: read from `path`, or built from the compiled-in extract.
arise::core::Result<arise::predict::ShiftTable> scoring_table(
    const std::optional<std::string>& path) {
    if (!path) {
        return arise::bench::benchmark_table(
            arise::test::join_chunks(arise::test::kNmrshiftdbAllChunks));
    }
    std::ifstream in(*path, std::ios::binary);
    const std::string text{std::istreambuf_iterator<char>(in), std::istreambuf_iterator<char>()};
    if (text.empty()) {
        return arise::core::Error{
            .code = arise::core::ErrorCode::InvalidArgument,
            .message = "cannot read the table " + *path,
        };
    }
    std::vector<std::byte> bytes(text.size());
    std::transform(text.begin(), text.end(), bytes.begin(),
                   [](char c) { return static_cast<std::byte>(c); });
    return arise::predict::ShiftTable::read(bytes);
}

// The 13C table (built from the compiled-in extract, or read from --table) and the 1H table
// (built from the compiled-in 1H extract).
arise::core::Result<Tables> tables_setup(const std::optional<std::string>& table_path) {
    auto carbon = scoring_table(table_path);
    if (!carbon) {
        return carbon.error();
    }
    return Tables{
        .carbon = std::move(carbon).value(),
        .proton = arise::bench::benchmark_table(
            arise::test::join_chunks(arise::test::kNmrshiftdb1hChunks)),
    };
}

// The pruning case: nmrshiftdb2's record and its search, with correlations derived from ARISE.
arise::core::Result<BenchCase> pruning_case(const Tables& tables) {
    const auto c = arise::bench::parse_benchmark_case(
        arise::test::join_chunks(arise::test::kBenchmarkSpectrumChunks));
    if (!c) {
        return c.error();
    }
    auto evidence = all_evidence(c.value());
    if (!evidence) {
        return evidence.error();
    }
    auto correlations = arise::bench::derive_correlations(
        c.value().record, arise::test::join_chunks(arise::test::kNmrshiftdbAllChunks),
        tables.proton);
    if (!correlations) {
        return correlations.error();
    }
    return BenchCase{
        .title = c.value().formula + ", nmrshiftdb2 record " + std::to_string(c.value().record),
        .correlated = "derived from ARISE",
        .csv = arise::test::join_chunks(arise::test::kBenchmarkPubchemChunks),
        .evidence = std::move(evidence).value(),
        .correlations = std::move(correlations).value(),
        .protons = {},
    };
}

// The real case: the BMRB sample the walk took, with its measured lists.
arise::core::Result<BenchCase> real_case() {
    const auto taken =
        arise::bench::taken_case(arise::test::join_chunks(arise::test::kRealCaseWalkedChunks));
    if (!taken) {
        return taken.error();
    }
    auto real = arise::bench::read_real_case(
        taken.value(), arise::test::join_chunks(arise::test::kBmrbCasesChunks),
        arise::test::join_chunks(arise::test::kBmrbPeaksChunks),
        arise::test::join_chunks(arise::test::kBmrbHmbcChunks));
    if (!real) {
        return real.error();
    }
    auto evidence = all_evidence(real.value().spectrum);
    if (!evidence) {
        return evidence.error();
    }
    return BenchCase{
        .title = taken.value().formula + ", BMRB " + taken.value().entry + " sample " +
                 taken.value().sample,
        .correlated = "measured",
        .csv = arise::test::join_chunks(arise::test::kRealCasePubchemChunks),
        .evidence = std::move(evidence).value(),
        .correlations = std::move(real.value().correlations),
        .protons = std::move(real.value().protons),
    };
}

// Times `bench_case` for `runs` runs after one warm-up and prints its report.
arise::core::Result<Samples> time_case(const BenchCase& bench_case, const Tables& tables,
                                       std::size_t runs) {
    Samples samples;
    for (std::size_t r = 0; r <= runs; ++r) {  // run 0 warms up
        if (const auto error = run_once(bench_case, tables, r == 0, samples)) {
            return arise::core::Error{
                .code = arise::core::ErrorCode::InvalidArgument,
                .message = *error,
            };
        }
    }
    print_report(bench_case, samples, runs);
    return samples;
}

int run(std::span<char*> raw) {
    std::vector<std::string_view> args;
    for (std::size_t i = 1; i < raw.size(); ++i) {
        args.emplace_back(raw[i]);
    }
    const auto options = arise::bench::parse_options(args);
    if (!options) {
        std::cerr << options.error().message
                  << "\nusage: arise_bench [--runs N] [--budget-ms X] [--score-budget-ms Y] "
                     "[--full-score-budget-ms Z] [--table FILE]\n";
        return kErrorExit;
    }
    const auto& o = options.value();
    // Setup, not timed: the tables, both cases' evidence and their HSQC and HMBC.
    const auto tables = tables_setup(o.table_path);
    const auto pruning =
        tables ? pruning_case(tables.value()) : arise::core::Result<BenchCase>{tables.error()};
    const auto real = pruning ? real_case() : arise::core::Result<BenchCase>{pruning.error()};
    if (!real) {
        std::cerr << real.error().message << "\n";
        return kErrorExit;
    }
    const auto pruning_samples = time_case(pruning.value(), tables.value(), o.runs);
    const auto real_samples = pruning_samples
                                  ? time_case(real.value(), tables.value(), o.runs)
                                  : arise::core::Result<Samples>{pruning_samples.error()};
    if (!real_samples) {
        std::cerr << real_samples.error().message << "\n";
        return kErrorExit;
    }
    int code = 0;
    for (const auto& [what, per_scenario, budget] : {
             std::tuple{"total (pruning case)", &pruning_samples.value().total, o.budget_ms},
             std::tuple{"13C scoring time (pruning case)", &pruning_samples.value().score,
                        o.score_budget_ms},
             std::tuple{"full scoring time (real case)", &real_samples.value().full,
                        o.full_score_budget_ms},
         }) {
        const auto slowest = slowest_median(*per_scenario);
        if (!slowest) {
            std::cerr << slowest.error().message << "\n";
            return kErrorExit;
        }
        code = std::max(code, report_budget(what, slowest.value(), budget));
    }
    return code;
}

}  // namespace

int main(int argc, char** argv) {
    try {
        return run(std::span{argv, static_cast<std::size_t>(argc)});
    } catch (const std::exception& error) {
        std::cerr << "arise_bench: " << error.what() << "\n";
    } catch (...) {
        std::cerr << "arise_bench: unknown error\n";
    }
    return kErrorExit;
}
