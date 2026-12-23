// Development-only: writes the snapshots of results the speed work must leave unchanged.
// Usage: arise_snapshot > tests/golden/equivalence_snapshot.tsv (plan 3d), or
//        arise_snapshot --scoring > tests/golden/scoring_snapshot.tsv (the 13C, HSQC and
//        HMBC scores of both benchmark cases' candidates).
#include "reference_fixtures.hpp"
#include "snapshot.hpp"

#include <exception>
#include <iostream>
#include <span>
#include <string_view>

namespace {

int write_equivalence(const arise::bench::BenchmarkCase& benchmark_case) {
    const auto all = arise::test::join_chunks(arise::test::kPubchemSearchesChunks);
    const auto results = arise::bench::results(arise::bench::split_searches(all), benchmark_case);
    if (!results) {
        std::cerr << results.error().message << "\n";
        return 1;
    }
    std::cout << arise::bench::snapshot_header() << arise::bench::snapshot(results.value());
    return 0;
}

int write_scoring(const arise::bench::BenchmarkCase& benchmark_case) {
    const auto taken =
        arise::bench::taken_case(arise::test::join_chunks(arise::test::kRealCaseWalkedChunks));
    const auto real =
        taken ? arise::bench::read_real_case(
                    taken.value(), arise::test::join_chunks(arise::test::kBmrbCasesChunks),
                    arise::test::join_chunks(arise::test::kBmrbPeaksChunks),
                    arise::test::join_chunks(arise::test::kBmrbHmbcChunks))
              : arise::core::Result<arise::bench::RealCase>{taken.error()};
    if (!real) {
        std::cerr << real.error().message << "\n";
        return 1;
    }
    const auto results = arise::bench::scoring_snapshot_results(
        benchmark_case, arise::test::join_chunks(arise::test::kBenchmarkPubchemChunks),
        real.value(), arise::test::join_chunks(arise::test::kRealCasePubchemChunks),
        arise::test::join_chunks(arise::test::kNmrshiftdbAllChunks),
        arise::test::join_chunks(arise::test::kNmrshiftdb1hChunks));
    if (!results) {
        std::cerr << results.error().message << "\n";
        return 1;
    }
    std::cout << arise::bench::scoring_header() << arise::bench::snapshot(results.value());
    return 0;
}

int run(std::span<char*> args) {
    const bool scoring = args.size() == 2 && std::string_view{args[1]} == "--scoring";
    if (args.size() > 1 && !scoring) {
        std::cerr << "usage: arise_snapshot [--scoring]\n";
        return 1;
    }
    const auto spectrum = arise::test::join_chunks(arise::test::kBenchmarkSpectrumChunks);
    const auto benchmark_case = arise::bench::parse_benchmark_case(spectrum);
    if (!benchmark_case) {
        std::cerr << benchmark_case.error().message << "\n";
        return 1;
    }
    return scoring ? write_scoring(benchmark_case.value())
                   : write_equivalence(benchmark_case.value());
}

}  // namespace

int main(int argc, char** argv) {
    try {
        return run(std::span<char*>{argv, static_cast<std::size_t>(argc)});
    } catch (const std::exception& error) {
        std::cerr << "arise_snapshot: " << error.what() << "\n";
    }
    return 1;
}
