# Benchmark (loaded when working under bench/)

Benchmark (plan 3d; development-only, `bench/`, built with the tests): `arise_bench` times
cleaning + pruning of a real 10,000+-row PubChem search (the builder's benchmark case) and
prints min/median/max per stage, plus the scoring of the survivors by predicted 13C and
against an HSQC and an HMBC derived from ARISE (`docs/methods/benchmark_full_scoring.md`);
`--budget-ms <ms>` exits 1 when the slowest scenario's median pruning total is over budget,
`--score-budget-ms <ms>` does the same for the median 13C scoring time and
`--full-score-budget-ms <ms>` for the median full (13C + HSQC + HMBC) scoring time.
`tests/golden/scoring_snapshot.tsv` (written by `build/release/bench/arise_snapshot --scoring`)
records every candidate's 13C, HSQC and HMBC results to the bit; speed work must leave it
unchanged. Time only optimized builds:
    cmake --preset release && cmake --build --preset release && build/release/bench/arise_bench
    cmake --preset wasm-release && cmake --build --preset wasm-release   # after emsdk_env.sh
    "$EMSDK_NODE" build/wasm-release/bench/arise_bench.js
