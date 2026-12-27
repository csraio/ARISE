# Benchmark (loaded when working under bench/)

Benchmark (plan 3d; development-only, `bench/`, built with the tests): `arise_bench` times
cleaning + pruning of two real 10,000+-row PubChem searches and prints min/median/max per
stage, plus the scoring of the survivors by predicted 13C and against an HSQC and an HMBC:
- the pruning case, nmrshiftdb2 record 2337 (C15H20O3), whose HSQC and HMBC are derived from
  ARISE (`docs/methods/benchmark_full_scoring.md`);
- the real case, the BMRB sample the walk took (`tests/data/benchmark_case/walked.tsv`), with
  measured 13C, DEPT, HSQC and HMBC (`docs/methods/benchmark_real_case.md`), and its 1D 1H
  list, whose 1H score is timed apart and not guarded (`docs/methods/p1h_full_key.md`).
`--budget-ms <ms>` exits 1 when the pruning case's slowest median pruning total is over budget,
`--score-budget-ms <ms>` does the same for its median 13C scoring time, and
`--full-score-budget-ms <ms>` for the real case's median full (13C + HSQC + HMBC) scoring time.
`tests/golden/scoring_snapshot.tsv` (written by `build/release/bench/arise_snapshot --scoring`)
records every candidate's 13C, HSQC and HMBC results in both cases to the bit; speed work must
leave it unchanged. The real case's search lives in `tests/data/benchmark_case/`, not
`tests/data/`, so the tests that glob `tests/data/pubchem_*.csv` do not pick it up.
Time only optimized builds:
    cmake --preset release && cmake --build --preset release && build/release/bench/arise_bench
    cmake --preset wasm-release && cmake --build --preset wasm-release   # after emsdk_env.sh
    "$EMSDK_NODE" build/wasm-release/bench/arise_bench.js
