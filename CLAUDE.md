# ARISE — Anisotropy-Resolved Isomer Scoring Engine

Deterministic, explainable NMR structure-elucidation engine that works like an expert:
candidates with the known molecular formula come from PubChem, cheap 1D NMR evidence
(DEPT counts, symmetry, confirmed functional groups) prunes them, and only the
survivors get shift prediction (HOSE baseline + 3D ring-current/anisotropy
correction) and optional HSQC/HMBC scoring.
Two deliverables: the portable C++ engine (native CLI and WebAssembly) and a static
web client (JavaScript UI). Design: `docs/adr/0002-expert-pipeline-pubchem-web.md`
(engine 1) and `docs/adr/0004-predict-then-compare.md` (engine 2); measured results in
`docs/results.md`, and paper-ready write-ups of how they were measured in `docs/methods/`;
the original proposal (no longer in the repository) is partly superseded by ADR 0002.
Licensed under Apache-2.0 (`LICENSE`); third-party data keeps its own terms (`NOTICE`).

## Golden rules
1. The engine (`include/`, `src/`) is idiomatic, portable C++20. It must compile
   natively and with Emscripten without code changes.
2. Every module has GoogleTest tests. No commit without a green build and
   passing tests (enforced by `.githooks/pre-commit`; never use `--no-verify`).
3. Python is allowed only in `research/` (throwaway experiments) and `scripts/`
   (development-time data builders). The engine never calls, embeds or needs Python;
   the CMake build must work on a machine without Python.
4. Same input gives the same output, byte-for-byte, on native and WebAssembly. Input
   includes the candidate list: PubChem changes over time, so results record the
   formula, query date and retrieved list.
5. The engine never touches the network or files. Only the app layer does: the web
   client fetches PubChem and handles uploads/downloads, the CLI reads saved files.
   The engine takes text in and returns results.

## Repository layout
- `include/arise/<module>/` public headers · `src/<module>/` implementation
- `tests/<module>/` GoogleTest files mirroring `src/` · `tests/golden/` reference data
- `bench/` in-house benchmark (arise_bench) · `apps/cli/` native CLI · `apps/wasm/` Emscripten bindings
- `public/` web client (static HTML + JavaScript ES modules, no backend; `public/vendor/` pinned third-party JS)
- `scripts/` Python data builders · `research/` Python experiments
- `data/` data compiled into the engine at configure time (e.g. measured group shifts),
  each file generated and test-checked, with its source licence beside it
- `tools/` development-only C++ tools (e.g. measuring group shifts with ARISE's own
  definitions); built with the tests, never part of the engine, CLI or web app
- `third-party/` pinned dependencies (do not edit) · `docs/adr/` design decisions

Modules (namespace `arise::<module>`), dependencies point downward only:
`core` (types, units, Result) → `io` (CSV, packed binary formats)
→ `nmr1d` (1D spectral interpretation, e.g. DEPT, solvents)
→ {`hsqc` (1H↔HSQC matching, exchangeable protons), `hmbc` (HMBC cross-peak partners in the 13C and HSQC lists)} — siblings,
neither depends on the other → `chem` (in-house SMILES reader, molecule graph)
→ `filter` (DEPT counts, symmetry, functional groups; candidate-vs-spectrum checks)
→ `predict` (HOSE baseline) → `aniso` (conformers, ring currents) → `pipeline`
(the web client's stateless calls, text in and JSON out; it uses `filter`, `io` and
`predict`, and `aniso` once it exists) → `apps/*`. See `docs/adr/0003-hsqc-hmbc-modules.md`.

## Build & test
    git config core.hooksPath .githooks      # once per clone
    sh scripts/install_dev_tools.sh          # once per machine: pinned clang-format/clang-tidy
    cmake --preset dev && cmake --build --preset dev
    ctest --preset dev --output-on-failure
    cmake --preset asan ...                  # sanitizers
    sh scripts/install_emsdk.sh              # once per machine: pinned Emscripten + Node 22
    . ~/.local/share/emsdk/emsdk_env.sh      # per shell, then the wasm preset:
    cmake --preset wasm && cmake --build --preset wasm && ctest --preset wasm
The wasm preset runs the tests under Node with UBSan, SAFE_HEAP, ASSERTIONS=2 and
stack-overflow checks. CI runs dev, asan and release on Linux x86_64, dev and release on arm64, plus wasm
and web.
macOS (Apple clang) is not in CI: run the dev, asan and release presets locally before
opening a PR. Apple silicon is not a target; wasm is the cross-platform build, and its
result does not depend on the machine, so CI's wasm job covers it (no local wasm run
needed). The asan test preset skips the heavy full-database tests (its "exclude" filter in
CMakePresets.json): they take most of asan's time, and dev and release run them. The dev
test preset (also the commit gate's) skips only the shipped-table download-budget test,
which builds the whole 13C table (minutes in a debug build); release runs it.

Web client (plan "web client"): the `web` preset builds the engine for the page
(`apps/wasm`, release) into `build/web/apps/wasm/arise_engine.{js,wasm}`. Its functions take
plain JavaScript values and answer in JSON (`arise::pipeline`). The page's JavaScript lives in
`public/js/`; its tests (`public/tests/*.test.js`) use Node's built-in runner and load that
engine (or the module named by `ARISE_ENGINE_JS`):
    cmake --preset web && cmake --build --preset web       # after emsdk_env.sh
    "$EMSDK_NODE" --test public/tests/*.test.js
    python3 -m http.server --directory build/web/site 8000  # then open http://localhost:8000
The build also assembles the page and the engine in `build/web/site` (`arise_site`), which any
static web server can serve (ES modules do not load from `file://`). The `web` preset
(`ARISE_SITE_TABLE`) also writes the shipped 13C shift table into `site/data/carbon_shifts.arst`,
with the nmrshiftdb2 licence and NMRexp notice beside it: `tools/self_train_shifts.cpp`, compiled
to WebAssembly, runs under Node at build time (about a minute), and a Node test checks it is
byte-identical to the native build's table. The engine gets it as bytes (`readShiftTable`), never
by itself. `public/js/main.js` only
wires the page to the tested modules (engine, peaks, pubchem, groups, results, record); it has
no tests until browser tests are added.
`apps/wasm` builds only with Emscripten, so scripts/run_clang_tidy.sh skips it; CI's `web`
job compiles it with every warning as an error and runs the Node tests.

Benchmark (plan 3d; development-only, `bench/`, built with the tests): `arise_bench` times
cleaning + pruning of a real 10,000+-row PubChem search (the builder's benchmark case) and
prints min/median/max per stage, plus the scoring of the survivors by predicted 13C;
`--budget-ms <ms>` exits 1 when the slowest scenario's median pruning total is over budget,
and `--score-budget-ms <ms>` does the same for the median scoring time. Time only optimized builds:
    cmake --preset release && cmake --build --preset release && build/release/bench/arise_bench
    cmake --preset wasm-release && cmake --build --preset wasm-release   # after emsdk_env.sh
    "$EMSDK_NODE" build/wasm-release/bench/arise_bench.js
`tests/golden/equivalence_snapshot.tsv` (written by `build/release/bench/arise_snapshot`)
fingerprints nmr_equivalence and the carbon fit for every recorded candidate; speed work
must leave it unchanged. Regenerate it only on purpose, saying why in the commit message.
CI's `benchmark (300 ms guard)` job runs it with `--budget-ms 300`, natively and in wasm,
so the speed gained cannot slip back (the chemist's decision, 2026-11-22; CI medians then:
154 ms native, 201 ms wasm). It also runs `--score-budget-ms 300`, guarding the 0.3 s scoring
budget of ADR 0004 (the chemist's decision, 2026-12-09; CI medians then: 134 ms native, 177 ms
wasm, run 48241402457). The 100 ms goal is revisited once the web client exists.

## C++ conventions
- C++20, no compiler extensions. Allowed: concepts, `std::span`, `<bit>`,
  designated initializers, `constexpr`. Avoid for now: modules, coroutines,
  `std::format` (Apple clang 14 lacks it; use fmt), and `<ranges>` beyond the basics.
- RAII only; no raw `new`/`delete`; ownership with `std::unique_ptr`/values.
  Pass views (`std::span`, `std::string_view`) in, return values out.
- Index with `operator[]`, not `.at()` (which throws). Debug builds harden the standard
  library (`_GLIBCXX_ASSERTIONS`, `_LIBCPP_HARDENING_MODE`), so out-of-range access traps
  in every test run instead of returning garbage.
- `const` by default, `[[nodiscard]]` on functions returning results, `enum class`,
  `noexcept` where true. No macros except include guards (`#pragma once`).
- Errors: `arise::Result<T>` (value or `Error`). Exceptions never cross ARISE module
  boundaries; any third-party exception is caught and converted where it is called.
- Strong unit types: `Ppm`, `Hz`, `Dalton`, `Angstrom`. Never pass bare doubles
  for physical quantities across module boundaries.
- Naming: `snake_case` functions/variables, `PascalCase` types,
  `kConstant` constants, `member_` private members, files `snake_case.hpp/.cpp`.
- Formatting by `.clang-format`; lint by `.clang-tidy` (`scripts/run_clang_tidy.sh`).
  Do not hand-format. Tool versions are pinned in `scripts/dev-tools-requirements.txt`;
  CI checks both.

## Portability (WebAssembly) rules
- Core modules: no file I/O, no threads, no globals with mutable state, no
  platform headers, no x86 intrinsics/inline asm, no `long double`.
- Don't assume `sizeof(size_t) == 8` (wasm32). Binary formats use fixed-width
  little-endian fields with a version header.
- Determinism: seeded RNGs (seed from config), stable sorts with explicit
  tie-breaks, never let `unordered_*` iteration order reach output.
- No `-ffast-math`, and no FMA contraction (`-ffp-contract=off` is set globally;
  arm64 clang would otherwise fuse `a*b+c` and change last bits). Floating-point
  tests compare with explicit tolerances; `tests/core/platform_test.cpp` guards
  the IEEE-754 assumptions.

## Testing
- Each new public function gets tests in `tests/<module>/` in the same commit.
- Name tests `TEST(ModuleName, BehaviorUnderCondition)`.
- Physics and chemistry code: test against hand-computed values and known
  literature cases; cite the source in a comment.
- Golden tests compare the pipeline to `tests/golden/` within stated tolerances.
  Regenerate golden files only on purpose, with a commit message explaining why.
- Speed targets, measured by benchmarks in `bench/`: cleaning + pruning 10,000
  candidates < 100 ms (native and wasm; the goal, guarded in CI at 300 ms for now);
  full chemistry on 12 candidates < 1 s.
  End to end, formula to pruned list should take about 2–5 s, mostly PubChem.
- The commit gate tests exactly the staged snapshot (exported to `.git/arise-gate/`),
  so unstaged edits and untracked files can neither break nor rescue a commit.
  A commit that stages only Markdown under `docs/` skips the build and tests, unless a
  build file (CMakeLists.txt, `*.cmake`, `*.in`, CMakePresets.json) names one of those files.
  The gate itself is tested by `scripts/verify_commit_gate.sh` (also in CI).
- Mutation testing (Mull) is planned for CI once more modules exist.

## Data files
- Built by `scripts/*.py`, consumed by C++. The C++ side owns and validates
  the format; each file records its generator script and source-data version.
- Large generated data is not committed; document how to rebuild it.

## Dependencies
- As few as possible. Pinned exact versions via CMake FetchContent in `third-party/`:
  GoogleTest (tests only); the benchmark uses an in-house timer (the chemist's choice,
  2026-11-22), so no benchmark library. Pinned tools:
  clang-format/clang-tidy, Emscripten. No RDKit, libcurl or JS framework. The page vendors
  one library, SmilesDrawer (`public/vendor/smiles-drawer/`, pinned by sha256; the chemist's
  approval, 2026-12-10, after a trial showed it numbers atoms as ARISE does). Whether RDKit
  is needed for 3D conformers is decided at the anisotropy stage.
  Ask before adding any new dependency.

## Git workflow
- Branch from `main`; small commits; Conventional Commits
  (`feat(aniso): add Johnson–Bovey ring current`).
- Never commit build output, data dumps or secrets. Never bypass hooks.
- Significant design choices get a short ADR in `docs/adr/`.
- Document as you go, not at the end (the chemist's rule, 2026-12-07): every reported
  measurement goes into `docs/results.md` in the PR that produces it, with its data
  version, reproducing command, date and any GitHub Actions run ID.
- CI (`.github/workflows/ci.yml`) runs on pull requests only (plus manual dispatch):
  Linux x86_64 `dev`, `asan`, `release` and arm64 `dev`, `release`, plus wasm, web
  (engine + Node tests), lint, the benchmark guard and the commit-gate self-test. No run on push to `main`: PRs must be up to date with
  `main` to merge, so the PR run already tested the merged tree. `main` only takes
  changes through green PRs.

## Safe experiments & shell hygiene
Lessons from a real incident: a deliberately broken test was "reverted" with
`git checkout` on a file that had never been committed, so nothing was restored,
and the failure was hidden by `;` chaining and `2>/dev/null`.

- **Isolate experiments.** Never edit, break or stage live working-tree files to
  test tooling (hooks, CI, test harnesses). Use `scripts/verify_commit_gate.sh` or
  a throwaway `git worktree add --detach "$(mktemp -d)" HEAD`.
- **Commit or stash before experimenting**, so every file has a git copy to
  return to. `git checkout -- <file>` cannot restore a file git has never seen.
- **Chain dependent steps with `&&`**, not `;`, and use `set -eu` in scripts,
  so the first failure stops everything after it.
- **Never silence cleanup or revert commands.** No `2>/dev/null`, `|| true` or
  `>/dev/null 2>&1` on anything whose failure would leave the tree changed.
- **Always clean up.** Scripts that create temp dirs, worktrees or branches remove
  them in a `trap '…' EXIT`.
- **Verify state, not strings.** After a revert or experiment, prove the tree is
  unchanged with `git status --porcelain` (empty) and `git diff --exit-code`,
  not by grepping for a pattern.
- **Scripts are POSIX `sh`; test them with `dash`.** On macOS `sh` is really bash, so
  bashisms pass locally and fail in CI (Ubuntu's `/bin/sh` is dash). Run
  `dash scripts/<name>.sh` before committing a script. `sh` has no `pipefail`:
  capture a command's output before piping it, so a crash cannot hide behind `| head`.
- **Stage files explicitly.** Prefer `git add <paths>` over `git add -A`, and
  check `git status --short` before every commit.

## For Claude
- Tests come first. Before implementing or changing code, write rigorous
  GoogleTest cases for every module touched: normal behavior, edge cases,
  invalid input, and known reference values. Then implement against them.
- In auto mode, never ship or run a full build until those tests exist and
  cover the change. A change "works" only when its tests prove it, not
  because a build succeeded.
- Report test failures with their output; never weaken or delete a test to
  make it pass.
- Keep changes inside one module where possible; follow existing patterns.
- When the science is uncertain (shift models, constants), say so and cite sources
  rather than guessing values.
