include(GoogleTest)

# Recorded real-world inputs, embedded at configure time so tests need no network or
# file access (also under wasm). Link `arise_test_fixtures` to use them.
set(ARISE_PUBCHEM_FIXTURE "${CMAKE_CURRENT_SOURCE_DIR}/data/pubchem_C4H8O2.csv")
file(READ "${ARISE_PUBCHEM_FIXTURE}" ARISE_PUBCHEM_C4H8O2)
set_property(DIRECTORY APPEND PROPERTY CMAKE_CONFIGURE_DEPENDS "${ARISE_PUBCHEM_FIXTURE}")
configure_file(fixtures/pubchem_fixture.hpp.in
               "${CMAKE_CURRENT_BINARY_DIR}/fixtures/pubchem_fixture.hpp" @ONLY)
# Reference data is larger than the 65,536 characters a string literal may portably hold,
# so it is embedded as raw-string chunks that tests join at run time. The ""sv suffix gives
# each chunk's length directly; constructing a string_view from a plain literal would count
# 60,000 characters at compile time and exceed clang's constexpr step limit with libstdc++.
function(arise_embed_chunks file out_chunks out_count)
    file(READ "${file}" content)
    string(LENGTH "${content}" length)
    set(chunk_size 60000)
    set(chunks "")
    set(count 0)
    set(offset 0)
    while(offset LESS length)
        string(SUBSTRING "${content}" ${offset} ${chunk_size} piece)
        string(APPEND chunks "    R\"ref(${piece})ref\"sv,\n")
        math(EXPR offset "${offset} + ${chunk_size}")
        math(EXPR count "${count} + 1")
    endwhile()
    set_property(DIRECTORY APPEND PROPERTY CMAKE_CONFIGURE_DEPENDS "${file}")
    set(${out_chunks} "${chunks}" PARENT_SCOPE)
    set(${out_count} ${count} PARENT_SCOPE)
endfunction()

set(ARISE_REFERENCE_DIR "${CMAKE_CURRENT_SOURCE_DIR}/data/reference")
arise_embed_chunks("${ARISE_REFERENCE_DIR}/nmrshiftdb2_13c_sample.tsv"
                   ARISE_NMRSHIFTDB_CHUNKS ARISE_NMRSHIFTDB_CHUNK_COUNT)
arise_embed_chunks("${ARISE_REFERENCE_DIR}/pubchem_rdkit_oracle.tsv"
                   ARISE_ORACLE_CHUNKS ARISE_ORACLE_CHUNK_COUNT)
arise_embed_chunks("${ARISE_REFERENCE_DIR}/path_rdkit_oracle.tsv"
                   ARISE_PATH_ORACLE_CHUNKS ARISE_PATH_ORACLE_CHUNK_COUNT)
arise_embed_chunks("${ARISE_REFERENCE_DIR}/chebi_classes.tsv"
                   ARISE_CHEBI_CHUNKS ARISE_CHEBI_CHUNK_COUNT)
arise_embed_chunks("${ARISE_REFERENCE_DIR}/known_differences.tsv"
                   ARISE_KNOWN_DIFFERENCES_CHUNKS ARISE_KNOWN_DIFFERENCES_CHUNK_COUNT)
arise_embed_chunks("${ARISE_REFERENCE_DIR}/measurements.tsv"
                   ARISE_MEASUREMENTS_CHUNKS ARISE_MEASUREMENTS_CHUNK_COUNT)
arise_embed_chunks("${ARISE_REFERENCE_DIR}/spec_rdkit_oracle.tsv"
                   ARISE_SPEC_ORACLE_CHUNKS ARISE_SPEC_ORACLE_CHUNK_COUNT)
arise_embed_chunks("${ARISE_REFERENCE_DIR}/valence_probes.tsv"
                   ARISE_VALENCE_PROBES_CHUNKS ARISE_VALENCE_PROBES_CHUNK_COUNT)
arise_embed_chunks("${ARISE_REFERENCE_DIR}/dou_checks.tsv"
                   ARISE_DOU_CHECKS_CHUNKS ARISE_DOU_CHECKS_CHUNK_COUNT)
# The signed-off definitions, so tests can hold the doc's ChEBI IDs and numbers to the data.
arise_embed_chunks("${PROJECT_SOURCE_DIR}/docs/chem_group_definitions.md"
                   ARISE_GROUP_DEFINITIONS_CHUNKS ARISE_GROUP_DEFINITIONS_CHUNK_COUNT)
arise_embed_chunks("${ARISE_REFERENCE_DIR}/nmrshiftdb2_13c_all.tsv"
                   ARISE_NMRSHIFTDB_ALL_CHUNKS ARISE_NMRSHIFTDB_ALL_CHUNK_COUNT)
arise_embed_chunks("${PROJECT_SOURCE_DIR}/data/group_shifts.tsv"
                   ARISE_GROUP_SHIFTS_CHUNKS ARISE_GROUP_SHIFTS_CHUNK_COUNT)
arise_embed_chunks("${ARISE_REFERENCE_DIR}/nmrshiftdb2_1h_all.tsv"
                   ARISE_NMRSHIFTDB_1H_CHUNKS ARISE_NMRSHIFTDB_1H_CHUNK_COUNT)
arise_embed_chunks("${PROJECT_SOURCE_DIR}/data/group_proton_shifts.tsv"
                   ARISE_GROUP_PROTON_SHIFTS_CHUNKS ARISE_GROUP_PROTON_SHIFTS_CHUNK_COUNT)
arise_embed_chunks("${PROJECT_SOURCE_DIR}/data/hybridization_shifts.tsv"
                   ARISE_HYBRIDIZATION_SHIFTS_CHUNKS ARISE_HYBRIDIZATION_SHIFTS_CHUNK_COUNT)
arise_embed_chunks("${PROJECT_SOURCE_DIR}/data/solvent_peaks.tsv"
                   ARISE_SOLVENT_PEAKS_CHUNKS ARISE_SOLVENT_PEAKS_CHUNK_COUNT)
arise_embed_chunks("${ARISE_REFERENCE_DIR}/solvent_sources.tsv"
                   ARISE_SOLVENT_SOURCES_CHUNKS ARISE_SOLVENT_SOURCES_CHUNK_COUNT)
arise_embed_chunks("${ARISE_REFERENCE_DIR}/nmrshiftdb2_pubchem_matches.tsv"
                   ARISE_NMRSHIFTDB_PUBCHEM_MATCHES_CHUNKS ARISE_NMRSHIFTDB_PUBCHEM_MATCHES_CHUNK_COUNT)
arise_embed_chunks("${CMAKE_CURRENT_SOURCE_DIR}/data/benchmark/formula_order.tsv"
                   ARISE_BENCHMARK_FORMULA_ORDER_CHUNKS ARISE_BENCHMARK_FORMULA_ORDER_CHUNK_COUNT)
arise_embed_chunks("${ARISE_REFERENCE_DIR}/nmrshiftdb2_exchangeable.tsv"
                   ARISE_NMRSHIFTDB_EXCHANGEABLE_CHUNKS ARISE_NMRSHIFTDB_EXCHANGEABLE_CHUNK_COUNT)
arise_embed_chunks("${ARISE_REFERENCE_DIR}/bmrb_cases.tsv"
                   ARISE_BMRB_CASES_CHUNKS ARISE_BMRB_CASES_CHUNK_COUNT)
arise_embed_chunks("${ARISE_REFERENCE_DIR}/bmrb_peaks.tsv"
                   ARISE_BMRB_PEAKS_CHUNKS ARISE_BMRB_PEAKS_CHUNK_COUNT)
arise_embed_chunks("${ARISE_REFERENCE_DIR}/bmrb_hmbc.tsv"
                   ARISE_BMRB_HMBC_CHUNKS ARISE_BMRB_HMBC_CHUNK_COUNT)
arise_embed_chunks("${ARISE_REFERENCE_DIR}/nmrshiftdb2_hmbc.tsv"
                   ARISE_NMRSHIFTDB_HMBC_CHUNKS ARISE_NMRSHIFTDB_HMBC_CHUNK_COUNT)
arise_embed_chunks("${ARISE_REFERENCE_DIR}/BMRB_NOTICE.md"
                   ARISE_BMRB_NOTICE_CHUNKS ARISE_BMRB_NOTICE_CHUNK_COUNT)
arise_embed_chunks("${ARISE_REFERENCE_DIR}/pubchem_cleaning_oracle.tsv"
                   ARISE_CLEANING_ORACLE_CHUNKS ARISE_CLEANING_ORACLE_CHUNK_COUNT)
arise_embed_chunks("${ARISE_REFERENCE_DIR}/named_compounds.tsv"
                   ARISE_NAMED_COMPOUNDS_CHUNKS ARISE_NAMED_COMPOUNDS_CHUNK_COUNT)
# The molecules and SMILES-reader strings the hand-written tests read by name
# (tests/fixtures/test_molecules.hpp): no test contains a SMILES literal.
arise_embed_chunks("${ARISE_REFERENCE_DIR}/test_compounds.tsv"
                   ARISE_TEST_COMPOUNDS_CHUNKS ARISE_TEST_COMPOUNDS_CHUNK_COUNT)
arise_embed_chunks("${ARISE_REFERENCE_DIR}/rule_compounds.tsv"
                   ARISE_RULE_COMPOUNDS_CHUNKS ARISE_RULE_COMPOUNDS_CHUNK_COUNT)
arise_embed_chunks("${ARISE_REFERENCE_DIR}/smiles_syntax_cases.tsv"
                   ARISE_SYNTAX_CASES_CHUNKS ARISE_SYNTAX_CASES_CHUNK_COUNT)
# Every recorded PubChem formula search, each file's chunks preceded by a "## <formula>"
# chunk, for the cleaning check.
set(ARISE_PUBCHEM_SEARCHES_CHUNKS "")
set(ARISE_PUBCHEM_SEARCHES_CHUNK_COUNT 0)
file(GLOB ARISE_PUBCHEM_SEARCHES "${CMAKE_CURRENT_SOURCE_DIR}/data/pubchem_*.csv")
list(SORT ARISE_PUBCHEM_SEARCHES)
foreach(search ${ARISE_PUBCHEM_SEARCHES})
    get_filename_component(stem "${search}" NAME_WE)
    string(REPLACE "pubchem_" "" formula "${stem}")
    arise_embed_chunks("${search}" chunks count)
    string(APPEND ARISE_PUBCHEM_SEARCHES_CHUNKS "    R\"ref(## ${formula}\n)ref\"sv,\n${chunks}")
    math(EXPR ARISE_PUBCHEM_SEARCHES_CHUNK_COUNT
         "${ARISE_PUBCHEM_SEARCHES_CHUNK_COUNT} + ${count} + 1")
endforeach()

# Every test source, so a test can require that none contains a SMILES literal.
set(ARISE_SPEC_SOURCES_CHUNKS "")
set(ARISE_SPEC_SOURCES_CHUNK_COUNT 0)
file(GLOB ARISE_TEST_SOURCES RELATIVE "${CMAKE_CURRENT_SOURCE_DIR}"
     "${CMAKE_CURRENT_SOURCE_DIR}/*/*.cpp" "${CMAKE_CURRENT_SOURCE_DIR}/*/*.hpp")
list(SORT ARISE_TEST_SOURCES)
foreach(source ${ARISE_TEST_SOURCES})
    arise_embed_chunks("${CMAKE_CURRENT_SOURCE_DIR}/${source}" chunks count)
    string(APPEND ARISE_SPEC_SOURCES_CHUNKS "    R\"ref(\n## ${source}\n)ref\"sv,\n")
    math(EXPR count "${count} + 1")
    string(APPEND ARISE_SPEC_SOURCES_CHUNKS "${chunks}")
    math(EXPR ARISE_SPEC_SOURCES_CHUNK_COUNT "${ARISE_SPEC_SOURCES_CHUNK_COUNT} + ${count}")
endforeach()
# The benchmark case (plan 3d): its spectrum names the formula of its PubChem search.
file(READ "${ARISE_REFERENCE_DIR}/benchmark_spectrum.tsv" ARISE_BENCHMARK_SPECTRUM)
string(REGEX MATCH "\nformula\t([A-Za-z0-9]+)" _ "${ARISE_BENCHMARK_SPECTRUM}")
if(NOT CMAKE_MATCH_1)
    message(FATAL_ERROR "benchmark_spectrum.tsv names no formula")
endif()
arise_embed_chunks("${CMAKE_CURRENT_SOURCE_DIR}/golden/equivalence_snapshot.tsv"
                   ARISE_EQUIVALENCE_SNAPSHOT_CHUNKS ARISE_EQUIVALENCE_SNAPSHOT_CHUNK_COUNT)
arise_embed_chunks("${CMAKE_CURRENT_SOURCE_DIR}/golden/scoring_snapshot.tsv"
                   ARISE_SCORING_SNAPSHOT_CHUNKS ARISE_SCORING_SNAPSHOT_CHUNK_COUNT)
arise_embed_chunks("${ARISE_REFERENCE_DIR}/benchmark_spectrum.tsv"
                   ARISE_BENCHMARK_SPECTRUM_CHUNKS ARISE_BENCHMARK_SPECTRUM_CHUNK_COUNT)
arise_embed_chunks("${CMAKE_CURRENT_SOURCE_DIR}/data/pubchem_${CMAKE_MATCH_1}.csv"
                   ARISE_BENCHMARK_PUBCHEM_CHUNKS ARISE_BENCHMARK_PUBCHEM_CHUNK_COUNT)
# The real benchmark case (docs/methods/benchmark_real_case.md; scripts/build_bench_case.py on
# GitHub Actions): walked.tsv names the BMRB case taken and its formula, whose PubChem search
# sits beside it. Its spectra are read from the embedded BMRB lists.
set(ARISE_REAL_CASE_DIR "${CMAKE_CURRENT_SOURCE_DIR}/data/benchmark_case")
file(READ "${ARISE_REAL_CASE_DIR}/walked.tsv" ARISE_REAL_CASE_WALKED)
string(REGEX MATCH "\n# result: taken [^ ]+ sample [^ ]+ \\(([A-Za-z0-9]+)," _
       "${ARISE_REAL_CASE_WALKED}")
if(NOT CMAKE_MATCH_1)
    message(FATAL_ERROR "tests/data/benchmark_case/walked.tsv names no case taken")
endif()
arise_embed_chunks("${ARISE_REAL_CASE_DIR}/walked.tsv"
                   ARISE_REAL_CASE_WALKED_CHUNKS ARISE_REAL_CASE_WALKED_CHUNK_COUNT)
arise_embed_chunks("${ARISE_REAL_CASE_DIR}/pubchem_${CMAKE_MATCH_1}.csv"
                   ARISE_REAL_CASE_PUBCHEM_CHUNKS ARISE_REAL_CASE_PUBCHEM_CHUNK_COUNT)
# The P2b benchmark (tests/data/benchmark, written by scripts/build_benchmark.py on GitHub
# Actions): its own header, included only by the benchmark tests, so the other tests do not
# compile its 5+ MB. The candidate lists are joined in file-name order, each after a
# "## <formula>" line.
set(ARISE_BENCHMARK_DIR "${CMAKE_CURRENT_SOURCE_DIR}/data/benchmark")
file(GLOB ARISE_BENCHMARK_CANDIDATE_FILES "${ARISE_BENCHMARK_DIR}/candidates/*.tsv")
list(SORT ARISE_BENCHMARK_CANDIDATE_FILES)
set(ARISE_BENCHMARK_JOINED "")
foreach(candidate_file IN LISTS ARISE_BENCHMARK_CANDIDATE_FILES)
    get_filename_component(candidate_formula "${candidate_file}" NAME_WE)
    file(READ "${candidate_file}" candidate_text)
    string(APPEND ARISE_BENCHMARK_JOINED "## ${candidate_formula}\n${candidate_text}")
    set_property(DIRECTORY APPEND PROPERTY CMAKE_CONFIGURE_DEPENDS "${candidate_file}")
endforeach()
set_property(DIRECTORY APPEND PROPERTY CMAKE_CONFIGURE_DEPENDS "${ARISE_BENCHMARK_DIR}/candidates")
file(WRITE "${CMAKE_CURRENT_BINARY_DIR}/fixtures/benchmark_candidates.tsv"
     "${ARISE_BENCHMARK_JOINED}")
arise_embed_chunks("${CMAKE_CURRENT_BINARY_DIR}/fixtures/benchmark_candidates.tsv"
                   ARISE_BENCHMARK_CANDIDATES_CHUNKS ARISE_BENCHMARK_CANDIDATES_CHUNK_COUNT)
arise_embed_chunks("${ARISE_BENCHMARK_DIR}/matches.tsv"
                   ARISE_BENCHMARK_MATCHES_CHUNKS ARISE_BENCHMARK_MATCHES_CHUNK_COUNT)
arise_embed_chunks("${ARISE_BENCHMARK_DIR}/picked.tsv"
                   ARISE_BENCHMARK_PICKED_CHUNKS ARISE_BENCHMARK_PICKED_CHUNK_COUNT)
configure_file(fixtures/benchmark_fixtures.hpp.in
               "${CMAKE_CURRENT_BINARY_DIR}/fixtures/benchmark_fixtures.hpp" @ONLY)

# The NMRexp labels, unpacked at configure time (top-level CMakeLists.txt). They are too
# large to embed in a test binary, so the native tests read the unpacked file by path.
configure_file(fixtures/nmrexp_fixture.hpp.in
               "${CMAKE_CURRENT_BINARY_DIR}/fixtures/nmrexp_fixture.hpp" @ONLY)

configure_file(fixtures/reference_fixtures.hpp.in
               "${CMAKE_CURRENT_BINARY_DIR}/fixtures/reference_fixtures.hpp" @ONLY)
add_library(arise_test_fixtures INTERFACE)
target_include_directories(arise_test_fixtures
    INTERFACE "${CMAKE_CURRENT_BINARY_DIR}/fixtures" "${CMAKE_CURRENT_SOURCE_DIR}/fixtures")

add_subdirectory(core)
if(ARISE_BUILD_BENCHMARKS)
    add_subdirectory(bench)
endif()
add_subdirectory(io)
add_subdirectory(nmr1d)
add_subdirectory(hsqc)
add_subdirectory(hmbc)
add_subdirectory(chem)
add_subdirectory(filter)
add_subdirectory(predict)
add_subdirectory(pipeline)
