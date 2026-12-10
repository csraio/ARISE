cmake_minimum_required(VERSION 3.25)

project(ARISE
    VERSION 0.1.0
    DESCRIPTION "Anisotropy-Resolved Isomer Scoring Engine"
    LANGUAGES CXX)

set(CMAKE_CXX_STANDARD 20)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)

option(ARISE_BUILD_TESTS "Build the GoogleTest suites" ON)
option(ARISE_BUILD_BENCHMARKS "Build the development-only benchmark (needs the tests)" ON)
option(ARISE_SITE_TABLE
    "Emscripten only: make the shipped 13C shift table for the web client's site (web preset)"
    OFF)
if(ARISE_SITE_TABLE AND NOT EMSCRIPTEN)
    message(FATAL_ERROR "ARISE_SITE_TABLE needs an Emscripten build (the web preset)")
endif()

list(APPEND CMAKE_MODULE_PATH "${CMAKE_CURRENT_SOURCE_DIR}/cmake")
include(AriseWarnings)

# Golden rule 4: never fuse a*b+c into one FMA. Clang does so by default on arm64 when
# optimizing, but not on x86-64 or wasm, so results would differ in the last bit.
# Guarded by tests/core/platform_test.cpp.
if(NOT MSVC)
    add_compile_options(-ffp-contract=off)
endif()

# Debug builds trap on out-of-range operator[] and other library precondition
# violations: libstdc++ (GCC/Linux) and libc++ >= 18 (Emscripten, newer Xcode).
# Older libc++ ignores the macro. Replaces clang-tidy's blanket ban on operator[].
add_compile_definitions(
    $<$<CONFIG:Debug>:_GLIBCXX_ASSERTIONS>
    $<$<CONFIG:Debug>:_LIBCPP_HARDENING_MODE=_LIBCPP_HARDENING_MODE_DEBUG>)

# The committed NMRexp labels (data/nmrexp_13c_labels.tar.gz; the chemist's decision,
# 2026-12-08), unpacked at configure time: the native tests read them, and the site's shift
# table is built from them (apps/wasm).
if(ARISE_BUILD_TESTS OR ARISE_SITE_TABLE)
    set(ARISE_NMREXP_LABELS_ARCHIVE "${PROJECT_SOURCE_DIR}/data/nmrexp_13c_labels.tar.gz")
    set(ARISE_NMREXP_LABELS_DIR "${CMAKE_BINARY_DIR}/data/nmrexp")
    file(ARCHIVE_EXTRACT INPUT "${ARISE_NMREXP_LABELS_ARCHIVE}"
         DESTINATION "${ARISE_NMREXP_LABELS_DIR}")
    set_property(DIRECTORY APPEND PROPERTY CMAKE_CONFIGURE_DEPENDS
                 "${ARISE_NMREXP_LABELS_ARCHIVE}")
    set(ARISE_NMREXP_LABELS_PATH "${ARISE_NMREXP_LABELS_DIR}/nmrexp_13c_labels.tsv")
endif()

add_subdirectory(third-party)
add_subdirectory(src)
if(ARISE_BUILD_TESTS OR ARISE_SITE_TABLE)
    # Development-only tools, never shipped; the site's table is written by one of them.
    add_subdirectory(tools)
endif()
add_subdirectory(apps)  # app layers; apps/wasm only under Emscripten

if(ARISE_BUILD_TESTS)
    enable_testing()
    add_subdirectory(tests)
    if(ARISE_BUILD_BENCHMARKS)
        add_subdirectory(bench)  # development-only timing of cleaning + pruning (plan 3d)
    endif()
endif()
