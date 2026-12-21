#!/bin/sh
# Self-test of scripts/ci_changes.sh, which decides whether a pull-request CI run must
# build and test, or may skip because the push changed only documentation the build does
# not read and the push before it was already tested. Runs in a throwaway git repository
# in a temporary directory, so the caller's repository is never touched.
set -eu

script=$(cd "$(dirname "$0")" && pwd)/ci_changes.sh
tmp_dir=$(mktemp -d "${TMPDIR:-/tmp}/arise-ci-changes.XXXXXX")
cleanup() {
    rm -rf "$tmp_dir"
}
trap cleanup EXIT
trap 'exit 130' INT TERM

mkdir "$tmp_dir/repo"
cd "$tmp_dir/repo"
git init --quiet
git config user.email "ci-changes@example.invalid"
git config user.name "ci_changes self-test"
git config commit.gpgsign false

commit() {
    git add -A
    git commit --quiet --allow-empty -m "$1"
    git rev-parse HEAD
}

mkdir -p docs src
printf 'int main() {}\n' >src/main.cpp
printf '# Results\n' >docs/results.md
printf '# Read by the build\n' >docs/read_by_build.md
printf 'configure_file(docs/read_by_build.md x)\n' >CMakeLists.txt
printf '# ARISE\n' >README.md
base=$(commit "base")

failures=0
# expect <name> <code: true|false> <before> <head> <tested: yes|no>
expect() {
    if ! out=$(sh "$script" "$3" "$4" "$5" 2>"$tmp_dir/reason"); then
        echo "FAIL $1: the script failed: $(cat "$tmp_dir/reason")"
        failures=$((failures + 1))
        return
    fi
    if [ "$out" = "code=$2" ]; then
        echo "ok   $1: code=$2 ($(cat "$tmp_dir/reason"))"
    else
        echo "FAIL $1: expected code=$2, got '$out'"
        failures=$((failures + 1))
    fi
}

printf '# Results\n\nA new measurement.\n' >docs/results.md
docs=$(commit "docs only")
expect "docs-only push after a tested push skips" false "$base" "$docs" yes
expect "docs-only push after an untested push runs" true "$base" "$docs" no
expect "a first push (no earlier push) runs" true "" "$docs" yes
expect "an all-zero earlier push runs" true 0000000000000000000000000000000000000000 "$docs" yes
expect "an unknown earlier push runs" true 1111111111111111111111111111111111111111 "$docs" yes

empty=$(commit "empty")
expect "a push changing no file skips" false "$docs" "$empty" yes

printf 'int main() { return 0; }\n' >src/main.cpp
code=$(commit "code")
expect "a code change runs" true "$empty" "$code" yes

printf '# Changed\n' >docs/read_by_build.md
read=$(commit "docs the build reads")
expect "Markdown under docs/ that a build file names runs" true "$code" "$read" yes

printf '# ARISE, again\n' >README.md
readme=$(commit "readme")
expect "Markdown outside docs/ runs" true "$read" "$readme" yes

printf 'png' >docs/figure.png
figure=$(commit "figure")
expect "a non-Markdown file under docs/ runs" true "$readme" "$figure" yes

git rm --quiet docs/results.md
deleted=$(commit "delete docs")
expect "deleting Markdown under docs/ skips" false "$figure" "$deleted" yes

printf '# Notes\n' >docs/notes.md
notes=$(commit "notes")
git mv docs/notes.md src/notes.md
moved=$(commit "move docs out of docs/")
expect "moving Markdown out of docs/ runs (both names count)" true "$notes" "$moved" yes

git checkout --quiet -b rewritten "$base"
printf '# Rewritten\n' >docs/results.md
rewritten=$(commit "rewritten history")
expect "an earlier push that is not an ancestor runs" true "$moved" "$rewritten" yes

if sh "$script" "$base" "$docs" maybe >/dev/null 2>&1; then
    echo "FAIL a bad 'tested' argument should be an error"
    failures=$((failures + 1))
else
    echo "ok   a bad 'tested' argument is an error"
fi

if [ "$failures" -ne 0 ]; then
    echo "verify_ci_changes: $failures check(s) failed" >&2
    exit 1
fi
echo "verify_ci_changes: all checks passed"
