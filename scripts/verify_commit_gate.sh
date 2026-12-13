#!/bin/sh
# Self-test of the pre-commit gate. Runs entirely inside a throwaway git worktree of
# HEAD, so the caller's working tree is never modified. Every check goes through a
# real `git commit`, so the hook runs with the environment git gives it
# (GIT_INDEX_FILE etc.), starting from a cold build that must fetch dependencies.
#   Check A: a clean commit is accepted.
#   Check B: a staged, deliberately failing canary test is rejected.
#   Check C: an untracked file cannot rescue a commit (the gate tests the index).
#   Check D: an unstaged breaking edit cannot fail a clean commit (same reason).
#   Check E: `git commit -a` is gated on what -a stages.
#   Check F: a commit of Markdown under docs/ only skips the build.
#   Check G: a failing test staged beside docs is still rejected.
#   Check H: a docs file the build reads (named in a CMakeLists.txt) runs the build.
# ARISE_GATE_HOOKS_DIR overrides the hooks directory under test (default: the
# worktree's own .githooks), so a new hook can be tested before it is committed.
set -eu

repo_root=$(git rev-parse --show-toplevel)
tmp_dir=$(mktemp -d "${TMPDIR:-/tmp}/arise-gate.XXXXXX")
worktree="$tmp_dir/worktree"
log="$tmp_dir/hook.log"

cleanup() {
    if [ -d "$worktree" ]; then
        git -C "$repo_root" worktree remove --force "$worktree"
    fi
    rm -rf "$tmp_dir"
    git -C "$repo_root" worktree prune
}
trap cleanup EXIT
trap 'exit 130' INT TERM

git -C "$repo_root" worktree add --detach --quiet "$worktree" HEAD
cd "$worktree"
base=$(git rev-parse HEAD)
hooks_dir=${ARISE_GATE_HOOKS_DIR:-$worktree/.githooks}
echo "verify_commit_gate: testing hooks in $hooks_dir"

failures=0
fail() {
    echo "  FAIL: $1"
    if [ "${2:-}" = "show-log" ]; then
        sed 's/^/    /' "$log"
    fi
    failures=$((failures + 1))
}

# Commits in the throwaway worktree through the hooks under test. The hook runs the
# gate-selftest test preset (every test but the heavy full-database ones, which take most
# of the time and do not bear on what the gate accepts; user decision
# 2026-11-21). Real commits run every test.
gate_commit() {
    ARISE_GATE_TEST_PRESET=gate-selftest \
        git -c core.hooksPath="$hooks_dir" -c user.name=gate -c user.email=gate@invalid \
        commit --quiet --message "gate check" "$@" >"$log" 2>&1
}

# Restores the worktree, its index and its HEAD to the starting commit.
reset_worktree() {
    git reset --quiet --hard "$base"
    git clean --quiet -d --force
}

# Formatted the way clang-format wants it, so checks fail on the test, not on style.
append_canary_test() {
    printf '\n%s\n%s\n%s\n' 'TEST(GateCanary, DeliberateFailure) {' \
        '    FAIL() << "canary: the commit gate must reject this";' '}' >>tests/core/result_test.cpp
}

echo "Check A: a clean commit is accepted ..."
if gate_commit --allow-empty; then
    echo "  PASS"
else
    fail "hook rejected a clean commit. Hook output:" show-log
fi
reset_worktree

echo "Check B: a staged failing test is rejected ..."
append_canary_test
git add tests/core/result_test.cpp
if gate_commit; then
    fail "hook accepted a staged failing test."
elif grep -q "GateCanary.DeliberateFailure" "$log"; then
    echo "  PASS"
else
    fail "hook failed, but not because of the canary test. Hook output:" show-log
fi
reset_worktree

echo "Check C: an untracked file cannot rescue a commit ..."
# Stage a build reference to a source file that exists only in the working tree.
printf '%s\n' '#include <gtest/gtest.h>' 'TEST(GateCanary, Untracked) { SUCCEED(); }' \
    >tests/core/gate_untracked_test.cpp
sed 's/    result_test.cpp/    result_test.cpp\
    gate_untracked_test.cpp/' tests/core/CMakeLists.txt >"$tmp_dir/CMakeLists.txt"
cp "$tmp_dir/CMakeLists.txt" tests/core/CMakeLists.txt
git add tests/core/CMakeLists.txt
if gate_commit; then
    fail "hook accepted a commit that only builds thanks to an untracked file."
elif grep -q "gate_untracked_test.cpp" "$log"; then
    echo "  PASS"
else
    fail "hook failed, but not because of the missing file. Hook output:" show-log
fi
reset_worktree

echo "Check D: an unstaged breaking edit cannot fail a clean commit ..."
append_canary_test
if gate_commit --allow-empty; then
    echo "  PASS"
else
    fail "hook rejected a clean index because of an unstaged edit. Hook output:" show-log
fi
reset_worktree

echo "Check E: git commit -a is gated on what -a stages ..."
append_canary_test
if gate_commit --all; then
    fail "hook accepted 'git commit -a' with a failing test."
elif grep -q "GateCanary.DeliberateFailure" "$log"; then
    echo "  PASS"
else
    fail "hook failed, but not because of the canary test. Hook output:" show-log
fi
reset_worktree

skip_message="skipping the build and tests"

echo "Check F: a docs-only commit skips the build ..."
mkdir -p docs/gate_check
printf '%s\n' '# Gate check' >docs/gate_check/note.md
git add docs/gate_check/note.md
if ! gate_commit; then
    fail "hook rejected a docs-only commit. Hook output:" show-log
elif grep -q "$skip_message" "$log" && ! grep -q "configuring" "$log"; then
    echo "  PASS"
else
    fail "hook built a docs-only commit. Hook output:" show-log
fi
reset_worktree

echo "Check G: a failing test staged beside docs is rejected ..."
printf '%s\n' '# Gate check' >docs/gate_check_note.md
append_canary_test
git add docs/gate_check_note.md tests/core/result_test.cpp
if gate_commit; then
    fail "hook accepted a failing test staged beside docs."
elif grep -q "GateCanary.DeliberateFailure" "$log"; then
    echo "  PASS"
else
    fail "hook failed, but not because of the canary test. Hook output:" show-log
fi
reset_worktree

echo "Check H: a docs file the build reads runs the build ..."
read_doc=docs/chem_group_definitions.md
if ! grep -q "$read_doc" tests/CMakeLists.txt; then
    fail "$read_doc is no longer named in tests/CMakeLists.txt; pick another docs file the build reads."
else
    printf '\n' >>"$read_doc"
    git add "$read_doc"
    # Accepted or rejected, what this check needs is that the build ran.
    if gate_commit; then
        outcome=accepted
    else
        outcome=rejected
    fi
    echo "  (the commit was $outcome)"
    if grep -q "configuring" "$log" && ! grep -q "$skip_message" "$log"; then
        echo "  PASS"
    else
        fail "hook skipped the build for a docs file the build reads. Hook output:" show-log
    fi
fi
reset_worktree

if [ "$failures" -ne 0 ]; then
    echo "verify_commit_gate: $failures check(s) failed."
    exit 1
fi
echo "verify_commit_gate: all checks passed."
