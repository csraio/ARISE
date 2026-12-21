#!/bin/sh
# Decides whether a pull-request CI run must build and test (prints "code=true") or may
# skip both (prints "code=false"), for $GITHUB_OUTPUT; the reason goes to stderr.
#   usage: ci_changes.sh <before> <head> <tested>
#     before: the PR head of the previous push (empty for a first push)
#     head:   the PR head of this push
#     tested: "yes" if CI succeeded on <before>, else "no"
# It skips only when the code was already tested: <tested> is yes, <before> is an ancestor
# of <head>, and every path changed between them (added, changed, deleted, or renamed, both
# names) is a Markdown file under docs/ that no build file names at <head>, the rule of the
# pre-commit gate (.githooks/pre-commit). Self-test: scripts/verify_ci_changes.sh.
set -eu

if [ "$#" -ne 3 ]; then
    echo "usage: ci_changes.sh <before> <head> <tested: yes|no>" >&2
    exit 2
fi
before=$1
head=$2
tested=$3
case "$tested" in
    yes | no) ;;
    *)
        echo "ci_changes: <tested> must be yes or no, got '$tested'" >&2
        exit 2
        ;;
esac

run() {
    echo "build and test: $1" >&2
    echo "code=true"
    exit 0
}

if [ -z "$before" ] || [ "$before" = 0000000000000000000000000000000000000000 ]; then
    run "no earlier push to compare with"
fi
if ! git cat-file -e "$before^{commit}" 2>/dev/null; then
    run "the earlier push $before is not in this history"
fi
if ! git merge-base --is-ancestor "$before" "$head"; then
    run "the earlier push is not an ancestor of this one (history rewritten)"
fi
if [ "$tested" != yes ]; then
    run "CI did not succeed on the earlier push"
fi

changed=$(git diff --name-only --no-renames "$before" "$head")
while IFS= read -r path; do
    [ -n "$path" ] || continue
    case "$path" in
        docs/*.md) ;;
        *) run "$path changed" ;;
    esac
    # git grep: 0 = named by a build file, 1 = not named, anything else = an error.
    if git grep -q -F -e "$path" "$head" -- '*CMakeLists.txt' '*.cmake' '*.in' \
        'CMakePresets.json'; then
        run "$path is read by the build"
    else
        status=$?
        if [ "$status" -ne 1 ]; then
            echo "ci_changes: git grep failed with status $status" >&2
            exit "$status"
        fi
    fi
done <<EOF
$changed
EOF
echo "skip: only documentation the build does not read changed since a tested push" >&2
echo "code=false"
