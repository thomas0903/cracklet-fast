#!/bin/bash
# Usage: tools/series/check_series.sh [ref]
#
# Checks the branches prepared for upstream cRacklet (docs/upstream-series.md):
#   1. each branch contains the one before, the first one upstream's 64520a3;
#   2. no branch touches the fork's tooling (benchmarks/, tests/compat/,
#      tools/, .github/, docs/);
#   3. the last branch holds the library of ref (default main): `git diff`
#      over src, cmake, CMakeLists.txt, python, examples and
#      get_release_info.sh is empty, apart from the two fork-only blocks
#      listed below, which the branches leave out on purpose.
#
# The branches and ref are read from the remote $REMOTE (default origin),
# after a `git fetch`: refs/remotes/<remote>/upstream/NN-topic and
# <remote>/<ref>. A branch or ref missing there is read locally, and the
# line of the check says so. Builds, tests and comparisons of results are
# not run here.
#
# Each check prints one line. The last line is the verdict, and the exit
# status says the same:
#   SERIES OK: ...   exit 0
#   SERIES FAILED    exit 1, after the lines of the failed checks
#   ERROR: ...       exit 2, a branch or the ref is missing
set -uo pipefail

ref_arg=${1:-main}
remote=${REMOTE:-origin}
base=64520a3
branches=(
  01-build-and-test-driver
  02-bug-fixes
  03-fft-and-model-lifetime
  04-step-without-temporaries
  05-kernel-table
  06-convolution-engine
  07-avx2-and-huge-pages
  08-zero-inputs
  09-blocked-ffts
  10-threads
  11-rate-and-state-threads
  12-one-engine
  13-buffered-dumpers
  14-single-precision
  15-balanced-mode-split
)
library=(src cmake CMakeLists.txt python examples get_release_info.sh)
tooling=(benchmarks tests/compat tools .github docs)

# The files with a fork-only block, and an awk program that prints a file
# without its block
fork_only_files=(CMakeLists.txt cmake/cRackletExtraCompilationProfiles.cmake)
fork_only_filter() {
  case $1 in
    CMakeLists.txt)
      # option CRACKLET_BENCHMARKS and add_subdirectory(benchmarks)
      awk '/^option\(CRACKLET_BENCHMARKS/ { skip = 1 }
           skip && /^endif\(\)/ { skip = 0; drop_blank = 1; next }
           drop_blank && /^$/ { drop_blank = 0; next }
           { drop_blank = 0 } !skip' ;;
    cmake/cRackletExtraCompilationProfiles.cmake)
      # the CRACKLET_CXX_FLAGS_<CONFIG> cache entries read by benchmarks/run.py
      awk '/^# Fork-only: the flags of cRacklet/ { skip = 1 }
           skip && /^endforeach\(\)/ { skip = 0; drop_blank = 1; next }
           drop_blank && /^$/ { drop_blank = 0; next }
           { drop_blank = 0 } !skip' ;;
  esac
}

error() { echo "ERROR: $*"; exit 2; }
# The remote's ref if it exists, else the local one (said in the output)
resolve() {
  if git rev-parse --verify -q "refs/remotes/$remote/$1^{commit}" > /dev/null; then
    echo "refs/remotes/$remote/$1"
  elif git rev-parse --verify -q "$1^{commit}" > /dev/null; then
    echo "$1 (local)"
  else
    return 1
  fi
}

git fetch -q "$remote" 2> /dev/null || echo "note: git fetch $remote failed, using the refs already fetched"
git rev-parse --verify -q "$base^{commit}" > /dev/null || error "no commit $base (upstream)"
ref_line=$(resolve "$ref_arg") || error "no ref $ref_arg ($remote or local)"
ref=${ref_line% (local)}

failed=0
prev=$base
prev_name=$base
for name in "${branches[@]}"; do
  line=$(resolve "upstream/$name") || error "no branch upstream/$name ($remote or local)"
  branch=${line% (local)}
  if git merge-base --is-ancestor "$prev" "$branch"; then
    echo "ok      $line contains $prev_name"
  else
    echo "FAILED  $line does not contain $prev_name"
    failed=1
  fi
  touched=$(git diff --name-only "$prev" "$branch" -- "${tooling[@]}")
  if [ -n "$touched" ]; then
    echo "FAILED  $line touches the fork's tooling:"
    echo "$touched" | sed 's/^/          /'
    failed=1
  fi
  prev=$branch
  prev_name=$line
done
top=$prev

# Every library path but the files with fork-only blocks: no difference
excludes=()
for file in "${fork_only_files[@]}"; do excludes+=(":(exclude)$file"); done
if git diff --quiet "$top" "$ref" -- "${library[@]}" "${excludes[@]}"; then
  echo "ok      $prev_name holds the library of $ref_line (${library[*]})"
else
  echo "FAILED  $prev_name differs from $ref_line in:"
  git diff --stat "$top" "$ref" -- "${library[@]}" "${excludes[@]}" | sed 's/^/          /'
  failed=1
fi

# The files with fork-only blocks: the ref's version without them
for file in "${fork_only_files[@]}"; do
  if diff <(git show "$ref:$file" | fork_only_filter "$file") <(git show "$top:$file") > /dev/null; then
    echo "ok      $file is that of $ref_line without its fork-only block"
  else
    echo "FAILED  $file differs from that of $ref_line beyond its fork-only block:"
    diff <(git show "$ref:$file" | fork_only_filter "$file") <(git show "$top:$file") | sed 's/^/          /'
    failed=1
  fi
done

if [ $failed -eq 0 ]; then
  echo "SERIES OK: ${#branches[@]} branches stacked on $base, the last one holds the library of $ref_line"
  exit 0
fi
echo "SERIES FAILED"
exit 1
