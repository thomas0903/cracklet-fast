#!/bin/bash
# Usage: tools/series/check_series.sh [tag]
#
# Checks the branches prepared for upstream cRacklet (docs/upstream-series.md):
#   1. each branch contains the one before, the first one upstream's 64520a3;
#   2. the last branch holds the library of the tag (default code-slimmed):
#      `git diff <last branch> <tag>` over src, cmake, CMakeLists.txt, python,
#      examples and get_release_info.sh is empty, apart from the fork-only
#      blocks listed below, which the branches leave out on purpose.
#
# A branch is looked up as upstream/NN-topic, then as <remote>/upstream/NN-topic
# with remote $REMOTE (default origin): run `git fetch` first in a clone.
# Builds, tests and comparisons of results are not run here.
#
# Each check prints one line. The last line is the verdict, and the exit
# status says the same:
#   SERIES OK: ...   exit 0
#   SERIES FAILED    exit 1, after the lines of the failed checks
#   ERROR: ...       exit 2, a branch or the tag is missing
set -uo pipefail

tag=${1:-code-slimmed}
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
)
library=(src cmake CMakeLists.txt python examples get_release_info.sh)

# The fork-only blocks: file, then an awk program that prints the file
# without the block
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
resolve() {
  if git rev-parse --verify -q "refs/heads/$1" > /dev/null; then echo "refs/heads/$1"
  elif git rev-parse --verify -q "refs/remotes/$remote/$1" > /dev/null; then echo "refs/remotes/$remote/$1"
  else return 1
  fi
}

git rev-parse --verify -q "$tag^{commit}" > /dev/null || error "no commit $tag"
git rev-parse --verify -q "$base^{commit}" > /dev/null || error "no commit $base (upstream)"

failed=0
prev=$base
prev_name=$base
for name in "${branches[@]}"; do
  ref=$(resolve "upstream/$name") || error "no branch upstream/$name (local or $remote)"
  if git merge-base --is-ancestor "$prev" "$ref"; then
    echo "ok      upstream/$name contains $prev_name"
  else
    echo "FAILED  upstream/$name does not contain $prev_name"
    failed=1
  fi
  prev=$ref
  prev_name=upstream/$name
done
top=$prev

# Every library path but the files with fork-only blocks: no difference
excludes=()
for file in "${fork_only_files[@]}"; do excludes+=(":(exclude)$file"); done
if git diff --quiet "$top" "$tag" -- "${library[@]}" "${excludes[@]}"; then
  echo "ok      $prev_name holds the library of $tag (${library[*]})"
else
  echo "FAILED  $prev_name differs from $tag in:"
  git diff --stat "$top" "$tag" -- "${library[@]}" "${excludes[@]}" | sed 's/^/          /'
  failed=1
fi

# The files with fork-only blocks: the tag's version without them
for file in "${fork_only_files[@]}"; do
  if diff <(git show "$tag:$file" | fork_only_filter "$file") <(git show "$top:$file") > /dev/null; then
    echo "ok      $file is that of $tag without its fork-only block"
  else
    echo "FAILED  $file differs from that of $tag beyond its fork-only block:"
    diff <(git show "$tag:$file" | fork_only_filter "$file") <(git show "$top:$file") | sed 's/^/          /'
    failed=1
  fi
done

if [ $failed -eq 0 ]; then
  echo "SERIES OK: ${#branches[@]} branches stacked on $base, the last one holds the library of $tag"
  exit 0
fi
echo "SERIES FAILED"
exit 1
