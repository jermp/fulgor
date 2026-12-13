#!/usr/bin/env bash
# Run after git submodule update --init --recursive; requires C++17, pthreads and zlib.
# Usage: bash tests/run_fastq_query_reader.sh [release|debug|sanitize]
# CPPFLAGS/CXXFLAGS/LDFLAGS permit dependency paths or additional compiler flags.
set -euo pipefail
repo=$(cd "$(dirname "$0")/.." && pwd)
build=$(mktemp -d "${TMPDIR:-/tmp}/fulgor-reader-test.XXXXXX")
trap 'rm -rf -- "$build"' EXIT
mode=${1:-release}
case "$mode" in
    release) flags=(-O2 -DNDEBUG) ;;
    debug) flags=(-O1 -g) ;;
    sanitize) flags=(-O1 -g -fsanitize=address,undefined -fno-omit-frame-pointer) ;;
    *) echo 'Expected release, debug, or sanitize' >&2; exit 2 ;;
esac
read -r -a cppflags <<< "${CPPFLAGS:-}"
read -r -a cxxflags <<< "${CXXFLAGS:-}"
read -r -a ldflags <<< "${LDFLAGS:-}"
includes=(
    .
    external/sshash
    external/sshash/external/pthash/include
    external/sshash/external/pthash/external/bits/include
    external/sshash/external/pthash/external/fastmod
    external/sshash/external/pthash/external/xxHash
    external/sshash/external/pthash/external/mm_file/include
    external/sshash/external/pthash/external/bits/external/essentials/include
    external/FQFeeder/include
    external/sketch/include
    external/sketch/include/blaze
)
libs=(-lz -ldl)
if [[ $(uname -s) != Darwin ]]; then libs+=(-lrt); fi
args=()
for include in "${includes[@]}"; do args+=(-I"$repo/$include"); done
"${CXX:-c++}" -std=c++17 -pthread "${flags[@]}" "${cppflags[@]}" "${cxxflags[@]}" \
    "${args[@]}" "$repo/tests/fastq_query_reader.cpp" "${ldflags[@]}" \
    "${libs[@]}" -o "$build/reader-test"
"$build/reader-test" "$build/queries.fa"
