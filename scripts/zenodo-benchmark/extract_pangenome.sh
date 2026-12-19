#!/usr/bin/env bash
# Extract a pangenome archive and recreate the input Fulgor expects:
# each genome individually gzipped, plus a filenames.txt listing them
# (absolute paths) in the pangenome's canonical order.
#
#   ./extract_pangenome.sh SE-10K.tar.zst /path/to/outdir
#
# Each genome is streamed from the archive directly into its own .gz
# file: the plain FASTA is never staged on disk, so peak disk usage is
# the final (gzipped) collection size. All checksums are verified.
#
# Then build with, e.g.:
#   fulgor build -l /path/to/outdir/filenames.txt -o SE-10K -k 31 -m 19 ...
#
# Requires: zstd >= 1.4 (about 2 GiB of RAM to decompress, --long=31)
# and python3. pigz or gzip is used if available (faster); otherwise
# Python's own gzip is the fallback.

set -euo pipefail

if [[ $# -ne 2 ]]; then
  grep '^#' "$0" | sed 's/^# \{0,1\}//' | head -16
  exit 2
fi

archive=$1
outdir=$2
here=$(cd "$(dirname "$0")" && pwd)

command -v zstd >/dev/null || { echo "zstd not found" >&2; exit 1; }
command -v python3 >/dev/null || { echo "python3 not found" >&2; exit 1; }

zstd -dc --long=31 -- "$archive" | python3 "$here/extract_pangenome.py" "$outdir"
