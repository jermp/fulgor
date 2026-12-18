#!/usr/bin/env bash
# Extract a pangenome archive and recreate the input Fulgor expects:
# each genome individually gzipped, plus a filenames.txt listing them
# (absolute paths) in the pangenome's canonical order.
#
#   ./extract_pangenome.sh SE-10K.tar.zst /path/to/outdir
#
# Then build with, e.g.:
#   fulgor build -l /path/to/outdir/filenames.txt -o SE-10K -k 31 -m 19 ...
#
# Requires: zstd >= 1.4 (about 2 GiB of RAM to decompress, --long=31),
# tar, gzip (pigz is used instead if available).

set -euo pipefail

if [[ $# -ne 2 ]]; then
  grep '^#' "$0" | sed 's/^# \{0,1\}//' | head -12
  exit 2
fi

archive=$(readlink -f "$1")
outdir=$2
mkdir -p "$outdir"
outdir=$(readlink -f "$outdir")

command -v zstd >/dev/null || { echo "zstd not found" >&2; exit 1; }

echo "extracting $archive ..."
zstd -dc --long=31 -- "$archive" | tar -x -C "$outdir"

[[ -f "$outdir/MANIFEST.txt" && -f "$outdir/SHA256SUMS.txt" ]] || {
  echo "MANIFEST.txt / SHA256SUMS.txt missing: not a pangenome archive?" >&2
  exit 1
}

echo "verifying checksums ..."
(cd "$outdir" && sha256sum --quiet -c SHA256SUMS.txt)

echo "gzipping genomes individually ..."
gz=gzip
command -v pigz >/dev/null && gz=pigz
tr '\n' '\0' < "$outdir/MANIFEST.txt" \
  | (cd "$outdir" && xargs -0 -n 64 -P "$(nproc)" "$gz" -f)

awk -v d="$outdir" '{print d "/" $0 ".gz"}' "$outdir/MANIFEST.txt" \
  > "$outdir/filenames.txt"

n=$(wc -l < "$outdir/filenames.txt")
echo "done: $n genomes; Fulgor file list: $outdir/filenames.txt"
