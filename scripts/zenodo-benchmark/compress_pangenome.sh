#!/usr/bin/env bash
# Build one compressed archive for a whole pangenome collection.
#
#   ./compress_pangenome.sh filelist.txt SE-10K.tar.zst [zstd-level]
#
# filelist.txt : one FASTA path per line (.gz or plain), in the canonical
#                genome order of the pangenome (this order is preserved and
#                defines the Fulgor color ids).
# zstd-level   : optional, default 19. Use 22 for a few extra percent at a
#                significant CPU cost (both are fine to decompress).
#
# The archive is a tar of PLAIN fastas compressed in one zstd pass with a
# 2 GiB long-range window (--long=31), so redundancy across genomes is
# captured. Decompression therefore also needs --long=31 (the companion
# extract_pangenome.sh passes it for you).
#
# Tip: the compression ratio improves if filelist.txt is ordered by genome
# similarity, since matches must fall within the 2 GiB window (~400
# bacterial genomes). Any reasonable similarity order works.

set -euo pipefail

if [[ $# -lt 2 || $# -gt 3 ]]; then
  grep '^#' "$0" | sed 's/^# \{0,1\}//' | head -20
  exit 2
fi

filelist=$1
out=$2
level=${3:-19}
here=$(cd "$(dirname "$0")" && pwd)

command -v zstd >/dev/null || { echo "zstd not found" >&2; exit 1; }
[[ $level =~ ^[0-9]+$ ]] || { echo "zstd level must be a number" >&2; exit 2; }

extra=()
(( level > 19 )) && extra+=(--ultra)

mkdir -p "$(dirname "$out")"

python3 "$here/make_pangenome_tar.py" "$filelist" \
  | zstd "-$level" ${extra[@]+"${extra[@]}"} --long=31 -T0 -f -o "$out"

(cd "$(dirname "$out")" && sha256sum "$(basename "$out")" > "$(basename "$out").sha256")
echo "wrote $out ($(du -h "$out" | cut -f1)) and $out.sha256"
