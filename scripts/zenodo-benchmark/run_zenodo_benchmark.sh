#!/usr/bin/env bash
# Reproduce the Fulgor reference benchmarks on the pangenome collections of
# the Zenodo record https://zenodo.org/records/25414978.
#
#   ./run_zenodo_benchmark.sh ZENODO_DIR WORK_DIR [THREADS]
#
# ZENODO_DIR : directory with the downloaded record files
#              (*.tar.zst, *.sha256, SRR801268_1.1M.fastq.gz,
#               SRR1928200_1.1M.fastq.gz).
# WORK_DIR   : working directory. Layout:
#                WORK_DIR/<COLLECTION>/  extracted genomes + filenames.txt
#                WORK_DIR/indexes/       <COLLECTION>.{fur,mfur,mdfur}
#                WORK_DIR/logs/          all logs and results
#              Needs ~200 GiB free for all six collections.
# THREADS    : number of threads (default 16).
#
# For every collection (SE-5K/10K/50K, EC-5K/10K/50K) the script:
#   1. verifies the archive checksum and extracts it (extract_pangenome.sh);
#   2. builds the three indexes:
#        h-Fulgor:   fulgor build -k 31 -m 20                  -> .fur
#        m-Fulgor:   fulgor build -k 31 -m 20 --meta           -> .mfur
#        md-Fulgor:  fulgor color -i X.fur --meta --diff       -> .mdfur
#                    (derived from the .mfur built just before)
#   3. prints index statistics (fulgor stats) for each index;
#   4. runs pseudoalignment (full-intersection, and threshold-union with
#      tau = 0.8) with binary output format written to /dev/null, TWICE:
#      reported timings are those of the SECOND run (warm disk cache).
#      SE collections are queried with SRR801268_1.1M.fastq.gz,
#      EC collections with SRR1928200_1.1M.fastq.gz.
#
# The script lives in scripts/zenodo-benchmark/ of the Fulgor repository and
# compiles the very checkout it is part of (in its build/ directory), so no
# cloning is needed: check out the branch you want to benchmark first
# (reference results use fixes/pre-v5). The branch and exact commit are
# printed and logged. To use an existing binary instead, set
# FULGOR_BIN=/path/to/fulgor.
#
# Every command's output is saved under WORK_DIR/logs/. The script is
# idempotent: extracted collections and already-built indexes are reused.

set -euo pipefail

if [[ $# -lt 2 || $# -gt 3 ]]; then
  sed -n '2,/^$/{/^#/s/^# \{0,1\}//p}' "$0"
  exit 2
fi

zenodo_dir=$(readlink -f "$1")
work_dir=$2
threads=${3:-16}
here=$(cd "$(dirname "$0")" && pwd)

K=31
M=20
RAM_GIB=${RAM_GIB:-16}
# shellcheck disable=SC2206
COLLECTIONS=(${COLLECTIONS:-SE-5K SE-10K SE-50K EC-5K EC-10K EC-50K})

if [[ -x /usr/bin/time ]]; then TIME_CMD=(/usr/bin/time -v); else TIME_CMD=(); fi

mkdir -p "$work_dir"
work_dir=$(readlink -f "$work_dir")
logs=$work_dir/logs
indexes=$work_dir/indexes
mkdir -p "$logs" "$indexes"
ulimit -n 4096 2>/dev/null || ulimit -n 2048 2>/dev/null || true

reads_for() {  # SE -> SRR801268, EC -> SRR1928200
  case $1 in
    SE-*) echo "$zenodo_dir/SRR801268_1.1M.fastq.gz" ;;
    EC-*) echo "$zenodo_dir/SRR1928200_1.1M.fastq.gz" ;;
  esac
}

# ---------------------------------------------------------------- Fulgor ---
if [[ -z ${FULGOR_BIN:-} ]]; then
  repo=$(readlink -f "$here/../..")  # the Fulgor checkout this script is part of
  [[ -f $repo/CMakeLists.txt ]] || {
    echo "cannot find the Fulgor repository at $repo" >&2; exit 1; }
  branch=$(git -C "$repo" rev-parse --abbrev-ref HEAD)
  commit=$(git -C "$repo" rev-parse HEAD)
  echo "== Fulgor: branch $branch, commit $commit" | tee "$logs/fulgor_commit.txt"
  if [[ $branch != fixes/pre-v5 ]]; then
    echo "WARNING: reference results use branch fixes/pre-v5 (current: $branch)" >&2
  fi
  echo "== compiling Fulgor (log: $logs/fulgor_compile.log)"
  (
    git -C "$repo" submodule update --init --recursive
    mkdir -p "$repo/build"
    cd "$repo/build"
    [[ -f CMakeCache.txt ]] || cmake ..
    make -j "$threads"
  ) > "$logs/fulgor_compile.log" 2>&1
  FULGOR_BIN=$repo/build/fulgor
else
  echo "== Fulgor: using provided binary $FULGOR_BIN" | tee "$logs/fulgor_commit.txt"
fi
"$FULGOR_BIN" help >/dev/null 2>&1 || { echo "fulgor binary does not run" >&2; exit 1; }

# ------------------------------------------------------ verify + extract ---
for c in "${COLLECTIONS[@]}"; do
  # filenames.txt is written by extract_pangenome.py only after the whole
  # archive is extracted and all per-genome checksums verified, so it marks
  # a complete extraction: skip the archive hash and the extraction then.
  if [[ -f $work_dir/$c/filenames.txt ]]; then
    echo "== $c: already extracted, skipping"
    continue
  fi
  # compare hash values directly: the .sha256 may store the archive under
  # the path it had when produced, so `sha256sum -c` is not reliable here
  want=$(cut -d' ' -f1 "$zenodo_dir/$c.tar.zst.sha256")
  have=$(sha256sum "$zenodo_dir/$c.tar.zst" | cut -d' ' -f1)
  [[ $want == "$have" ]] || { echo "CHECKSUM MISMATCH for $c.tar.zst" >&2; exit 1; }
  echo "== $c: archive checksum OK"
  "$here/extract_pangenome.sh" "$zenodo_dir/$c.tar.zst" "$work_dir/$c" \
    2>&1 | tee "$logs/extract_$c.log"
done

# ------------------------------------------------------------- build -------
for c in "${COLLECTIONS[@]}"; do
  base=$indexes/$c
  tmp=$work_dir/$c/tmp_dir
  mkdir -p "$tmp"

  if [[ ! -f $base.fur ]]; then
    "$FULGOR_BIN" build -l "$work_dir/$c/filenames.txt" -o "$base" \
      -k $K -m $M -d "$tmp" -g "$RAM_GIB" -t "$threads" --verbose \
      2>&1 | tee "$logs/build_h_$c.log"
  fi
  if [[ ! -f $base.mfur ]]; then
    "$FULGOR_BIN" build -l "$work_dir/$c/filenames.txt" -o "$base" \
      -k $K -m $M -d "$tmp" -g "$RAM_GIB" -t "$threads" --meta --verbose \
      2>&1 | tee "$logs/build_m_$c.log"
  fi
  if [[ ! -f $base.mdfur ]]; then
    "$FULGOR_BIN" color -i "$base.fur" -d "$tmp" -t "$threads" --verbose --meta --diff \
      2>&1 | tee "$logs/build_md_$c.log"
  fi
  rm -rf "$tmp"

  for ext in fur mfur mdfur; do
    "$FULGOR_BIN" stats -i "$base.$ext" 2>&1 | tee "$logs/stats_${ext}_$c.log"
  done
done

# ------------------------------------------------------------- queries -----
for c in "${COLLECTIONS[@]}"; do
  base=$indexes/$c
  reads=$(reads_for "$c")
  for ext in fur mfur mdfur; do
    # full-intersection, then threshold-union (tau = 0.8); each run twice:
    # the SECOND run (warm cache) gives the reported timing.
    for mode in fi tu; do
      extra=()
      [[ $mode == tu ]] && extra=(-r 0.8)
      for run in 1 2; do
        log=$logs/query_${mode}_${ext}_${c}_run$run.log
        ${TIME_CMD[@]+"${TIME_CMD[@]}"} "$FULGOR_BIN" pseudoalign -i "$base.$ext" -q "$reads" \
          -o /dev/null --format binary -t "$threads" ${extra[@]+"${extra[@]}"} --verbose \
          > "$log" 2>&1
        echo "== $c $ext $mode run$run: $(grep -m1 -i 'elapsed' "$log" || true)"
      done
    done
  done
done

echo
echo "All done. Logs in $logs."
echo "Report query timings from the *_run2.log files (warm cache)."
