# Experimental threshold result cache

The cache is **off by default**. To try it on a meta-differential index:

```sh
./build/fulgor pseudoalign -i index.mdfur -q reads.fa -o results.tsv -r .8 -t 2 \
  --experimental-result-cache on
```

`-t 2` means one query worker plus the parser. `off` disables the cache;
`keys` computes keys and counters without lookup or storage, for measuring key
preparation overhead. Enabled modes require a `.mdfur` index and `-r`.
Each enabled worker prints a `CACHE_STATS` line to stderr after its work finishes.
No environment variable enables the cache. Index and output formats are unchanged.

## Scope and exactness

After weighted lookup and iterator construction, a worker caches the merge result
for a sorted signature of `(color-set ID, uint32 weight)` pairs and the actual
truncated uint64 threshold used by the existing merge. Hash matches also require
full key equality. Results preserve internal reference-ID order; query ordinals
and serialization are processed normally. Assertion builds still check cache hits
against the existing union checker.

Each worker owns a cache for one immutable index lifetime. A different owner pointer
clears entries. Library callers must destroy the context before mutating or
reconstructing the index, including reconstructing it at the same address. Contexts
must not be shared between threads. The original three-argument query API remains
uncached. Low-level storage helpers are internal and require bounded keys/values
and lookup-before-store.

The cache has 4,096 entries in two-way buckets with LRU replacement within each
bucket. Keys with more than 16 distinct color sets, outputs with more than 64 IDs,
and empty weighted inputs use the normal merge. Empty results and nonempty inputs
with effective integer threshold zero can be cached.

## Memory and portability

The CLI permits at most **64 MiB of cache-owned storage** across its query workers:
page-rounded anonymous mappings, fixed keys/values/replacement metadata, worker
contexts/counters/scratch, and the reporting mutex. It is **not a process RSS cap**.
Index storage, input/output vectors, thread stacks, runtime I/O, and kernel mapping
bookkeeping are outside that budget. The budget is for this CLI run, not a global
reservation service for independently created library contexts.

On Linux x86-64 with 4 KiB pages, a mapping is 1,708,032 bytes and a context is
272 bytes. Up to 39 workers fit (66,623,896 bytes including the mutex); 40 or more
query workers disable caching before mapping. Actual limits are computed from
`sizeof` and the system page size. Mapping failure also falls back to the uncached
path and is reported. `keys` allocates no entry mapping.

The implementation uses POSIX `mmap`/`munmap` and `sysconf`. Linux/GCC has been tested;
macOS and other platforms, whole-application sanitizers/TSan, and forced mapping
failure have not been tested.

## Evidence and limits

A preceding prototype, combined with a separate unused-reader-pass optimization,
was measured on 100,000 mate-1 reads each from SRR801268 and SRR801269 against ten
Salmonella references. Seven randomized paired repetitions (after warmup), fresh
processes with warm OS file cache, real ASCII output, and one query worker gave
median wall times of 296.37 to 273.63 ms and 299.76 to 274.88 ms versus that
reader-optimized baseline (about 8% lower elapsed time). Every timed output was
compared by ordinal. Seven-worker gains were small and uncertain. Both datasets
are from the same species/study context.

Those measurements motivate this experiment; they are **not a benchmark of this
standalone patch**, which excludes the reader optimization and uses a CLI option
instead of prototype environment controls. There is no claim of a scalable,
cross-species, large-reference, cold-storage, or general throughput improvement.
Measure `off`, `keys`, and `on` with your own representative queries before using it.
Keep output enabled, compare every result by ordinal (worker output order can vary),
and report memory alongside timing. A wider real collection and capacity/eligibility
measurements are needed before considering any default change.

## Reproduce correctness tests

The independent cache tests need only a C++17 compiler, POSIX APIs, and CMake;
submodules and GGCAT are not needed for this target:

```sh
cmake -S . -B build-cache-tests -DFULGOR_BUILD_CACHE_TESTS=ON
cmake --build build-cache-tests --target threshold_result_cache_test
ctest --test-dir build-cache-tests --output-on-failure
```

They cover full-hash collisions, key/weight/64-bit-threshold distinctions, duplicate
aggregation, ordered/empty results, capacity bypass, owner reset, off/keys/on,
all allowed worker contexts simultaneously, no-heap checks with preallocated caller
vectors, and 100,000 operations against an independent two-way LRU model.

For ASan/UBSan (GCC or Clang):

```sh
c++ -std=c++17 -O1 -g -pthread -fsanitize=address,undefined -fno-omit-frame-pointer \
  -Iinclude tests/threshold_result_cache.cpp -o /tmp/fulgor-cache-sanitized
ASAN_OPTIONS=detect_leaks=1 /tmp/fulgor-cache-sanitized
```

After building the full executable using the README instructions:

```sh
python3 tests/test_cache_cli.py ./build/fulgor
```

This creates deterministic synthetic unitigs in a temporary directory, builds all
four representations, and compares actual outputs against a separate weighted
canonical-k-mer oracle. It exercises four fractional thresholds (including an
effective zero threshold), full intersection, two worker counts, all three
serializers, default/off/keys/on behavior, and invalid CLI combinations. Inputs
include repeated names, empty/short/N reads, reverse complements and unequal weights.
