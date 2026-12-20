# Bacterial pangenome benchmark collections for colored de Bruijn graph indexing

Ready-to-use pangenome collections for quick, reproducible indexing
experiments (e.g., with [Fulgor](https://github.com/jermp/fulgor)):
*Salmonella enterica* (SE) and *Escherichia coli* (EC) assemblies from
[AllTheBacteria](https://allthebacteria.org/) (Hunt et al., 2024), at
5,000 / 10,000 / 50,000 genomes per collection, plus the sequencing
reads used for query benchmarks.

The collections are published on Zenodo:
<https://zenodo.org/records/25414978>.

## What is in this record

| File | Content | Download size | Plain FASTA size | Re-gzipped size |
|---|---|---|---|---|
| `SE-5K.tar.zst`  | 5,000 *S. enterica* assemblies  | 108 MiB | 22.4 GiB | 6.3 GiB |
| `SE-10K.tar.zst` | 10,000 *S. enterica* assemblies | 192 MiB | 45.0 GiB | 12.7 GiB |
| `SE-50K.tar.zst` | 50,000 *S. enterica* assemblies | 1.09 GiB | 224.8 GiB | 63.2 GiB |
| `EC-5K.tar.zst`  | 5,000 *E. coli* assemblies      | 192 MiB | 23.7 GiB | 6.6 GiB |
| `EC-10K.tar.zst` | 10,000 *E. coli* assemblies     | 385 MiB | 47.2 GiB | 13.3 GiB |
| `EC-50K.tar.zst` | 50,000 *E. coli* assemblies     | 2.03 GiB | 236.2 GiB | 66.4 GiB |
| `SRR801268_1.1M.fastq.gz`  | first 10^6 reads of run SRR801268 (SE queries)  | 48 MiB | — | — |
| `SRR1928200_1.1M.fastq.gz` | first 10^6 reads of run SRR1928200 (EC queries) | 92 MiB | — | — |

The "plain FASTA size" is the size of the extracted collection as
uncompressed FASTA (what the archive contains); the "re-gzipped size"
is the disk space the collection takes after extraction, since the
extraction script recompresses each genome individually with gzip —
this is also the peak disk space needed to extract.

Each archive is accompanied by a `.sha256` file with its SHA-256
checksum. The files list the archive under the path it had when it was
created, so `sha256sum -c` does not work as is: compare the first
field instead, e.g. the output of `sha256sum SE-10K.tar.zst` against
`cut -d' ' -f1 SE-10K.tar.zst.sha256`.

Within each species, the collections are **nested prefixes**: SE-5K is
the first 5,000 genomes of SE-10K, which is the first 10,000 of SE-50K
(same for EC). The genome order is the canonical order of the
collection — it defines the color (genome) identifiers of the indexes —
so indexes built at different scales are directly comparable.

## Archive format

Each `.tar.zst` is a tar of **plain** (uncompressed) FASTA files,
compressed in a single `zstd` pass with a 2 GiB long-range matching
window (`--long=31`). Compressing each collection jointly — instead of
gzipping genomes individually — lets the LZ matcher exploit the
redundancy *across* genomes of the same pangenome, which shrinks the
download by an order of magnitude or more.

Inside each archive: `MANIFEST.txt` (genome basenames in canonical
order), one plain FASTA per genome, and `SHA256SUMS.txt` (per-genome
checksums of the plain FASTA).

## Getting the original data back

Use the extraction script `extract_pangenome.sh`, available in the
[`scripts/zenodo-benchmark/`](https://github.com/jermp/fulgor/tree/fixes/pre-v5/scripts/zenodo-benchmark)
directory of the Fulgor repository. It requires `zstd` >= 1.4 (about 2
GiB of RAM for decompression) and `python3`; `pigz`/`gzip` are used
automatically if present.

```bash
./extract_pangenome.sh SE-10K.tar.zst SE-10K/
```

This streams every genome out of the archive **directly into its own
gzipped file** (the plain FASTA is never staged on disk, so peak disk
usage is just the re-gzipped collection size in the table above),
verifies all checksums, and writes `SE-10K/filenames.txt` — the list of
absolute paths, in canonical order, that Fulgor's builder takes:

```bash
fulgor build -l SE-10K/filenames.txt -k 31 -m 20 -d tmp_dir -o SE-10K -g 16 -t 16 --verbose
```

To decompress an archive manually instead, note that `--long=31` is
required:

```bash
zstd -dc --long=31 SE-10K.tar.zst | tar -x
```

The companion scripts `compress_pangenome.sh` and
`make_pangenome_tar.py`, used to produce the archives, are in the same
directory, for reproducibility.

## Reference performance of Fulgor

As a reference point, we report the performance of three Fulgor
variants (see the [Fulgor](https://github.com/jermp/fulgor) repository
for details) on every collection of this record: the base index
h-Fulgor and the two repetition-aware variants m-Fulgor and md-Fulgor.
All results were collected on 20 December 2026 with Fulgor built from
the `fixes/pre-v5` branch, commit
`1ef24d0912fdd8a17e3b68ffab89d91321c1ef33`, by running
[`run_zenodo_benchmark.sh`](run_zenodo_benchmark.sh). The complete logs
of that run are in [`results-20-12-26/`](results-20-12-26/).

### Index space (machine-independent)

Space of the indexes built with `-k 31 -m 20`: h-Fulgor and m-Fulgor
with `fulgor build` (the latter with `--meta`), md-Fulgor with
`fulgor color --meta --diff` from the m-Fulgor index. The k-mer
dictionary ("dBG") is the same for all three variants; "color sets" is
the space of the compressed color sets alone, and "total" is the whole
index (dBG, color sets, and the map from unitigs to color sets).
1 GB = 10^9 bytes. The smallest values per collection are in bold.

| Collection | dBG (GB) | h-Fulgor color sets (GB) | h-Fulgor total (GB) | m-Fulgor color sets (GB) | m-Fulgor total (GB) | md-Fulgor color sets (GB) | md-Fulgor total (GB) |
|---|--:|--:|--:|--:|--:|--:|--:|
| SE-5K | 0.140 | 0.787 | 0.928 | 0.168 | 0.308 | **0.111** | **0.251** |
| SE-10K | 0.174 | 1.775 | 1.951 | 0.279 | 0.455 | **0.158** | **0.334** |
| SE-50K | 0.493 | 19.915 | 20.414 | 1.662 | 2.161 | **1.055** | **1.554** |
| EC-5K | 0.223 | 1.518 | 1.742 | 0.350 | 0.575 | **0.201** | **0.426** |
| EC-10K | 0.318 | 4.070 | 4.391 | 0.721 | 1.041 | **0.414** | **0.734** |
| EC-50K | 0.727 | 36.240 | 36.975 | 4.912 | 5.647 | **2.907** | **3.641** |

### Query time (machine-dependent)

Pseudoalignment over the read files of this record (SE collections are
queried with `SRR801268_1.1M.fastq.gz`, EC collections with
`SRR1928200_1.1M.fastq.gz`; 10^6 reads each), using the following
commands — full-intersection (FI) and threshold-union with τ = 0.8
(TU) respectively:

```bash
fulgor pseudoalign -i INDEX -q READS.fastq.gz -o /dev/null --format binary -t 16 --verbose
```

```bash
fulgor pseudoalign -i INDEX -q READS.fastq.gz -o /dev/null --format binary -t 16 -r 0.8 --verbose
```

**FI = full-intersection, TU = threshold-union (τ = 0.8).** Best values
per collection are in bold. Timings (FI time, TU time) are total query
time in seconds, excluding index loading, on a second run (indexes
served from the disk cache), using the binary output format and
writing to `/dev/null` to exclude I/O overhead. Since every read file
has 10^6 reads, seconds equal microseconds per read. Peak RSS is the
maximum resident set size of the query process (the larger of FI and
TU), as reported by `/usr/bin/time -v`. FI mapped and TU mapped are
the mapping rates, i.e., the percentage of reads with a non-empty
result under each algorithm; they are identical for the three indexes,
so they are reported once per collection.

Machine ("vignole"): AMD Ryzen Threadripper PRO 7985WX (64 cores),
Ubuntu 26.04.1 LTS (GNU/Linux 7.0.0-48-generic x86_64); Fulgor
compiled with gcc 15.2.0 (Ubuntu 15.2.0-16ubuntu1). Indexes were built
with 16 threads and a RAM limit of 16 GiB (`-t 16 -g 16`); queries
were run with 16 threads (`-t 16`).

| Collection | Index | FI time (s) | TU time (s) | Peak RSS (GB) | FI mapped (%) | TU mapped (%) |
|---|---|--:|--:|--:|--:|--:|
| SE-5K | h-Fulgor | 1.77 | 2.22 | 0.95 | 88.70 | 88.97 |
|  | m-Fulgor | **1.44** | **2.03** | 0.33 |  |  |
|  | md-Fulgor | 3.15 | 3.08 | **0.27** |  |  |
| SE-10K | h-Fulgor | 3.06 | 4.27 | 1.97 | 88.76 | 89.03 |
|  | m-Fulgor | **1.94** | **3.53** | 0.48 |  |  |
|  | md-Fulgor | 5.68 | 5.34 | **0.36** |  |  |
| SE-50K | h-Fulgor | 22.67 | 34.10 | 20.44 | 89.19 | 89.75 |
|  | m-Fulgor | **6.93** | **16.61** | 2.18 |  |  |
|  | md-Fulgor | 21.84 | 22.48 | **1.58** |  |  |
| EC-5K | h-Fulgor | 6.91 | 8.87 | 1.78 | 99.33 | 99.78 |
|  | m-Fulgor | **2.81** | **4.71** | 0.61 |  |  |
|  | md-Fulgor | 7.13 | 6.64 | **0.46** |  |  |
| EC-10K | h-Fulgor | 15.80 | 20.51 | 4.43 | 99.05 | 99.73 |
|  | m-Fulgor | **4.65** | **8.20** | 1.08 |  |  |
|  | md-Fulgor | 11.35 | 11.24 | **0.77** |  |  |
| EC-50K | h-Fulgor | 121.89 | 173.78 | 37.01 | 98.46 | 99.59 |
|  | m-Fulgor | **25.16** | **46.78** | 5.68 |  |  |
|  | md-Fulgor | 59.81 | 67.43 | **3.69** |  |  |

## Credits and citation

Assemblies are from AllTheBacteria (Hunt et al., *AllTheBacteria — all
bacterial genomes assembled, available and searchable*, 2024). Reads
are from the Sequence Read Archive, runs SRR801268 and SRR1928200. If
you use these collections, please cite this record and the relevant
Fulgor papers (see the repository's README for the list).
