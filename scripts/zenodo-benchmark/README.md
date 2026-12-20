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

Each archive is accompanied by a `.sha256` file with its checksum.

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

Use the extraction script included in this record (also maintained in
the Fulgor repository under `scripts/zenodo-benchmark/`). It requires
`zstd` >= 1.4 (about 2 GiB of RAM for decompression) and `python3`;
`pigz`/`gzip` are used automatically if present.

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
`make_pangenome_tar.py`, used to produce the archives, are included for
reproducibility.

## Reference performance of Fulgor

As a reference point, we report the performance of the two
repetition-aware Fulgor variants, m-Fulgor and md-Fulgor (see the
[Fulgor](https://github.com/jermp/fulgor) repository for details), on
every collection of this record. All results are produced with Fulgor
built from the `fixes/pre-v5` branch, commit `<FULGOR_COMMIT>`.

### Index space (machine-independent)

Space of the indexes built with the `fulgor build` command given above
(`-k 31 -m 20`). The k-mer dictionary ("dBG") is shared by both
variants; "Color sets" is the space of the compressed color sets alone.

| Collection | dBG (GB) | m-Fulgor color sets (GB) | m-Fulgor total (GB) | md-Fulgor color sets (GB) | md-Fulgor total (GB) |
|---|---|---|---|---|---|
| SE-5K  | TBD | TBD | TBD | TBD | TBD |
| SE-10K | TBD | TBD | TBD | TBD | TBD |
| SE-50K | TBD | TBD | TBD | TBD | TBD |
| EC-5K  | TBD | TBD | TBD | TBD | TBD |
| EC-10K | TBD | TBD | TBD | TBD | TBD |
| EC-50K | TBD | TBD | TBD | TBD | TBD |

### Query time (machine-dependent)

Pseudoalignment over the read files of this record (SE collections are
queried with `SRR801268_1.1M.fastq.gz`, EC collections with
`SRR1928200_1.1M.fastq.gz`), using the following commands —
full-intersection and threshold-union (τ = 0.8) respectively:

```bash
fulgor pseudoalign -i INDEX -q READS.fastq.gz -o /dev/null --format binary -t 16 --verbose
```

```bash
fulgor pseudoalign -i INDEX -q READS.fastq.gz -o /dev/null --format binary -t 16 -r 0.8 --verbose
```

Timings are total query time, excluding index loading, on a second run
(indexes served from the disk cache), using the binary output format
and writing to `/dev/null` to exclude I/O overhead. The mapping rate
is the percentage of reads with a non-empty result (full-intersection).

Machine ("vignole"): `<CPU_MODEL>`, `<N_CORES>` cores, `<RAM>` GiB of
RAM, `<OS_AND_KERNEL>`; Fulgor compiled with `<COMPILER_VERSION>` from
branch `fixes/pre-v5`, commit `<FULGOR_COMMIT>`.

| Collection | Index | Full-intersection | Threshold-union (τ = 0.8) | Mapping rate (%) |
|---|---|---|---|---|
| SE-5K  | m-Fulgor  | TBD | TBD | TBD |
| SE-5K  | md-Fulgor | TBD | TBD | TBD |
| SE-10K | m-Fulgor  | TBD | TBD | TBD |
| SE-10K | md-Fulgor | TBD | TBD | TBD |
| SE-50K | m-Fulgor  | TBD | TBD | TBD |
| SE-50K | md-Fulgor | TBD | TBD | TBD |
| EC-5K  | m-Fulgor  | TBD | TBD | TBD |
| EC-5K  | md-Fulgor | TBD | TBD | TBD |
| EC-10K | m-Fulgor  | TBD | TBD | TBD |
| EC-10K | md-Fulgor | TBD | TBD | TBD |
| EC-50K | m-Fulgor  | TBD | TBD | TBD |
| EC-50K | md-Fulgor | TBD | TBD | TBD |

## Credits and citation

Assemblies are from AllTheBacteria (Hunt et al., *AllTheBacteria — all
bacterial genomes assembled, available and searchable*, 2024). Reads
are from the Sequence Read Archive, runs SRR801268 and SRR1928200. If
you use these collections, please cite this record and the relevant
Fulgor papers (see the repository's README for the list).
