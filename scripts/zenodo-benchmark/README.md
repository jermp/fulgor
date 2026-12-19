# Bacterial pangenome benchmark collections for colored de Bruijn graph indexing

Ready-to-use pangenome collections for quick, reproducible indexing
experiments (e.g., with [Fulgor](https://github.com/jermp/fulgor)):
*Salmonella enterica* (SE) and *Escherichia coli* (EC) assemblies from
[AllTheBacteria](https://allthebacteria.org/) (Hunt et al., 2024), at
5,000 / 10,000 / 50,000 genomes per collection, plus the sequencing
reads used for query benchmarks.

## What is in this record

| File | Content | Download size | Size after extraction (plain / re-gzipped) |
|---|---|---|---|
| `SE-5K.tar.zst`  | 5,000 *S. enterica* assemblies  | 108 MiB | `<SE5K_PLAIN>` / `<SE5K_GZ>` |
| `SE-10K.tar.zst` | 10,000 *S. enterica* assemblies | 192 MiB | `<SE10K_PLAIN>` / `<SE10K_GZ>` |
| `SE-50K.tar.zst` | 50,000 *S. enterica* assemblies | 1.09 GiB | `<SE50K_PLAIN>` / `<SE50K_GZ>` |
| `EC-5K.tar.zst`  | 5,000 *E. coli* assemblies      | 192 MiB | `<EC5K_PLAIN>` / `<EC5K_GZ>` |
| `EC-10K.tar.zst` | 10,000 *E. coli* assemblies     | 385 MiB | `<EC10K_PLAIN>` / `<EC10K_GZ>` |
| `EC-50K.tar.zst` | 50,000 *E. coli* assemblies     | 2.03 GiB | `<EC50K_PLAIN>` / `<EC50K_GZ>` |
| `SRR801268_1.1M.fastq.gz`  | first 10^6 reads of run SRR801268 (SE queries)  | 48 MiB | — |
| `SRR1928200_1.1M.fastq.gz` | first 10^6 reads of run SRR1928200 (EC queries) | 92 MiB | — |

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
fulgor build -l SE-10K/filenames.txt -k 31 -m 19 -d tmp_dir -o SE-10K -g 8 -t 8 --verbose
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

As a reference point, the table below reports the performance of Fulgor
variants on these collections (single machine; see the
[Fulgor](https://github.com/jermp/fulgor) repository for details on the
variants and query modes). Queries are the read files of this record;
times exclude index loading.

| Collection | Index | Color sets (GB) | Total (GB) | Full-intersection | Threshold-union (0.8) | Mapping rate |
|---|---|---|---|---|---|---|
| SE-10K | h-Fulgor  | TBD | TBD | TBD | TBD | TBD |
| SE-10K | m-Fulgor  | TBD | TBD | TBD | TBD | TBD |
| SE-10K | md-Fulgor | TBD | TBD | TBD | TBD | TBD |
| SE-50K | md-Fulgor | TBD | TBD | TBD | TBD | TBD |
| EC-50K | md-Fulgor | TBD | TBD | TBD | TBD | TBD |

## Credits and citation

Assemblies are from AllTheBacteria (Hunt et al., *AllTheBacteria — all
bacterial genomes assembled, available and searchable*, 2024). Reads
are from the Sequence Read Archive, runs SRR801268 and SRR1928200. If
you use these collections, please cite this record and the relevant
Fulgor papers (see the repository's README for the list).
