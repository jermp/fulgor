# Bacterial pangenome collections for colored de Bruijn graph indexing

Small- and medium-scale pangenome collections for quick, reproducible
indexing experiments (e.g., with [Fulgor](https://github.com/jermp/fulgor)):
*Salmonella enterica* (SE) and *Escherichia coli* (EC) assemblies from
[AllTheBacteria](https://allthebacteria.org/), at 5,000 / 10,000 / 50,000
genomes per collection.

## Files

| File | Genomes |
|---|---|
| `SE-5K.tar.zst`  | 5,000 S. enterica |
| `SE-10K.tar.zst` | 10,000 S. enterica |
| `SE-50K.tar.zst` | 50,000 S. enterica |
| `EC-5K.tar.zst`  | 5,000 E. coli |
| `EC-10K.tar.zst` | 10,000 E. coli |
| `EC-50K.tar.zst` | 50,000 E. coli |

Each `.tar.zst` is accompanied by a `.sha256` checksum file. The smaller
collections are prefixes of the larger ones (SE-5K = the first 5,000
genomes of SE-50K, etc.), so indexes built on them are directly comparable.

## Format

Each archive is a tar of **plain** (uncompressed) FASTA files, compressed
in a single `zstd` pass with a 2 GiB long-range matching window
(`--long=31`). Compressing the collection jointly — instead of gzipping
each genome individually — lets the LZ matcher capture the redundancy
*across* genomes of the same pangenome, which reduces the archive size by
more than an order of magnitude.

Inside each archive:

- `MANIFEST.txt` — genome basenames, one per line, in the **canonical
  order** of the collection. This order defines the color (genome)
  identifiers of the indexes, so keep it.
- one plain FASTA per genome;
- `SHA256SUMS.txt` — per-genome checksums.

## Usage

Requires `zstd` ≥ 1.4 (≈2 GiB RAM for decompression), `tar`, `gzip`
(`pigz` is used automatically if present).

```bash
./extract_pangenome.sh SE-10K.tar.zst SE-10K/
```

This extracts the archive, verifies all checksums, re-compresses each
genome individually with gzip, and writes `SE-10K/filenames.txt` — the
file list, in canonical order, that Fulgor's builder takes:

```bash
fulgor build -l SE-10K/filenames.txt -k 31 -m 19 -o SE-10K [...]
```

To decompress manually instead, note that `--long=31` is required:

```bash
zstd -dc --long=31 SE-10K.tar.zst | tar -x
```

The companion script `compress_pangenome.sh` (with `make_pangenome_tar.py`)
is the one used to produce the archives, included for reproducibility.

## Credits

Assemblies from AllTheBacteria (Hunt et al., 2024). Prepared in the
context of the Fulgor project.
