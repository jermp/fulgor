#!/usr/bin/env python3
"""Stream a pangenome collection into ONE uncompressed tar on stdout.

Each input FASTA (gzipped or plain) is decompressed on the fly and stored
as a plain entry, so that a single LZ pass over the whole tar (zstd/xz)
can exploit the redundancy ACROSS genomes of the same pangenome --
individually gzipped files would hide it.

Nothing is staged on disk: each genome is held in memory one at a time
(bacterial assemblies are a few MB), so the script needs no temp space.

The tar contains, in this order:
  MANIFEST.txt    -- the basenames (without .gz), one per line, in the
                     canonical genome order of the pangenome (= the order
                     of the input file list). This order defines the
                     Fulgor color ids, so it is part of the dataset.
  <genome fastas> -- plain (uncompressed) FASTA, in MANIFEST order.
  SHA256SUMS.txt  -- sha256 of each plain FASTA, for integrity checks.

Usage (compression; see compress_pangenome.sh for a one-liner wrapper):
  python3 make_pangenome_tar.py filelist.txt \
    | zstd -19 --long=31 -T0 -o SE-10K.tar.zst

filelist.txt: one path per line (absolute or relative), .fa/.fna/.fasta
optionally .gz; blank lines and lines starting with '#' are ignored.
"""

import gzip
import hashlib
import io
import os
import sys
import tarfile


def payload(path: str) -> bytes:
    """Return the decompressed content of a (possibly gzipped) file."""
    with open(path, "rb") as f:
        if f.read(2) == b"\x1f\x8b":
            f.seek(0)
            with gzip.open(f) as g:
                return g.read()
        f.seek(0)
        return f.read()


def entry_name(path: str) -> str:
    name = os.path.basename(path)
    if name.endswith(".gz"):
        name = name[:-3]
    return name


def add_bytes(tar: tarfile.TarFile, name: str, data: bytes) -> None:
    info = tarfile.TarInfo(name)
    info.size = len(data)
    info.mtime = 0  # deterministic output
    info.mode = 0o644
    tar.addfile(info, io.BytesIO(data))


def main() -> int:
    if len(sys.argv) != 2:
        sys.stderr.write(__doc__)
        return 2
    if sys.stdout.isatty():
        sys.stderr.write("refusing to write a tar to the terminal; "
                         "pipe stdout into zstd (see usage).\n")
        return 2

    with open(sys.argv[1]) as f:
        paths = [ln.strip() for ln in f
                 if ln.strip() and not ln.lstrip().startswith("#")]
    if not paths:
        sys.stderr.write("empty file list\n")
        return 2

    names = [entry_name(p) for p in paths]
    seen = {}
    for p, n in zip(paths, names):
        if n in seen:
            sys.stderr.write(f"basename collision: {seen[n]} and {p} "
                             f"would both be stored as '{n}'\n")
            return 2
        seen[n] = p

    tar = tarfile.open(fileobj=sys.stdout.buffer, mode="w|",
                       format=tarfile.PAX_FORMAT)
    add_bytes(tar, "MANIFEST.txt", "".join(n + "\n" for n in names).encode())

    sums = []
    for i, (p, n) in enumerate(zip(paths, names), 1):
        data = payload(p)
        sums.append(f"{hashlib.sha256(data).hexdigest()}  {n}\n")
        add_bytes(tar, n, data)
        if i % 1000 == 0 or i == len(paths):
            sys.stderr.write(f"\r{i}/{len(paths)} genomes")
            sys.stderr.flush()
    sys.stderr.write("\n")

    add_bytes(tar, "SHA256SUMS.txt", "".join(sums).encode())
    tar.close()
    return 0


if __name__ == "__main__":
    sys.exit(main())
