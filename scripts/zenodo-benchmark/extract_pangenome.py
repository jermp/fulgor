#!/usr/bin/env python3
"""Stream-extract a pangenome archive produced by compress_pangenome.sh.

Reads the tar from stdin and writes each genome DIRECTLY as an
individually-gzipped file: the plain FASTA is never staged on disk, so
peak disk usage is just the final (gzipped) collection size. Checksums
are computed on the fly and verified against the archive's
SHA256SUMS.txt; a filenames.txt (absolute paths, canonical order) is
written for Fulgor's builder.

Normally invoked by extract_pangenome.sh; direct use:
  zstd -dc --long=31 ARCHIVE.tar.zst | python3 extract_pangenome.py OUTDIR

Uses pigz (or gzip) if available for fast compression; falls back to
Python's gzip module otherwise.
"""

import hashlib
import os
import shutil
import subprocess
import sys

CHUNK = 1 << 20


class GzipSink:
    """Write-through compressor to <path>, via pigz/gzip or Python gzip."""

    tool = shutil.which("pigz") or shutil.which("gzip")

    def __init__(self, path: str):
        if self.tool:
            self._file = open(path, "wb")
            self._proc = subprocess.Popen(
                [self.tool, "-c"], stdin=subprocess.PIPE, stdout=self._file)
            self._sink = self._proc.stdin
        else:
            import gzip
            self._file = None
            self._proc = None
            self._sink = gzip.open(path, "wb", compresslevel=6)

    def write(self, data: bytes) -> None:
        self._sink.write(data)

    def close(self) -> None:
        self._sink.close()
        if self._proc is not None:
            rc = self._proc.wait()
            self._file.close()
            if rc != 0:
                raise RuntimeError(f"{self.tool} exited with status {rc}")


def main() -> int:
    import tarfile

    if len(sys.argv) != 2 or sys.stdin.isatty():
        sys.stderr.write(__doc__)
        return 2
    outdir = os.path.abspath(sys.argv[1])
    os.makedirs(outdir, exist_ok=True)

    manifest = None
    expected = None  # name -> sha256 from SHA256SUMS.txt
    computed = {}    # name -> sha256 of what we wrote

    tar = tarfile.open(fileobj=sys.stdin.buffer, mode="r|")
    n = 0
    for member in tar:
        if not member.isfile() or os.path.dirname(member.name):
            sys.stderr.write(f"unexpected tar entry: {member.name}\n")
            return 1
        src = tar.extractfile(member)
        if member.name in ("MANIFEST.txt", "SHA256SUMS.txt"):
            text = src.read().decode()
            with open(os.path.join(outdir, member.name), "w") as f:
                f.write(text)
            if member.name == "MANIFEST.txt":
                manifest = text.splitlines()
            else:
                expected = dict(
                    (line[66:], line[:64])
                    for line in text.splitlines() if line)
            continue
        sink = GzipSink(os.path.join(outdir, member.name + ".gz"))
        h = hashlib.sha256()
        while True:
            chunk = src.read(CHUNK)
            if not chunk:
                break
            h.update(chunk)
            sink.write(chunk)
        sink.close()
        computed[member.name] = h.hexdigest()
        n += 1
        if n % 1000 == 0:
            sys.stderr.write(f"\r{n} genomes")
            sys.stderr.flush()
    tar.close()
    sys.stderr.write(f"\r{n} genomes extracted\n")

    if manifest is None or expected is None:
        sys.stderr.write("MANIFEST.txt / SHA256SUMS.txt missing: "
                         "not a pangenome archive?\n")
        return 1
    bad = [name for name, sha in expected.items()
           if computed.get(name) != sha]
    missing = [name for name in manifest if name not in computed]
    if bad or missing:
        for name in bad:
            sys.stderr.write(f"CHECKSUM MISMATCH: {name}\n")
        for name in missing:
            sys.stderr.write(f"MISSING: {name}\n")
        return 1
    sys.stderr.write(f"all {len(expected)} checksums OK\n")

    listing = os.path.join(outdir, "filenames.txt")
    with open(listing, "w") as f:
        for name in manifest:
            f.write(os.path.join(outdir, name) + ".gz\n")
    print(f"done: {len(manifest)} genomes; Fulgor file list: {listing}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
