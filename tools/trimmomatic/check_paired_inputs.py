"""Fail if the two paired-end FASTQ inputs hold different numbers of reads.

Trimmomatic PE (at least 0.41 and 0.42) never exits when one input runs out
of reads before the other and it runs with more than one thread, so a job with
mismatched inputs runs until the cluster kills it. With one thread it drops the
extra reads and reports success. Check the inputs before starting it.

Usage: check_paired_inputs.py FORWARD REVERSE (each plain or gzipped FASTQ)
"""

import gzip
import itertools
import sys
from concurrent.futures import ThreadPoolExecutor

CHUNK_SIZE = 1 << 20


def open_fastq(path):
    with open(path, "rb") as fh:
        magic = fh.read(2)
    if magic == b"\x1f\x8b":
        return gzip.open(path, "rb")
    return open(path, "rb")


def scan(path):
    """Return the number of lines, ignoring trailing blank lines, and the first line."""
    newlines = 0
    # Line breaks after the last character that is not a line break.
    trailing_newlines = 0
    has_content = False
    with open_fastq(path) as fh:
        first_line = fh.readline()
        for chunk in itertools.chain((first_line,), iter(lambda: fh.read(CHUNK_SIZE), b"")):
            chunk_newlines = chunk.count(b"\n")
            newlines += chunk_newlines
            content = chunk.rstrip(b"\r\n")
            if content:
                has_content = True
                trailing_newlines = chunk.count(b"\n", len(content))
            else:
                trailing_newlines += chunk_newlines
    if not has_content:
        return 0, first_line
    # The last line with content counts whether or not it ends in a line break.
    return newlines - trailing_newlines + 1, first_line


def read_name(first_line):
    name = first_line.decode("utf-8", "replace").strip()
    name = name[1:] if name.startswith("@") else name
    return name.split()[0] if name else "(empty file)"


def main(forward, reverse):
    with ThreadPoolExecutor(max_workers=2) as pool:
        (forward_lines, forward_first), (reverse_lines, reverse_first) = pool.map(scan, (forward, reverse))
    if forward_lines == reverse_lines:
        return 0
    # Count a truncated last record as a read.
    forward_reads = (forward_lines + 3) // 4
    reverse_reads = (reverse_lines + 3) // 4
    sys.stderr.write(
        "The forward and reverse inputs have different numbers of reads "
        f"({forward_reads} and {reverse_reads}). Check that each pair's forward and "
        "reverse files come from the same sample/run and that neither file is truncated. "
        f"The first forward read is '{read_name(forward_first)}', "
        f"the first reverse read is '{read_name(reverse_first)}'.\n"
    )
    return 1


if __name__ == "__main__":
    sys.exit(main(*sys.argv[1:3]))
