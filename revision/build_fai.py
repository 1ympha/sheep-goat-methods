#!/usr/bin/env python3
"""Build a samtools-compatible FASTA .fai index."""

import argparse
from pathlib import Path


def build_index(fasta):
    output = Path(str(fasta) + ".fai")
    entries = []
    with fasta.open("rb") as stream:
        name = None
        length = 0
        sequence_offset = 0
        line_bases = 0
        line_width = 0
        while True:
            offset = stream.tell()
            line = stream.readline()
            if not line:
                if name is not None:
                    entries.append((name, length, sequence_offset, line_bases, line_width))
                break
            if line.startswith(b">"):
                if name is not None:
                    entries.append((name, length, sequence_offset, line_bases, line_width))
                name = line[1:].split(None, 1)[0].decode("utf-8")
                length = 0
                sequence_offset = stream.tell()
                line_bases = 0
                line_width = 0
            else:
                bases = len(line.rstrip(b"\r\n"))
                if line_bases == 0:
                    line_bases = bases
                    line_width = len(line)
                length += bases
    with output.open("w", encoding="utf-8") as stream:
        for entry in entries:
            stream.write("\t".join(map(str, entry)) + "\n")
    return output


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("fasta", nargs="+", type=Path)
    args = parser.parse_args()
    for fasta in args.fasta:
        print(build_index(fasta))


if __name__ == "__main__":
    main()
