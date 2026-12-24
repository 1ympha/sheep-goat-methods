import csv
import re
import sys
from collections import defaultdict
from pathlib import Path

import numpy as np


SPECIES, OUTPUT, REFERENCE, COUNT = sys.argv[1:]
OUTPUT = Path(OUTPUT)
COUNT = int(COUNT)


def reference_gaps():
    lengths = {}
    gaps = {}
    sequence = bytearray()
    chrom = None
    with open(REFERENCE, "rb") as fasta:
        for line in fasta:
            if line.startswith(b">"):
                if chrom:
                    lengths[chrom] = len(sequence)
                    gaps[chrom] = np.array([(m.start(), m.end()) for m in re.finditer(
                        rb"[^ACGTacgt]+", sequence)], dtype=np.int64).reshape(-1, 2)
                    sequence.clear()
                match = re.search(rb" chromosome ([0-9]+),", line)
                chrom = int(match.group(1)) if match and int(match.group(1)) <= COUNT else None
            elif chrom:
                sequence.extend(line.strip())
    if chrom:
        lengths[chrom] = len(sequence)
        gaps[chrom] = np.array([(m.start(), m.end()) for m in re.finditer(
            rb"[^ACGTacgt]+", sequence)], dtype=np.int64).reshape(-1, 2)
    assert set(lengths) == set(range(1, COUNT+1)), lengths
    return lengths, gaps


def called_blocks(positions, packed):
    called = positions[packed != 1]
    if not called.size:
        return np.empty((0, 2), dtype=np.int64), 0
    breaks = np.flatnonzero(np.diff(called) > 100000)
    return np.column_stack((called[np.r_[0, breaks+1]]-1,
                            called[np.r_[breaks, called.size-1]])), called.size


def subtract_gaps(blocks, gaps):
    result = []
    for start, end in blocks:
        first = np.searchsorted(gaps[:, 1], start, side="right")
        stop = np.searchsorted(gaps[:, 0], end)
        cursor = start
        for left, right in gaps[first:stop]:
            if left > cursor:
                result.append((cursor, left))
            cursor = max(cursor, right)
        if end > cursor:
            result.append((cursor, end))
    return np.array(result, dtype=np.int64).reshape(-1, 2)


def overlap(blocks, left, right):
    start = np.searchsorted(blocks[:, 1], left, side="right")
    stop = np.searchsorted(blocks[:, 0], right)
    lo, hi = blocks[start:stop].T
    return int(np.maximum(0, np.minimum(hi, right) - np.maximum(lo, left)).sum())


def main():
    lengths, gaps = reference_gaps()
    header = (OUTPUT / "source_header.vcf").read_text()
    vcf_lengths = {int(chrom): int(length) for chrom, length in
                   re.findall(r"^##contig=<ID=(\d+),length=(\d+)", header, re.M)}
    assert all(vcf_lengths[chrom] == lengths[chrom] for chrom in lengths), (vcf_lengths, lengths)
    ids = [row.split()[1] for row in (OUTPUT / "panel.fam").read_text().splitlines()]
    assert len(ids) == len(set(ids))
    vcf_ids = next(line.split("\t")[9:] for line in header.splitlines() if line.startswith("#CHROM"))
    assert len(vcf_ids) == len(ids) and set(vcf_ids) == set(ids)
    offsets = defaultdict(list)
    with (OUTPUT / "panel.bim").open() as handle:
        for row in handle:
            chrom, _, _, pos, _, _ = row.split()
            chrom, pos = int(chrom), int(pos)
            assert 1 <= pos <= lengths[chrom]
            offsets[chrom].append(pos)
    row_size = (len(ids)+3)//4
    variants = sum(map(len, offsets.values()))
    bed = OUTPUT / "panel.bed"
    assert bed.stat().st_size == 3 + variants * row_size
    with bed.open("rb") as handle:
        assert handle.read(3) == b"\x6c\x1b\x01"
    packed = np.memmap(bed, dtype="u1", mode="r", offset=3, shape=(variants, row_size))
    retained = defaultdict(int)
    mask_length = defaultdict(int)
    masks = {}
    cursor = 0
    coverage = []
    for chrom in range(1, COUNT+1):
        coords = np.asarray(offsets[chrom])
        assert coords.size > 100 and np.all(np.diff(coords) >= 1000)
        section = packed[cursor:cursor+coords.size]
        cursor += coords.size
        covered = []
        for index, sample in enumerate(ids):
            block, num_called = called_blocks(coords, (section[:, index//4] >> (2*(index%4))) & 3)
            mask = subtract_gaps(block, gaps[chrom])
            masks[sample, chrom] = mask
            size = int(np.sum(mask[:, 1]-mask[:, 0]))
            covered.append(size)
            mask_length[sample] += size
            retained[sample] += num_called
        coverage.append((chrom, lengths[chrom], len(coords), min(covered), max(covered)))
    with (OUTPUT / "panel_coverage.tsv").open("w") as handle:
        handle.write("chromosome\tassembly_bp\tpanel_snps\tmin_marker_callable_bp\tmax_marker_callable_bp\n")
        for row in coverage:
            handle.write("\t".join(map(str,row))+"\n")
    with (OUTPUT / "individual_roh.tsv").open("w") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow(["species", "sample_id", "minimum_kb", "n_roh", "total_roh_bp",
                         "marker_callable_autosomal_bp", "F_ROH", "assembly_autosomal_bp",
                         "F_ROH_assembly_sensitivity", "panel_call_rate"])
        for minimum in (500, 1000, 2000):
            segments = defaultdict(list)
            with (OUTPUT / f"roh_{minimum}.hom").open() as source:
                columns = source.readline().split()
                for line in source:
                    row = dict(zip(columns, line.split()))
                    sample, chrom = row["IID"], int(row["CHR"])
                    left, right = int(row["POS1"])-1, int(row["POS2"])
                    assert 0 <= left < right <= lengths[chrom] and right-left >= minimum*1000
                    segments[sample, chrom].append((left, right))
            for sample in ids:
                bp = count = 0
                for chrom in lengths:
                    last = -1
                    for left, right in sorted(segments[sample, chrom]):
                        assert left >= last
                        last = right
                        covered = overlap(masks[sample, chrom], left, right)
                        if covered:
                            count += 1
                            bp += covered
                assert 0 <= bp <= mask_length[sample] <= sum(lengths.values())
                assert mask_length[sample] > 0
                writer.writerow([SPECIES, sample, minimum, count, bp, mask_length[sample],
                                 bp/mask_length[sample], sum(lengths.values()),
                                 bp/sum(lengths.values()), retained[sample]/variants])


if __name__ == "__main__":
    main()
