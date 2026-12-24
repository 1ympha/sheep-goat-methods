"""Map ungapped sequence offsets to a two-sequence MAFFT alignment."""
import argparse
from pathlib import Path

complement = str.maketrans('ACGTNacgtn','TGCANtgcan')

def fasta(path):
    result, header, parts = {}, None, []
    for line in path.read_text().splitlines():
        if line.startswith('>'):
            if header is not None:
                result[header] = ''.join(parts).upper()
            header, parts = line[1:], []
        else:
            parts.append(line.strip())
    if header is not None:
        result[header] = ''.join(parts).upper()
    return result


def project(header, alignment, original, position):
    reverse = header.startswith("_R_")
    sequence = original.translate(complement)[::-1] if reverse else original
    if alignment.replace("-", "") != sequence or not 1 <= position <= len(sequence):
        raise ValueError("Inconsistent FASTA sequence or position")
    target = len(sequence) - position + 1 if reverse else position
    seen = 0
    for column, base in enumerate(alignment, 1):
        if base != "-":
            seen += 1
            if seen == target:
                return column


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("original", type=Path)
    parser.add_argument("aligned", type=Path)
    parser.add_argument("offsets", type=int, nargs=2, help="1-based offsets in original FASTA order")
    args = parser.parse_args()
    originals = fasta(args.original)
    aligned = fasta(args.aligned)
    if len(originals) != 2 or len(aligned) != 2 or len(set(map(len, aligned.values()))) != 1:
        parser.error("Expected a pair of sequences and their alignment")
    print("sequence\tcolumn_1based\treversed")
    for (name, seq), pos in zip(originals.items(), args.offsets):
        header = name if name in aligned else "_R_" + name
        col = project(header, aligned[header], seq, pos)
        print(name, col, int(header != name), sep="\t")
