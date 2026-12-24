"""Test species- and scan-specific backgrounds using user-provided files."""
import argparse
import math
from bisect import bisect_left, bisect_right
from collections import defaultdict
from pathlib import Path

import enrichment as core


def paired_symbols(path, focal):
    degree = {sp: defaultdict(set) for sp in core.SPECIES}
    for row in core.rows(path):
        goat, sheep = row["goat"], row["sheep"]
        if not goat or not sheep:
            raise ValueError("Empty ortholog symbol")
        degree["goat"][goat].add(sheep)
        degree["sheep"][sheep].add(goat)
    other = "goat" if focal == "sheep" else "sheep"
    unique = {name for name, partners in degree[focal].items()
              if len(partners) == 1 and len(degree[other][next(iter(partners))]) == 1}
    return set(degree[focal]), unique


def main(args):
    out, species = args.out, args.species
    out.mkdir()
    annotated, names, family_sets, _ = core.prepare_gmt(
        species, args.annotations, args.mapping, out)
    ids = defaultdict(set)
    for gene, symbol in names.items():
        ids[symbol].add(gene)
    all_symbols, reciprocal = paired_symbols(args.pairs, species)
    starts, ends = defaultdict(list), defaultdict(list)
    for row in core.rows(args.windows):
        if math.isfinite(float(row["score"])):
            starts[row["chrom"]].append(int(row["start"]))
            ends[row["chrom"]].append(int(row["end"]))
    for vector in (*starts.values(), *ends.values()):
        vector.sort()
    coords = defaultdict(set)
    for row in core.rows(args.genes):
        coords[row["symbol"]].add((row["chrom"], int(row["start"]), int(row["end"])))
    valid = {}
    for symbol in all_symbols:
        if len(coords[symbol]) != 1 or len(ids[symbol]) != 1:
            continue
        chrom, start, end = next(iter(coords[symbol]))
        overlap = bisect_right(starts[chrom], end) - bisect_left(ends[chrom], start)
        gene = next(iter(ids[symbol]))
        if overlap > 0 and gene in annotated:
            valid[symbol] = gene
    candidates = set(args.candidates.read_text().split())
    modes = {"reciprocal": reciprocal, "all_pairs": all_symbols}
    if args.strict:
        modes["strict"] = set(args.strict.read_text().split()) & all_symbols
    for mode, symbols in modes.items():
        background = {valid[s] for s in symbols if s in valid}
        foreground = {valid[s] for s in candidates & symbols if s in valid}
        if not foreground or not foreground < background:
            raise ValueError(f"Check foreground and background membership for {mode}")
        for family, terms in family_sets.items():
            records, _ = core.enrich(terms, foreground, background, names)
            core.save(out / f"{mode}_{family}.tsv", core.TERM_COLUMNS, records)
            if family == "KEGG":
                distinct = {}
                for record in records:
                    if record[8] < 0.05:
                        distinct.setdefault(record[0].removeprefix("ko").removeprefix("map"), record)
                core.save(out / f"{mode}_pathways.tsv", core.TERM_COLUMNS, distinct.values())


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("species", choices=core.SPECIES)
    for field in ("pairs", "genes", "windows", "annotations", "mapping", "candidates", "out"):
        parser.add_argument(field, type=Path)
    parser.add_argument("--strict", type=Path, help="Optional prevalidated single-copy symbol list")
    main(parser.parse_args())
