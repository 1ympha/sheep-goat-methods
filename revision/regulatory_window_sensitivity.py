#!/usr/bin/env python3
"""Test candidate-gene and shared-orthogroup sensitivity to gene flanks."""

import argparse
import csv
from collections import defaultdict
from pathlib import Path

from project_paths import matplotlib_cache

matplotlib_cache()
import matplotlib.pyplot as plt
import pandas as pd


def load_genes(path):
    genes = defaultdict(list)
    with path.open(encoding="utf-8") as stream:
        for line in stream:
            chromosome, start, end, gene = line.rstrip("\n").split("\t")[:4]
            genes[chromosome].append((int(start), int(end), gene))
    for chromosome in genes:
        genes[chromosome].sort()
    return genes


def load_windows(path):
    with path.open(encoding="utf-8", newline="") as stream:
        data = list(csv.reader(stream, delimiter="\t"))
    header = data[1]
    chromosome_index = header.index("Chromosome")
    start_index = header.index("Bin_start")
    end_index = header.index("Bin_end")
    windows = set()
    for row in data[2:]:
        if len(row) <= end_index or not row[chromosome_index].strip():
            continue
        windows.add((row[chromosome_index].strip(), int(float(row[start_index])), int(float(row[end_index]))))
    return sorted(windows)


def selected_genes(windows, genes, flank):
    selected = set()
    windows_by_chr = defaultdict(list)
    for chromosome, start, end in windows:
        windows_by_chr[chromosome].append((start, end))
    for chromosome, chromosome_genes in genes.items():
        chromosome_windows = windows_by_chr.get(chromosome, [])
        if not chromosome_windows:
            continue
        for gene_start, gene_end, gene in chromosome_genes:
            expanded_start = max(1, gene_start - flank)
            expanded_end = gene_end + flank
            if any(window_start <= expanded_end and window_end >= expanded_start
                   for window_start, window_end in chromosome_windows):
                selected.add(gene)
    return selected


def orthology_maps(path):
    goat, sheep = defaultdict(set), defaultdict(set)
    counts = defaultdict(int)
    with path.open(encoding="utf-8", newline="") as stream:
        rows = list(csv.reader(stream, delimiter="\t"))[3:]
    parsed = []
    for row in rows:
        row += [""] * (8 - len(row))
        group = row[2].strip()
        if group and group == row[6].strip():
            counts[group] += 1
            parsed.append((group, row[3].strip(), row[7].strip()))
    strict = {group for group, count in counts.items() if count == 1}
    for group, goat_gene, sheep_gene in parsed:
        if group not in strict:
            continue
        if goat_gene:
            goat[goat_gene].add(group)
        if sheep_gene:
            sheep[sheep_gene].add(group)
    return {"goat": goat, "sheep": sheep}, strict


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--tables", required=True, type=Path)
    parser.add_argument("--sheep-genes", required=True, type=Path)
    parser.add_argument("--goat-genes", required=True, type=Path)
    parser.add_argument("--output", required=True, type=Path)
    args = parser.parse_args()
    args.output.mkdir(parents=True, exist_ok=True)

    genes = {"sheep": load_genes(args.sheep_genes), "goat": load_genes(args.goat_genes)}
    maps, universe = orthology_maps(args.tables / "Table_S5.tsv")
    stages = {
        "PI": {"sheep": "Table_S8.tsv", "goat": "Table_S9.tsv"},
        "FST": {"sheep": "Table_S10.tsv", "goat": "Table_S11.tsv"},
    }
    windows = {stage: {species: load_windows(args.tables / name)
                       for species, name in names.items()} for stage, names in stages.items()}
    flanks = [0, 3000, 10000, 50000]
    result = []
    selected_cache = {}
    for stage in stages:
        for flank in flanks:
            groups = {}
            gene_sets = {}
            for species in ("sheep", "goat"):
                selected = selected_genes(windows[stage][species], genes[species], flank)
                gene_sets[species] = selected
                groups[species] = set().union(*(maps[species].get(gene, set()) for gene in selected)) & universe
                selected_cache[(stage, flank, species)] = groups[species]
            shared = groups["sheep"] & groups["goat"]
            reference = None
            if flank != 3000:
                # Filled after all flank sets exist below.
                reference = "pending"
            result.append({"stage": stage, "flank_bp": flank,
                           "sheep_candidate_genes": len(gene_sets["sheep"]),
                           "goat_candidate_genes": len(gene_sets["goat"]),
                           "sheep_mapped_orthogroups": len(groups["sheep"]),
                           "goat_mapped_orthogroups": len(groups["goat"]),
                           "shared_orthogroups": len(shared)})

    for row in result:
        stage, flank = row["stage"], row["flank_bp"]
        current = selected_cache[(stage, flank, "sheep")] & selected_cache[(stage, flank, "goat")]
        reference = selected_cache[(stage, 3000, "sheep")] & selected_cache[(stage, 3000, "goat")]
        row["shared_retained_from_3kb"] = len(current & reference)
        row["shared_added_vs_3kb"] = len(current - reference)
        row["shared_lost_vs_3kb"] = len(reference - current)
        row["shared_jaccard_vs_3kb"] = len(current & reference) / len(current | reference) if current | reference else 1.0

    frame = pd.DataFrame(result)
    frame.to_csv(args.output / "regulatory_window_sensitivity.tsv", sep="\t", index=False)

    fig, axes = plt.subplots(1, 2, figsize=(10, 4.3), sharex=True)
    for axis, stage in zip(axes, ("PI", "FST")):
        subset = frame[frame.stage == stage]
        axis.plot(subset.flank_bp / 1000, subset.shared_orthogroups, marker="o", linewidth=2)
        axis.set_title(stage)
        axis.set_xlabel("Gene flank (kb)")
        axis.set_ylabel("Shared selected orthogroups")
        axis.grid(alpha=0.25)
    fig.tight_layout()
    fig.savefig(args.output / "regulatory_window_sensitivity.pdf")
    fig.savefig(args.output / "regulatory_window_sensitivity.png", dpi=300)


if __name__ == "__main__":
    main()
