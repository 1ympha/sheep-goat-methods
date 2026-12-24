#!/usr/bin/env python3
"""Test enrichment of shared selected orthogroups in sheep and goats."""

import argparse
import csv
from collections import Counter, defaultdict
from pathlib import Path

from project_paths import matplotlib_cache

matplotlib_cache()
import matplotlib.pyplot as plt
import numpy as np
from scipy.stats import hypergeom


def rows(path, header_index):
    with path.open(encoding="utf-8", newline="") as stream:
        data = list(csv.reader(stream, delimiter="\t"))
    header = data[header_index]
    for row in data[header_index + 1:]:
        row = row + [""] * (len(header) - len(row))
        if any(row):
            yield dict(zip(header, row))


def candidate_genes(path, column):
    return {record[column].strip() for record in rows(path, 1) if record.get(column, "").strip()}


def gene_chromosomes(path):
    mapping = {}
    with path.open(encoding="utf-8") as stream:
        for line in stream:
            fields = line.rstrip("\n").split("\t")
            if len(fields) >= 4:
                mapping[fields[3]] = fields[0]
    return mapping


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--tables", required=True, type=Path)
    parser.add_argument("--sheep-genes", required=True, type=Path)
    parser.add_argument("--goat-genes", required=True, type=Path)
    parser.add_argument("--output", required=True, type=Path)
    parser.add_argument("--permutations", type=int, default=100000)
    parser.add_argument("--seed", type=int, default=20260824)
    args = parser.parse_args()
    args.output.mkdir(parents=True, exist_ok=True)

    goat_gene_to_groups = defaultdict(set)
    sheep_gene_to_groups = defaultdict(set)
    group_rows = Counter()
    for record in rows(args.tables / "Table_S5.tsv", 2):
        goat_group = record.get("Ortholog Group", "").strip()
        # Duplicate header names are collapsed by DictReader-like mapping, so use
        # fixed-position parsing below if goat_group is unavailable.
        pass

    # Table S5 has repeated column labels; parse it positionally.
    with (args.tables / "Table_S5.tsv").open(encoding="utf-8", newline="") as stream:
        data = list(csv.reader(stream, delimiter="\t"))[3:]
    for row in data:
        row = row + [""] * (8 - len(row))
        goat_group, goat_gene = row[2].strip(), row[3].strip()
        sheep_group, sheep_gene = row[6].strip(), row[7].strip()
        if not goat_group or goat_group != sheep_group:
            continue
        group_rows[goat_group] += 1
        if goat_gene:
            goat_gene_to_groups[goat_gene].add(goat_group)
        if sheep_gene:
            sheep_gene_to_groups[sheep_gene].add(goat_group)

    universe = {group for group, count in group_rows.items() if count == 1}
    sheep_chr_by_gene = gene_chromosomes(args.sheep_genes)
    goat_chr_by_gene = gene_chromosomes(args.goat_genes)

    group_chr = {"sheep": {}, "goat": {}}
    for gene, groups in sheep_gene_to_groups.items():
        if gene in sheep_chr_by_gene:
            for group in groups & universe:
                group_chr["sheep"].setdefault(group, sheep_chr_by_gene[gene])
    for gene, groups in goat_gene_to_groups.items():
        if gene in goat_chr_by_gene:
            for group in groups & universe:
                group_chr["goat"].setdefault(group, goat_chr_by_gene[gene])

    configurations = {
        "PI": ("Table_S8.tsv", "Table_S9.tsv", "Genes"),
        "FST": ("Table_S10.tsv", "Table_S11.tsv", "Genes"),
    }
    rng = np.random.default_rng(args.seed)
    summaries = []
    selected_output = []

    fig, axes = plt.subplots(1, 2, figsize=(11, 4.5))
    for axis, (stage, (sheep_table, goat_table, column)) in zip(axes, configurations.items()):
        sheep_genes = candidate_genes(args.tables / sheep_table, column)
        goat_genes = candidate_genes(args.tables / goat_table, column)
        sheep_selected = set().union(*(sheep_gene_to_groups.get(gene, set()) for gene in sheep_genes)) & universe
        goat_selected = set().union(*(goat_gene_to_groups.get(gene, set()) for gene in goat_genes)) & universe
        observed_groups = sheep_selected & goat_selected
        N, K, n, observed = len(universe), len(sheep_selected), len(goat_selected), len(observed_groups)
        expected = K * n / N
        p_hypergeom = hypergeom.sf(observed - 1, N, K, n)

        # Chromosome-stratified permutation, using only groups mapped in both species.
        shared_mapped_universe = universe & set(group_chr["sheep"]) & set(group_chr["goat"])
        sheep_mapped = sheep_selected & shared_mapped_universe
        goat_mapped = goat_selected & shared_mapped_universe
        observed_mapped = len(sheep_mapped & goat_mapped)
        pools = {
            species: {chromosome: np.array(sorted(group for group in shared_mapped_universe
                                                   if group_chr[species][group] == chromosome), dtype=object)
                      for chromosome in sorted(set(group_chr[species][group] for group in shared_mapped_universe))}
            for species in ("sheep", "goat")
        }
        counts = {
            "sheep": Counter(group_chr["sheep"][group] for group in sheep_mapped),
            "goat": Counter(group_chr["goat"][group] for group in goat_mapped),
        }
        null = np.empty(args.permutations, dtype=np.int32)
        for iteration in range(args.permutations):
            sampled = {}
            for species in ("sheep", "goat"):
                chosen = set()
                for chromosome, count in counts[species].items():
                    pool = pools[species][chromosome]
                    chosen.update(rng.choice(pool, size=count, replace=False).tolist())
                sampled[species] = chosen
            null[iteration] = len(sampled["sheep"] & sampled["goat"])
        p_permutation = (1 + int(np.sum(null >= observed_mapped))) / (args.permutations + 1)
        fold = observed / expected if expected else float("nan")
        z = (observed_mapped - null.mean()) / null.std(ddof=1)
        summaries.append({
            "stage": stage, "strict_one_to_one_universe": N,
            "sheep_selected_orthogroups": K, "goat_selected_orthogroups": n,
            "observed_shared": observed, "hypergeom_expected": expected,
            "fold_enrichment": fold, "hypergeom_p": p_hypergeom,
            "chromosome_mapped_universe": len(shared_mapped_universe),
            "observed_shared_mapped": observed_mapped,
            "permutation_mean": float(null.mean()), "permutation_sd": float(null.std(ddof=1)),
            "permutation_z": float(z), "permutation_p": p_permutation,
            "permutations": args.permutations,
        })
        for group in sorted(observed_groups):
            selected_output.append((stage, group))

        bins = np.arange(null.min() - 0.5, null.max() + 1.5)
        axis.hist(null, bins=bins, color="#7BA7C9", edgecolor="none")
        axis.axvline(observed_mapped, color="#B23A48", linewidth=2,
                     label=f"Observed = {observed_mapped}")
        axis.set_title(f"{stage}: chromosome-stratified null")
        axis.set_xlabel("Shared selected orthogroups")
        axis.set_ylabel("Permutation count")
        axis.legend(frameon=False)
    fig.tight_layout()
    fig.savefig(args.output / "ortholog_overlap_permutation.pdf")
    fig.savefig(args.output / "ortholog_overlap_permutation.png", dpi=300)

    with (args.output / "ortholog_overlap_enrichment.tsv").open("w", encoding="utf-8", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(summaries[0]), delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(summaries)
    with (args.output / "shared_selected_orthogroups.tsv").open("w", encoding="utf-8", newline="") as stream:
        writer = csv.writer(stream, delimiter="\t", lineterminator="\n")
        writer.writerow(["stage", "orthogroup"])
        writer.writerows(selected_output)


if __name__ == "__main__":
    main()
