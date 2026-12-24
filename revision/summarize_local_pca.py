#!/usr/bin/env python3
"""Plot local PCAs and quantify wild/native/improved group separation."""

import argparse
import re
from itertools import combinations
from pathlib import Path

from project_paths import matplotlib_cache

matplotlib_cache()
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd


def pseudo_f(coordinates, labels):
    labels = np.asarray(labels)
    grand = coordinates.mean(axis=0)
    groups = np.unique(labels)
    between = 0.0
    within = 0.0
    for group in groups:
        subset = coordinates[labels == group]
        centroid = subset.mean(axis=0)
        between += len(subset) * np.sum((centroid - grand) ** 2)
        within += np.sum((subset - centroid) ** 2)
    return (between / (len(groups) - 1)) / (within / (len(coordinates) - len(groups)))


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--results", required=True, type=Path)
    parser.add_argument("--metadata", required=True, type=Path)
    parser.add_argument("--output", required=True, type=Path)
    parser.add_argument("--permutations", type=int, default=9999)
    args = parser.parse_args()
    args.output.mkdir(parents=True, exist_ok=True)
    metadata = pd.read_csv(args.metadata, sep="\t", dtype=str)
    rng = np.random.default_rng(20260824)
    genes = sorted({p.name[len("sheep."):-len(".eigenvec")] for p in args.results.glob("sheep.*.eigenvec")}
                   & {p.name[len("goat."):-len(".eigenvec")] for p in args.results.glob("goat.*.eigenvec")})
    if not genes:
        parser.error("Provide paired sheep and goat eigenvector files")
    species_order = ["sheep", "goat"]
    colors = {"wild_ancestor": "#D55E00", "native": "#0072B2", "improved": "#009E73"}
    records = []
    fig, axes = plt.subplots(len(genes), 2, figsize=(10, 4 * len(genes)), squeeze=False)
    for row_index, gene in enumerate(genes):
        for column_index, species in enumerate(species_order):
            prefix = args.results / f"{species}.{gene}"
            frame = pd.read_csv(str(prefix) + ".eigenvec", sep="\t", dtype={"IID": str})
            frame = frame.merge(metadata[metadata.species == species], left_on="IID", right_on="sample_id")
            pc_columns = [f"PC{index}" for index in range(1, 11)]
            coordinates = frame[pc_columns].to_numpy(float)
            labels = frame.group.to_numpy()
            observed = pseudo_f(coordinates, labels)
            null = np.empty(args.permutations)
            for iteration in range(args.permutations):
                null[iteration] = pseudo_f(coordinates, rng.permutation(labels))
            p_value = (1 + np.sum(null >= observed)) / (args.permutations + 1)
            centroids = {group: coordinates[labels == group].mean(axis=0) for group in np.unique(labels)}
            distances = {f"centroid_distance_{left}_vs_{right}": float(np.linalg.norm(centroids[left] - centroids[right]))
                         for left, right in combinations(sorted(centroids), 2)}
            log_text = Path(str(prefix) + ".log").read_text(errors="replace")
            match = re.search(r"(\d+) variants remaining after main filters", log_text)
            records.append({"species": species, "gene": gene, "samples": len(frame),
                            "variants": int(match.group(1)) if match else None,
                            "pseudo_F_10PC": observed, "permutation_p": p_value, **distances})
            axis = axes[row_index, column_index]
            for group in ["wild_ancestor", "native", "improved"]:
                subset = frame[frame.group == group]
                axis.scatter(subset.PC1, subset.PC2, s=14, alpha=0.65,
                             color=colors[group], label=group.replace("_", " "))
            axis.set_title(f"{species.capitalize()} {gene} (n={len(frame)})")
            axis.set_xlabel("PC1")
            axis.set_ylabel("PC2")
            if row_index == 0 and column_index == 1:
                axis.legend(frameon=False, bbox_to_anchor=(1.02, 1), loc="upper left")
    fig.tight_layout()
    fig.savefig(args.output / "local_candidate_pca.pdf")
    fig.savefig(args.output / "local_candidate_pca.png", dpi=300)
    pd.DataFrame(records).to_csv(args.output / "local_candidate_pca_summary.tsv", sep="\t", index=False)


if __name__ == "__main__":
    main()
