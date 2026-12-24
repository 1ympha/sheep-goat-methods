#!/usr/bin/env python3
"""Summarize allele-direction, wild-frequency, and statistic concordance."""

import argparse
import csv
from pathlib import Path

from project_paths import matplotlib_cache

matplotlib_cache()
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.stats import spearmanr


COMPLEMENT = str.maketrans("ACGT", "TGCA")


def orient(allele, reverse):
    allele = str(allele)
    if "," in allele or len(allele) != 1 or allele not in "ACGT":
        return allele
    return allele.translate(COMPLEMENT) if str(reverse).lower() in {"1", "true"} else allele


def classify(row):
    gr, ga = orient(row.goat_ref, row.goat_reverse), orient(row.goat_alt, row.goat_reverse)
    sr, sa = orient(row.sheep_ref, row.sheep_reverse), orient(row.sheep_alt, row.sheep_reverse)
    if any(len(value) != 1 or value not in "ACGT" for value in (gr, ga, sr, sa)):
        return "multiallelic_or_indel", gr, ga, sr, sa
    if (gr, ga) == (sr, sa):
        return "same_oriented_change", gr, ga, sr, sa
    if (gr, ga) == (sa, sr):
        return "opposite_direction_same_pair", gr, ga, sr, sa
    if {gr, ga} == {sr, sa}:
        return "same_unordered_pair", gr, ga, sr, sa
    return "different_change", gr, ga, sr, sa


def parse_af(value):
    if pd.isna(value) or str(value).strip() == "":
        return np.nan
    return sum(float(item) for item in str(value).split(","))


def empirical_correlation(frame, permutations, rng):
    aggregated = frame.groupby("Gene_pair", as_index=False)[["Goat_value", "Sheep_value"]].median()
    observed = spearmanr(aggregated.Goat_value, aggregated.Sheep_value).statistic
    goat = aggregated.Goat_value.to_numpy()
    sheep = aggregated.Sheep_value.to_numpy()
    null = np.empty(permutations)
    for index in range(permutations):
        null[index] = spearmanr(rng.permutation(goat), sheep).statistic
    p_two = (1 + np.sum(np.abs(null) >= abs(observed))) / (permutations + 1)
    return observed, p_two, len(aggregated), null


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--candidate-table", required=True, type=Path)
    parser.add_argument("--table-s14", required=True, type=Path)
    parser.add_argument("--table-s15", required=True, type=Path)
    parser.add_argument("--output-directory", required=True, type=Path)
    parser.add_argument("--permutations", type=int, default=20000)
    args = parser.parse_args()
    args.output_directory.mkdir(parents=True, exist_ok=True)
    rng = np.random.default_rng(20260824)

    candidates = pd.read_csv(args.candidate_table, sep="\t", dtype=str)
    classifications = candidates.apply(classify, axis=1, result_type="expand")
    classifications.columns = ["allele_change_class", "goat_oriented_ref", "goat_oriented_alt",
                               "sheep_oriented_ref", "sheep_oriented_alt"]
    candidates = pd.concat([candidates, classifications], axis=1)
    candidates.to_csv(args.output_directory / "candidate_pairs_allele_direction.tsv", sep="\t", index=False)

    summaries = []
    for stage in ("PI", "FST"):
        subset = candidates[candidates.metric == stage]
        for category, count in subset.allele_change_class.value_counts().items():
            summaries.append({"analysis": "allele_direction", "stage": stage,
                              "category": category, "n": count, "value": count / len(subset)})

    detail_frames = {}
    nulls = {}
    for stage, path in [("PI", args.table_s14), ("FST", args.table_s15)]:
        frame = pd.read_csv(path, sep="\t", skiprows=1, usecols=range(17))
        frame = frame.dropna(subset=["Gene_pair", "Goat_value", "Sheep_value"])
        frame[["Goat_value", "Sheep_value"]] = frame[["Goat_value", "Sheep_value"]].astype(float)
        detail_frames[stage] = frame
        rho, p_value, genes, null = empirical_correlation(frame, args.permutations, rng)
        nulls[stage] = null
        summaries.append({"analysis": "gene_median_spearman", "stage": stage,
                          "category": f"n_gene_pairs={genes}; permutation_p={p_value:.6g}",
                          "n": genes, "value": rho})

    # Wild/domestic frequency summaries apply to the PI candidates.
    pi = candidates[candidates.metric == "PI"].copy()
    for species, wild, domestic in [
        ("sheep", "sheep_pi_wild_asiatic_mouflon_AF", "sheep_pi_domestic_AF"),
        ("goat", "goat_pi_wild_ibex_AF", "goat_pi_domestic_AF"),
    ]:
        pi[wild] = pi[wild].map(parse_af)
        pi[domestic] = pi[domestic].map(parse_af)
        delta = pi[domestic] - pi[wild]
        for category, mask in {
            "wild_AF_zero": pi[wild] == 0,
            "wild_AF_positive": pi[wild] > 0,
            "domestic_AF_increased": delta > 0,
            "domestic_AF_decreased": delta < 0,
            "absolute_delta_AF_ge_0.2": delta.abs() >= 0.2,
        }.items():
            summaries.append({"analysis": f"{species}_wild_frequency", "stage": "PI",
                              "category": category, "n": int(mask.sum()), "value": float(mask.mean())})

    pd.DataFrame(summaries).to_csv(args.output_directory / "candidate_snp_summary.tsv", sep="\t", index=False)

    fig, axes = plt.subplots(2, 2, figsize=(10, 9))
    colors = {"PI": "#2B7A78", "FST": "#B56576"}
    for axis, stage in zip(axes[0], ("PI", "FST")):
        frame = detail_frames[stage]
        axis.scatter(frame.Goat_value, frame.Sheep_value, s=5, alpha=0.25, color=colors[stage], rasterized=True)
        rho = spearmanr(frame.Goat_value, frame.Sheep_value).statistic
        axis.set(title=f"{stage} aligned SNPs (Spearman rho={rho:.3f})",
                 xlabel="Goat statistic", ylabel="Sheep statistic")
    for axis, (species, wild, domestic) in zip(axes[1], [
        ("Sheep", "sheep_pi_wild_asiatic_mouflon_AF", "sheep_pi_domestic_AF"),
        ("Goat", "goat_pi_wild_ibex_AF", "goat_pi_domestic_AF"),
    ]):
        axis.scatter(pi[wild], pi[domestic], s=8, alpha=0.35, color="#4C78A8")
        axis.plot([0, 1], [0, 1], "--", color="black", linewidth=1)
        axis.set(xlim=(0, 1), ylim=(0, 1), xlabel="Wild-group ALT frequency",
                 ylabel="Domestic-group ALT frequency", title=f"{species} PI candidates")
    fig.tight_layout()
    fig.savefig(args.output_directory / "candidate_snp_concordance.pdf")
    fig.savefig(args.output_directory / "candidate_snp_concordance.png", dpi=300)


if __name__ == "__main__":
    main()
