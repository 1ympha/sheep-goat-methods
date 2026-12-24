import csv
import hashlib
import json
import os
import sys
from collections import defaultdict
from pathlib import Path

import numpy as np
from scipy.stats import beta


REPLICATES = 20000
BATCH = 128
SPECIES = ("goat", "sheep")
STAGES = ("PI", "FST")
BIN_WIDTH = 0.25
DESIGNS = ("length_only", "length_and_chromosome")


def read_rows(path, headers=True):
    with path.open(encoding="utf-8", newline="") as source:
        reader = csv.DictReader if headers else csv.reader
        return list(reader(source, delimiter="\t"))


def write_rows(path, columns, rows):
    with path.open("x", encoding="utf-8", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow(columns)
        writer.writerows(rows)


def observed_inputs(path, destination):
    rows = read_rows(path)
    rows.sort(key=lambda row: row["orthogroup"])
    ids = [row["orthogroup"] for row in rows]
    if len(ids) != len(set(ids)):
        raise ValueError("Duplicate orthogroup IDs")
    for species in SPECIES:
        gene_ids = [row[f"{species}_ncbi_gene_id"] for row in rows]
        if len(gene_ids) != len(set(gene_ids)):
            raise ValueError(f"Duplicate {species} GeneIDs in the strict background")
    lengths = {species: np.array([int(row[f"{species}_gene_body_bp"]) for row in rows]) for species in SPECIES}
    for index, row in enumerate(rows):
        for species in SPECIES:
            expected = int(row[f"{species}_end_1based"]) - int(row[f"{species}_start_1based"]) + 1
            if expected <= 0 or lengths[species][index] != expected:
                raise ValueError(f"Invalid gene length: {species} {row['orthogroup']}")
            if any(int(row[f"{species}_eligible_{stage.lower()}_windows"]) <= 0 for stage in STAGES):
                raise ValueError("Input includes groups outside the common eligible two-stage universe")
    selected = {
        (species, stage): np.array([int(row[f"{species}_selected_{stage.lower()}_windows"]) > 0 for row in rows])
        for species in SPECIES for stage in STAGES
    }
    shared = {stage: selected[("goat", stage)] & selected[("sheep", stage)] for stage in STAGES}
    columns = ("orthogroup", "goat_gene_id", "sheep_gene_id", "goat_gene_body_bp", "sheep_gene_body_bp",
               "goat_PI", "sheep_PI", "goat_FST", "sheep_FST", "shared_PI", "shared_FST")
    write_rows(destination / "observed_gene_sets.tsv", columns,
               ((row["orthogroup"], row["goat_ncbi_gene_id"], row["sheep_ncbi_gene_id"],
                 lengths["goat"][index], lengths["sheep"][index],
                 *(int(selected[(species, stage)][index]) for stage in STAGES for species in SPECIES),
                 *(int(shared[stage][index]) for stage in STAGES)) for index, row in enumerate(rows)))
    chromosomes = {species: [row[f"{species}_chromosome"] for row in rows] for species in SPECIES}
    return rows, lengths, chromosomes, selected, shared


def build_strata(lengths, chromosomes, taxa, selected, use_chromosome):
    bins = [np.floor(np.log2(lengths[species]) / BIN_WIDTH).astype(int) for species in taxa]
    all_keys = list(zip(*bins))
    if use_chromosome:
        all_keys = [key + tuple(chromosomes[species][index] for species in taxa) for index, key in enumerate(all_keys)]
    pools = defaultdict(list)
    for index, key in enumerate(all_keys):
        pools[key].append(index)
    strata = []
    probabilities = np.zeros(len(selected))
    for key, positions in sorted(pools.items()):
        pool = np.asarray(positions)
        wanted = int(selected[pool].sum())
        if wanted:
            strata.append((key, pool, wanted))
            probabilities[pool] = wanted / len(pool)
    if sum(wanted for _, _, wanted in strata) != int(selected.sum()):
        raise ValueError("Length strata do not preserve foreground size")
    return strata, probabilities


def draw_indices(random, strata, draws, candidate_size):
    selected = np.empty((draws, candidate_size), dtype=np.int32)
    start = 0
    for _, pool, wanted in strata:
        if wanted == len(pool):
            indices = pool
        elif wanted == 1:
            indices = pool[random.integers(len(pool), size=(draws, 1))]
        else:
            scores = random.random((draws, len(pool)))
            ranks = np.argpartition(scores, wanted - 1, axis=1)[:, :wanted]
            indices = pool[ranks]
        selected[:, start:start + wanted] = indices
        start += wanted
    if start != candidate_size:
        raise ValueError("Random draw has the wrong size")
    return selected


def test_overlap(test, mode, seed, work, lengths, chromosomes, sides):
    rng = np.random.default_rng(seed)
    use_chromosome = mode == "length_and_chromosome"
    population = len(next(iter(lengths.values())))
    sizes = [int(selection.sum()) for _, _, selection in sides]
    if min(sizes) == 0:
        raise ValueError(f"Empty candidate set for {test}")
    strata = [build_strata(lengths, chromosomes, taxa, selection, use_chromosome)
              for _, taxa, selection in sides]
    expected = float(np.dot(strata[0][1], strata[1][1]))
    observed = int(np.count_nonzero(sides[0][2] & sides[1][2]))
    distribution = np.empty(REPLICATES, dtype=np.int32)
    for start in range(0, REPLICATES, BATCH):
        draws = min(BATCH, REPLICATES - start)
        batch_index = np.arange(draws)[:, None]
        first, second = [draw_indices(rng, detail[0], draws, size) for detail, size in zip(strata, sizes)]
        if start == 0:
            for sample, size in zip((first, second), sizes):
                if np.any(np.diff(np.sort(sample, axis=1), axis=1) == 0) or sample.shape[1] != size:
                    raise ValueError("Detected duplicate in a without-replacement draw")
        status = np.zeros((draws, population), dtype=bool)
        status[batch_index, first] = True
        distribution[start:start + draws] = status[batch_index, second].sum(axis=1)
    mean = float(distribution.mean())
    std = float(distribution.std(ddof=1))
    if abs(mean - expected) > max(1e-8, 6 * std / np.sqrt(REPLICATES)):
        raise ValueError(f"Monte Carlo mean differs from conditional expectation: {test} {mode}")
    exceed = int(np.count_nonzero(distribution >= observed))
    p_value = (1 + exceed) / (REPLICATES + 1)
    ci_upper = 1.0 if exceed == REPLICATES else float(beta.ppf(0.975, exceed + 1, REPLICATES - exceed))
    lower, upper = np.percentile(distribution, [2.5, 97.5])
    write_rows(work / "permutation_null_distributions" / f"{test}_{mode}.tsv",
               ("iteration", "overlap"), enumerate(distribution, 1))

    matches, histograms = [], []
    for (side, taxa, selection), (partitions, probabilities), size in zip(sides, strata, sizes):
        pooled_genes = sum(len(pool) for _, pool, _ in partitions)
        forced = sum(wanted for _, pool, wanted in partitions if wanted == len(pool))
        for species in taxa:
            observed_length = lengths[species][selection]
            observed_log = np.log2(observed_length)
            random_log = np.dot(np.log2(lengths[species]), probabilities) / size
            spread = observed_log.std(ddof=1) if size > 1 else 0
            standardized = (random_log - observed_log.mean()) / spread if spread else float("nan")
            if abs(standardized) >= 0.10:
                raise ValueError(f"Length matching balance exceeded |SMD| 0.10: {test} {mode} {side} {species}")
            edge_values = np.arange(2.0, 7.01, 0.15)
            all_log10 = np.log10(lengths[species])
            edge_values = np.r_[min(edge_values[0] - 0.15, np.min(all_log10) - 0.01), edge_values,
                                max(edge_values[-1] + 0.15, np.max(all_log10) + 0.01)]
            observed_hist = np.histogram(np.log10(observed_length), bins=edge_values)[0]
            expected_hist = np.histogram(all_log10, bins=edge_values, weights=probabilities)[0]
            if observed_hist.sum() != size or not np.isclose(expected_hist.sum(), size):
                raise ValueError("Length histogram does not preserve sample size")
            matches.append((test, mode, side, species, size, len(partitions), pooled_genes, forced, forced / size,
                            float(np.median(observed_length)), float(observed_log.mean()), float(random_log),
                            float(standardized), float(np.max(np.abs(np.cumsum(observed_hist - expected_hist))) / size)))
            histograms.extend((test, mode, side, species, lo, hi, observed_count, expected_count)
                              for lo, hi, observed_count, expected_count in zip(
                                  edge_values[:-1], edge_values[1:], observed_hist, expected_hist))
    result = (test, mode, population, *sizes, observed, REPLICATES, seed, mean, float(np.median(distribution)),
              std, int(distribution.min()), int(distribution.max()), lower, upper, expected, observed / mean if mean else float("nan"),
              exceed, p_value, ci_upper)
    return result, matches, histograms


def adjust_bh(values):
    order = sorted(range(len(values)), key=values.__getitem__)
    output = [0.0] * len(values)
    running = 1.0
    for rank, index in reversed(list(enumerate(order, 1))):
        running = min(running, values[index] * len(values) / rank)
        output[index] = running
    return output


def main(work, destination):
    destination.mkdir(exist_ok=False)
    (destination / "permutation_null_distributions").mkdir()
    source = work
    rows, lengths, chromosomes, selected, shared = observed_inputs(source, destination)
    tests = {
        stage: [(species, (species,), selected[species, stage]) for species in SPECIES] for stage in STAGES
    }
    tests["PI_vs_FST_shared"] = [(stage, SPECIES, shared[stage]) for stage in STAGES]
    results, matches, histograms = [], [], []
    for index, (test, sides) in enumerate(tests.items()):
        for mode_index, mode in enumerate(DESIGNS):
            result, balance, histogram = test_overlap(test, mode, 2026111800 + 10 * index + mode_index,
                                                      destination, lengths, chromosomes, sides)
            results.append(result)
            matches.extend(balance)
            histograms.extend(histogram)
            print(f"{test} {mode}: observed={result[5]}, null mean={result[8]:.3f}, p={result[-2]:.6g}", flush=True)
    all_adjusted = adjust_bh([row[-2] for row in results])
    columns = ("test", "matching", "eligible_background", "first_set_size", "second_set_size", "observed_overlap",
               "permutations", "seed", "null_mean", "null_median", "null_sd", "null_min", "null_max", "null_p025",
               "null_p975", "analytical_null_mean", "fold_enrichment", "at_least_observed", "p_empirical",
               "mc_tail_95pct_upper", "q_BH_all_six")
    write_rows(destination / "length_matched_overlap_results.tsv", columns,
               (row + (adjusted,) for row, adjusted in zip(results, all_adjusted)))
    write_rows(destination / "matching_diagnostics.tsv",
               ("test", "matching", "sampled_set", "length_species", "candidate_size", "occupied_strata",
                "matching_pool_genes", "forced_genes", "forced_fraction", "observed_median_bp", "observed_mean_log2_bp",
                "expected_random_mean_log2_bp", "standardized_mean_difference_log2_bp", "max_binned_cdf_difference"),
               matches)
    write_rows(destination / "length_histograms.tsv", ("test", "matching", "sampled_set", "length_species",
               "bin_log10_min", "bin_log10_max", "observed_genes", "expected_random_genes"), histograms)
    receipt = {
        "background": str(source), "background_groups": len(rows),
        "background_sha256": hashlib.sha256(source.read_bytes()).hexdigest(), "replicates_per_test": REPLICATES,
        "log2_length_bin_width": BIN_WIDTH, "statistic": "intersection size of orthogroup IDs",
        "conditional_null": "independent uniform sampling without replacement within each candidate stratum",
        "same_stage_sets": "separate goat and sheep selected sets using their own lengths",
        "cross_stage_sets": "shared PI and shared FST sets using joint goat/sheep length strata",
        "sensitivity": "exact chromosome within the identical length bin, or both chromosomes for the cross-stage test",
        "status": "PASS",
    }
    (destination / "validation.json").write_text(json.dumps(receipt, indent=2) + "\n", encoding="utf-8")


if __name__ == "__main__":
    import argparse
    parser = argparse.ArgumentParser(description="Matched cross-species overlap tests")
    parser.add_argument("background", type=Path)
    parser.add_argument("out", type=Path)
    parser.add_argument("--replicates", type=int, default=REPLICATES)
    args = parser.parse_args()
    if args.replicates < 2:
        parser.error("At least two replicates are required")
    REPLICATES = args.replicates
    main(args.background, args.out)
