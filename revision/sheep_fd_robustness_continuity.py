#!/usr/bin/env python3
"""Summarize sheep local fd robustness, continuity, and matched enrichment."""

from collections import defaultdict

import csv

import numpy as np
import pandas as pd

from project_paths import project_root

BASE = project_root()
ROOT = BASE / "population/sheep_introgression"
OUT = ROOT / "completed_sheep_analysis"
OUT.mkdir(parents=True, exist_ok=True)
N_PERM = 20_000
RNG = np.random.default_rng(20260826)


def ortholog_map():
    counts, genes = defaultdict(int), {}
    with (BASE / "extracted_tables/Table_S5.tsv").open() as handle:
        rows = list(csv.reader(handle, delimiter="\t"))[3:]
    for row in rows:
        row += [""] * (8 - len(row))
        goat_og, sheep_og, sheep_gene = row[2].strip(), row[6].strip(), row[7].strip()
        if goat_og and goat_og == sheep_og:
            counts[goat_og] += 1
            if sheep_gene:
                genes[goat_og] = sheep_gene
    return {og: genes[og] for og, n in counts.items() if n == 1 and og in genes}


coords = {}
with (BASE / "new.sheep.protein.coding.gene.region").open() as handle:
    for line in handle:
        chrom, start, end, gene = line.rstrip().split("\t")[:4]
        if chrom.isdigit() and 1 <= int(chrom) <= 26:
            coords[gene] = (int(chrom), int(start), int(end))
universe = {og: gene for og, gene in ortholog_map().items() if gene in coords}

selected = defaultdict(set)
with (BASE / "population/ortholog_enrichment/shared_selected_orthogroups.tsv").open() as handle:
    for row in csv.DictReader(handle, delimiter="\t"):
        if row["orthogroup"] in universe:
            selected[row["stage"]].add(row["orthogroup"])

fd = pd.read_csv(ROOT / "window_50kb_step25kb_fd.tsv.gz", sep="\t")
fd = fd[(fd.n_sites >= 100) & np.isfinite(fd.fd)].copy()
p3s = sorted(fd.P3.unique())


def merge_high(frame):
    regions = []
    for chrom, group in frame.sort_values(["chrom", "start"]).groupby("chrom"):
        current = None
        n_windows = 0
        max_fd = -np.inf
        for row in group.itertuples():
            if current is None or row.start > current[1] + 1:
                if current is not None:
                    regions.append((int(chrom), current[0], current[1], n_windows, max_fd))
                current, n_windows, max_fd = [int(row.start), int(row.end)], 1, float(row.fd)
            else:
                current[1] = max(current[1], int(row.end))
                n_windows += 1
                max_fd = max(max_fd, float(row.fd))
        if current is not None:
            regions.append((int(chrom), current[0], current[1], n_windows, max_fd))
    return regions


metric_rows, region_rows, threshold_rows = [], [], []
for p3 in p3s:
    sub = fd[fd.P3.eq(p3)]
    thresholds = {5: float(sub.fd.quantile(0.95)), 1: float(sub.fd.quantile(0.99))}
    windows_by_chr = {}
    for chrom, group in sub.groupby("chrom"):
        group = group.sort_values("start").reset_index(drop=True)
        windows_by_chr[int(chrom)] = (
            group,
            group.start.to_numpy(),
            group.end.to_numpy(),
        )
    regions_by_tail_chr = {}
    for tail, threshold in thresholds.items():
        high = sub[sub.fd >= threshold]
        regions = merge_high(high)
        regions_by_tail_chr[tail] = defaultdict(list)
        for chrom, start, end, n_windows, max_fd in regions:
            regions_by_tail_chr[tail][chrom].append((start, end, n_windows, max_fd))
            region_rows.append(
                {"P3": p3, "fd_tail": f"top{tail}%", "chrom": chrom,
                 "start": start, "end": end, "region_length_bp": end - start + 1,
                 "n_high_fd_windows": n_windows, "max_fd": max_fd}
            )
        threshold_rows.append(
            {"P3": p3, "fd_tail": f"top{tail}%", "fd_threshold": threshold,
             "n_high_windows": len(high), "n_merged_regions": len(regions)}
        )

    # Both sliding windows and merged regions are coordinate sorted.  Binary
    # searches reduce gene-overlap lookup from a full chromosome scan per gene
    # to a small local slice.
    region_indexes = {}
    for tail in thresholds:
        region_indexes[tail] = {}
        for chrom, regions in regions_by_tail_chr[tail].items():
            region_indexes[tail][chrom] = (
                regions,
                np.fromiter((r[0] for r in regions), dtype=np.int64),
                np.fromiter((r[1] for r in regions), dtype=np.int64),
            )

    for og, gene in universe.items():
        chrom, gene_start, gene_end = coords[gene]
        proximal_start, proximal_end = max(1, gene_start - 3000), gene_end + 3000
        length = proximal_end - proximal_start + 1
        window_index = windows_by_chr.get(chrom)
        if window_index is None:
            overlap = pd.DataFrame()
        else:
            chrom_windows, window_starts, window_ends = window_index
            left = int(np.searchsorted(window_ends, proximal_start, side="left"))
            right = int(np.searchsorted(window_starts, proximal_end, side="right"))
            overlap = chrom_windows.iloc[left:right]
        row = {
            "P3": p3, "orthogroup": og, "sheep_gene": gene, "chrom": chrom,
            "gene_start": gene_start, "gene_end": gene_end,
            "proximal_start": proximal_start, "proximal_end": proximal_end,
            "proximal_length_bp": length, "n_overlapping_fd_windows": len(overlap),
            "max_fd": float(overlap.fd.max()) if len(overlap) else np.nan,
            "mean_fd": float(overlap.fd.mean()) if len(overlap) else np.nan,
            "median_fd": float(overlap.fd.median()) if len(overlap) else np.nan,
        }
        for tail, threshold in thresholds.items():
            high_overlap = overlap[overlap.fd >= threshold] if len(overlap) else overlap
            region_index = region_indexes[tail].get(chrom)
            if region_index is None:
                regions = []
            else:
                all_regions, region_starts, region_ends = region_index
                left = int(np.searchsorted(region_ends, proximal_start, side="left"))
                right = int(np.searchsorted(region_starts, proximal_end, side="right"))
                regions = all_regions[left:right]
            covered = [(max(proximal_start, r[0]), min(proximal_end, r[1])) for r in regions]
            covered_bp = sum(end - start + 1 for start, end in covered)
            prefix = f"top{tail}"
            row[f"{prefix}_n_windows"] = len(high_overlap)
            row[f"{prefix}_window_proportion"] = len(high_overlap) / len(overlap) if len(overlap) else np.nan
            row[f"{prefix}_n_contiguous_regions"] = len(regions)
            row[f"{prefix}_max_contiguous_region_length_bp"] = max(
                (r[1] - r[0] + 1 for r in regions), default=0
            )
            row[f"{prefix}_total_contiguous_region_length_bp"] = sum(r[1] - r[0] + 1 for r in regions)
            row[f"{prefix}_proximal_covered_bp"] = covered_bp
            row[f"{prefix}_proximal_covered_proportion"] = covered_bp / length
        in_pi, in_fst = og in selected["PI"], og in selected["FST"]
        row["selection_statistic_support"] = (
            "PI_and_FST" if in_pi and in_fst else "PI_only" if in_pi else
            "FST_only" if in_fst else "background"
        )
        row["biological_stage_support"] = (
            "domestication_and_improvement" if in_pi and in_fst else
            "domestication" if in_pi else "improvement" if in_fst else "background"
        )
        metric_rows.append(row)

metrics = pd.DataFrame(metric_rows)
metrics.to_csv(OUT / "all_ortholog_genes_fd_robustness_continuity.tsv.gz", sep="\t", index=False)
candidates = metrics[metrics.selection_statistic_support.ne("background")].copy()
candidates.to_csv(OUT / "candidate_genes_fd_robustness_continuity.tsv", sep="\t", index=False)
pd.DataFrame(region_rows).to_csv(OUT / "merged_high_fd_regions.tsv", sep="\t", index=False)
pd.DataFrame(threshold_rows).to_csv(OUT / "fd_thresholds_region_counts.tsv", sep="\t", index=False)

# Exact chromosome + proximal-length-decile matching.
base = metrics[metrics.P3.eq(p3s[0])][["orthogroup", "chrom", "proximal_length_bp"]].copy()
base["length_bin"] = pd.qcut(base.proximal_length_bp.rank(method="first"), 10, labels=False)
stratum = dict(zip(base.orthogroup, zip(base.chrom, base.length_bin)))
pools = defaultdict(list)
for og, value in stratum.items():
    pools[value].append(og)
for value in pools:
    pools[value] = sorted(pools[value])

tests = []
stage_for_statistic = {"PI": "domestication", "FST": "improvement"}
canonical_ogs = sorted(universe)
og_to_index = {og: index for index, og in enumerate(canonical_ogs)}

# Candidate membership and matching strata do not change among P3 taxa or fd
# metrics.  Generate each statistic's exact matched draw once and reuse it for
# all 24 summaries, rather than repeating the same expensive random sampling.
for statistic in ("PI", "FST"):
    candidate_set = selected[statistic] & set(canonical_ogs)
    candidate_ogs = sorted(candidate_set)
    candidate_indices = np.fromiter((og_to_index[og] for og in candidate_ogs), dtype=np.int32)
    counts = defaultdict(int)
    for og in candidate_ogs:
        counts[stratum[og]] += 1

    draw_indices = np.empty((N_PERM, len(candidate_ogs)), dtype=np.int32)
    column = 0
    for stratum_value, n in sorted(counts.items()):
        pool_indices = np.fromiter(
            (og_to_index[og] for og in pools[stratum_value]), dtype=np.int32
        )
        for low in range(0, N_PERM, 1000):
            high = min(low + 1000, N_PERM)
            keys = RNG.random((high - low, len(pool_indices)))
            local = np.argpartition(keys, n - 1, axis=1)[:, :n]
            draw_indices[low:high, column:column + n] = pool_indices[local]
        column += n

    for p3 in p3s:
        frame = metrics[metrics.P3.eq(p3)].set_index("orthogroup").reindex(canonical_ogs)
        for tail in (5, 1):
            values_by_metric = {
                "any_high_fd_overlap": (frame[f"top{tail}_n_windows"] > 0).astype(float),
                "high_fd_window_proportion": frame[f"top{tail}_window_proportion"].fillna(0).astype(float),
            }
            for test_metric, values in values_by_metric.items():
                value_array = values.to_numpy()
                observed = float(value_array[candidate_indices].mean())
                null = value_array[draw_indices].mean(axis=1)
                null_mean, null_sd = float(null.mean()), float(null.std(ddof=1))
                tests.append(
                    {"P3": p3, "selection_statistic": statistic,
                     "biological_stage": stage_for_statistic[statistic],
                     "fd_tail": f"top{tail}%", "test_metric": test_metric,
                     "n_candidate_genes": len(candidate_set), "observed": observed,
                     "matched_null_mean": null_mean,
                     "fold_vs_null": observed / null_mean if null_mean else np.nan,
                     "permutation_z": (observed - null_mean) / null_sd if null_sd else np.nan,
                     "permutation_p_enrichment": (1 + int((null >= observed).sum())) / (N_PERM + 1),
                     "permutations": N_PERM}
                )

test_frame = pd.DataFrame(tests)
pvalues = test_frame.permutation_p_enrichment.to_numpy()
order = np.argsort(pvalues)
ranked = pvalues[order] * len(pvalues) / np.arange(1, len(pvalues) + 1)
ranked = np.minimum.accumulate(ranked[::-1])[::-1]
adjusted = np.empty(len(pvalues))
adjusted[order] = np.minimum(ranked, 1)
test_frame["BH_FDR"] = adjusted
test_frame.to_csv(OUT / "fd_matched_permutation_enrichment.tsv", sep="\t", index=False)

print(f"universe={len(universe):,}; PI={len(selected['PI'])}; FST={len(selected['FST'])}; candidate union={candidates.orthogroup.nunique()}")
print(test_frame.to_string(index=False))
