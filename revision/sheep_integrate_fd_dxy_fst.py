#!/usr/bin/env python3
"""Integrate sheep fd continuity, relative dXY/FST, and selection strata."""

from collections import defaultdict

import numpy as np
import pandas as pd
from project_paths import matplotlib_cache, project_root

matplotlib_cache()
import matplotlib.pyplot as plt
from scipy.stats import kruskal


BASE = project_root()
ROOT = BASE / "population/sheep_introgression"
OUT = ROOT / "completed_sheep_analysis"
FD_GENE = OUT / "all_ortholog_genes_fd_robustness_continuity.tsv.gz"
WINDOWS = ROOT / "window_50kb_step25kb_fd_dxy_fst.tsv.gz"
N_PERM = 20_000
RNG = np.random.default_rng(20260827)

fd_genes = pd.read_csv(FD_GENE, sep="\t")
windows_all = pd.read_csv(WINDOWS, sep="\t")
fd_threshold_frame = pd.read_csv(OUT / "fd_thresholds_region_counts.tsv", sep="\t")
p3s = sorted(fd_genes.P3.unique())


def merge_intervals(intervals):
    merged = []
    for start, end in sorted(intervals):
        if not merged or start > merged[-1][1] + 1:
            merged.append([start, end])
        else:
            merged[-1][1] = max(merged[-1][1], end)
    return merged


candidate_intervals = defaultdict(list)
one_taxon = fd_genes[fd_genes.P3.eq(p3s[0])]
for row in one_taxon[one_taxon.selection_statistic_support.ne("background")].itertuples():
    if row.selection_statistic_support in {"PI_only", "PI_and_FST"}:
        candidate_intervals[("domestication", int(row.chrom))].append((row.proximal_start, row.proximal_end))
    if row.selection_statistic_support in {"FST_only", "PI_and_FST"}:
        candidate_intervals[("improvement", int(row.chrom))].append((row.proximal_start, row.proximal_end))
candidate_intervals = {key: merge_intervals(value) for key, value in candidate_intervals.items()}


def interval_overlap_mask(frame, stage):
    result = pd.Series(False, index=frame.index)
    for chrom, group in frame.groupby("chrom"):
        intervals = candidate_intervals.get((stage, int(chrom)), [])
        if not intervals:
            continue
        starts = group.start.to_numpy()
        ends = group.end.to_numpy()
        interval_starts = np.fromiter((x[0] for x in intervals), dtype=np.int64)
        interval_ends = np.fromiter((x[1] for x in intervals), dtype=np.int64)
        previous_interval = np.searchsorted(interval_starts, ends, side="right") - 1
        mask = previous_interval >= 0
        valid = previous_interval[mask]
        mask[mask] = interval_ends[valid] >= starts[mask]
        result.loc[group.index] = mask
    return result


gene_dxy_rows = []
window_summary_rows = []
threshold_rows = []
joint_windows = {}
for p3 in p3s:
    fd5 = float(fd_threshold_frame.loc[
        fd_threshold_frame.P3.eq(p3) & fd_threshold_frame.fd_tail.eq("top5%"), "fd_threshold"
    ].iloc[0])
    fd1 = float(fd_threshold_frame.loc[
        fd_threshold_frame.P3.eq(p3) & fd_threshold_frame.fd_tail.eq("top1%"), "fd_threshold"
    ].iloc[0])
    frame = windows_all[
        windows_all.P3.eq(p3)
        & windows_all.n_fd_sites.ge(100)
        & np.isfinite(windows_all.fd)
        & windows_all.n_retained_callable_snps.ge(100)
        & np.isfinite(windows_all.dxy_per_bp_retained_snp_vcf)
    ].copy()
    joint_windows[p3] = frame
    dxy5 = float(frame.dxy_per_bp_retained_snp_vcf.quantile(0.05))
    dxy1 = float(frame.dxy_per_bp_retained_snp_vcf.quantile(0.01))
    threshold_rows.append(
        {"P3": p3, "fd_top5_threshold": fd5, "fd_top1_threshold": fd1,
         "relative_dxy_bottom5_threshold": dxy5, "relative_dxy_bottom1_threshold": dxy1,
         "n_joint_windows": len(frame)}
    )
    by_chr = {}
    for chrom, group in frame.groupby("chrom"):
        group = group.sort_values("start").reset_index(drop=True)
        by_chr[int(chrom)] = (
            group,
            group.start.to_numpy(),
            group.end.to_numpy(),
        )
    genes = fd_genes[fd_genes.P3.eq(p3)]
    for row in genes.itertuples():
        window_index = by_chr.get(int(row.chrom))
        if window_index is None:
            overlap = pd.DataFrame()
        else:
            chrom_windows, window_starts, window_ends = window_index
            left = int(np.searchsorted(window_ends, row.proximal_start, side="left"))
            right = int(np.searchsorted(window_starts, row.proximal_end, side="right"))
            overlap = chrom_windows.iloc[left:right]
        gene_dxy_rows.append(
            {"P3": p3, "orthogroup": row.orthogroup, "n_overlapping_dxy_windows": len(overlap),
             "mean_dxy_per_bp": float(overlap.dxy_per_bp_retained_snp_vcf.mean()) if len(overlap) else np.nan,
             "median_dxy_per_bp": float(overlap.dxy_per_bp_retained_snp_vcf.median()) if len(overlap) else np.nan,
             "min_dxy_per_bp": float(overlap.dxy_per_bp_retained_snp_vcf.min()) if len(overlap) else np.nan,
             "mean_hudson_fst": float(overlap.hudson_fst.mean()) if len(overlap) else np.nan,
             "median_hudson_fst": float(overlap.hudson_fst.median()) if len(overlap) else np.nan}
        )
    groups = {
        "genome_wide_background": pd.Series(True, index=frame.index),
        "top5_fd_windows": frame.fd >= fd5,
        "top1_fd_windows": frame.fd >= fd1,
        "domestication_candidate_windows": interval_overlap_mask(frame, "domestication"),
        "improvement_candidate_windows": interval_overlap_mask(frame, "improvement"),
    }
    for label, mask in groups.items():
        values = frame[mask]
        window_summary_rows.append(
            {"P3": p3, "window_group": label, "n_windows": len(values),
             "mean_dxy_per_bp": values.dxy_per_bp_retained_snp_vcf.mean(),
             "median_dxy_per_bp": values.dxy_per_bp_retained_snp_vcf.median(),
             "q25_dxy_per_bp": values.dxy_per_bp_retained_snp_vcf.quantile(0.25),
             "q75_dxy_per_bp": values.dxy_per_bp_retained_snp_vcf.quantile(0.75),
             "mean_hudson_fst": values.hudson_fst.mean(),
             "median_hudson_fst": values.hudson_fst.median(),
             "proportion_bottom5_dxy": (values.dxy_per_bp_retained_snp_vcf <= dxy5).mean(),
             "proportion_bottom1_dxy": (values.dxy_per_bp_retained_snp_vcf <= dxy1).mean()}
        )

gene_dxy = pd.DataFrame(gene_dxy_rows)
pd.DataFrame(window_summary_rows).to_csv(OUT / "dxy_fst_window_group_summary.tsv", sep="\t", index=False)
pd.DataFrame(threshold_rows).to_csv(OUT / "joint_window_thresholds.tsv", sep="\t", index=False)

master = fd_genes.merge(gene_dxy, on=["P3", "orthogroup"], how="left")
master["dxy_comparison"] = "Domestic_TableS1_vs_P3"
master["dxy_measurement_status"] = "relative_MAF0.05_variant_only_not_absolute_callable_sites_dxy"
master["gene_mean_dxy_bottom5"] = False
master["gene_mean_dxy_bottom1"] = False
master["joint_fd_dxy_class"] = ""
for p3 in p3s:
    mask = master.P3.eq(p3)
    all_gene_values = master.loc[mask, "mean_dxy_per_bp"].dropna()
    dxy5, dxy1 = all_gene_values.quantile(0.05), all_gene_values.quantile(0.01)
    master.loc[mask, "gene_mean_dxy_bottom5"] = master.loc[mask, "mean_dxy_per_bp"] <= dxy5
    master.loc[mask, "gene_mean_dxy_bottom1"] = master.loc[mask, "mean_dxy_per_bp"] <= dxy1
    high = master.loc[mask, "top5_n_windows"] > 0
    low = master.loc[mask, "gene_mean_dxy_bottom5"]
    labels = np.select(
        [high & low, high & ~low, ~high & low],
        ["high_fd_and_low_relative_dxy", "high_fd_and_normal_relative_dxy", "low_fd_and_low_relative_dxy"],
        default="background_like",
    )
    master.loc[mask, "joint_fd_dxy_class"] = labels

candidate_master = master[master.selection_statistic_support.ne("background")].copy()
candidate_master.to_csv(OUT / "sheep_candidate_gene_master.tsv", sep="\t", index=False)
master.to_csv(OUT / "sheep_all_ortholog_gene_master.tsv.gz", sep="\t", index=False)

# Conditional matched tests among high-fd genes.
base = master[master.P3.eq(p3s[0])][["orthogroup", "chrom", "proximal_length_bp"]].copy()
base["length_bin"] = pd.qcut(base.proximal_length_bp.rank(method="first"), 10, labels=False)
stratum = dict(zip(base.orthogroup, zip(base.chrom, base.length_bin)))
tests = []
for p3 in p3s:
    frame = master[master.P3.eq(p3)].set_index("orthogroup")
    for statistic, stage, categories in (
        ("PI", "domestication", {"PI_only", "PI_and_FST"}),
        ("FST", "improvement", {"FST_only", "PI_and_FST"}),
    ):
        stage_genes = set(frame.index[frame.selection_statistic_support.isin(categories)])
        for tail in (5, 1):
            eligible = set(frame.index[
                (frame[f"top{tail}_n_windows"] > 0) & np.isfinite(frame.mean_dxy_per_bp)
            ])
            candidates = stage_genes & eligible
            pools = defaultdict(list)
            for og in sorted(eligible):
                pools[stratum[og]].append(og)
            counts = defaultdict(int)
            for og in sorted(candidates):
                counts[stratum[og]] += 1
            canonical_ogs = sorted(eligible)
            og_to_index = {og: index for index, og in enumerate(canonical_ogs)}
            candidate_ogs = sorted(candidates)
            candidate_indices = np.fromiter(
                (og_to_index[og] for og in candidate_ogs), dtype=np.int32
            )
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
            for metric, alternative in (("mean_dxy_per_bp", "depletion"), ("gene_mean_dxy_bottom5", "enrichment")):
                if not candidate_ogs:
                    continue
                value_array = frame[metric].astype(float).reindex(canonical_ogs).to_numpy()
                observed = float(value_array[candidate_indices].mean())
                null = value_array[draw_indices].mean(axis=1)
                pvalue = (
                    (1 + int((null <= observed).sum())) / (N_PERM + 1)
                    if alternative == "depletion" else
                    (1 + int((null >= observed).sum())) / (N_PERM + 1)
                )
                null_mean, null_sd = float(null.mean()), float(null.std(ddof=1))
                tests.append(
                    {"P3": p3, "selection_statistic": statistic, "biological_stage": stage,
                     "fd_tail": f"top{tail}%", "test_metric": metric,
                     "n_high_fd_candidate_genes": len(candidate_ogs), "observed": observed,
                     "matched_null_mean": null_mean,
                     "fold_vs_null": observed / null_mean if null_mean else np.nan,
                     "permutation_z": (observed - null_mean) / null_sd if null_sd else np.nan,
                     "alternative": alternative, "permutation_p": pvalue, "permutations": N_PERM}
                )

test_frame = pd.DataFrame(tests)
pvalues = test_frame.permutation_p.to_numpy()
order = np.argsort(pvalues)
ranked = pvalues[order] * len(pvalues) / np.arange(1, len(pvalues) + 1)
ranked = np.minimum.accumulate(ranked[::-1])[::-1]
adjusted = np.empty(len(pvalues))
adjusted[order] = np.minimum(ranked, 1)
test_frame["BH_FDR"] = adjusted
test_frame.to_csv(OUT / "high_fd_candidate_low_relative_dxy_matched_tests.tsv", sep="\t", index=False)

categories = ["PI_only", "FST_only", "PI_and_FST"]
descriptions, comparisons = [], []
for p3, frame in candidate_master.groupby("P3"):
    for category, group in frame.groupby("selection_statistic_support"):
        stage = {
            "PI_only": "domestication", "FST_only": "improvement",
            "PI_and_FST": "domestication_and_improvement",
        }[category]
        descriptions.append(
            {"P3": p3, "selection_statistic_support": category,
             "biological_stage_support": stage, "n_genes": group.orthogroup.nunique(),
             "median_max_fd": group.max_fd.median(), "median_mean_fd": group.mean_fd.median(),
             "mean_top5_window_proportion": group.top5_window_proportion.mean(),
             "median_relative_dxy_per_bp": group.mean_dxy_per_bp.median(),
             "median_hudson_fst": group.mean_hudson_fst.median()}
        )
    for metric in ["max_fd", "mean_fd", "top5_window_proportion", "mean_dxy_per_bp", "mean_hudson_fst"]:
        arrays = [frame.loc[frame.selection_statistic_support.eq(category), metric].dropna().to_numpy() for category in categories]
        if all(len(array) for array in arrays):
            statistic, pvalue = kruskal(*arrays)
            comparisons.append(
                {"P3": p3, "metric": metric, "test": "Kruskal-Wallis",
                 "groups_compared": "PI_only;FST_only;PI_and_FST",
                 "statistic": statistic, "p_value": pvalue}
            )
pd.DataFrame(descriptions).to_csv(OUT / "selection_statistic_stage_fd_dxy_summary.tsv", sep="\t", index=False)
pd.DataFrame(comparisons).to_csv(OUT / "selection_statistic_stage_comparison_tests.tsv", sep="\t", index=False)

# One long table combining genome-wide D and all candidate fd enrichment tests.
d = pd.read_csv(ROOT / "genomewide_polarized_D.tsv", sep="\t")
enrichment = pd.read_csv(OUT / "fd_matched_permutation_enrichment.tsv", sep="\t")
d.merge(enrichment, on="P3", how="right", validate="one_to_many").to_csv(
    OUT / "wild_ovis_D_candidate_enrichment_master.tsv", sep="\t", index=False
)

# Explicit definition and input-availability audits.
raw = pd.read_csv(BASE / "population/ortholog_enrichment/shared_selected_orthogroups.tsv", sep="\t")
one = candidate_master[candidate_master.P3.eq(p3s[0])]
definition_rows = []
for statistic, stage, supports, definition in (
    ("PI", "domestication", {"PI_only", "PI_and_FST"}, "domestic sheep versus Asiatic mouflon PI-ratio candidate set"),
    ("FST", "improvement", {"FST_only", "PI_and_FST"}, "improved versus native domestic-sheep FST candidate set"),
):
    definition_rows.append(
        {"selection_statistic": statistic, "biological_stage": stage,
         "raw_shared_orthogroups": raw.loc[raw.stage.eq(statistic), "orthogroup"].nunique(),
         "strict_one_to_one_autosomal_coordinate_mapped_genes": one.loc[
             one.selection_statistic_support.isin(supports), "orthogroup"
         ].nunique(), "definition": definition}
    )
pd.DataFrame(definition_rows).to_csv(
    OUT / "candidate_statistic_biological_stage_definition_audit.tsv", sep="\t", index=False
)

# Simple diagnostics.
plot = enrichment[(enrichment.fd_tail.eq("top5%")) & (enrichment.test_metric.eq("any_high_fd_overlap"))]
fig, ax = plt.subplots(figsize=(10, 4.8))
x = np.arange(len(p3s)); width = 0.36
for j, (statistic, label, color) in enumerate([
    ("PI", "PI / domestication", "#0072B2"), ("FST", "FST / improvement", "#E69F00")
]):
    values = [plot.loc[plot.P3.eq(p3) & plot.selection_statistic.eq(statistic), "fold_vs_null"].iloc[0] for p3 in p3s]
    bars = ax.bar(x + (j - 0.5) * width, values, width, label=label, color=color)
    for bar, p3 in zip(bars, p3s):
        fdr = plot.loc[plot.P3.eq(p3) & plot.selection_statistic.eq(statistic), "BH_FDR"].iloc[0]
        if fdr < 0.05:
            ax.text(bar.get_x() + bar.get_width() / 2, bar.get_height() + 0.04, "*", ha="center")
ax.axhline(1, color="black", lw=0.8)
ax.set_xticks(x, [p3.replace("_", "\n") for p3 in p3s])
ax.set_ylabel("Observed / chromosome-length matched null")
ax.legend(frameon=False)
fig.tight_layout()
fig.savefig(OUT / "fd_enrichment_robustness.pdf")
fig.savefig(OUT / "fd_enrichment_robustness.png", dpi=300)
plt.close(fig)

fig, ax = plt.subplots(figsize=(8, 4.5))
dplot = d.set_index("P3").loc[p3s]
ax.errorbar(np.arange(len(p3s)), dplot.D, yerr=dplot.jackknife_SE, fmt="o", color="#0072B2", capsize=3)
ax.axhline(0, color="black", lw=0.8)
ax.set_xticks(np.arange(len(p3s)), [p3.replace("_", "\n") for p3 in p3s])
ax.set_ylabel("Polarized D ± jackknife SE")
fig.tight_layout()
fig.savefig(OUT / "wild_ovis_genomewide_D.pdf")
fig.savefig(OUT / "wild_ovis_genomewide_D.png", dpi=300)
plt.close(fig)

print(pd.DataFrame(window_summary_rows).to_string(index=False))
print(test_frame.to_string(index=False))
