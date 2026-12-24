#!/usr/bin/env python3
"""Summarize local fd robustness, continuity, and matched enrichment."""

from collections import defaultdict
import csv

import numpy as np
import pandas as pd
from project_paths import matplotlib_cache, project_root

matplotlib_cache()
import matplotlib.pyplot as plt

BASE = project_root()
ROOT = BASE / "population/goat_introgression"
OUT = ROOT / "completed_goat_analysis"
OUT.mkdir(parents=True, exist_ok=True)
N_PERM = 20_000
RNG = np.random.default_rng(20260824)


def ortholog_map():
    counts, genes = defaultdict(int), {}
    with open(BASE / "extracted_tables/Table_S5.tsv") as h:
        rows = list(csv.reader(h, delimiter="\t"))[3:]
    for r in rows:
        r += [""] * (8-len(r))
        og, gene, sog = r[2].strip(), r[3].strip(), r[6].strip()
        if og and og == sog:
            counts[og] += 1
            if gene: genes[og] = gene
    return {og: genes[og] for og, n in counts.items() if n == 1 and og in genes}


coords = {}
with open(BASE / "new.goat.protein.coding.gene.region") as h:
    for line in h:
        chrom, start, end, gene = line.rstrip().split("\t")[:4]
        if chrom.isdigit() and 1 <= int(chrom) <= 29:
            coords[gene] = (int(chrom), int(start), int(end))
universe = {og: gene for og, gene in ortholog_map().items() if gene in coords}

selected = defaultdict(set)
with open(BASE / "population/ortholog_enrichment/shared_selected_orthogroups.tsv") as h:
    for r in csv.DictReader(h, delimiter="\t"):
        if r["orthogroup"] in universe: selected[r["stage"]].add(r["orthogroup"])

fd = pd.read_csv(ROOT / "window_50kb_step25kb_fd.tsv.gz", sep="\t")
fd = fd[(fd.n_sites >= 100) & np.isfinite(fd.fd)].copy()
p3s = list(fd.P3.drop_duplicates())


def merge_high(x):
    regions = []
    for chrom, g in x.sort_values(["chrom", "start"]).groupby("chrom"):
        cur = None
        nwin = 0
        maxfd = -np.inf
        for r in g.itertuples():
            if cur is None or r.start > cur[1] + 1:
                if cur is not None: regions.append((int(chrom), cur[0], cur[1], nwin, maxfd))
                cur, nwin, maxfd = [int(r.start), int(r.end)], 1, float(r.fd)
            else:
                cur[1] = max(cur[1], int(r.end)); nwin += 1; maxfd = max(maxfd, float(r.fd))
        if cur is not None: regions.append((int(chrom), cur[0], cur[1], nwin, maxfd))
    return regions


metrics = []
region_rows = []
threshold_rows = []
for p3 in p3s:
    sub = fd[fd.P3 == p3]
    thresholds = {5: float(sub.fd.quantile(.95)), 1: float(sub.fd.quantile(.99))}
    win_chr = {int(c): x.sort_values("start") for c, x in sub.groupby("chrom")}
    region_by_tail_chr = {}
    for tail, threshold in thresholds.items():
        high = sub[sub.fd >= threshold]
        regs = merge_high(high)
        region_by_tail_chr[tail] = defaultdict(list)
        for chrom, start, end, nwin, maxfd in regs:
            region_by_tail_chr[tail][chrom].append((start, end, nwin, maxfd))
            region_rows.append({"P3": p3, "fd_tail": f"top{tail}%", "chrom": chrom,
                                "start": start, "end": end, "region_length_bp": end-start+1,
                                "n_high_fd_windows": nwin, "max_fd": maxfd})
        threshold_rows.append({"P3": p3, "fd_tail": f"top{tail}%", "fd_threshold": threshold,
                               "n_high_windows": len(high), "n_merged_regions": len(regs)})

    for og, gene in universe.items():
        chrom, gene_start0, gene_end0 = coords[gene]
        start, end = max(1, gene_start0-3000), gene_end0+3000
        length = end-start+1
        w = win_chr.get(chrom)
        ov = w[(w.start <= end) & (w.end >= start)] if w is not None else pd.DataFrame()
        row = {"P3": p3, "orthogroup": og, "goat_gene": gene, "chrom": chrom,
               "gene_start": gene_start0, "gene_end": gene_end0,
               "proximal_start": start, "proximal_end": end, "proximal_length_bp": length,
               "n_overlapping_fd_windows": len(ov),
               "max_fd": float(ov.fd.max()) if len(ov) else np.nan,
               "mean_fd": float(ov.fd.mean()) if len(ov) else np.nan,
               "median_fd": float(ov.fd.median()) if len(ov) else np.nan}
        for tail, threshold in thresholds.items():
            high_ov = ov[ov.fd >= threshold] if len(ov) else ov
            regs = [r for r in region_by_tail_chr[tail][chrom] if r[0] <= end and r[1] >= start]
            covered_intervals = [(max(start, r[0]), min(end, r[1])) for r in regs]
            covered_bp = sum(b-a+1 for a, b in covered_intervals)
            prefix = f"top{tail}"
            row[f"{prefix}_n_windows"] = len(high_ov)
            row[f"{prefix}_window_proportion"] = len(high_ov)/len(ov) if len(ov) else np.nan
            row[f"{prefix}_n_contiguous_regions"] = len(regs)
            row[f"{prefix}_max_contiguous_region_length_bp"] = max((r[1]-r[0]+1 for r in regs), default=0)
            row[f"{prefix}_total_contiguous_region_length_bp"] = sum(r[1]-r[0]+1 for r in regs)
            row[f"{prefix}_proximal_covered_bp"] = covered_bp
            row[f"{prefix}_proximal_covered_proportion"] = covered_bp/length
        in_pi, in_fst = og in selected["PI"], og in selected["FST"]
        row["selection_statistic_support"] = (
            "PI_and_FST" if in_pi and in_fst else
            "PI_only" if in_pi else
            "FST_only" if in_fst else
            "background"
        )
        row["biological_stage_support"] = (
            "domestication_and_improvement" if in_pi and in_fst else
            "domestication" if in_pi else
            "improvement" if in_fst else
            "background"
        )
        metrics.append(row)

metric_df = pd.DataFrame(metrics)
metric_df.to_csv(OUT / "all_ortholog_genes_fd_robustness_continuity.tsv.gz", sep="\t", index=False)
candidate_df = metric_df[metric_df.selection_statistic_support != "background"].copy()
candidate_df.to_csv(OUT / "candidate_genes_fd_robustness_continuity.tsv", sep="\t", index=False)
pd.DataFrame(region_rows).to_csv(OUT / "merged_high_fd_regions.tsv", sep="\t", index=False)
pd.DataFrame(threshold_rows).to_csv(OUT / "fd_thresholds_region_counts.tsv", sep="\t", index=False)

# Exact chromosome + length-decile matched randomization. Two enrichment metrics:
# (i) any high-fd overlap and (ii) mean proportion of local windows in the tail.
base = metric_df[metric_df.P3 == p3s[0]][["orthogroup", "chrom", "proximal_length_bp"]].copy()
base["length_bin"] = pd.qcut(base.proximal_length_bp.rank(method="first"), 10, labels=False)
stratum = dict(zip(base.orthogroup, zip(base.chrom, base.length_bin)))
pools = defaultdict(list)
for og, s in stratum.items(): pools[s].append(og)

tests = []
stage_for_statistic = {"PI": "domestication", "FST": "improvement"}
for p3 in p3s:
    x = metric_df[metric_df.P3 == p3].set_index("orthogroup")
    for stage in ("PI", "FST"):
        candidates = selected[stage] & set(x.index)
        counts = defaultdict(int)
        for og in sorted(candidates): counts[stratum[og]] += 1
        for tail in (5, 1):
            prop_col = f"top{tail}_window_proportion"
            values_by_metric = {
                "any_high_fd_overlap": (x[f"top{tail}_n_windows"] > 0).astype(float),
                "high_fd_window_proportion": x[prop_col].fillna(0).astype(float),
            }
            for test_metric, values in values_by_metric.items():
                observed = float(values.loc[sorted(candidates)].mean())
                null_sums = np.zeros(N_PERM)
                for s, n in sorted(counts.items()):
                    pool = pools[s]
                    vals = values.loc[pool].to_numpy()
                    # Independent exact samples without replacement, generated in chunks.
                    chunk = 1000
                    for lo in range(0, N_PERM, chunk):
                        hi = min(lo+chunk, N_PERM)
                        keys = RNG.random((hi-lo, len(vals)))
                        idx = np.argpartition(keys, n-1, axis=1)[:, :n]
                        null_sums[lo:hi] += vals[idx].sum(axis=1)
                null = null_sums/len(candidates)
                tests.append({"P3": p3, "selection_statistic": stage,
                              "biological_stage": stage_for_statistic[stage],
                              "fd_tail": f"top{tail}%",
                              "test_metric": test_metric, "n_candidate_genes": len(candidates),
                              "observed": observed, "matched_null_mean": float(null.mean()),
                              "fold_vs_null": observed/null.mean() if null.mean() else np.nan,
                              "permutation_z": (observed-null.mean())/null.std(ddof=1),
                              "permutation_p_enrichment": (1+int((null >= observed).sum()))/(N_PERM+1),
                              "permutations": N_PERM})

test_df = pd.DataFrame(tests)
p = test_df.permutation_p_enrichment.to_numpy(); order = np.argsort(p)
ranked = p[order]*len(p)/np.arange(1, len(p)+1)
ranked = np.minimum.accumulate(ranked[::-1])[::-1]
adjusted = np.empty(len(p)); adjusted[order] = np.minimum(ranked, 1)
test_df["BH_FDR"] = adjusted
test_df.to_csv(OUT / "fd_matched_permutation_enrichment.tsv", sep="\t", index=False)


# Diagnostics: fd distributions by selection category for Nubian ibex.
nub = metric_df[metric_df.P3 == "Nubian_ibex"]
order_cat = ["background", "PI_only", "FST_only", "PI_and_FST"]
fig, axes = plt.subplots(1, 2, figsize=(10, 4.2), constrained_layout=True)
for ax, col, label in zip(axes, ["max_fd", "top5_window_proportion"], ["Maximum local $f_d$", "Proportion of local windows in top 5%"]):
    data = [nub.loc[nub.selection_statistic_support == c, col].dropna().to_numpy() for c in order_cat]
    ax.boxplot(data, tick_labels=[c.replace("_", "\n") for c in order_cat], showfliers=False)
    ax.set_ylabel(label)
    ax.grid(axis="y", alpha=.2)
fig.savefig(OUT / "nubian_fd_by_selection_category.pdf")
fig.savefig(OUT / "nubian_fd_by_selection_category.png", dpi=300)
plt.close(fig)
print(test_df.to_string(index=False))
