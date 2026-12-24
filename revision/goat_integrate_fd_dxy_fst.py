#!/usr/bin/env python3
"""Integrate goat fd continuity, Nubian dXY/FST, and selection categories."""

from collections import defaultdict
import csv

import numpy as np
import pandas as pd
from project_paths import matplotlib_cache, project_root

matplotlib_cache()
import matplotlib.pyplot as plt
from scipy.stats import kruskal

BASE = project_root()
ROOT = BASE / "population/goat_introgression"
OUT = ROOT / "completed_goat_analysis"
FD_PATH = OUT / "all_ortholog_genes_fd_robustness_continuity.tsv.gz"
DXY_PATH = ROOT / "dxy_fst/domestic_vs_nubian.window50kb_step25kb.dxy_fst.tsv.gz"
N_PERM = 20_000
RNG = np.random.default_rng(20260825)

fdgene = pd.read_csv(FD_PATH, sep="\t")
dxy = pd.read_csv(DXY_PATH, sep="\t")
dxy = dxy[(dxy.n_retained_callable_snps >= 100) & np.isfinite(dxy.dxy_per_bp_retained_snp_vcf)].copy()
nubfd = pd.read_csv(ROOT / "window_50kb_step25kb_fd.tsv.gz", sep="\t")
nubfd = nubfd[(nubfd.P3 == "Nubian_ibex") & (nubfd.n_sites >= 100) & np.isfinite(nubfd.fd)]
windows = dxy.merge(nubfd[["chrom", "start", "fd"]], on=["chrom", "start"], how="inner")
fd5, fd1 = windows.fd.quantile(.95), windows.fd.quantile(.99)
dxy5, dxy1 = windows.dxy_per_bp_retained_snp_vcf.quantile(.05), windows.dxy_per_bp_retained_snp_vcf.quantile(.01)

# One Nubian dXY/FST summary per ortholog gene.
base = fdgene[fdgene.P3 == "Nubian_ibex"].copy()
by_chr = {int(c): x.sort_values("start") for c, x in windows.groupby("chrom")}
dxy_gene_rows = []
for r in base.itertuples():
    w = by_chr.get(int(r.chrom))
    ov = w[(w.start <= r.proximal_end) & (w.end >= r.proximal_start)] if w is not None else pd.DataFrame()
    dxy_gene_rows.append({"orthogroup": r.orthogroup,
                          "n_overlapping_dxy_windows": len(ov),
                          "mean_dxy_per_bp": float(ov.dxy_per_bp_retained_snp_vcf.mean()) if len(ov) else np.nan,
                          "median_dxy_per_bp": float(ov.dxy_per_bp_retained_snp_vcf.median()) if len(ov) else np.nan,
                          "min_dxy_per_bp": float(ov.dxy_per_bp_retained_snp_vcf.min()) if len(ov) else np.nan,
                          "mean_hudson_fst": float(ov.hudson_fst.mean()) if len(ov) else np.nan,
                          "median_hudson_fst": float(ov.hudson_fst.median()) if len(ov) else np.nan})
dxygene = pd.DataFrame(dxy_gene_rows)

# Window comparison groups (not mutually exclusive).
candidate_intervals = defaultdict(list)
for r in base[base.selection_statistic_support != "background"].itertuples():
    if r.selection_statistic_support in {"PI_only", "PI_and_FST"}:
        candidate_intervals[("domestication_candidates", int(r.chrom))].append((r.proximal_start, r.proximal_end))
    if r.selection_statistic_support in {"FST_only", "PI_and_FST"}:
        candidate_intervals[("improvement_candidates", int(r.chrom))].append((r.proximal_start, r.proximal_end))

def in_intervals(row, label):
    return any(a <= row.end and b >= row.start for a, b in candidate_intervals[(label, int(row.chrom))])

groups = {
    "genome_wide_background": np.ones(len(windows), dtype=bool),
    "top5_fd_windows": windows.fd >= fd5,
    "top1_fd_windows": windows.fd >= fd1,
    "domestication_candidate_windows": windows.apply(lambda r: in_intervals(r, "domestication_candidates"), axis=1),
    "improvement_candidate_windows": windows.apply(lambda r: in_intervals(r, "improvement_candidates"), axis=1),
}
comp_rows = []
for label, mask in groups.items():
    x = windows[mask]
    comp_rows.append({"window_group": label, "n_windows": len(x),
                      "mean_dxy_per_bp": x.dxy_per_bp_retained_snp_vcf.mean(),
                      "median_dxy_per_bp": x.dxy_per_bp_retained_snp_vcf.median(),
                      "q25_dxy_per_bp": x.dxy_per_bp_retained_snp_vcf.quantile(.25),
                      "q75_dxy_per_bp": x.dxy_per_bp_retained_snp_vcf.quantile(.75),
                      "mean_hudson_fst": x.hudson_fst.mean(), "median_hudson_fst": x.hudson_fst.median(),
                      "proportion_bottom5_dxy": (x.dxy_per_bp_retained_snp_vcf <= dxy5).mean(),
                      "proportion_bottom1_dxy": (x.dxy_per_bp_retained_snp_vcf <= dxy1).mean()})
pd.DataFrame(comp_rows).to_csv(OUT / "dxy_fst_window_group_summary.tsv", sep="\t", index=False)
pd.DataFrame([{"fd_top5_threshold": fd5, "fd_top1_threshold": fd1,
               "dxy_bottom5_threshold": dxy5, "dxy_bottom1_threshold": dxy1,
               "n_joint_windows": len(windows)}]).to_csv(OUT / "nubian_joint_window_thresholds.tsv", sep="\t", index=False)

# Merge gene dXY/FST into the long master; classification is defined for Nubian only.
master = fdgene.merge(dxygene, on="orthogroup", how="left")
master["dxy_comparison"] = "Domestic_goat_panel_only_vs_Nubian_ibex"
master["dxy_measurement_status"] = "relative_MAF0.05_variant_only_not_absolute_callable_sites_dxy"
gene_dxy5 = dxygene.mean_dxy_per_bp.quantile(.05)
gene_dxy1 = dxygene.mean_dxy_per_bp.quantile(.01)
master["gene_mean_dxy_bottom5"] = master.mean_dxy_per_bp <= gene_dxy5
master["gene_mean_dxy_bottom1"] = master.mean_dxy_per_bp <= gene_dxy1
master["joint_fd_dxy_class"] = "not_applicable_non_Nubian_P3"
nub = master.P3 == "Nubian_ibex"
high = master.top5_n_windows > 0
low = master.gene_mean_dxy_bottom5
master.loc[nub & high & low, "joint_fd_dxy_class"] = "high_fd_and_low_dxy"
master.loc[nub & high & ~low, "joint_fd_dxy_class"] = "high_fd_and_normal_dxy"
master.loc[nub & ~high & low, "joint_fd_dxy_class"] = "low_fd_and_low_dxy"
master.loc[nub & ~high & ~low, "joint_fd_dxy_class"] = "background_like"
candidate_master = master[master.selection_statistic_support != "background"].copy()
candidate_master.to_csv(OUT / "goat_candidate_gene_master.tsv", sep="\t", index=False)
master.to_csv(OUT / "goat_all_ortholog_gene_master.tsv.gz", sep="\t", index=False)

# Conditional test: among high-fd genes, do selection candidates have lower dXY
# than chromosome + length-matched high-fd background genes?
base2 = master[master.P3 == "Nubian_ibex"][["orthogroup", "chrom", "proximal_length_bp"]].copy()
base2["length_bin"] = pd.qcut(base2.proximal_length_bp.rank(method="first"), 10, labels=False)
stratum = dict(zip(base2.orthogroup, zip(base2.chrom, base2.length_bin)))
tests = []
x = master[master.P3 == "Nubian_ibex"].set_index("orthogroup")
for selection_statistic, biological_stage, cats in (
    ("PI", "domestication", {"PI_only", "PI_and_FST"}),
    ("FST", "improvement", {"FST_only", "PI_and_FST"}),
):
    stage_ogs = set(x.index[x.selection_statistic_support.isin(cats)])
    for tail in (5, 1):
        high_col = f"top{tail}_n_windows"
        eligible = set(x.index[x[high_col] > 0])
        candidates = stage_ogs & eligible
        pools = defaultdict(list)
        for og in sorted(eligible): pools[stratum[og]].append(og)
        counts = defaultdict(int)
        for og in sorted(candidates): counts[stratum[og]] += 1
        for metric, direction in (("mean_dxy_per_bp", "depletion"), ("gene_mean_dxy_bottom5", "enrichment")):
            values = x[metric].astype(float)
            observed = float(values.loc[sorted(candidates)].mean())
            null_sum = np.zeros(N_PERM)
            for s, n in sorted(counts.items()):
                vals = values.loc[pools[s]].dropna().to_numpy()
                if len(vals) < n: continue
                for lo in range(0, N_PERM, 1000):
                    hi = min(lo+1000, N_PERM)
                    keys = RNG.random((hi-lo, len(vals)))
                    idx = np.argpartition(keys, n-1, axis=1)[:, :n]
                    null_sum[lo:hi] += vals[idx].sum(axis=1)
            null = null_sum/len(candidates)
            pval = (1+int((null <= observed).sum()))/(N_PERM+1) if direction == "depletion" else \
                   (1+int((null >= observed).sum()))/(N_PERM+1)
            null_sd = null.std(ddof=1)
            tests.append({"selection_statistic": selection_statistic,
                          "biological_stage": biological_stage,
                          "fd_tail": f"top{tail}%", "test_metric": metric,
                          "n_high_fd_candidate_genes": len(candidates), "observed": observed,
                          "matched_null_mean": null.mean(), "fold_vs_null": observed/null.mean() if null.mean() else np.nan,
                          "permutation_z": (observed-null.mean())/null_sd if null_sd > 0 else np.nan,
                          "alternative": direction, "permutation_p": pval, "permutations": N_PERM})
testdf = pd.DataFrame(tests)
p = testdf.permutation_p.to_numpy(); order = np.argsort(p)
ranked = p[order]*len(p)/np.arange(1, len(p)+1); ranked = np.minimum.accumulate(ranked[::-1])[::-1]
adj = np.empty(len(p)); adj[order] = np.minimum(ranked, 1); testdf["BH_FDR"] = adj
testdf.to_csv(OUT / "high_fd_candidate_low_dxy_matched_tests.tsv", sep="\t", index=False)

# Selection-statistic stratification, plus Kruskal-Wallis comparisons.
cats = ["PI_only", "FST_only", "PI_and_FST"]
desc = []
for p3, z in candidate_master.groupby("P3"):
    for cat, g in z.groupby("selection_statistic_support"):
        stage_label = {
            "PI_only": "domestication", "FST_only": "improvement",
            "PI_and_FST": "domestication_and_improvement",
        }[cat]
        desc.append({"P3": p3, "selection_statistic_support": cat,
                     "biological_stage_support": stage_label,
                     "n_genes": g.orthogroup.nunique(),
                     "median_max_fd": g.max_fd.median(), "median_mean_fd": g.mean_fd.median(),
                     "mean_top5_window_proportion": g.top5_window_proportion.mean(),
                     "median_dxy_per_bp": g.mean_dxy_per_bp.median(),
                     "median_hudson_fst": g.mean_hudson_fst.median()})
desc_df = pd.DataFrame(desc)
desc_df.to_csv(OUT / "selection_statistic_stage_fd_dxy_summary.tsv", sep="\t", index=False)
# Compatibility filename retained, but its columns now explicitly separate
# selection statistic from biological stage.
desc_df.to_csv(OUT / "selection_category_fd_dxy_summary.tsv", sep="\t", index=False)
stat_rows = []
for p3, z in candidate_master.groupby("P3"):
    for metric in ["max_fd", "mean_fd", "top5_window_proportion"] + (["mean_dxy_per_bp", "mean_hudson_fst"] if p3 == "Nubian_ibex" else []):
        arrays = [z.loc[z.selection_statistic_support == c, metric].dropna().to_numpy() for c in cats]
        if all(len(a) for a in arrays):
            h, pval = kruskal(*arrays)
            stat_rows.append({"P3": p3, "metric": metric, "test": "Kruskal-Wallis",
                              "groups_compared": "PI_only;FST_only;PI_and_FST",
                              "statistic": h, "p_value": pval})
stat_df = pd.DataFrame(stat_rows)
stat_df.to_csv(OUT / "selection_statistic_stage_comparison_tests.tsv", sep="\t", index=False)
stat_df.to_csv(OUT / "selection_category_comparison_tests.tsv", sep="\t", index=False)

# Diagnostic plots.
nubcand = candidate_master[candidate_master.P3 == "Nubian_ibex"].copy()
colors = {"PI_only": "#0072B2", "FST_only": "#E69F00", "PI_and_FST": "#009E73"}
fig, ax = plt.subplots(figsize=(7, 5.4))
for cat in cats:
    g = nubcand[nubcand.selection_statistic_support == cat]
    ax.scatter(g.mean_fd, g.mean_dxy_per_bp, s=16, alpha=.65, label=cat.replace("_", " "), color=colors[cat])
ax.axhline(gene_dxy5, color="grey", ls="--", lw=1, label="gene dXY bottom 5%")
ax.set(xlabel="Mean local Nubian $f_d$", ylabel="Mean retained-SNP dXY per bp")
ax.legend(frameon=False, fontsize=8)
fig.tight_layout(); fig.savefig(OUT / "nubian_fd_vs_dxy_candidate_genes.pdf"); fig.savefig(OUT / "nubian_fd_vs_dxy_candidate_genes.png", dpi=300); plt.close(fig)

fig, ax = plt.subplots(figsize=(8, 4.8))
plot_groups = ["genome_wide_background", "top5_fd_windows", "top1_fd_windows", "domestication_candidate_windows", "improvement_candidate_windows"]
vals = [windows.loc[groups[g], "dxy_per_bp_retained_snp_vcf"].to_numpy() for g in plot_groups]
ax.boxplot(vals, tick_labels=[g.replace("_", "\n") for g in plot_groups], showfliers=False)
ax.set_ylabel("Retained-SNP dXY per bp"); ax.grid(axis="y", alpha=.2)
fig.tight_layout(); fig.savefig(OUT / "nubian_dxy_window_groups.pdf"); fig.savefig(OUT / "nubian_dxy_window_groups.png", dpi=300); plt.close(fig)

print(pd.DataFrame(comp_rows).to_string(index=False))
print(testdf.to_string(index=False))
