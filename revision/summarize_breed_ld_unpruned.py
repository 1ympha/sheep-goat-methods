#!/usr/bin/env python3
"""Summarize breed-level unpruned PopLDdecay replicates for LD."""

from itertools import combinations
import gzip

from project_paths import matplotlib_cache, project_root

matplotlib_cache()
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd


BASE = project_root()
ROOT = BASE / "ld_decay/breed_level_unpruned"
OUT = ROOT / "summary"
OUT.mkdir(parents=True, exist_ok=True)
SEEDS = {1: 20260825, 2: 20260826, 3: 20260827}


def read_stat(path, replicate):
    with gzip.open(path, "rt") as handle:
        x = pd.read_csv(handle, sep="\t")
    x.columns = [c.lstrip("#") for c in x.columns]
    x = x.rename(columns={"Mean_r^2": "Mean_r2", "Sum_r^2": "Sum_r2"})
    x["replicate"] = replicate
    return x[["Dist", "Mean_r2", "Sum_r2", "NumberPairs", "replicate"]]


def add_bins(x):
    # 1--10 kb: 100 bp; >10--300 kb: 1 kb.
    short = x["Dist"] <= 10_000
    x = x.copy()
    x["bin_width_bp"] = np.where(short, 100, 1000)
    x["bin_start_bp"] = np.where(
        short,
        ((x["Dist"] - 1) // 100) * 100 + 1,
        10_001 + ((x["Dist"] - 10_001) // 1000) * 1000,
    ).astype(int)
    x["bin_mid_bp"] = x["bin_start_bp"] + (x["bin_width_bp"] - 1) / 2
    return x


def weighted_interval(raw, lo, hi):
    z = raw[raw.Dist.between(lo, hi)][["Sum_r2", "NumberPairs"]].sum()
    return (z.Sum_r2 / z.NumberPairs if z.NumberPairs else np.nan, int(z.NumberPairs))


def crossing(curve, target):
    curve = curve.sort_values("bin_mid_bp")
    xx = curve.bin_mid_bp.to_numpy(float)
    yy = curve.mean_r2.to_numpy(float)
    ids = np.flatnonzero(yy <= target)
    if not len(ids):
        return np.nan
    i = int(ids[0])
    if i == 0 or yy[i] == yy[i - 1]:
        return float(xx[i])
    return float(xx[i - 1] + (target - yy[i - 1]) * (xx[i] - xx[i - 1]) / (yy[i] - yy[i - 1]))


manifest = pd.read_csv(ROOT / "breed_manifest.tsv", sep="\t")
eligible = manifest[manifest.analysis_eligible].copy()
all_binned = []
all_pooled = []
rep_metrics = []
combined_metrics = []
pair_qc = []

intervals = [(1, 100, "1_100bp"), (101, 500, "100_500bp"),
             (501, 1000, "0.5_1kb"), (1001, 5000, "1_5kb"),
             (5001, 10_000, "5_10kb")]

for row in eligible.itertuples(index=False):
    work = ROOT / "work" / row.species / row.breed
    raw_parts = [read_stat(work / f"{row.species}.{row.breed}.rep{rep}.stat.gz", rep)
                 for rep in (1, 2, 3)]
    raw = pd.concat(raw_parts, ignore_index=True)
    raw = add_bins(raw)
    rb = (raw.groupby(["replicate", "bin_start_bp", "bin_width_bp", "bin_mid_bp"], as_index=False)
          .agg(Sum_r2=("Sum_r2", "sum"), NumberPairs=("NumberPairs", "sum")))
    rb["mean_r2"] = rb.Sum_r2 / rb.NumberPairs
    rb.insert(0, "breed_type", row.breed_type)
    rb.insert(0, "breed", row.breed)
    rb.insert(0, "species", row.species)
    all_binned.append(rb)

    for rep in (1, 2, 3):
        rr = raw[raw.replicate == rep]
        cc = rb[rb.replicate == rep]
        initial, initial_pairs = weighted_interval(rr, 1, 100)
        background, background_pairs = weighted_interval(rr, 250_000, 300_000)
        half = (initial + background) / 2
        rep_metrics.append({
            "species": row.species, "breed": row.breed, "breed_name": row.breed_name,
            "breed_type": row.breed_type, "n_samples": row.n_samples,
            "replicate": rep, "seed": SEEDS[rep],
            "initial_r2_1_100bp": initial, "initial_NumberPairs": initial_pairs,
            "background_r2_250_300kb": background, "background_NumberPairs": background_pairs,
            "distance_to_r2_0.2_bp": crossing(cc, 0.2),
            "distance_to_r2_0.1_bp": crossing(cc, 0.1),
            "half_decay_target_r2": half, "defined_half_decay_distance_bp": crossing(cc, half),
        })
        q = {"species": row.species, "breed": row.breed, "replicate": rep, "seed": SEEDS[rep]}
        for lo, hi, label in intervals:
            value, pairs = weighted_interval(rr, lo, hi)
            q[f"NumberPairs_{label}"] = pairs
            q[f"mean_r2_{label}"] = value
        pair_qc.append(q)

    pooled = (rb.groupby(["bin_start_bp", "bin_width_bp", "bin_mid_bp"], as_index=False)
              .agg(Sum_r2=("Sum_r2", "sum"), NumberPairs=("NumberPairs", "sum"),
                   min_r2=("mean_r2", "min"), max_r2=("mean_r2", "max")))
    pooled["mean_r2"] = pooled.Sum_r2 / pooled.NumberPairs
    initial, initial_pairs = weighted_interval(raw, 1, 100)
    background, background_pairs = weighted_interval(raw, 250_000, 300_000)
    half = (initial + background) / 2
    reps = pd.DataFrame([x for x in rep_metrics if x["species"] == row.species and x["breed"] == row.breed])
    wide = rb.pivot(index="bin_mid_bp", columns="replicate", values="mean_r2")
    cors = [wide[a].corr(wide[b]) for a, b in combinations((1, 2, 3), 2)]
    combined_metrics.append({
        "species": row.species, "breed": row.breed, "breed_name": row.breed_name,
        "breed_type": row.breed_type, "n_samples": row.n_samples,
        "combined_initial_r2_1_100bp": initial, "combined_initial_NumberPairs": initial_pairs,
        "combined_background_r2_250_300kb": background, "combined_background_NumberPairs": background_pairs,
        "combined_distance_to_r2_0.2_bp": crossing(pooled, 0.2),
        "combined_distance_to_r2_0.1_bp": crossing(pooled, 0.1),
        "combined_half_decay_target_r2": half,
        "combined_defined_half_decay_distance_bp": crossing(pooled, half),
        "defined_half_decay_mean_bp": reps.defined_half_decay_distance_bp.mean(),
        "defined_half_decay_sd_bp": reps.defined_half_decay_distance_bp.std(),
        "defined_half_decay_min_bp": reps.defined_half_decay_distance_bp.min(),
        "defined_half_decay_max_bp": reps.defined_half_decay_distance_bp.max(),
        "distance_r2_0.2_mean_bp": reps["distance_to_r2_0.2_bp"].mean(),
        "distance_r2_0.2_sd_bp": reps["distance_to_r2_0.2_bp"].std(),
        "distance_r2_0.2_min_bp": reps["distance_to_r2_0.2_bp"].min(),
        "distance_r2_0.2_max_bp": reps["distance_to_r2_0.2_bp"].max(),
        "distance_r2_0.1_mean_bp": reps["distance_to_r2_0.1_bp"].mean(),
        "distance_r2_0.1_sd_bp": reps["distance_to_r2_0.1_bp"].std(),
        "distance_r2_0.1_min_bp": reps["distance_to_r2_0.1_bp"].min(),
        "distance_r2_0.1_max_bp": reps["distance_to_r2_0.1_bp"].max(),
        "curve_correlation_mean": np.nanmean(cors), "curve_correlation_min": np.nanmin(cors),
    })
    pooled.insert(0, "breed_type", row.breed_type)
    pooled.insert(0, "breed", row.breed)
    pooled.insert(0, "species", row.species)
    all_pooled.append(pooled)
    pooled.to_csv(OUT / f"{row.species}.{row.breed}.combined_binned.tsv", sep="\t", index=False)

rep_df = pd.DataFrame(rep_metrics)
combined_df = pd.DataFrame(combined_metrics)
pair_df = pd.DataFrame(pair_qc)
rep_df.to_csv(ROOT / "ld_decay_metrics_by_breed_replicate.tsv", sep="\t", index=False)
combined_df.to_csv(ROOT / "ld_decay_metrics_by_breed.tsv", sep="\t", index=False)

pair_df["shortest_pair_count_flag"] = pair_df.NumberPairs_1_100bp < 1000
initial_cv = pair_df.groupby(["species", "breed"]).mean_r2_1_100bp.agg(lambda x: x.std() / x.mean()).rename("initial_r2_replicate_cv")
pair_df = pair_df.merge(initial_cv, on=["species", "breed"], how="left")
pair_df["replicate_instability_flag"] = pair_df.initial_r2_replicate_cv > 0.10
pair_df.to_csv(ROOT / "short_distance_pair_count_qc.tsv", sep="\t", index=False)

binned = pd.concat(all_binned, ignore_index=True)
binned.to_csv(OUT / "all_breeds_replicate_binned.tsv.gz", sep="\t", index=False)
pd.concat(all_pooled, ignore_index=True).to_csv(
    ROOT / "figure_1b_source_data.tsv.gz", sep="\t", index=False
)

# Final audit table; raw SNPs are biallelic A/C/G/T SNPs in the species input.
raw_counts = {}
for species in ("goat", "sheep"):
    pvar = ROOT / "whole_pgen" / f"{species}.all_biallelic_snps.pvar.zst"
    import subprocess
    with subprocess.Popen(["zstdcat", str(pvar)], stdout=subprocess.PIPE) as reader:
        n = sum(1 for line in reader.stdout if not line.startswith(b"#"))
        if reader.wait():
            raise RuntimeError(f"Failed to read {pvar}")
    raw_counts[species] = n
qc_counts = {(r.species, r.breed): sum(1 for _ in open(ROOT / "work" / r.species / r.breed / f"{r.species}.{r.breed}.qc_pass.snplist"))
             for r in eligible.itertuples(index=False)}
audit = manifest.copy()
audit["raw_SNPs"] = audit.species.map(raw_counts)
audit["QC_pass_SNPs"] = [qc_counts.get((r.species, r.breed), np.nan) for r in audit.itertuples(index=False)]
audit["SNPs_per_replicate"] = audit.QC_pass_SNPs.map(lambda n: min(500_000, n) if pd.notna(n) else np.nan)
audit.to_csv(ROOT / "breed_sample_qc.tsv", sep="\t", index=False)

colors = {"improved": "#111111", "landrace": "#D55E00"}
fig, axes = plt.subplots(2, 2, figsize=(12, 8), constrained_layout=True)
for i, species in enumerate(("sheep", "goat")):
    for j, xmax in enumerate((50_000, 300_000)):
        ax = axes[i, j]
        for row in combined_df[combined_df.species == species].itertuples(index=False):
            x = pd.read_csv(OUT / f"{species}.{row.breed}.combined_binned.tsv", sep="\t")
            x = x[x.bin_mid_bp <= xmax]
            ax.plot(x.bin_mid_bp / 1000, x.mean_r2, color=colors[row.breed_type], alpha=.42, lw=.65)
        ax.set(xlim=(0, xmax / 1000), ylim=(0, 1), xlabel="Physical distance (kb)", ylabel="Mean $r^2$",
               title=f"{species.capitalize()}: {'0–50 kb' if xmax == 50_000 else '0–300 kb'}")
        ax.grid(alpha=.15, lw=.4)
for label, color in colors.items():
    axes[0, 1].plot([], [], color=color, lw=1.5, label=label.capitalize())
axes[0, 1].legend(frameon=False)
fig.savefig(ROOT / "revised_Figure_1b_breed_level_LD_decay.pdf", bbox_inches="tight")
fig.savefig(ROOT / "revised_Figure_1b_breed_level_LD_decay.png", dpi=600, bbox_inches="tight")
plt.close(fig)

# Replicate stability: one faint line per replicate, organized by species and breed type.
fig, axes = plt.subplots(2, 2, figsize=(12, 8), constrained_layout=True)
for i, species in enumerate(("sheep", "goat")):
    for j, breed_type in enumerate(("improved", "landrace")):
        ax = axes[i, j]
        z = binned[(binned.species == species) & (binned.breed_type == breed_type) & (binned.bin_mid_bp <= 50_000)]
        for (_, _), x in z.groupby(["breed", "replicate"]):
            ax.plot(x.bin_mid_bp / 1000, x.mean_r2, color=colors[breed_type], alpha=.16, lw=.45)
        ax.set(xlim=(0, 50), ylim=(0, 1), xlabel="Physical distance (kb)", ylabel="Mean $r^2$",
               title=f"{species.capitalize()} {breed_type}s: replicate curves")
        ax.grid(alpha=.12, lw=.4)
fig.savefig(ROOT / "supplementary_breed_replicate_stability.pdf", bbox_inches="tight")
fig.savefig(ROOT / "supplementary_breed_replicate_stability.png", dpi=400, bbox_inches="tight")
plt.close(fig)

print(f"Summarized {len(combined_df)} breeds and {len(rep_df)} replicate analyses")
