#!/usr/bin/env python3
"""Test whether all shared selection candidates are enriched in high-fd windows."""

from collections import defaultdict
import csv

import numpy as np
import pandas as pd
from project_paths import matplotlib_cache, project_root

matplotlib_cache()
import matplotlib.pyplot as plt

BASE = project_root()
IN = BASE / "population/goat_introgression"
OUT = IN / "candidate_overlap"
OUT.mkdir(parents=True, exist_ok=True)
RNG = np.random.default_rng(20260824)
N_PERM = 20_000


def parse_orthologs():
    og_to_goat, counts = {}, defaultdict(int)
    with open(BASE / "extracted_tables/Table_S5.tsv") as handle:
        rows = list(csv.reader(handle, delimiter="\t"))[3:]
    for r in rows:
        r += [""] * (8-len(r))
        gog, gene, sog = r[2].strip(), r[3].strip(), r[6].strip()
        if gog and gog == sog:
            counts[gog] += 1
            if gene:
                og_to_goat[gog] = gene
    return {og: og_to_goat[og] for og, n in counts.items() if n == 1 and og in og_to_goat}


coords = {}
with open(BASE / "new.goat.protein.coding.gene.region") as handle:
    for line in handle:
        chrom, start, end, gene = line.rstrip().split("\t")[:4]
        if chrom.isdigit() and 1 <= int(chrom) <= 29:
            coords[gene] = (int(chrom), int(start), int(end))

og_gene = parse_orthologs()
universe = {og: gene for og, gene in og_gene.items() if gene in coords}
selected = defaultdict(set)
with open(BASE / "population/ortholog_enrichment/shared_selected_orthogroups.tsv") as handle:
    for row in csv.DictReader(handle, delimiter="\t"):
        if row["orthogroup"] in universe:
            selected[row["stage"]].add(row["orthogroup"])

fd = pd.read_csv(IN / "window_50kb_step25kb_fd.tsv.gz", sep="\t")
fd = fd[(fd.n_sites >= 100) & np.isfinite(fd.fd)].copy()
p3s = list(fd.P3.drop_duplicates())

# Map windows to genes through a chromosome-wise sweep. Gene interval includes ±3 kb,
# matching the manuscript's proximal candidate assignment.
genes_by_chr = defaultdict(list)
for og, gene in universe.items():
    chrom, start, end = coords[gene]
    genes_by_chr[chrom].append((max(1, start-3000), end+3000, og, gene))

gene_rows = []
thresholds = {}
high_sets = {}
for p3 in p3s:
    sub = fd[fd.P3 == p3]
    thresholds[p3] = {q: float(sub.fd.quantile(1-q)) for q in (0.05, 0.01)}
    high_sets[p3] = {q: set(zip(sub.loc[sub.fd >= thresholds[p3][q], "chrom"].astype(int),
                                   sub.loc[sub.fd >= thresholds[p3][q], "start"].astype(int)))
                     for q in (0.05, 0.01)}
    by_chr = {int(c): x.sort_values("start") for c, x in sub.groupby("chrom")}
    for og, gene in universe.items():
        chrom, start, end = coords[gene]
        start, end = max(1, start-3000), end+3000
        w = by_chr.get(chrom)
        ov = w[(w.start <= end) & (w.end >= start)] if w is not None else pd.DataFrame()
        maxfd = float(ov.fd.max()) if len(ov) else np.nan
        gene_rows.append({"P3": p3, "orthogroup": og, "goat_gene": gene,
                          "chrom": chrom, "gene_start": start, "gene_end": end,
                          "gene_length_with_3kb": end-start+1, "n_overlapping_windows": len(ov),
                          "max_fd": maxfd,
                          "top5_fd": bool(len(ov) and (ov.fd >= thresholds[p3][0.05]).any()),
                          "top1_fd": bool(len(ov) and (ov.fd >= thresholds[p3][0.01]).any()),
                          "PI_candidate": og in selected["PI"], "FST_candidate": og in selected["FST"]})

gene_df = pd.DataFrame(gene_rows)
gene_df.to_csv(OUT / "all_ortholog_genes_local_fd.tsv.gz", sep="\t", index=False)
gene_df[(gene_df.PI_candidate) | (gene_df.FST_candidate)].to_csv(
    OUT / "shared_candidate_genes_local_fd.tsv", sep="\t", index=False)

# Chromosome + gene-length-decile matched permutation.
base = gene_df[gene_df.P3 == p3s[0]][["orthogroup", "chrom", "gene_length_with_3kb"]].copy()
base["length_bin"] = pd.qcut(base.gene_length_with_3kb.rank(method="first"), 10, labels=False)
stratum = dict(zip(base.orthogroup, zip(base.chrom, base.length_bin)))
pools = defaultdict(list)
for og, s in stratum.items(): pools[s].append(og)

enrichment = []
for p3 in p3s:
    gd = gene_df[gene_df.P3 == p3].set_index("orthogroup")
    for stage in ("PI", "FST"):
        candidates = selected[stage] & set(gd.index)
        for q, col in ((0.05, "top5_fd"), (0.01, "top1_fd")):
            hit_ogs = set(gd.index[gd[col].astype(bool)])
            observed = len(candidates & hit_ogs)
            null = np.zeros(N_PERM, dtype=int)
            candidate_strata = defaultdict(int)
            for og in candidates: candidate_strata[stratum[og]] += 1
            for s, n in candidate_strata.items():
                pool = pools[s]
                n_hit = sum(og in hit_ogs for og in pool)
                n_miss = len(pool) - n_hit
                if n <= len(pool):
                    null += RNG.hypergeometric(n_hit, n_miss, n, size=N_PERM)
                else:
                    # This should not occur because candidates are a subset of the pool.
                    null += RNG.binomial(n, n_hit / len(pool), size=N_PERM)
            expected = float(null.mean())
            enrichment.append({"P3": p3, "stage": stage, "fd_tail": f"top{int(q*100)}%",
                               "n_candidate_genes": len(candidates), "observed_overlap": observed,
                               "expected_overlap": expected, "fold_enrichment": observed/expected if expected else np.nan,
                               "permutation_z": (observed-expected)/null.std(ddof=1),
                               "permutation_p_enrichment": (1+int((null >= observed).sum()))/(N_PERM+1),
                               "permutations": N_PERM})

enrich_df = pd.DataFrame(enrichment)
# Benjamini-Hochberg correction across all donor × stage × tail tests.
p = enrich_df.permutation_p_enrichment.to_numpy()
order = np.argsort(p)
adjusted = np.empty(len(p), dtype=float)
ranked = p[order] * len(p) / np.arange(1, len(p)+1)
ranked = np.minimum.accumulate(ranked[::-1])[::-1]
adjusted[order] = np.minimum(ranked, 1.0)
enrich_df["BH_FDR"] = adjusted
enrich_df.to_csv(OUT / "candidate_gene_fd_enrichment.tsv", sep="\t", index=False)


# Annotate every aligned candidate SNP pair from Tables S14/S15.
cand = pd.read_csv(BASE / "population/candidates/candidate_pairs.tsv", sep="\t")
snp_rows = []
for p3 in p3s:
    sub = fd[fd.P3 == p3]
    by_chr = {int(c): x for c, x in sub.groupby("chrom")}
    for _, r in cand.iterrows():
        chrom, pos = int(r.goat_chr), int(r.goat_pos)
        w = by_chr.get(chrom)
        ov = w[(w.start <= pos) & (w.end >= pos)] if w is not None else pd.DataFrame()
        snp_rows.append({"P3": p3, "metric": r.metric, "gene_pair": r.gene_pair,
                         "goat_gene": r.goat_gene, "goat_chr": chrom, "goat_pos": pos,
                         "max_fd": float(ov.fd.max()) if len(ov) else np.nan,
                         "top5_fd": bool(len(ov) and (ov.fd >= thresholds[p3][0.05]).any()),
                         "top1_fd": bool(len(ov) and (ov.fd >= thresholds[p3][0.01]).any())})
pd.DataFrame(snp_rows).to_csv(OUT / "aligned_candidate_snps_local_fd.tsv.gz", sep="\t", index=False)

# Compact figure for the enrichment result.
plot = enrich_df[enrich_df.fd_tail == "top5%"].copy()
fig, ax = plt.subplots(figsize=(9, 4.8))
x = np.arange(len(p3s)); width = 0.36
for j, stage in enumerate(("PI", "FST")):
    y = [plot[(plot.P3 == p3) & (plot.stage == stage)].fold_enrichment.iloc[0] for p3 in p3s]
    ax.bar(x + (j-.5)*width, y, width, label=stage)
ax.axhline(1, color="black", lw=.8)
ax.set_xticks(x, [x.replace("_", " ") for x in p3s], rotation=20, ha="right")
ax.set_ylabel("Observed / matched-null overlap")
ax.set_title("Shared selection genes in top 5% local $f_d$ windows")
ax.legend(frameon=False)
fig.tight_layout()
fig.savefig(OUT / "candidate_gene_fd_enrichment.pdf")
fig.savefig(OUT / "candidate_gene_fd_enrichment.png", dpi=300)
plt.close(fig)

print(enrich_df.to_string(index=False))
