#!/usr/bin/env python3
"""Polarized goat D and fd using est-sfs ancestral alleles and population AFs."""

from collections import defaultdict

import math
import subprocess
import sys

import numpy as np
import pandas as pd

from project_paths import project_root, tool
BASE = project_root()
OUT = BASE / "population/goat_introgression"
OUT.mkdir(parents=True, exist_ok=True)
VCF = BASE / "goat.expanded.vcf.gz"
AA = BASE / "chrall.goat.ref.alt.aa.snp"
BCF = tool("bcftools")
GROUP_FILE = OUT / "sample_to_population.tsv"
SAMPLE_FILE = OUT / "all_analysis_samples.txt"
P3S = ["Alpine_ibex", "Siberian_ibex", "Iberian_ibex", "Nubian_ibex", "Markhor"]
from project_paths import sample_counts
N = sample_counts(GROUP_FILE, ["Domestic", "Bezoar", *P3S])
MIN_AN = {g: math.ceil(2 * n * 0.8) for g, n in N.items()}
BLOCK = 5_000_000
WIN, STEP = 50_000, 25_000


def split_ancestral():
    aa_dir = OUT / "ancestral_by_chr"
    aa_dir.mkdir(exist_ok=True)
    done = aa_dir / "COMPLETE"
    if done.exists():
        return aa_dir
    handles = {str(c): open(aa_dir / f"chr{c}.tsv", "w") for c in range(1, 30)}
    try:
        with open(AA) as source:
            for line in source:
                fields = line.rstrip().split("\t")
                chrom, sep, pos = fields[0].partition("_")
                if sep and chrom in handles:
                    handles[chrom].write("\t".join([pos] + fields[1:4]) + "\n")
    finally:
        for h in handles.values():
            h.close()
    done.write_text("complete\n")
    return aa_dir


def load_aa(path):
    result = {}
    with open(path) as handle:
        for line in handle:
            pos, ref, alt, ancestral = line.rstrip().split("\t")
            if ancestral == ref or ancestral == alt:
                result[int(pos)] = (ref, alt, ancestral)
    return result


def jackknife(block_values):
    total_num = sum(x[0] for x in block_values.values())
    total_den = sum(x[1] for x in block_values.values())
    estimate = total_num / total_den if total_den else np.nan
    loo = []
    for num, den in block_values.values():
        if total_den != den:
            loo.append((total_num - num) / (total_den - den))
    loo = np.asarray(loo)
    n = len(loo)
    se = math.sqrt((n - 1) / n * np.sum((loo - loo.mean()) ** 2)) if n > 1 else np.nan
    return estimate, se, estimate / se if se and se > 0 else np.nan, n


aa_dir = split_ancestral()
blocks = {p3: defaultdict(lambda: [0.0, 0.0]) for p3 in P3S}
windows = {p3: defaultdict(lambda: [0.0, 0.0, 0, 0.0, 0.0]) for p3 in P3S}
site_counts = defaultdict(int)

tags = ["Domestic", "Bezoar"] + P3S
fmt = "%CHROM\\t%POS\\t%REF\\t%ALT"
for group in tags:
    fmt += f"\\t%AC_{group}\\t%AN_{group}"
fmt += "\\n"

for chrom in range(1, 30):
    aa = load_aa(aa_dir / f"chr{chrom}.tsv")
    if not aa:
        continue
    view = subprocess.Popen([str(BCF), "view", "-r", str(chrom), "-S", str(SAMPLE_FILE),
                             "-Ou", str(VCF)], stdout=subprocess.PIPE)
    fill = subprocess.Popen([str(BCF), "+fill-tags", "-Ou", "--", "-S", str(GROUP_FILE),
                             "-t", "AC,AN"], stdin=view.stdout, stdout=subprocess.PIPE)
    view.stdout.close()
    query = subprocess.Popen([str(BCF), "query", "-f", fmt], stdin=fill.stdout,
                             stdout=subprocess.PIPE, text=True)
    fill.stdout.close()
    for line in query.stdout:
        f = line.rstrip().split("\t")
        pos, ref, alt = int(f[1]), f[2], f[3]
        ancestral = aa.get(pos)
        if ancestral is None or ancestral[0] != ref or ancestral[1] != alt or "," in alt:
            continue
        vals = f[4:]
        freq = {}
        valid = True
        for i, group in enumerate(tags):
            try:
                ac, an = float(vals[2*i]), float(vals[2*i+1])
            except ValueError:
                valid = False
                break
            if an < MIN_AN[group]:
                valid = False
                break
            p_alt = ac / an
            freq[group] = p_alt if ancestral[2] == ref else 1.0 - p_alt
        if not valid:
            continue
        p1, p2 = freq["Bezoar"], freq["Domestic"]
        for p3name in P3S:
            p3 = freq[p3name]
            abba = (1-p1) * p2 * p3
            baba = p1 * (1-p2) * p3
            numerator = abba - baba
            dden = abba + baba
            p_donor = p2 if p2 >= p3 else p3
            fd_den = (1-p1) * p_donor * p_donor - p1 * (1-p_donor) * p_donor
            key = (chrom, (pos-1)//BLOCK)
            blocks[p3name][key][0] += numerator
            blocks[p3name][key][1] += dden
            site_counts[p3name] += 1
            last_start = ((pos - 1) // STEP) * STEP + 1
            for start in (last_start - STEP, last_start):
                if start >= 1 and start <= pos <= start + WIN - 1:
                    w = windows[p3name][(chrom, start)]
                    w[0] += numerator
                    w[1] += fd_den
                    w[2] += 1
                    w[3] += abba
                    w[4] += baba
    if query.wait() or fill.wait() or view.wait():
        raise RuntimeError(f"bcftools pipeline failed on chromosome {chrom}")
    print(f"chromosome {chrom} complete; ancestral sites={len(aa):,}", flush=True)

summary = []
for p3 in P3S:
    d, se, z, nblocks = jackknife(blocks[p3])
    summary.append({"P1": "Bezoar", "P2": "Domestic_goat_panel_only", "P3": p3,
                    "ancestral_polarization": "est-sfs_outgroups", "D": d,
                    "jackknife_SE": se, "Z": z, "n_5Mb_blocks": nblocks,
                    "n_informative_sites": site_counts[p3]})
pd.DataFrame(summary).to_csv(OUT / "genomewide_polarized_D.tsv", sep="\t", index=False)

outrows = []
for p3 in P3S:
    for (chrom, start), (num, den, nsites, abba, baba) in windows[p3].items():
        outrows.append({"P3": p3, "chrom": chrom, "start": start,
                        "end": start + WIN - 1, "n_sites": nsites,
                        "ABBA": abba, "BABA": baba, "D": num/(abba+baba) if abba+baba else np.nan,
                        "fd": num/den if den > 0 else np.nan})
pd.DataFrame(outrows).sort_values(["P3", "chrom", "start"]).to_csv(
    OUT / "window_50kb_step25kb_fd.tsv.gz", sep="\t", index=False)
print(pd.DataFrame(summary).to_string(index=False), flush=True)
