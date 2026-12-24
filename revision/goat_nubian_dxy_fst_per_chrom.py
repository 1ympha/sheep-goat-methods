#!/usr/bin/env python3
"""Per-chromosome/merge implementation of goat Nubian dXY and Hudson FST."""

from collections import defaultdict

import argparse
import math
import subprocess

import pandas as pd

from project_paths import project_root, tool
BASE = project_root()
OUT = BASE / "population/goat_introgression/dxy_fst"
PERCHR = OUT / "per_chrom"
PERCHR.mkdir(parents=True, exist_ok=True)
VCF = BASE / "goat.expanded.vcf.gz"
BCF = tool("bcftools")
SAMPLES = OUT / "domestic_nubian.samples.txt"
GROUPS = OUT / "domestic_nubian.groups.tsv"
WIN, STEP = 50_000, 25_000
from project_paths import sample_counts
sizes = sample_counts(GROUPS, ["Domestic", "Nubian_ibex"])
MIN_AN_DOMESTIC = math.ceil(2 * sizes["Domestic"] * .8)
MIN_AN_NUBIAN = math.ceil(2 * sizes["Nubian_ibex"] * .8)


def run_chrom(chrom):
    target = PERCHR / f"chr{chrom}.tsv.gz"
    if target.exists() and target.stat().st_size > 100:
        print(f"chromosome {chrom} cached", flush=True); return
    windows = defaultdict(lambda: [0.0, 0.0, 0.0, 0])
    fmt = "%CHROM\\t%POS\\t%AC_Domestic\\t%AN_Domestic\\t%AC_Nubian_ibex\\t%AN_Nubian_ibex\\n"
    view = subprocess.Popen([str(BCF), "view", "-r", str(chrom), "-S", str(SAMPLES), "-Ou", str(VCF)], stdout=subprocess.PIPE)
    fill = subprocess.Popen([str(BCF), "+fill-tags", "-Ou", "--", "-S", str(GROUPS), "-t", "AC,AN"],
                            stdin=view.stdout, stdout=subprocess.PIPE)
    view.stdout.close()
    query = subprocess.Popen([str(BCF), "query", "-f", fmt], stdin=fill.stdout, stdout=subprocess.PIPE, text=True)
    fill.stdout.close()
    for line in query.stdout:
        f = line.rstrip().split("\t"); pos = int(f[1])
        try: ac1, an1, ac2, an2 = map(float, f[2:6])
        except ValueError: continue
        if an1 < MIN_AN_DOMESTIC or an2 < MIN_AN_NUBIAN: continue
        p1, p2 = ac1/an1, ac2/an2
        dxy = p1*(1-p2) + p2*(1-p1)
        fst_num = (p1-p2)**2 - p1*(1-p1)/(an1-1) - p2*(1-p2)/(an2-1)
        last = ((pos-1)//STEP)*STEP+1
        for start in (last-STEP, last):
            if start >= 1 and start <= pos <= start+WIN-1:
                w = windows[start]; w[0] += dxy; w[1] += fst_num; w[2] += dxy; w[3] += 1
    if query.wait() or fill.wait() or view.wait(): raise RuntimeError(f"pipeline failed chr{chrom}")
    rows = [{"chrom": chrom, "start": start, "end": start+WIN-1,
             "n_retained_callable_snps": v[3], "dxy_sum_retained_snps": v[0],
             "dxy_per_bp_retained_snp_vcf": v[0]/WIN,
             "mean_pairwise_difference_per_retained_snp": v[0]/v[3] if v[3] else float("nan"),
             "hudson_fst": v[1]/v[2] if v[2] > 0 else float("nan")} for start, v in windows.items()]
    pd.DataFrame(rows).sort_values("start").to_csv(target, sep="\t", index=False)
    print(f"chromosome {chrom} complete: {len(rows)} windows", flush=True)


def merge():
    frames = []
    for chrom in range(1, 30):
        path = PERCHR / f"chr{chrom}.tsv.gz"
        if not path.exists(): raise FileNotFoundError(path)
        frames.append(pd.read_csv(path, sep="\t"))
    x = pd.concat(frames, ignore_index=True).sort_values(["chrom", "start"])
    x.to_csv(OUT / "domestic_vs_nubian.window50kb_step25kb.dxy_fst.tsv.gz", sep="\t", index=False)
    (OUT / "COMPLETE").write_text("complete\n")
    print(f"merged {len(x):,} windows", flush=True)


ap = argparse.ArgumentParser(); ap.add_argument("--chrom", type=int); ap.add_argument("--merge", action="store_true")
args = ap.parse_args()
if args.merge: merge()
elif args.chrom: run_chrom(args.chrom)
else: ap.error("use --chrom N or --merge")
