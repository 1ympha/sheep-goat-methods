#!/usr/bin/env python3
"""Per-chromosome polarized D/fd and relative dXY/FST for sheep Population."""

from collections import defaultdict

import argparse
import math
import subprocess

import numpy as np
import pandas as pd

from project_paths import project_root, tool

BASE = project_root()
ROOT = BASE / "population/sheep_introgression"
PERCHR = ROOT / "per_chrom"
AADIR = ROOT / "ancestral_by_chr"
PERCHR.mkdir(parents=True, exist_ok=True)
AADIR.mkdir(parents=True, exist_ok=True)
VCF = BASE / "sheep.expanded.vcf.gz"
AA = BASE / "chrall.sheep.ref.alt.aa.snp"
BCF = tool("bcftools")
GROUP_FILE = ROOT / "wild_sample_to_population.tsv"
SAMPLE_FILE = ROOT / "all_analysis_samples.txt"
P3S = [
    "European_mouflon", "Urial", "Argali", "Snow_sheep",
    "Thinhorn_sheep", "Bighorn_sheep",
]
from project_paths import sample_counts
N = sample_counts(ROOT / "sample_to_population.tsv", ["Domestic", "Asiatic_mouflon", *P3S])
MIN_AN = {group: math.ceil(2 * n * 0.8) for group, n in N.items()}
BLOCK = 5_000_000
WIN, STEP = 50_000, 25_000
AUTOSOMES = range(1, 27)


def split_ancestral():
    done = AADIR / "COMPLETE"
    if done.exists() and all((AADIR / f"chr{c}.tsv").exists() for c in AUTOSOMES):
        return
    handles = {str(c): (AADIR / f"chr{c}.tsv").open("w") for c in AUTOSOMES}
    try:
        with AA.open() as source:
            for line in source:
                fields = line.rstrip().split("\t")
                chrom, sep, pos = fields[0].partition("_")
                if sep and chrom in handles:
                    handles[chrom].write("\t".join([pos] + fields[1:4]) + "\n")
    finally:
        for handle in handles.values():
            handle.close()
    done.write_text("complete\n")


def load_ancestral(chrom):
    result = {}
    with (AADIR / f"chr{chrom}.tsv").open() as handle:
        for line in handle:
            pos, ref, alt, ancestral = line.rstrip().split("\t")
            if ancestral in {ref, alt}:
                result[int(pos)] = (ref, alt, ancestral)
    return result


def starts_for_position(pos):
    last = ((pos - 1) // STEP) * STEP + 1
    for start in (last - STEP, last):
        if start >= 1 and start <= pos <= start + WIN - 1:
            yield start


def run_chrom(chrom):
    block_path = PERCHR / f"chr{chrom}.blocks.tsv.gz"
    window_path = PERCHR / f"chr{chrom}.windows.tsv.gz"
    if block_path.exists() and block_path.stat().st_size > 100 and window_path.exists() and window_path.stat().st_size > 100:
        print(f"chromosome {chrom} cached", flush=True)
        return
    ancestral = load_ancestral(chrom)
    blocks = {p3: defaultdict(lambda: [0.0, 0.0, 0]) for p3 in P3S}
    # D numerator, fd denominator, fd n, ABBA, BABA, dXY sum,
    # Hudson numerator, Hudson denominator, retained SNP n.
    windows = {p3: defaultdict(lambda: [0.0, 0.0, 0, 0.0, 0.0, 0.0, 0.0, 0.0, 0]) for p3 in P3S}
    wild_tags = ["Asiatic_mouflon"] + P3S
    fmt = "%CHROM\t%POS\t%REF\t%ALT\t%AC\t%AN" + "".join(
        f"\t%AC_{group}\t%AN_{group}" for group in wild_tags
    ) + "\n"
    view = subprocess.Popen(
        [str(BCF), "view", "-r", str(chrom), "-S", str(SAMPLE_FILE), "-Ou", str(VCF)],
        stdout=subprocess.PIPE,
    )
    fill = subprocess.Popen(
        [str(BCF), "+fill-tags", "-Ou", "--", "-S", str(GROUP_FILE), "-t", "AC,AN"],
        stdin=view.stdout,
        stdout=subprocess.PIPE,
    )
    view.stdout.close()
    query = subprocess.Popen(
        [str(BCF), "query", "-f", fmt], stdin=fill.stdout, stdout=subprocess.PIPE, text=True
    )
    fill.stdout.close()
    for line in query.stdout:
        fields = line.rstrip().split("\t")
        pos, ref, alt = int(fields[1]), fields[2], fields[3]
        if "," in alt or len(ref) != 1 or len(alt) != 1:
            continue
        values = fields[4:]
        counts = {}
        raw_wild_counts = {}
        try:
            total_ac, total_an = float(values[0]), float(values[1])
        except ValueError:
            continue
        for i, group in enumerate(wild_tags):
            try:
                ac, an = float(values[2 + 2 * i]), float(values[3 + 2 * i])
            except ValueError:
                continue
            raw_wild_counts[group] = (ac, an)
            if an >= MIN_AN[group] and an > 0:
                counts[group] = (ac, an, ac / an)
        # Subtract mutually exclusive wild groups from the complete sample totals.
        if all(group in raw_wild_counts for group in wild_tags):
            domestic_ac = total_ac - sum(raw_wild_counts[group][0] for group in wild_tags)
            domestic_an = total_an - sum(raw_wild_counts[group][1] for group in wild_tags)
            if domestic_an >= MIN_AN["Domestic"] and domestic_an > 0:
                counts["Domestic"] = (domestic_ac, domestic_an, domestic_ac / domestic_an)

        # Relative dXY and supporting Hudson FST do not require polarization.
        if "Domestic" in counts:
            p_dom, an_dom = counts["Domestic"][2], counts["Domestic"][1]
            for p3name in P3S:
                if p3name not in counts:
                    continue
                p3, an3 = counts[p3name][2], counts[p3name][1]
                dxy = p_dom * (1 - p3) + p3 * (1 - p_dom)
                fst_num = (p_dom - p3) ** 2 - p_dom * (1 - p_dom) / (an_dom - 1) - p3 * (1 - p3) / (an3 - 1)
                for start in starts_for_position(pos):
                    w = windows[p3name][start]
                    w[5] += dxy
                    w[6] += fst_num
                    w[7] += dxy
                    w[8] += 1

        state = ancestral.get(pos)
        if state is None or state[0] != ref or state[1] != alt:
            continue
        if "Domestic" not in counts or "Asiatic_mouflon" not in counts:
            continue
        ancestor = state[2]

        def derived_frequency(group):
            p_alt = counts[group][2]
            return p_alt if ancestor == ref else 1.0 - p_alt

        p1, p2 = derived_frequency("Asiatic_mouflon"), derived_frequency("Domestic")
        for p3name in P3S:
            if p3name not in counts:
                continue
            p3 = derived_frequency(p3name)
            abba = (1 - p1) * p2 * p3
            baba = p1 * (1 - p2) * p3
            numerator = abba - baba
            d_den = abba + baba
            donor = p2 if p2 >= p3 else p3
            fd_den = (1 - p1) * donor * donor - p1 * (1 - donor) * donor
            block = (pos - 1) // BLOCK
            b = blocks[p3name][block]
            b[0] += numerator
            b[1] += d_den
            b[2] += 1
            for start in starts_for_position(pos):
                w = windows[p3name][start]
                w[0] += numerator
                w[1] += fd_den
                w[2] += 1
                w[3] += abba
                w[4] += baba

    if query.wait() or fill.wait() or view.wait():
        raise RuntimeError(f"bcftools pipeline failed on chromosome {chrom}")

    block_rows = []
    for p3name in P3S:
        for block, (num, den, nsites) in blocks[p3name].items():
            block_rows.append(
                {"P3": p3name, "chrom": chrom, "block_5Mb": block,
                 "D_numerator": num, "D_denominator": den, "n_informative_sites": nsites}
            )
    window_rows = []
    for p3name in P3S:
        for start, values in windows[p3name].items():
            num, fd_den, nfd, abba, baba, dxy_sum, fst_num, fst_den, ndxy = values
            window_rows.append(
                {"P3": p3name, "chrom": chrom, "start": start, "end": start + WIN - 1,
                 "n_fd_sites": nfd, "ABBA": abba, "BABA": baba,
                 "D": num / (abba + baba) if abba + baba else np.nan,
                 "fd": num / fd_den if fd_den > 0 else np.nan,
                 "n_retained_callable_snps": ndxy, "dxy_sum_retained_snps": dxy_sum,
                 "dxy_per_bp_retained_snp_vcf": dxy_sum / WIN,
                 "mean_pairwise_difference_per_retained_snp": dxy_sum / ndxy if ndxy else np.nan,
                 "hudson_fst": fst_num / fst_den if fst_den > 0 else np.nan}
            )
    pd.DataFrame(block_rows).sort_values(["P3", "block_5Mb"]).to_csv(block_path, sep="\t", index=False)
    pd.DataFrame(window_rows).sort_values(["P3", "start"]).to_csv(window_path, sep="\t", index=False)
    print(
        f"chromosome {chrom} complete: ancestral={len(ancestral):,}, windows={len(window_rows):,}",
        flush=True,
    )


def jackknife(frame):
    total_num = frame.D_numerator.sum()
    total_den = frame.D_denominator.sum()
    estimate = total_num / total_den if total_den else np.nan
    loo = (total_num - frame.D_numerator) / (total_den - frame.D_denominator)
    loo = loo[np.isfinite(loo)].to_numpy()
    n = len(loo)
    se = math.sqrt((n - 1) / n * np.sum((loo - loo.mean()) ** 2)) if n > 1 else np.nan
    return estimate, se, estimate / se if se and se > 0 else np.nan, n


def merge():
    block_frames, window_frames = [], []
    for chrom in AUTOSOMES:
        bp = PERCHR / f"chr{chrom}.blocks.tsv.gz"
        wp = PERCHR / f"chr{chrom}.windows.tsv.gz"
        if not bp.exists() or not wp.exists():
            raise FileNotFoundError(f"missing chromosome outputs: {chrom}")
        block_frames.append(pd.read_csv(bp, sep="\t"))
        window_frames.append(pd.read_csv(wp, sep="\t"))
    blocks = pd.concat(block_frames, ignore_index=True)
    windows = pd.concat(window_frames, ignore_index=True).sort_values(["P3", "chrom", "start"])
    summary = []
    for p3name in P3S:
        z = blocks[blocks.P3.eq(p3name)]
        d, se, zscore, nblocks = jackknife(z)
        summary.append(
            {"P1": "Asiatic_mouflon_PI_group", "P2": "Domestic_TableS1",
             "P3": p3name, "ancestral_polarization": "est-sfs_outgroups",
             "D": d, "jackknife_SE": se, "Z": zscore, "n_5Mb_blocks": nblocks,
             "n_informative_sites": int(z.n_informative_sites.sum())}
        )
    pd.DataFrame(summary).to_csv(ROOT / "genomewide_polarized_D.tsv", sep="\t", index=False)
    windows.to_csv(ROOT / "window_50kb_step25kb_fd_dxy_fst.tsv.gz", sep="\t", index=False)
    windows[["P3", "chrom", "start", "end", "n_fd_sites", "ABBA", "BABA", "D", "fd"]].rename(
        columns={"n_fd_sites": "n_sites"}
    ).to_csv(ROOT / "window_50kb_step25kb_fd.tsv.gz", sep="\t", index=False)
    dxy_dir = ROOT / "dxy_fst"
    dxy_dir.mkdir(exist_ok=True)
    windows[[
        "P3", "chrom", "start", "end", "n_retained_callable_snps",
        "dxy_sum_retained_snps", "dxy_per_bp_retained_snp_vcf",
        "mean_pairwise_difference_per_retained_snp", "hudson_fst",
    ]].to_csv(dxy_dir / "domestic_vs_related_wild.window50kb_step25kb.dxy_fst.tsv.gz", sep="\t", index=False)
    (ROOT / "COMPLETE").write_text("complete\n")
    print(pd.DataFrame(summary).to_string(index=False), flush=True)
    print(f"merged windows={len(windows):,}", flush=True)


parser = argparse.ArgumentParser()
parser.add_argument("--split-ancestral", action="store_true")
parser.add_argument("--chrom", type=int)
parser.add_argument("--merge", action="store_true")
args = parser.parse_args()
if args.split_ancestral:
    split_ancestral()
elif args.chrom:
    run_chrom(args.chrom)
elif args.merge:
    merge()
else:
    parser.error("use --split-ancestral, --chrom N, or --merge")
