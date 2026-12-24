#!/usr/bin/env python3
"""Audit aligned sheep candidate SNP frequencies and ancestral/wild states."""


import subprocess

import numpy as np
import pandas as pd

from project_paths import project_root, tool

BASE = project_root()
ROOT = BASE / "population/sheep_introgression"
OUT = ROOT / "completed_sheep_analysis"
OUT.mkdir(parents=True, exist_ok=True)
BCF = tool("bcftools")
VCF = BASE / "sheep.expanded.vcf.gz"
BED = BASE / "population/candidates/sheep_all_candidate_sites.bed"
SAMPLES = ROOT / "all_analysis_samples.txt"
GROUPS = ROOT / "wild_sample_to_population.tsv"
P3S = ["European_mouflon", "Urial", "Argali", "Snow_sheep", "Thinhorn_sheep", "Bighorn_sheep"]
WILD = ["Asiatic_mouflon"] + P3S
POPS = ["Domestic"] + WILD

candidates = pd.read_csv(BASE / "population/candidate_pairs_with_alleles_and_frequencies.tsv", sep="\t")
candidate_keys = {(int(r.sheep_chr), int(r.sheep_pos)) for r in candidates.itertuples()}

ancestral = {}
with (BASE / "chrall.sheep.ref.alt.aa.snp").open() as handle:
    for line in handle:
        site, ref, alt, ancestor = line.rstrip().split("\t")
        chrom, sep, pos = site.partition("_")
        if sep and chrom.isdigit() and (int(chrom), int(pos)) in candidate_keys:
            ancestral[(int(chrom), int(pos))] = (ref, alt, ancestor)

fd = pd.read_csv(ROOT / "window_50kb_step25kb_fd.tsv.gz", sep="\t")
fd = fd[(fd.n_sites >= 100) & np.isfinite(fd.fd)].copy()
fd_by_p3_chr = {
    p3: {int(chrom): group for chrom, group in frame.groupby("chrom")}
    for p3, frame in fd.groupby("P3")
}
thresholds = {
    p3: (float(frame.fd.quantile(0.95)), float(frame.fd.quantile(0.99)))
    for p3, frame in fd.groupby("P3")
}

fmt = "%CHROM\t%POS\t%REF\t%ALT\t%AC\t%AN" + "".join(
    f"\t%AC_{pop}\t%AN_{pop}" for pop in WILD
) + "\n"
view = subprocess.Popen(
    [str(BCF), "view", "-R", str(BED), "-S", str(SAMPLES), "-Ou", str(VCF)],
    stdout=subprocess.PIPE,
)
fill = subprocess.Popen(
    [str(BCF), "+fill-tags", "-Ou", "--", "-S", str(GROUPS), "-t", "AC,AN"],
    stdin=view.stdout,
    stdout=subprocess.PIPE,
)
view.stdout.close()
query = subprocess.Popen([str(BCF), "query", "-f", fmt], stdin=fill.stdout, stdout=subprocess.PIPE, text=True)
fill.stdout.close()

variants = {}
for line in query.stdout:
    fields = line.rstrip().split("\t")
    chrom, pos, ref, alt = int(fields[0]), int(fields[1]), fields[2], fields[3]
    if "," in alt or len(ref) != 1 or len(alt) != 1:
        continue
    try:
        total_ac, total_an = float(fields[4]), float(fields[5])
    except ValueError:
        continue
    record = {"REF": ref, "ALT": alt}
    raw_wild = {}
    for i, pop in enumerate(WILD):
        try:
            ac, an = float(fields[6 + 2 * i]), float(fields[7 + 2 * i])
        except ValueError:
            ac, an = np.nan, np.nan
        raw_wild[pop] = (ac, an)
        record[f"{pop}_ALT_AC"] = ac
        record[f"{pop}_AN"] = an
        record[f"{pop}_ALT_AF"] = ac / an if np.isfinite(an) and an > 0 else np.nan
    if all(np.isfinite(ac) and np.isfinite(an) for ac, an in raw_wild.values()):
        domestic_ac = total_ac - sum(ac for ac, _ in raw_wild.values())
        domestic_an = total_an - sum(an for _, an in raw_wild.values())
        record["Domestic_ALT_AC"] = domestic_ac
        record["Domestic_AN"] = domestic_an
        record["Domestic_ALT_AF"] = domestic_ac / domestic_an if domestic_an > 0 else np.nan
    variants[(chrom, pos)] = record
if query.wait() or fill.wait() or view.wait():
    raise RuntimeError("bcftools sheep candidate-site pipeline failed")

rows = []
for row in candidates.itertuples(index=False):
    key = (int(row.sheep_chr), int(row.sheep_pos))
    variant = variants.get(key, {})
    ref, alt = variant.get("REF", row.sheep_ref), variant.get("ALT", row.sheep_alt)
    if row.metric == "PI":
        biological_stage = "domestication"
        selected_group, comparison_group = "domestic", "Asiatic_mouflon"
        selected_alt_af, comparison_alt_af = row.sheep_pi_domestic_AF, row.sheep_pi_wild_asiatic_mouflon_AF
        selected_alt_ac, selected_an = row.sheep_pi_domestic_AC, row.sheep_pi_domestic_AN
        comparison_alt_ac, comparison_an = row.sheep_pi_wild_asiatic_mouflon_AC, row.sheep_pi_wild_asiatic_mouflon_AN
    else:
        biological_stage = "improvement"
        selected_group, comparison_group = "improved", "native"
        selected_alt_af, comparison_alt_af = row.sheep_fst_improved_AF, row.sheep_fst_native_AF
        selected_alt_ac, selected_an = row.sheep_fst_improved_AC, row.sheep_fst_improved_AN
        comparison_alt_ac, comparison_an = row.sheep_fst_native_AC, row.sheep_fst_native_AN
    try:
        selected_alt_af, comparison_alt_af = float(selected_alt_af), float(comparison_alt_af)
        selected_allele = alt if selected_alt_af >= comparison_alt_af else ref
        selected_group_af = selected_alt_af if selected_allele == alt else 1 - selected_alt_af
        selected_group_ac = float(selected_alt_ac) if selected_allele == alt else float(selected_an) - float(selected_alt_ac)
        comparison_group_ac = float(comparison_alt_ac) if selected_allele == alt else float(comparison_an) - float(comparison_alt_ac)
        comparison_group_af = comparison_group_ac / float(comparison_an)
    except (TypeError, ValueError):
        selected_allele = ""
        selected_group_ac = selected_an = selected_group_af = np.nan
        comparison_group_ac = comparison_an = comparison_group_af = np.nan
    ancestor = ancestral.get(key, ("", "", ""))[2]
    selected_state = (
        "derived" if selected_allele and ancestor in {ref, alt} and selected_allele != ancestor else
        "ancestral" if selected_allele and selected_allele == ancestor else "unpolarized"
    )
    out = {
        "selection_statistic": row.metric, "biological_stage": biological_stage,
        "gene_pair": row.gene_pair, "sheep_gene": row.sheep_gene,
        "sheep_chr": key[0], "sheep_pos": key[1], "REF": ref, "ALT": alt,
        "ancestral_allele": ancestor,
        "derived_allele": alt if ancestor == ref else ref if ancestor == alt else "",
        "selected_group": selected_group, "comparison_group": comparison_group,
        "selected_allele": selected_allele, "selected_allele_state": selected_state,
        "selected_group_selected_allele_AC": selected_group_ac,
        "selected_group_AN": selected_an,
        "selected_group_selected_allele_AF": selected_group_af,
        "comparison_group_selected_allele_AC": comparison_group_ac,
        "comparison_group_AN": comparison_an,
        "comparison_group_selected_allele_AF": comparison_group_af,
    }
    wild_selected = []
    for pop in POPS:
        alt_ac = variant.get(f"{pop}_ALT_AC", np.nan)
        an = variant.get(f"{pop}_AN", np.nan)
        alt_af = variant.get(f"{pop}_ALT_AF", np.nan)
        selected_ac = (
            alt_ac if selected_allele == alt else an - alt_ac
            if selected_allele == ref and np.isfinite(alt_ac) and np.isfinite(an) else np.nan
        )
        selected_af = selected_ac / an if np.isfinite(selected_ac) and np.isfinite(an) and an > 0 else np.nan
        out[f"{pop}_ALT_AC"] = alt_ac
        out[f"{pop}_AN"] = an
        out[f"{pop}_ALT_AF"] = alt_af
        out[f"{pop}_selected_allele_AC"] = selected_ac
        out[f"{pop}_selected_allele_AF"] = selected_af
        if pop != "Domestic" and np.isfinite(selected_af):
            wild_selected.append((pop, selected_af))
    if wild_selected:
        best_pop, best_af = max(wild_selected, key=lambda value: value[1])
        out["max_wild_Ovis_selected_allele_AF"] = best_af
        out["wild_Ovis_with_max_AF"] = best_pop
        out["selected_allele_common_in_any_wild_Ovis_AFge0.5"] = best_af >= 0.5
        out["selected_allele_high_in_any_wild_Ovis_AFge0.8"] = best_af >= 0.8
    if selected_state == "ancestral":
        out["selected_allele_origin_wild_class"] = "ancestral selected"
    elif selected_state == "derived" and wild_selected and best_af >= 0.5:
        out["selected_allele_origin_wild_class"] = "derived & common in wild"
    elif selected_state == "derived":
        out["selected_allele_origin_wild_class"] = "derived & rare in wild"
    else:
        out["selected_allele_origin_wild_class"] = "unpolarized"
    for p3 in P3S:
        local = fd_by_p3_chr.get(p3, {}).get(key[0])
        local = local[(local.start <= key[1]) & (local.end >= key[1])] if local is not None else pd.DataFrame()
        out[f"{p3}_max_local_fd"] = float(local.fd.max()) if len(local) else np.nan
        out[f"{p3}_in_top5_fd_window"] = bool(len(local) and (local.fd >= thresholds[p3][0]).any())
        out[f"{p3}_in_top1_fd_window"] = bool(len(local) and (local.fd >= thresholds[p3][1]).any())
    rows.append(out)

audit = pd.DataFrame(rows)
audit.to_csv(OUT / "candidate_snp_allele_frequency_audit.tsv", sep="\t", index=False)
summary = (
    audit.groupby(["selection_statistic", "biological_stage", "selected_allele_origin_wild_class"], dropna=False)
    .agg(
        n_records=("sheep_pos", "size"),
        n_common_any_wild=("selected_allele_common_in_any_wild_Ovis_AFge0.5", "sum"),
        n_high_any_wild=("selected_allele_high_in_any_wild_Ovis_AFge0.8", "sum"),
        median_asiatic_selected_AF=("Asiatic_mouflon_selected_allele_AF", "median"),
    )
    .reset_index()
)
summary.to_csv(OUT / "candidate_snp_allele_audit_summary.tsv", sep="\t", index=False)
print(summary.to_string(index=False))
