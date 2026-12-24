#!/usr/bin/env python3
"""Audit aligned goat candidate SNP frequencies and ancestral/derived states."""


import subprocess

import numpy as np
import pandas as pd

from project_paths import project_root, tool
BASE = project_root()
ROOT = BASE / "population/goat_introgression"
OUT = ROOT / "completed_goat_analysis"
OUT.mkdir(parents=True, exist_ok=True)
BCF = tool("bcftools")
VCF = BASE / "goat.expanded.vcf.gz"
BED = BASE / "population/candidates/goat_all_candidate_sites.bed"
SAMPLES = ROOT / "all_analysis_samples.txt"
GROUPS = ROOT / "sample_to_population.tsv"
P3S = ["Alpine_ibex", "Siberian_ibex", "Iberian_ibex", "Nubian_ibex", "Markhor"]
POPS = ["Domestic", "Bezoar"] + P3S

candidates = pd.read_csv(BASE / "population/candidate_pairs_with_alleles_and_frequencies.tsv", sep="\t")
candidate_keys = {(int(r.goat_chr), int(r.goat_pos)) for r in candidates.itertuples()}
nubfd = pd.read_csv(ROOT / "window_50kb_step25kb_fd.tsv.gz", sep="\t")
nubfd = nubfd[(nubfd.P3 == "Nubian_ibex") & (nubfd.n_sites >= 100) & np.isfinite(nubfd.fd)]
nubfd5, nubfd1 = nubfd.fd.quantile(.95), nubfd.fd.quantile(.99)
nubfd_chr = {int(c): x for c, x in nubfd.groupby("chrom")}

aa = {}
with open(BASE / "chrall.goat.ref.alt.aa.snp") as h:
    for line in h:
        site, ref, alt, ancestral = line.rstrip().split("\t")
        chrom, sep, pos = site.partition("_")
        if sep and chrom.isdigit() and (int(chrom), int(pos)) in candidate_keys:
            aa[(int(chrom), int(pos))] = (ref, alt, ancestral)

fmt = "%CHROM\\t%POS\\t%REF\\t%ALT"
for pop in POPS:
    fmt += f"\\t%AC_{pop}\\t%AN_{pop}"
fmt += "\\n"
view = subprocess.Popen([str(BCF), "view", "-R", str(BED), "-S", str(SAMPLES), "-Ou", str(VCF)], stdout=subprocess.PIPE)
fill = subprocess.Popen([str(BCF), "+fill-tags", "-Ou", "--", "-S", str(GROUPS), "-t", "AC,AN"],
                        stdin=view.stdout, stdout=subprocess.PIPE)
view.stdout.close()
query = subprocess.Popen([str(BCF), "query", "-f", fmt], stdin=fill.stdout, stdout=subprocess.PIPE, text=True)
fill.stdout.close()

variants = {}
for line in query.stdout:
    f = line.rstrip().split("\t")
    chrom, pos, ref, alt = int(f[0]), int(f[1]), f[2], f[3]
    if "," in alt: continue
    record = {"REF": ref, "ALT": alt}
    for i, pop in enumerate(POPS):
        try: ac, an = float(f[4+2*i]), float(f[5+2*i])
        except ValueError: ac, an = np.nan, np.nan
        record[f"{pop}_AC"] = ac; record[f"{pop}_AN"] = an
        record[f"{pop}_ALT_AF"] = ac/an if an and np.isfinite(an) else np.nan
    variants[(chrom, pos)] = record
if query.wait() or fill.wait() or view.wait():
    raise RuntimeError("bcftools candidate-site pipeline failed")

rows = []
for r in candidates.itertuples(index=False):
    key = (int(r.goat_chr), int(r.goat_pos)); v = variants.get(key, {})
    ref, alt = v.get("REF", r.goat_ref), v.get("ALT", r.goat_alt)
    if r.metric == "PI":
        biological_stage = "domestication"
        selected_group, comparison_group = "domestic", "Bezoar"
        selected_alt_af, comparison_alt_af = r.goat_pi_domestic_AF, r.goat_pi_wild_ibex_AF
        selected_alt_ac, selected_an = r.goat_pi_domestic_AC, r.goat_pi_domestic_AN
        comparison_alt_ac, comparison_an = r.goat_pi_wild_ibex_AC, r.goat_pi_wild_ibex_AN
    else:
        biological_stage = "improvement"
        selected_group, comparison_group = "improved", "native"
        selected_alt_af, comparison_alt_af = r.goat_fst_improved_AF, r.goat_fst_native_AF
        selected_alt_ac, selected_an = r.goat_fst_improved_AC, r.goat_fst_improved_AN
        comparison_alt_ac, comparison_an = r.goat_fst_native_AC, r.goat_fst_native_AN
    try:
        selected_alt_af, comparison_alt_af = float(selected_alt_af), float(comparison_alt_af)
        selected_allele = alt if selected_alt_af >= comparison_alt_af else ref
        selected_group_af = selected_alt_af if selected_allele == alt else 1-selected_alt_af
        selected_group_ac = float(selected_alt_ac) if selected_allele == alt else float(selected_an)-float(selected_alt_ac)
        comparison_group_ac = float(comparison_alt_ac) if selected_allele == alt else float(comparison_an)-float(comparison_alt_ac)
        comparison_group_af = comparison_group_ac/float(comparison_an)
    except (TypeError, ValueError):
        selected_allele, selected_group_af = "", np.nan
        selected_group_ac = selected_an = comparison_group_ac = comparison_an = comparison_group_af = np.nan
    ancestor = aa.get(key, ("", "", ""))[2]
    selected_state = "derived" if selected_allele and ancestor in {ref, alt} and selected_allele != ancestor else \
                     "ancestral" if selected_allele and selected_allele == ancestor else "unpolarized"
    out = {"selection_statistic": r.metric, "biological_stage": biological_stage,
           "gene_pair": r.gene_pair, "goat_gene": r.goat_gene,
           "goat_chr": key[0], "goat_pos": key[1], "REF": ref, "ALT": alt,
           "ancestral_allele": ancestor, "derived_allele": alt if ancestor == ref else ref if ancestor == alt else "",
           "selected_group": selected_group, "comparison_group": comparison_group,
           "selected_allele": selected_allele, "selected_allele_state": selected_state,
           "selected_group_selected_allele_AC": selected_group_ac,
           "selected_group_AN": selected_an,
           "selected_group_selected_allele_AF": selected_group_af,
           "comparison_group_selected_allele_AC": comparison_group_ac,
           "comparison_group_AN": comparison_an,
           "comparison_group_selected_allele_AF": comparison_group_af}
    local = nubfd_chr.get(key[0])
    local = local[(local.start <= key[1]) & (local.end >= key[1])] if local is not None else pd.DataFrame()
    out["max_local_Nubian_fd"] = float(local.fd.max()) if len(local) else np.nan
    out["in_Nubian_top5_fd_window"] = bool(len(local) and (local.fd >= nubfd5).any())
    out["in_Nubian_top1_fd_window"] = bool(len(local) and (local.fd >= nubfd1).any())
    wild_selected_af = []
    for pop in POPS:
        alt_ac = v.get(f"{pop}_AC", np.nan)
        an = v.get(f"{pop}_AN", np.nan)
        alt_af = v.get(f"{pop}_ALT_AF", np.nan)
        sel_af = alt_af if selected_allele == alt else 1-alt_af if selected_allele == ref and np.isfinite(alt_af) else np.nan
        sel_ac = alt_ac if selected_allele == alt else an-alt_ac if selected_allele == ref and np.isfinite(alt_ac) and np.isfinite(an) else np.nan
        out[f"{pop}_ALT_AC"] = alt_ac
        out[f"{pop}_ALT_AF"] = alt_af
        out[f"{pop}_selected_allele_AC"] = sel_ac
        out[f"{pop}_selected_allele_AF"] = sel_af
        out[f"{pop}_AN"] = an
        if pop != "Domestic" and np.isfinite(sel_af): wild_selected_af.append((pop, sel_af))
    if wild_selected_af:
        best_pop, best_af = max(wild_selected_af, key=lambda z: z[1])
        out["max_wild_Capra_selected_allele_AF"] = best_af
        out["wild_Capra_with_max_AF"] = best_pop
        out["selected_allele_common_in_any_wild_Capra_AFge0.5"] = best_af >= .5
        out["selected_allele_high_in_any_wild_Capra_AFge0.8"] = best_af >= .8
    if selected_state == "ancestral":
        out["selected_allele_origin_wild_class"] = "ancestral selected"
    elif selected_state == "derived" and wild_selected_af and best_af >= .5:
        out["selected_allele_origin_wild_class"] = "derived & common in wild"
    elif selected_state == "derived":
        out["selected_allele_origin_wild_class"] = "derived & rare in wild"
    else:
        out["selected_allele_origin_wild_class"] = "unpolarized"
    rows.append(out)

audit = pd.DataFrame(rows)
audit.to_csv(OUT / "candidate_snp_allele_frequency_audit.tsv", sep="\t", index=False)
summary = (audit.groupby(["selection_statistic", "biological_stage", "selected_allele_origin_wild_class"], dropna=False)
           .agg(n_records=("goat_pos", "size"),
                n_common_any_wild=("selected_allele_common_in_any_wild_Capra_AFge0.5", "sum"),
                n_high_any_wild=("selected_allele_high_in_any_wild_Capra_AFge0.8", "sum"),
                median_nubian_selected_AF=("Nubian_ibex_selected_allele_AF", "median"))
           .reset_index())
summary.to_csv(OUT / "candidate_snp_allele_audit_summary.tsv", sep="\t", index=False)
print(summary.to_string(index=False))
