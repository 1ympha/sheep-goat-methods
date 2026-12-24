#!/usr/bin/env python3
"""Prepare nonoverlapping goat groups for polarized ABBA-BABA analyses."""


import csv
import subprocess

from project_paths import project_root, tool
BASE = project_root()
OUT = BASE / "population/goat_introgression"
OUT.mkdir(parents=True, exist_ok=True)
BCFTOOLS = tool("bcftools")
VCF_PANEL = BASE / "goat.panel.vcf.gz"
VCF_EXPANDED = BASE / "goat.expanded.vcf.gz"


def samples(path):
    x = subprocess.run([str(BCFTOOLS), "query", "-l", str(path)], check=True,
                       capture_output=True, text=True).stdout
    return {s for s in x.splitlines() if s}


panel_ids, expanded_ids = samples(VCF_PANEL), samples(VCF_EXPANDED)
wild_panel = {x.strip() for x in open(BASE / "population/sample_groups/goat_pi_wild_ibex.samples.txt") if x.strip()}
groups = {"Domestic": panel_ids - wild_panel, "Bezoar": wild_panel}

taxon_to_group = {
    "Capra pyrenaica": "Iberian_ibex",
    "Capra nubiana": "Nubian_ibex",
    "Capra ibex": "Alpine_ibex",
    "Capra sibirica": "Siberian_ibex",
    "Capra falconeri": "Markhor",
}
with open(BASE / "related_wild_sample_audit/wild_and_related_samples_vcf_audit.tsv") as handle:
    for row in csv.DictReader(handle, delimiter="\t"):
        group = taxon_to_group.get(row["organism"])
        sample = row["matched_id_goat_expanded"]
        if group and sample:
            groups.setdefault(group, set()).add(sample)

assert groups["Domestic"] <= expanded_ids
assert groups["Bezoar"] <= expanded_ids
assert all(len(a & b) == 0 for i, a in enumerate(groups.values()) for b in list(groups.values())[i + 1:])

with open(OUT / "sample_to_population.tsv", "w") as handle:
    for group in sorted(groups):
        for sample in sorted(groups[group]):
            handle.write(f"{sample}\t{group}\n")

with open(OUT / "all_analysis_samples.txt", "w") as handle:
    for sample in sorted(set().union(*groups.values())):
        handle.write(sample + "\n")

with open(OUT / "population_summary.tsv", "w") as handle:
    handle.write("population\tn_samples\tsource\n")
    for group in sorted(groups):
        source = "goat_panel" if group in {"Domestic", "Bezoar"} else "goat_expanded_related_wild"
        handle.write(f"{group}\t{len(groups[group])}\t{source}\n")

print({k: len(v) for k, v in sorted(groups.items())})

# Stage the two-population files before dispatching chromosome jobs.
target = OUT / "dxy_fst"
target.mkdir(exist_ok=True)
with (target / "domestic_nubian.samples.txt").open("w") as sample_out, \
     (target / "domestic_nubian.groups.tsv").open("w") as group_out:
    for group in ("Domestic", "Nubian_ibex"):
        for sample in sorted(groups[group]):
            sample_out.write(sample + "\n")
            group_out.write(f"{sample}\t{group}\n")
