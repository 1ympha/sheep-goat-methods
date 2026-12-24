#!/usr/bin/env python3
"""Prepare nonoverlapping Ovis groups for Population analyses."""


import subprocess

import pandas as pd

from project_paths import project_root, tool

BASE = project_root()
OUT = BASE / "population/sheep_introgression"
OUT.mkdir(parents=True, exist_ok=True)
VCF = BASE / "sheep.expanded.vcf.gz"
BCF = tool("bcftools")
TABLE = BASE / "wild_table.xlsx"
PI_AMUF = BASE / "population/sample_groups/sheep_pi_wild_asiatic_mouflon.samples.txt"

taxon_to_group = {
    "Ovis musimon": "European_mouflon",
    "Ovis vignei": "Urial",
    "Ovis ammon": "Argali",
    "Ovis nivicola": "Snow_sheep",
    "Ovis dalli": "Thinhorn_sheep",
    "Ovis canadensis": "Bighorn_sheep",
}

vcf_samples = set(
    subprocess.check_output([str(BCF), "query", "-l", str(VCF)], text=True).splitlines()
)
x = pd.read_excel(TABLE, sheet_name="Table S1", header=1)
x.columns = [
    "organism", "breed", "code", "category", "region", "location", "sample_id",
    "biosample", "depth", "run", "project", "latitude", "longitude", "source",
]
x[["organism", "breed", "code", "category", "region", "location"]] = x[
    ["organism", "breed", "code", "category", "region", "location"]
].ffill()


def resolve(row):
    for value in (row.sample_id, row.run, row.biosample):
        if pd.notna(value):
            value = str(value).strip()
            if value in vcf_samples:
                return value
    return ""


x["resolved_sample"] = x.apply(resolve, axis=1)
domestic = set(
    x.loc[x.category.isin(["Native sheep", "Improved sheep"]), "resolved_sample"]
) - {""}
asiatic = {s.strip() for s in PI_AMUF.read_text().splitlines() if s.strip()}
groups = {"Domestic": domestic, "Asiatic_mouflon": asiatic}
for organism, group in taxon_to_group.items():
    groups[group] = set(x.loc[x.organism.eq(organism), "resolved_sample"]) - {""}

assert all(groups.values()), "Missing population"
assert all(s <= vcf_samples for s in groups.values())
group_items = list(groups.items())
assert all(
    not a.intersection(b)
    for i, (_, a) in enumerate(group_items)
    for _, b in group_items[i + 1 :]
)

with (OUT / "sample_to_population.tsv").open("w") as handle:
    for group in sorted(groups):
        for sample in sorted(groups[group]):
            handle.write(f"{sample}\t{group}\n")
# Avoid short domestic IDs in the fill-tags group file. Reconstruct domestic
# allele counts by subtracting disjoint wild groups from the combined counts.
with (OUT / "wild_sample_to_population.tsv").open("w") as handle:
    for group in sorted(g for g in groups if g != "Domestic"):
        for sample in sorted(groups[group]):
            handle.write(f"{sample}\t{group}\n")
with (OUT / "all_analysis_samples.txt").open("w") as handle:
    for sample in sorted(set().union(*groups.values())):
        handle.write(sample + "\n")
for group, samples in groups.items():
    (OUT / f"{group}.samples.txt").write_text("\n".join(sorted(samples)) + "\n")
with (OUT / "population_summary.tsv").open("w") as handle:
    handle.write("population\tn_samples\tsource\n")
    for group in sorted(groups):
        if group == "Domestic":
            source = "Table_S1_native_and_improved_sheep"
        elif group == "Asiatic_mouflon":
            source = "SP_Table_S6_PI_wild_ancestor"
        else:
            source = "Table_S1_related_wild_Ovis"
        handle.write(f"{group}\t{len(groups[group])}\t{source}\n")

audit = x[x.resolved_sample.ne("")].copy()
audit["analysis_population"] = "excluded"
for group, samples in groups.items():
    audit.loc[audit.resolved_sample.isin(samples), "analysis_population"] = group
audit.to_csv(OUT / "supplementary_sample_mapping_audit.tsv", sep="\t", index=False)

excluded = sorted(vcf_samples - set().union(*groups.values()))
(OUT / "excluded_vcf_samples.txt").write_text("\n".join(excluded) + "\n")
print({g: len(s) for g, s in groups.items()})
print(f"analysis samples={len(set().union(*groups.values()))}; excluded VCF samples={len(excluded)}")
