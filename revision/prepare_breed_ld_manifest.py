#!/usr/bin/env python3
"""Build the LD breed/sample manifest from the VCFs and metadata."""


import subprocess

import pandas as pd

from project_paths import project_root, tool

BASE = project_root()
ROOT = BASE / "ld_decay" / "breed_level_unpruned"
ROOT.mkdir(parents=True, exist_ok=True)
(ROOT / "samples").mkdir(exist_ok=True)

SPECS = {
    "goat": {
        "metadata": BASE / "Capra_sample.info",
        "vcf": BASE / "goat.panel.vcf.gz",
        "code": "Code",
        "category": "Categories",
        "sample": "Accession number (RUN)",
    },
    "sheep": {
        "metadata": BASE / "Ovis_sample.info",
        "vcf": BASE / "sheep.panel.vcf.gz",
        "code": "Codes",
        "category": "Category",
        "sample": "Sample ID",
    },
}

rows = []
for species, spec in SPECS.items():
    data = pd.read_csv(spec["metadata"], sep="\t", skiprows=1, dtype=str).fillna("")
    vcf_samples = subprocess.check_output(
        [tool("bcftools"), "query", "-l", str(spec["vcf"])],
        text=True,
    ).splitlines()
    selected = data[data[spec["sample"]].isin(vcf_samples)].copy()
    if len(selected) != len(vcf_samples) or selected[spec["sample"]].nunique() != len(vcf_samples):
        raise RuntimeError(f"{species}: metadata-to-VCF sample mapping is not one-to-one")

    for code, group in selected.groupby(spec["code"], sort=True):
        category = group[spec["category"]].iloc[0]
        if "wild" in category.lower():
            continue
        n = len(group)
        breed_type = "improved" if "improved" in category.lower() else "landrace"
        eligible = n >= 3
        reason = "" if eligible else "n_samples_lt_3_unreliable_within_breed_LD"
        keep = ROOT / "samples" / f"{species}.{code}.keep"
        keep.write_text("#IID\n" + "\n".join(group[spec["sample"]]) + "\n")
        names = sorted(set(group["Species/Breeds"]))
        rows.append({
            "species": species,
            "breed": code,
            "breed_name": " / ".join(names),
            "breed_type": breed_type,
            "n_samples": n,
            "analysis_eligible": eligible,
            "exclusion_reason": reason,
            "sample_file": str(keep),
            "input_vcf": str(spec["vcf"]),
        })

manifest = pd.DataFrame(rows).sort_values(["species", "breed"])
manifest.to_csv(ROOT / "breed_manifest.tsv", sep="\t", index=False)
print(manifest.groupby(["species", "analysis_eligible"]).size())
