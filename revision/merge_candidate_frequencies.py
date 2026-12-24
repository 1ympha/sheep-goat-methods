#!/usr/bin/env python3
"""Join group allele counts and REF/ALT onto paired candidate sites."""

import argparse
import csv
from pathlib import Path


GROUPS = {
    "PI": {
        "sheep": ["sheep_pi_wild_asiatic_mouflon", "sheep_pi_domestic"],
        "goat": ["goat_pi_wild_ibex", "goat_pi_domestic"],
    },
    "FST": {
        "sheep": ["sheep_fst_native", "sheep_fst_improved"],
        "goat": ["goat_fst_native", "goat_fst_improved"],
    },
}


def read_frequency(path):
    values = {}
    with path.open(encoding="utf-8") as stream:
        reader = csv.DictReader(stream, delimiter="\t")
        for row in reader:
            values[(row["CHROM"], row["POS"])] = row
    return values


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--candidate-pairs", required=True, type=Path)
    parser.add_argument("--frequencies-directory", required=True, type=Path)
    parser.add_argument("--output", required=True, type=Path)
    args = parser.parse_args()

    frequency = {}
    for stage, species_groups in GROUPS.items():
        for species, groups in species_groups.items():
            for group in groups:
                frequency[(stage, species, group)] = read_frequency(args.frequencies_directory / f"{group}.tsv")

    with args.candidate_pairs.open(encoding="utf-8") as source:
        reader = csv.DictReader(source, delimiter="\t")
        base_fields = reader.fieldnames
        added = []
        for species in ("goat", "sheep"):
            added.extend([f"{species}_ref", f"{species}_alt"])
            for stage_groups in GROUPS.values():
                for group in stage_groups[species]:
                    if group not in [field.rsplit("_", 1)[0] for field in added]:
                        added.extend([f"{group}_AN", f"{group}_AC", f"{group}_AF", f"{group}_NS"])
        # Preserve order while removing duplicates.
        fields = list(dict.fromkeys(base_fields + added))
        with args.output.open("w", encoding="utf-8", newline="") as target:
            writer = csv.DictWriter(target, fieldnames=fields, delimiter="\t", lineterminator="\n")
            writer.writeheader()
            for row in reader:
                stage = row["metric"]
                for species in ("goat", "sheep"):
                    key = (row[f"{species}_chr"], row[f"{species}_pos"])
                    groups = GROUPS[stage][species]
                    records = [frequency[(stage, species, group)].get(key) for group in groups]
                    representative = next((record for record in records if record), None)
                    row[f"{species}_ref"] = representative["REF"] if representative else ""
                    row[f"{species}_alt"] = representative["ALT"] if representative else ""
                    for group, record in zip(groups, records):
                        for statistic in ("AN", "AC", "AF", "NS"):
                            row[f"{group}_{statistic}"] = record[statistic] if record else ""
                writer.writerow(row)


if __name__ == "__main__":
    main()
