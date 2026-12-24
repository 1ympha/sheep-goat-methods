#!/usr/bin/env python3
"""Create PLINK keep files and non-overlapping wild/native/improved labels."""

import argparse
import csv
from pathlib import Path


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("audit", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    args.output.mkdir(parents=True, exist_ok=True)

    labels = {"sheep": {}, "goat": {}}
    with args.audit.open(encoding="utf-8") as stream:
        for row in csv.DictReader(stream, delimiter="\t"):
            if row["present_in_vcf"] != "True" or not row["vcf_sample_id"]:
                continue
            group = row["group"]
            if "wild" in group:
                label = "wild_ancestor"
            elif group.endswith("_improved"):
                label = "improved"
            elif group.endswith("_native"):
                label = "native"
            else:
                continue
            labels[row["species"]][row["vcf_sample_id"]] = label

    with (args.output / "local_pca_sample_metadata.tsv").open("w", encoding="utf-8", newline="") as stream:
        writer = csv.writer(stream, delimiter="\t", lineterminator="\n")
        writer.writerow(["species", "sample_id", "group"])
        for species in ("sheep", "goat"):
            for sample, group in sorted(labels[species].items()):
                writer.writerow([species, sample, group])
    for species in ("sheep", "goat"):
        with (args.output / f"{species}.keep").open("w", encoding="utf-8") as stream:
            for sample in sorted(labels[species]):
                stream.write(sample + "\n")


if __name__ == "__main__":
    main()
