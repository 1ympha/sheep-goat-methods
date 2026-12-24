#!/usr/bin/env python3
"""Normalize Tables S14-S17 and prepare exact VCF regions for allele counting."""

import argparse
import csv
from pathlib import Path


BASE_COLUMNS = [
    "gene_pair", "goat_gene", "sheep_gene", "metric", "alignment_pos",
    "goat_relative_pos", "sheep_relative_pos", "goat_chr", "sheep_chr",
    "goat_pos", "sheep_pos", "goat_selection_value", "sheep_selection_value",
    "goat_reverse", "sheep_reverse", "goat_annotation", "sheep_annotation",
]


def read_table(path):
    with path.open(encoding="utf-8", newline="") as stream:
        rows = list(csv.reader(stream, delimiter="\t"))
    header = [value.strip() for value in rows[1]]
    records = []
    for row in rows[2:]:
        if not row or not row[0].strip():
            continue
        padded = row + [""] * (len(header) - len(row))
        records.append(dict(zip(header, padded)))
    return records


def annotation_key(record):
    return (
        record.get("Gene_pair", ""), record.get("Alignment_pos", ""),
        record.get("Goat_chr", ""), record.get("Goat_genomic_pos", ""),
        record.get("Sheep_chr", ""), record.get("Sheep_genomic_pos", ""),
    )


def normalize(stage, final_record, detail):
    return {
        "gene_pair": final_record.get("Gene_pair", ""),
        "goat_gene": final_record.get("Goat_gene", ""),
        "sheep_gene": final_record.get("Sheep_gene", ""),
        "metric": stage,
        "alignment_pos": final_record.get("Alignment_pos", ""),
        "goat_relative_pos": final_record.get("Goat_relative_pos", ""),
        "sheep_relative_pos": final_record.get("Sheep_relative_pos", ""),
        "goat_chr": final_record.get("Goat_chr", ""),
        "sheep_chr": final_record.get("Sheep_chr", ""),
        "goat_pos": final_record.get("Goat_genomic_pos", ""),
        "sheep_pos": final_record.get("Sheep_genomic_pos", ""),
        "goat_selection_value": final_record.get("Goat_value", ""),
        "sheep_selection_value": final_record.get("Sheep_value", ""),
        "goat_reverse": detail.get("Goat_reverse", ""),
        "sheep_reverse": detail.get("Sheep_reverse", ""),
        "goat_annotation": detail.get("Goat_annotation", ""),
        "sheep_annotation": detail.get("Sheep_annotation", ""),
    }


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--tables-directory", required=True, type=Path)
    parser.add_argument("--output-directory", required=True, type=Path)
    args = parser.parse_args()
    args.output_directory.mkdir(parents=True, exist_ok=True)

    configurations = [
        ("PI", "Table_S14.tsv", "Table_S16.tsv"),
        ("FST", "Table_S15.tsv", "Table_S17.tsv"),
    ]
    normalized = []
    for stage, detail_name, final_name in configurations:
        details = read_table(args.tables_directory / detail_name)
        detail_index = {annotation_key(record): record for record in details}
        for final_record in read_table(args.tables_directory / final_name):
            detail = detail_index.get(annotation_key(final_record), {})
            normalized.append(normalize(stage, final_record, detail))

    output = args.output_directory / "candidate_pairs.tsv"
    with output.open("w", encoding="utf-8", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=BASE_COLUMNS, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(normalized)

    for stage in ("PI", "FST", "ALL"):
        for species in ("sheep", "goat"):
            regions = sorted({
                (str(record[f"{species}_chr"]), int(float(record[f"{species}_pos"])))
                for record in normalized if stage == "ALL" or record["metric"] == stage
            }, key=lambda item: (not item[0].isdigit(), int(item[0]) if item[0].isdigit() else item[0], item[1]))
            path = args.output_directory / f"{species}_{stage.lower()}_candidate_sites.bed"
            with path.open("w", encoding="utf-8") as stream:
                for chromosome, position in regions:
                    stream.write(f"{chromosome}\t{position - 1}\t{position}\n")
    print(output)


if __name__ == "__main__":
    main()
