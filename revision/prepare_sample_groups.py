#!/usr/bin/env python3
"""Build analysis groups from SP.xlsx and audit VCF membership."""

import argparse
import csv
from collections import defaultdict
from pathlib import Path

from openpyxl import load_workbook


def clean(value):
    return "" if value is None else str(value).strip()


def rows_as_dicts(sheet, header_row, first_data_row, columns):
    columns = list(columns)
    maximum = max(columns)
    selected = [column - 1 for column in columns]
    header_values = next(sheet.iter_rows(min_row=header_row, max_row=header_row,
                                         max_col=maximum, values_only=True))
    headers = [clean(header_values[index]) for index in selected]
    for row in sheet.iter_rows(min_row=first_data_row, max_col=maximum, values_only=True):
        values = [clean(row[index]) for index in selected]
        if any(values):
            yield dict(zip(headers, values))


def load_vcf_samples(path):
    with path.open(encoding="utf-8") as stream:
        return {line.strip() for line in stream if line.strip()}


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--workbook", required=True, type=Path)
    parser.add_argument("--sheep-vcf-samples", required=True, type=Path)
    parser.add_argument("--goat-vcf-samples", required=True, type=Path)
    parser.add_argument("--output-directory", required=True, type=Path)
    args = parser.parse_args()
    args.output_directory.mkdir(parents=True, exist_ok=True)

    workbook = load_workbook(args.workbook, read_only=True, data_only=True)
    sheep_vcf = load_vcf_samples(args.sheep_vcf_samples)
    goat_vcf = load_vcf_samples(args.goat_vcf_samples)

    # Table S1 maps RUN accessions used in analysis tables to sheep VCF Sample IDs.
    sheep_metadata = list(rows_as_dicts(workbook["Table S1"], 2, 3, range(1, 16)))
    sheep_by_run = defaultdict(list)
    for record in sheep_metadata:
        sheep_by_run[record["Accession number (RUN)"]].append(record)

    used_matches = defaultdict(set)

    def sheep_id(record, analysis_key):
        run = record.get("Accession number (RUN)", "")
        code = record.get("Codes", "")
        breed = record.get("Breeds", record.get("Species", ""))
        location = record.get("Sampling locations", "")
        category = record.get("Category", "")
        candidates = []
        if run and run.upper() not in {"NA", "/"}:
            candidates = sheep_by_run.get(run, [])
        if not candidates:
            # Prefer an exact code, then use breed and location to resolve aliases.
            for require_code in (True, False):
                for candidate in sheep_metadata:
                    if require_code and code and candidate.get("Codes") != code:
                        continue
                    if breed and candidate.get("Species/Breeds") != breed:
                        continue
                    if location and candidate.get("Sampling locations") != location:
                        continue
                    if category and candidate.get("Category", "").lower() != category.lower():
                        continue
                    candidates.append(candidate)
                if candidates:
                    break
        for candidate in candidates:
            sample = candidate.get("Sample ID", "")
            if sample and sample not in used_matches[analysis_key]:
                used_matches[analysis_key].add(sample)
                return sample
        return ""

    groups = defaultdict(list)
    audit = []

    s6 = workbook["Table S6"]
    blocks = [
        ("sheep_pi_wild_asiatic_mouflon", "sheep", range(1, 8)),
        ("goat_pi_wild_ibex", "goat", range(9, 17)),
        ("sheep_pi_domestic", "sheep", range(18, 25)),
        ("goat_pi_domestic", "goat", range(26, 34)),
    ]
    for group, species, columns in blocks:
        for record in rows_as_dicts(s6, 3, 4, columns):
            run = record.get("Accession number (RUN)", "")
            if species == "sheep":
                sample = sheep_id(record, group)
                present = sample in sheep_vcf
            else:
                sample = run if run.upper() not in {"", "NA", "/"} else ""
                present = sample in goat_vcf
            groups[group].append((sample, record, present))
            audit.append((group, species, sample, run, record.get("Codes", ""),
                          record.get("Species", record.get("Breeds", "")),
                          record.get("Category", ""), present))

    s7 = workbook["Table S7"]
    for species, columns in [("sheep", range(1, 8)), ("goat", range(9, 17))]:
        for record in rows_as_dicts(s7, 3, 4, columns):
            category = record.get("Category", "").lower()
            status = "improved" if "improved" in category else "native" if "native" in category or "local" in category else "unclassified"
            group = f"{species}_fst_{status}"
            run = record.get("Accession number (RUN)", "")
            if species == "sheep":
                sample = sheep_id(record, "sheep_fst_all")
                present = sample in sheep_vcf
            else:
                sample = run if run.upper() not in {"", "NA", "/"} else ""
                present = sample in goat_vcf
            groups[group].append((sample, record, present))
            audit.append((group, species, sample, run, record.get("Codes", ""),
                          record.get("Breeds", ""), record.get("Category", ""), present))

    with (args.output_directory / "sample_group_audit.tsv").open("w", newline="", encoding="utf-8") as stream:
        writer = csv.writer(stream, delimiter="\t", lineterminator="\n")
        writer.writerow(["group", "species", "vcf_sample_id", "run_accession", "code", "taxon_or_breed", "category", "present_in_vcf"])
        writer.writerows(audit)

    with (args.output_directory / "sample_group_summary.tsv").open("w", newline="", encoding="utf-8") as stream:
        writer = csv.writer(stream, delimiter="\t", lineterminator="\n")
        writer.writerow(["group", "listed_rows", "resolved_sample_ids", "present_in_vcf", "missing_or_unresolved"])
        for group in sorted(groups):
            records = groups[group]
            resolved = sum(bool(sample) for sample, _, _ in records)
            present = sum(present for _, _, present in records)
            writer.writerow([group, len(records), resolved, present, len(records) - present])

    for group, records in groups.items():
        with (args.output_directory / f"{group}.samples.txt").open("w", encoding="utf-8") as stream:
            for sample, _, present in records:
                if sample and present:
                    stream.write(sample + "\n")


if __name__ == "__main__":
    main()
