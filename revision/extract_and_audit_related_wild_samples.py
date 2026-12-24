#!/usr/bin/env python3
"""Extract Table S1 and audit wild/related samples against project VCFs."""

import csv
import subprocess
from copy import copy

from openpyxl import Workbook, load_workbook

from project_paths import project_root, tool

BASE = project_root()
SOURCE = BASE / "wild_metadata.xlsx"
EXTRACTED = BASE / "wild_table.xlsx"
OUTDIR = BASE / "related_wild_sample_audit"
OUTDIR.mkdir(exist_ok=True)


def extract_first_sheet():
    source_book = load_workbook(SOURCE)
    source = source_book.worksheets[0]
    target_book = Workbook()
    target = target_book.active
    target.title = source.title.strip()
    for row in source.iter_rows():
        for cell in row:
            new = target[cell.coordinate]
            new.value = cell.value
            if cell.has_style:
                new.font = copy(cell.font)
                new.fill = copy(cell.fill)
                new.border = copy(cell.border)
                new.alignment = copy(cell.alignment)
                new.number_format = cell.number_format
                new.protection = copy(cell.protection)
    for key, dim in source.column_dimensions.items():
        target.column_dimensions[key].width = dim.width
        target.column_dimensions[key].hidden = dim.hidden
    for key, dim in source.row_dimensions.items():
        target.row_dimensions[key].height = dim.height
        target.row_dimensions[key].hidden = dim.hidden
    for region in source.merged_cells.ranges:
        target.merge_cells(str(region))
    target.freeze_panes = source.freeze_panes
    target.auto_filter.ref = source.auto_filter.ref
    target_book.save(EXTRACTED)


def vcf_samples(path):
    result = subprocess.run(
        [tool("bcftools"), "query", "-l", str(path)],
        check=True, text=True, capture_output=True)
    return {x.strip() for x in result.stdout.splitlines() if x.strip()}


def clean(value):
    if value is None:
        return ""
    if isinstance(value, float) and value.is_integer():
        return str(int(value))
    value = str(value).strip()
    return "" if value.upper() == "NA" else value


extract_first_sheet()
book = load_workbook(SOURCE, read_only=True, data_only=True)
sheet = book.worksheets[0]
headers = [clean(x.value) for x in sheet[2]]

vcfs = {
    "sheep_panel": BASE / "sheep.panel.vcf.gz",
    "goat_panel": BASE / "goat.panel.vcf.gz",
    "goat_expanded": BASE / "goat.expanded.vcf.gz",
}
sample_sets = {name: vcf_samples(path) for name, path in vcfs.items()}

rows = []
last_organism = ""
last_species = ""
for excel_row, values in enumerate(sheet.iter_rows(min_row=4, values_only=True), start=4):
    values = list(values) + [None] * (14 - len(values))
    organism = clean(values[0]) or last_organism
    species = clean(values[1]) or last_species
    if clean(values[0]):
        last_organism = clean(values[0])
    if clean(values[1]):
        last_species = clean(values[1])
    category = clean(values[3])
    if "wild" not in category.lower():
        continue
    sample_id, biosample, run = clean(values[6]), clean(values[7]), clean(values[9])
    identifiers = [x for x in (sample_id, biosample, run) if x]
    record = {
        "excel_row": excel_row,
        "organism": organism,
        "species_breed": species,
        "code": clean(values[2]),
        "category": category,
        "geographic_region": clean(values[4]),
        "sampling_location": clean(values[5]),
        "sample_id": sample_id,
        "biosample": biosample,
        "run_accession": run,
    }
    for vcf_name, samples in sample_sets.items():
        hits = [x for x in identifiers if x in samples]
        record[f"in_{vcf_name}"] = "yes" if hits else "no"
        record[f"matched_id_{vcf_name}"] = ";".join(hits)
    rows.append(record)

fields = list(rows[0])
with open(OUTDIR / "wild_and_related_samples_vcf_audit.tsv", "w", newline="") as handle:
    writer = csv.DictWriter(handle, fieldnames=fields, delimiter="\t")
    writer.writeheader()
    writer.writerows(rows)

summary = {}
for row in rows:
    key = (row["organism"], row["species_breed"], row["code"], row["category"])
    if key not in summary:
        summary[key] = {"listed": 0, "sheep_panel": 0, "goat_panel": 0, "goat_expanded": 0}
    summary[key]["listed"] += 1
    for vcf_name in ("sheep_panel", "goat_panel", "goat_expanded"):
        summary[key][vcf_name] += row[f"in_{vcf_name}"] == "yes"

with open(OUTDIR / "wild_and_related_species_summary.tsv", "w", newline="") as handle:
    fields = ["organism", "species_breed", "code", "category", "listed", "in_sheep_panel", "in_goat_panel", "in_goat_expanded"]
    writer = csv.DictWriter(handle, fieldnames=fields, delimiter="\t")
    writer.writeheader()
    for key, count in summary.items():
        writer.writerow(dict(zip(fields[:4], key)) | {
            "listed": count["listed"], "in_sheep_panel": count["sheep_panel"],
            "in_goat_panel": count["goat_panel"], "in_goat_expanded": count["goat_expanded"]})

with open(OUTDIR / "vcf_sample_counts.tsv", "w", newline="") as handle:
    writer = csv.writer(handle, delimiter="\t")
    writer.writerow(["vcf", "sample_count"])
    for name, samples in sample_sets.items():
        writer.writerow([name, len(samples)])

print(f"Extracted: {EXTRACTED}")
print(f"Wild rows audited: {len(rows)}")
print("VCF sample counts:", {k: len(v) for k, v in sample_sets.items()})
