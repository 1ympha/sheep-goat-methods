#!/usr/bin/env python3
"""Summarize heterogeneous breeding objectives and candidate functional breadth."""

import argparse
import csv
import re
from collections import defaultdict
from pathlib import Path

from project_paths import matplotlib_cache

matplotlib_cache()
import matplotlib.pyplot as plt
import pandas as pd
from openpyxl import load_workbook


TRAITS = {
    "meat_growth": re.compile(r"meat|mutton|growth|body|carcass|weight", re.I),
    "milk": re.compile(r"milk|dairy", re.I),
    "fiber": re.compile(r"wool|cashmere|hair|fur", re.I),
    "reproduction": re.compile(r"prolific|fecund|fertil|litter|reproduction", re.I),
    "adaptation": re.compile(r"adapt|toler|resistan|climat|altitude|mountain|hardy|environment", re.I),
    "color": re.compile(r"color|colour|white|brown|black", re.I),
}


def classify_traits(text):
    text = "" if text is None else str(text)
    labels = [name for name, pattern in TRAITS.items() if pattern.search(text)]
    return labels or ["other_unspecified"]


def clean(value):
    return "" if value is None else str(value).strip()


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--workbook", required=True, type=Path)
    parser.add_argument("--table-s18", required=True, type=Path)
    parser.add_argument("--table-s21", required=True, type=Path)
    parser.add_argument("--output", required=True, type=Path)
    args = parser.parse_args()
    args.output.mkdir(parents=True, exist_ok=True)

    workbook = load_workbook(args.workbook, read_only=True, data_only=True)
    compositions = []
    # Table S6: wild and domestic blocks; retain domestic comparison groups.
    s6 = workbook["Table S6"]
    for group, characteristic_col in [("sheep_PI_domestic", 23), ("goat_PI_domestic", 31)]:
        for row in s6.iter_rows(min_row=4, values_only=True):
            value = row[characteristic_col - 1] if len(row) >= characteristic_col else None
            if value not in (None, ""):
                for trait in classify_traits(value):
                    compositions.append((group, trait))
    # Table S7: native/improved categories in both species.
    s7 = workbook["Table S7"]
    for species, category_col, characteristic_col in [("sheep", 5, 6), ("goat", 13, 14)]:
        for row in s7.iter_rows(min_row=4, values_only=True):
            category = clean(row[category_col - 1]) if len(row) >= category_col else ""
            characteristic = row[characteristic_col - 1] if len(row) >= characteristic_col else None
            if not category or characteristic in (None, ""):
                continue
            status = "improved" if "improved" in category.lower() else "native"
            for trait in classify_traits(characteristic):
                compositions.append((f"{species}_FST_{status}", trait))

    composition = pd.DataFrame(compositions, columns=["analysis_group", "trait_category"])
    summary = composition.value_counts().reset_index(name="sample_trait_mentions")
    totals = summary.groupby("analysis_group")["sample_trait_mentions"].transform("sum")
    summary["proportion_of_trait_mentions"] = summary.sample_trait_mentions / totals
    summary.to_csv(args.output / "breeding_objective_composition.tsv", sep="\t", index=False)

    # Curated common genes from Table S18.
    with args.table_s18.open(encoding="utf-8", newline="") as stream:
        rows18 = list(csv.reader(stream, delimiter="\t"))
    curated = {}
    for row in rows18[2:]:
        row += [""] * (4 - len(row))
        gene = row[0].strip()
        if gene:
            curated[gene] = {"general_functions": row[1].strip(), "main_category": row[2].strip()}

    # Broader reported-function table; repeated pairs/categories indicate functional breadth.
    with args.table_s21.open(encoding="utf-8", newline="") as stream:
        rows21 = list(csv.reader(stream, delimiter="\t"))[3:]
    evidence = defaultdict(lambda: {"categories": set(), "functions": set()})
    for row in rows21:
        row += [""] * (13 - len(row))
        goat_gene, sheep_gene = row[0].strip(), row[5].strip()
        key = f"{goat_gene}__{sheep_gene}"
        if goat_gene or sheep_gene:
            if row[10].strip():
                evidence[key]["categories"].add(row[10].strip())
            if row[11].strip():
                evidence[key]["functions"].add(row[11].strip())

    records = []
    for pair, values in evidence.items():
        goat_gene, sheep_gene = pair.split("__", 1)
        curated_match = curated.get(goat_gene) or curated.get(sheep_gene) or {}
        categories = sorted(values["categories"])
        functions = sorted(values["functions"])
        records.append({
            "gene_pair": pair, "goat_gene": goat_gene, "sheep_gene": sheep_gene,
            "reported_categories": "; ".join(categories),
            "n_reported_categories": len(categories),
            "n_reported_functions": len(functions),
            "reported_functions": "; ".join(functions),
            "common_both_stages_curated": bool(curated_match),
            "curated_general_functions": curated_match.get("general_functions", ""),
            "curated_main_category": curated_match.get("main_category", ""),
            "pleiotropy_or_trait_ambiguity_flag": len(categories) > 1 or len(functions) > 1 or "," in curated_match.get("general_functions", ""),
        })
    function_frame = pd.DataFrame(records).sort_values(
        ["pleiotropy_or_trait_ambiguity_flag", "n_reported_categories", "n_reported_functions"], ascending=False)
    function_frame.to_csv(args.output / "candidate_function_pleiotropy_evidence.tsv", sep="\t", index=False)

    pivot = summary.pivot(index="analysis_group", columns="trait_category", values="proportion_of_trait_mentions").fillna(0)
    axis = pivot.plot(kind="bar", stacked=True, figsize=(11, 5), colormap="tab20")
    axis.set_ylabel("Proportion of trait mentions")
    axis.set_xlabel("")
    axis.legend(title="Trait category", bbox_to_anchor=(1.02, 1), loc="upper left", frameon=False)
    plt.tight_layout()
    plt.savefig(args.output / "breeding_objective_composition.pdf")
    plt.savefig(args.output / "breeding_objective_composition.png", dpi=300)


if __name__ == "__main__":
    main()
