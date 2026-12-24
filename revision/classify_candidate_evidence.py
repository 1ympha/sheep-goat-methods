#!/usr/bin/env python3
"""Attach wild frequencies to all candidates and classify evidential strength."""

import argparse
from pathlib import Path

import numpy as np
import pandas as pd


def af(value):
    if pd.isna(value) or str(value).strip() == "":
        return np.nan
    return sum(float(item) for item in str(value).split(","))


def frequency_map(path):
    frame = pd.read_csv(path, sep="\t", dtype=str)
    return {(str(row.CHROM), str(row.POS)): af(row.AF) for row in frame.itertuples()}


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--allele-table", required=True, type=Path)
    parser.add_argument("--sheep-fst-wild", required=True, type=Path)
    parser.add_argument("--goat-fst-wild", required=True, type=Path)
    parser.add_argument("--output", required=True, type=Path)
    args = parser.parse_args()

    frame = pd.read_csv(args.allele_table, sep="\t", dtype=str)
    sheep_fst = frequency_map(args.sheep_fst_wild)
    goat_fst = frequency_map(args.goat_fst_wild)
    sheep_af, goat_af = [], []
    for row in frame.itertuples():
        if row.metric == "PI":
            sheep_af.append(af(row.sheep_pi_wild_asiatic_mouflon_AF))
            goat_af.append(af(row.goat_pi_wild_ibex_AF))
        else:
            sheep_af.append(sheep_fst.get((str(row.sheep_chr), str(row.sheep_pos)), np.nan))
            goat_af.append(goat_fst.get((str(row.goat_chr), str(row.goat_pos)), np.nan))
    frame["sheep_wild_alt_AF"] = sheep_af
    frame["goat_wild_alt_AF"] = goat_af
    frame["alt_present_in_both_wild_groups"] = ((frame.sheep_wild_alt_AF > 0) & (frame.goat_wild_alt_AF > 0))
    frame["same_oriented_nucleotide_change"] = frame.allele_change_class == "same_oriented_change"

    def interpretation(row):
        if row.alt_present_in_both_wild_groups and row.same_oriented_nucleotide_change:
            return "same_change_but_standing_or_ancestral_polymorphism_plausible"
        if row.alt_present_in_both_wild_groups:
            return "shared_selected_position_but_not_same_oriented_change; ancestral_polymorphism_plausible"
        if row.same_oriented_nucleotide_change:
            return "candidate_same_change; requires_outgroup_polarization_and_introgression_test"
        return "shared_selection_signature_only"

    frame["evidence_interpretation"] = frame.apply(interpretation, axis=1)
    frame.to_csv(args.output, sep="\t", index=False)

    summary = (frame.groupby(["metric", "evidence_interpretation"], dropna=False)
               .size().reset_index(name="n"))
    summary["proportion"] = summary.groupby("metric")["n"].transform(lambda values: values / values.sum())
    summary.to_csv(args.output.with_name("candidate_evidence_summary.tsv"), sep="\t", index=False)


if __name__ == "__main__":
    main()
