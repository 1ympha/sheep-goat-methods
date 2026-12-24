"""Summarize the two goat configurations and validate the reconstructed control."""

from collections import Counter, defaultdict
from pathlib import Path
import argparse
import csv
import json

import numpy as np
import pandas as pd

from project_paths import project_root

SCENARIOS = ["original_control", "siberian_subset", "without_siberian"]
STEP = 25_000
PERMUTATIONS = 20_000


def load_checkpoints(output):
    columns = ["scenario", "P3", "kind", "index", "n_sites", "num", "den", "fd_den", "ABBA", "BABA"]
    return pd.concat(
        [
            pd.read_csv(output / "checkpoints" / f"chr{chrom}.tsv.gz", sep="\t", names=columns).assign(chrom=chrom)
            for chrom in range(1, 30)
        ],
        ignore_index=True,
    )


def genomewide(blocks):
    rows = []
    for (scenario, p3), sub in blocks.groupby(["scenario", "P3"], sort=False):
        numerator, denominator = sub["num"].sum(), sub["den"].sum()
        loo = ((numerator - sub["num"]) / (denominator - sub["den"])).replace([np.inf, -np.inf], np.nan).dropna()
        se = float(np.sqrt((len(loo) - 1) / len(loo) * np.square(loo - loo.mean()).sum()))
        rows.append({
            "scenario": scenario,
            "P3": p3,
            "D": numerator / denominator,
            "jackknife_SE": se,
            "Z": numerator / denominator / se,
            "n_5Mb_blocks": len(loo),
            "n_informative_sites": sub["n_sites"].sum(),
        })
    return pd.DataFrame(rows)


def compare_control(d_all, w_all, baseline):
    d_ref = pd.read_csv(baseline / "genomewide_polarized_D.tsv", sep="\t").set_index("P3").sort_index()
    d_new = d_all[d_all.scenario.eq("original_control")].set_index("P3").sort_index()
    for name in ["n_5Mb_blocks", "n_informative_sites"]:
        np.testing.assert_array_equal(d_ref[name], d_new[name], err_msg=name)
    for name in ["D", "jackknife_SE", "Z"]:
        np.testing.assert_allclose(d_ref[name], d_new[name], atol=1e-11, rtol=1e-10, err_msg=name)
    keys = ["P3", "chrom", "start", "end"]
    w_ref = pd.read_csv(baseline / "window_50kb_step25kb_fd.tsv.gz", sep="\t").sort_values(keys).reset_index(drop=True)
    w_new = w_all[w_all.scenario.eq("original_control")].sort_values(keys).reset_index(drop=True)
    pd.testing.assert_frame_equal(w_new[keys + ["n_sites"]], w_ref[keys + ["n_sites"]])
    for name in ["ABBA", "BABA", "D", "fd"]:
        np.testing.assert_allclose(w_ref[name], w_new[name], atol=1e-10, rtol=1e-9, equal_nan=True, err_msg=name)
    return w_ref, {"genomewide_contrasts": len(d_ref), "window_rows": len(w_ref), "control": "matches archived D, SE, Z, block/site counts and all window coordinates, counts and statistics"}


def gene_universe(project):
    with (project / "extracted_tables" / "Table_S5.tsv").open() as f:
        rows = list(csv.reader(f, delimiter="\t"))[3:]
    genes, counts = {}, Counter()
    for row in rows:
        row += [""] * (8 - len(row))
        og, gene, sog = (row[i].strip() for i in (2, 3, 6))
        if og and og == sog:
            counts[og] += 1
            if gene:
                genes[og] = gene
    coords = {}
    with (project / "new.goat.protein.coding.gene.region").open() as f:
        for line in f:
            chrom, start, end, gene = line.rstrip().split("\t")[:4]
            if chrom.isdigit() and 1 <= int(chrom) <= 29:
                coords[gene] = (int(chrom), max(1, int(start) - 3000), int(end) + 3000)
    table = pd.DataFrame(
        [(og, gene, *coords[gene]) for og, n in counts.items() if n == 1 and (gene := genes.get(og)) in coords],
        columns=["og", "gene", "chrom", "start", "end"],
    )
    table["length"] = table.end - table.start + 1
    table["length_bin"] = pd.qcut(table.length.rank(method="first"), 10, labels=False)
    selected = defaultdict(set)
    with (project / "population" / "ortholog_enrichment" / "shared_selected_orthogroups.tsv").open() as f:
        for row in csv.DictReader(f, delimiter="\t"):
            selected[row["stage"]].add(row["orthogroup"])
    if not all(table.og.isin(selected[stage]).any() for stage in ("PI", "FST")):
        raise ValueError("Empty mapped foreground")
    return table, selected


def window_metrics(windows, genes):
    columns, values, thresholds = [], [], []
    for (scenario, p3), sub in windows.groupby(["scenario", "P3"], sort=False):
        sub = sub[sub.n_sites.ge(100) & np.isfinite(sub.fd)].sort_values(["chrom", "start"])
        for tail in (5, 1):
            threshold = sub.fd.quantile(1 - tail / 100)
            high = sub.fd.ge(threshold)
            thresholds.append((scenario, p3, tail, len(sub), int(high.sum()), threshold))
            overlap = np.zeros(len(genes))
            proportion = np.zeros(len(genes))
            for chrom, g_idx in genes.groupby("chrom").groups.items():
                w = sub[sub.chrom.eq(chrom)]
                if w.empty:
                    continue
                g = genes.loc[g_idx]
                starts, ends = w.start.to_numpy(), w.end.to_numpy()
                lo = np.searchsorted(ends, g.start.to_numpy(), side="left")
                hi = np.searchsorted(starts, g.end.to_numpy(), side="right")
                covered = hi - lo
                cumsum = np.r_[0, w.fd.ge(threshold).to_numpy().cumsum()]
                count = cumsum[hi] - cumsum[lo]
                overlap[g_idx] = count > 0
                proportion[g_idx] = np.divide(count, covered, out=np.zeros(len(g)), where=covered > 0)
            columns.extend([(scenario, p3, tail, metric) for metric in ("any_high_fd_overlap", "high_fd_window_proportion")])
            values.extend([overlap, proportion])
    return columns, np.column_stack(values), pd.DataFrame(
        thresholds, columns=["scenario", "P3", "fd_tail_pct", "eligible_windows", "high_windows", "fd_threshold"],
    )


def enrich(columns, values, genes, selected):
    # Reuse the same matched draws across configurations to compare like with like.
    rng = np.random.default_rng(20260824)
    strata = genes.groupby(["chrom", "length_bin"], sort=True).groups
    results = []
    for stage in ("PI", "FST"):
        mask = genes.og.isin(selected[stage]).to_numpy()
        obs = values[mask].mean(axis=0)
        null = np.zeros((PERMUTATIONS, values.shape[1]))
        for indexes in strata.values():
            indexes = np.asarray(indexes)
            choose = int(mask[indexes].sum())
            if choose == 0:
                continue
            pool = values[indexes]
            for left in range(0, PERMUTATIONS, 500):
                right = min(left + 500, PERMUTATIONS)
                keys = rng.random((right - left, len(indexes)))
                draw = np.argpartition(keys, choose - 1, axis=1)[:, :choose]
                null[left:right] += pool[draw].sum(axis=1)
        null /= mask.sum()
        mean = null.mean(axis=0)
        for i, (scenario, p3, tail, metric) in enumerate(columns):
            # Treat floating-point representations of identical permutation sums as ties.
            p = (1 + np.count_nonzero(null[:, i] >= obs[i] - 1e-12)) / (PERMUTATIONS + 1)
            results.append((scenario, p3, stage, tail, metric, int(mask.sum()), obs[i], mean[i],
                            obs[i]/mean[i] if mean[i] else np.nan, p, PERMUTATIONS))
    table = pd.DataFrame(results, columns=[
        "scenario", "P3", "selection_statistic", "fd_tail_pct", "test_metric", "n_candidate_genes",
        "observed", "matched_null_mean", "fold_vs_null", "permutation_p", "permutations",
    ])
    for _, sub in table.groupby("scenario"):
        order = sub.permutation_p.sort_values()
        rank = order.to_numpy() * len(sub) / np.arange(1, len(sub) + 1)
        table.loc[order.index, "BH_FDR"] = np.minimum(np.minimum.accumulate(rank[::-1])[::-1], 1)
    return table


def compare_nubian_windows(windows, thresholds):
    keys = ["chrom", "start"]
    sub = windows[windows.P3.eq("Nubian_ibex") & windows.n_sites.ge(100) & np.isfinite(windows.fd)]
    windows_by_scenario = {s: x.set_index(keys).fd for s, x in sub.groupby("scenario")}
    rows = []
    for scenario in SCENARIOS[1:]:
        old, new = windows_by_scenario[SCENARIOS[0]], windows_by_scenario[scenario]
        common = old.index.intersection(new.index)
        for tail in (5, 1):
            high = {}
            for s, data in [(SCENARIOS[0], old), (scenario, new)]:
                cutoff = thresholds.loc[
                    thresholds.scenario.eq(s) & thresholds.P3.eq("Nubian_ibex")
                    & thresholds.fd_tail_pct.eq(tail), "fd_threshold"
                ].item()
                high[s] = set(data.index[data.ge(cutoff)])
            before, after = high[SCENARIOS[0]], high[scenario]
            rows.append((scenario, tail, len(old), len(new), len(common),
                         old.loc[common].corr(new.loc[common], method="spearman"),
                         len(before), len(after), len(before & after),
                         len(before & after) / len(before | after)))
    return pd.DataFrame(rows, columns=[
        "scenario", "fd_tail_pct", "eligible_original", "eligible_new", "eligible_common",
        "spearman_on_common_windows", "high_fd_original", "high_fd_new", "high_fd_overlap", "high_fd_jaccard",
    ])


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--project", type=Path, default=project_root())
    parser.add_argument("--output", type=Path, help="Run directory containing checkpoints/ and receiving summary tables")
    args = parser.parse_args()
    project = args.project.resolve()
    population_dir = project / "population"
    output = args.output or population_dir / "goat_sensitivity"
    baseline = population_dir / "goat_introgression"
    data = load_checkpoints(output)
    d_all = genomewide(data[data.kind.eq("b")])
    w_all = data[data.kind.eq("w")].copy()
    w_all["start"] = w_all["index"] * STEP + 1
    w_all["end"] = w_all.start + 49_999
    w_all["D"] = w_all.num / w_all.den.where(w_all.den.ne(0))
    w_all["fd"] = w_all.num / w_all.fd_den.where(w_all.fd_den.gt(0))
    _, validation = compare_control(d_all, w_all, baseline)
    (output / "control_validation.json").write_text(json.dumps(validation, indent=2) + "\n")
    print(validation, flush=True)
    d_all.to_csv(output / "genomewide_D_comparison.tsv", sep="\t", index=False)
    window_cols = ["P3", "chrom", "start", "end", "n_sites", "ABBA", "BABA", "D", "fd"]
    for scenario in SCENARIOS[1:]:
        w_all.loc[w_all.scenario.eq(scenario), window_cols].sort_values(window_cols[:3]).to_csv(
            output / f"{scenario}_window_fd.tsv.gz", sep="\t", index=False,
        )
    genes, selected = gene_universe(project)
    columns, values, thresholds = window_metrics(w_all, genes)
    thresholds.to_csv(output / "fd_window_thresholds.tsv", sep="\t", index=False)
    compare_nubian_windows(w_all, thresholds).to_csv(output / "nubian_window_overlap.tsv", sep="\t", index=False)
    # Check original candidate overlaps against the archived, independently generated report.
    original = pd.read_csv(baseline / "completed_goat_analysis" / "fd_matched_permutation_enrichment.tsv", sep="\t")
    for i, (scenario, p3, tail, metric) in enumerate(columns):
        if scenario != "original_control":
            continue
        for stage in ("PI", "FST"):
            expected = original.loc[
                original.P3.eq(p3) & original.fd_tail.eq(f"top{tail}%")
                & original.test_metric.eq(metric) & original.selection_statistic.eq(stage), "observed"
            ].item()
            np.testing.assert_allclose(values[genes.og.isin(selected[stage]), i].mean(), expected, atol=1e-12)
    results = enrich(columns, values, genes, selected)
    results.to_csv(output / "fd_enrichment_comparison.tsv", sep="\t", index=False)
    print(d_all.to_string(index=False), flush=True)
    print(results[results.P3.eq("Nubian_ibex")].to_string(index=False), flush=True)


if __name__ == "__main__":
    main()
