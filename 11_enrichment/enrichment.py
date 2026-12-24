import csv
import hashlib
import json
import os
import re
import sys
from collections import defaultdict
from pathlib import Path

import numpy as np
import scipy
from scipy.stats import fisher_exact, hypergeom


SPECIES = ("goat", "sheep")
STAGES = ("PI", "FST")
FIELDS = {"GO": "GOs", "KEGG": "KEGG_Pathway", "KO": "KEGG_ko"}
TERM_PATTERNS = {
    "GO": re.compile(r"GO:\d{7}"),
    "KEGG": re.compile(r"[a-z]{2,4}\d{5}"),
    "KO": re.compile(r"(?:ko:)?K\d{5}"),
}
TERM_COLUMNS = (
    "term", "overlap", "term_genes_in_background", "foreground_size", "background_size",
    "expected_overlap", "fold_enrichment", "p_value", "q_bh", "odds_ratio_ha",
    "hit_gene_ids", "hit_symbols",
)


def rows(path):
    with path.open(encoding="utf-8", newline="") as stream:
        yield from csv.DictReader(stream, delimiter="\t")


def save(path, columns, records):
    with path.open("x", encoding="utf-8", newline="") as stream:
        output = csv.writer(stream, delimiter="\t", lineterminator="\n")
        output.writerow(columns)
        output.writerows(records)


def digest(path):
    checksum = hashlib.sha256()
    with path.open("rb") as source:
        for data in iter(lambda: source.read(1 << 20), b""):
            checksum.update(data)
    return checksum.hexdigest()


def prepare_gmt(species, path, map_path, destination):
    checksum = digest(path)
    source_map = list(rows(map_path))
    queries = {row["query"]: row for row in source_map}
    names = {int(row["ncbi_gene_id"]): row["symbol"] for row in source_map}
    if len(source_map) != len(queries) or len(queries) != len(names):
        raise ValueError(f"{species} query and gene identifiers are not unique")

    members = {key: defaultdict(set) for key in FIELDS}
    indices = {}
    version, declared_queries, columns = None, None, None
    annotated, seen = set(), set()
    with path.open(encoding="utf-8") as source:
        for line in source:
            if line.startswith("##"):
                version_match = re.fullmatch(r"## emapper-(\S+)\s*", line)
                count_match = re.fullmatch(r"## (\d+) queries scanned\s*", line)
                if version_match:
                    version = version_match[1]
                if count_match:
                    declared_queries = int(count_match[1])
                continue
            if line.startswith("#query\t"):
                columns = line[1:].rstrip().split("\t")
                indices = {family: columns.index(column) for family, column in FIELDS.items()}
                continue
            if line.startswith("#") or not line.strip():
                continue
            parts = line.rstrip("\r\n").split("\t")
            if not columns or len(parts) != len(columns):
                raise ValueError(f"Malformed {species} annotation row near {len(seen) + 1}")
            query = parts[0]
            if query in seen or query not in queries:
                raise ValueError(f"Unexpected or duplicate {species} query: {query}")
            seen.add(query)
            gene_id = int(queries[query]["ncbi_gene_id"])
            annotated.add(gene_id)
            for family, index in indices.items():
                for term in parts[index].split(","):
                    if term and term != "-":
                        if not TERM_PATTERNS[family].fullmatch(term):
                            raise ValueError(f"Unrecognized {family} identifier: {term}")
                        members[family][term].add(gene_id)
    if version != "2.1.13" or declared_queries != len(seen) or set(FIELDS) != set(indices):
        raise ValueError(f"Invalid annotation provenance or trailer: {species}, {version}, {declared_queries}")
    if not all(members.values()):
        raise ValueError(f"Missing functional annotation family for {species}")

    family_qc = {}
    for family, term_sets in members.items():
        output_file = destination / f"{species}_{family}_eggnog_2.1.13.gmt"
        with output_file.open("x", encoding="utf-8", newline="\n") as output:
            for term, gene_ids in sorted(term_sets.items()):
                output.write("\t".join((term, f"eggNOG-mapper 2.1.13 {species}", *map(str, sorted(gene_ids)))) + "\n")
        family_qc[family] = {
            "terms": len(term_sets),
            "genes_with_terms": len(set().union(*term_sets.values())),
            "gmt_sha256": digest(output_file),
        }
    save(destination / f"{species}_annotation_map.tsv",
         ("query", "ncbi_gene_id", "gene_symbol", "annotated"),
         [(query, row["ncbi_gene_id"], row["symbol"], int(query in seen)) for query, row in sorted(queries.items())])
    evidence = {
        "file": str(path), "file_sha256": checksum, "mapping": str(map_path), "mapping_sha256": digest(map_path),
        "version": version, "input_queries": len(queries), "annotation_records": len(annotated),
        "missing_queries": len(queries) - len(seen), "family_qc": family_qc,
    }
    return annotated, names, members, evidence

def bh(probabilities):
    order = np.argsort(probabilities, kind="stable")
    count = len(order)
    sorted_values = probabilities[order]
    corrected = np.minimum(1, np.minimum.accumulate((sorted_values * count / np.arange(1, count + 1))[::-1])[::-1])
    if (np.diff(corrected) < 0).any() or (corrected + 1e-14 < sorted_values).any():
        raise ValueError("BH adjustment failed invariants")
    output = np.empty(count, dtype=float)
    output[order] = corrected
    return output


def enrich(terms, foreground, background, names):
    if not foreground < background:
        raise ValueError("Foreground must be a proper subset of the supplied background")
    results, count_terms_in_background = [], 0
    for term, genes in terms.items():
        members = genes & background
        count_terms_in_background += bool(members)
        hits = genes & foreground
        if hits:
            results.append((term, len(members), hits))
    if not results:
        raise ValueError("No term has a foreground hit")

    population, query_size = len(background), len(foreground)
    overlaps = np.array([len(hits) for _, _, hits in results])
    term_sizes = np.array([term_size for _, term_size, _ in results])
    probabilities = hypergeom.sf(overlaps - 1, population, term_sizes, query_size)
    if not np.all(np.isfinite(probabilities)) or (probabilities <= 0).any() or (probabilities > 1).any():
        raise ValueError("Invalid exact-test probability")
    adjusted = bh(probabilities)
    expected = term_sizes * query_size / population
    other_term = term_sizes - overlaps
    other_query = query_size - overlaps
    neither = population - term_sizes - query_size + overlaps
    if (np.minimum(np.minimum(other_term, other_query), neither) < 0).any():
        raise ValueError("Negative margin in contingency table")
    odds_ratios = (overlaps + 0.5) * (neither + 0.5) / ((other_term + 0.5) * (other_query + 0.5))
    for index in set(np.linspace(0, len(results) - 1, min(8, len(results)), dtype=int)) | {int(np.argmin(probabilities))}:
        table = [[overlaps[index], other_query[index]], [other_term[index], neither[index]]]
        if not np.isclose(probabilities[index], fisher_exact(table, alternative="greater")[1], rtol=1e-10, atol=1e-15):
            raise ValueError(f"Independent Fisher check failed for {results[index][0]}")

    ordered = sorted(range(len(results)), key=lambda number: (adjusted[number], probabilities[number], results[number][0]))
    table_rows = []
    for number in ordered:
        term, term_size, hits = results[number]
        gene_ids = sorted(hits)
        table_rows.append((
            term, len(hits), term_size, query_size, population, expected[number], len(hits) / expected[number],
            probabilities[number], adjusted[number], odds_ratios[number],
            ";".join(map(str, gene_ids)), ";".join(names[gene_id] for gene_id in gene_ids),
        ))
    return table_rows, count_terms_in_background
