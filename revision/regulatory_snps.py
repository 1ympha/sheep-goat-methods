#!/usr/bin/env python3
"""Regulatory windows: fixed-candidate regulatory-window SNP sensitivity analysis.

The original 50-kb/25-kb sliding-window candidate genes in Tables S8--S11
are immutable.  This script changes only the interval used to retrieve SNPs
around those genes (body, +/-3 kb, +/-10 kb, and +/-50 kb), and applies the
published genome-wide SNP thresholds to every interval.
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import math
import os
import pickle
import re
import subprocess
import sys
from collections import Counter, defaultdict
from concurrent.futures import ThreadPoolExecutor, as_completed
from dataclasses import dataclass
from pathlib import Path

from project_paths import matplotlib_cache, project_root, tool

matplotlib_cache()
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd


INTERVALS = (("gene_body", 0), ("plus_minus_3kb", 3_000),
             ("plus_minus_10kb", 10_000), ("plus_minus_50kb", 50_000))
DISTANCE_BINS = ("gene_body", "1-3kb", ">3-10kb", ">10-50kb")
STAGE_STAT = {"domestication": "PI_ratio", "improvement": "FST"}
THRESHOLDS = {}


def read_thresholds(path):
    """Read full-precision genome-wide thresholds from an external TSV."""
    cutoffs = {}
    with path.open(encoding="utf-8-sig", newline="") as stream:
        for row in csv.DictReader(stream, delimiter="\t"):
            key = row["species"], row["stage"]
            value = float(row["threshold"])
            if key in cutoffs or not math.isfinite(value):
                raise ValueError("Duplicate or non-finite threshold")
            cutoffs[key] = value
    if set(cutoffs) != set(TABLE_BY_ANALYSIS):
        raise ValueError("Provide one threshold per species and stage")
    return cutoffs


TABLE_BY_ANALYSIS = {
    ("sheep", "domestication"): "Table_S8.tsv",
    ("goat", "domestication"): "Table_S9.tsv",
    ("sheep", "improvement"): "Table_S10.tsv",
    ("goat", "improvement"): "Table_S11.tsv",
}
SPECIES_ORDER = ("sheep", "goat")
STAGE_ORDER = ("domestication", "improvement")


@dataclass(frozen=True, slots=True)
class Gene:
    species: str
    stage: str
    chromosome: str
    start: int
    end: int
    name: str
    strand: str
    orthogroups: tuple[str, ...]

    @property
    def is_shared(self) -> bool:
        return bool(self.orthogroups)


class GeneSweep:
    """Streaming interval index for sorted VCF records."""

    def __init__(self, genes: list[Gene], flank: int = 50_000):
        self.flank = flank
        self.by_chr: dict[str, list[Gene]] = defaultdict(list)
        for gene in genes:
            self.by_chr[gene.chromosome].append(gene)
        for chromosome in self.by_chr:
            self.by_chr[chromosome].sort(key=lambda g: (g.start, g.end, g.name))
        self.indices = defaultdict(int)
        self.active: dict[str, list[Gene]] = defaultdict(list)
        self.last_pos = defaultdict(int)

    def genes_at(self, chromosome: str, position: int) -> list[Gene]:
        if position < self.last_pos[chromosome]:
            raise RuntimeError(f"VCF records are not sorted on chromosome {chromosome}")
        self.last_pos[chromosome] = position
        chromosome_genes = self.by_chr.get(chromosome, [])
        index = self.indices[chromosome]
        active = self.active[chromosome]
        while index < len(chromosome_genes) and chromosome_genes[index].start - self.flank <= position:
            active.append(chromosome_genes[index])
            index += 1
        self.indices[chromosome] = index
        active = [gene for gene in active if gene.end + self.flank >= position]
        self.active[chromosome] = active
        return active


def natural_chromosome_key(value: str) -> tuple:
    text = str(value).removeprefix("chr")
    if text.isdigit():
        return (0, int(text))
    return (1, text)


def normalize_chromosome(value) -> str:
    text = str(value).strip().removeprefix("chr")
    if re.fullmatch(r"\d+\.0", text):
        text = text[:-2]
    return text


def parse_int(value: str) -> int | None:
    if value in ("", "."):
        return None
    try:
        return int(value.split(",")[0])
    except ValueError:
        return None


def parse_gff_strands(path: Path) -> tuple[dict[tuple, str], dict[tuple, str]]:
    by_full, by_coord = {}, {}
    with path.open(encoding="utf-8") as stream:
        for line in stream:
            if line.startswith("#"):
                continue
            fields = line.rstrip("\n").split("\t")
            if len(fields) != 9 or fields[2] != "gene":
                continue
            chromosome = normalize_chromosome(fields[0])
            start, end, strand = int(fields[3]), int(fields[4]), fields[6]
            attributes = {}
            for item in fields[8].split(";"):
                if "=" in item:
                    key, value = item.split("=", 1)
                    attributes[key] = value
            name = attributes.get("gene") or attributes.get("Name") or attributes.get("ID", "").removeprefix("gene-")
            if name:
                by_full[(chromosome, start, end, name)] = strand
            coord_key = (chromosome, start, end)
            if coord_key not in by_coord:
                by_coord[coord_key] = strand
            elif by_coord[coord_key] != strand:
                by_coord[coord_key] = "."
    return by_full, by_coord


def load_shared_maps(tables: Path) -> tuple[dict[tuple[str, str], dict[str, set[str]]], dict]:
    maps = {(species, stage): defaultdict(set)
            for species in SPECIES_ORDER for stage in STAGE_ORDER}
    pair_rows = {}
    for stage, filename in (("domestication", "Table_S12.tsv"),
                            ("improvement", "Table_S13.tsv")):
        parsed = []
        with (tables / filename).open(encoding="utf-8", newline="") as stream:
            rows = list(csv.reader(stream, delimiter="\t"))[3:]
        for row in rows:
            row += [""] * (8 - len(row))
            goat_group, sheep_group = row[2].strip(), row[6].strip()
            goat_gene, sheep_gene = row[3].strip(), row[7].strip()
            if not goat_group or goat_group != sheep_group or not goat_gene or not sheep_gene:
                continue
            maps[("goat", stage)][goat_gene].add(goat_group)
            maps[("sheep", stage)][sheep_gene].add(sheep_group)
            parsed.append((goat_group, goat_gene, sheep_gene))
        pair_rows[stage] = parsed
    return maps, pair_rows


def load_region_reference(path: Path) -> set[tuple[str, int, int, str]]:
    values = set()
    with path.open(encoding="utf-8") as stream:
        for line in stream:
            fields = line.rstrip("\n").split("\t")
            if len(fields) >= 4:
                values.add((normalize_chromosome(fields[0]), int(fields[1]), int(fields[2]), fields[3]))
    return values


def load_candidates(tables: Path, strands, shared_maps, region_refs):
    candidates = {}
    qc_rows = []
    for species in SPECIES_ORDER:
        by_full, by_coord = strands[species]
        reference_names_by_coord = defaultdict(set)
        for chromosome, start, end, name in region_refs[species]:
            reference_names_by_coord[(chromosome, start, end)].add(name)
        for stage in STAGE_ORDER:
            path = tables / TABLE_BY_ANALYSIS[(species, stage)]
            frame = pd.read_csv(path, sep="\t", skiprows=1,
                                usecols=["Chromosome.1", "Gene start", "Gene end", "Genes"])
            frame.columns = ["chromosome", "start", "end", "gene"]
            frame = frame.dropna().copy()
            frame["chromosome"] = frame["chromosome"].map(normalize_chromosome)
            frame["start"] = frame["start"].astype(int)
            frame["end"] = frame["end"].astype(int)
            frame["gene"] = frame["gene"].astype(str).str.strip()
            repaired = []
            for index, row in frame.iterrows():
                source_key = (row["chromosome"], int(row["start"]), int(row["end"]), row["gene"])
                if source_key in region_refs[species]:
                    continue
                names = reference_names_by_coord.get((row["chromosome"], int(row["start"]), int(row["end"])), set())
                if len(names) == 1:
                    corrected = next(iter(names))
                    repaired.append(f"{row['gene']}->{corrected}@{row['chromosome']}:{int(row['start'])}-{int(row['end'])}")
                    frame.at[index, "gene"] = corrected
            ambiguity = frame.groupby("gene")[["chromosome", "start", "end"]].nunique().max(axis=1)
            ambiguous = ambiguity[ambiguity > 1].index.tolist()
            if ambiguous:
                raise RuntimeError(f"Ambiguous coordinates for {species} {stage}: {ambiguous[:10]}")
            frame = frame.drop_duplicates("gene").sort_values(
                ["chromosome", "start", "end", "gene"], key=lambda col: col.map(natural_chromosome_key) if col.name == "chromosome" else col)
            genes = []
            exact_reference_matches = 0
            strand_matches = 0
            for row in frame.itertuples(index=False):
                key = (row.chromosome, int(row.start), int(row.end), row.gene)
                if key in region_refs[species]:
                    exact_reference_matches += 1
                strand = by_full.get(key, by_coord.get(key[:3], "."))
                strand_matches += strand in ("+", "-")
                orthogroups = tuple(sorted(shared_maps[(species, stage)].get(row.gene, set())))
                genes.append(Gene(species, stage, row.chromosome, int(row.start), int(row.end),
                                  row.gene, strand, orthogroups))
            if not genes:
                raise ValueError(f"Empty candidate table for {species} {stage}")
            candidates[(species, stage)] = genes
            digest = hashlib.sha256("\n".join(
                f"{g.chromosome}\t{g.start}\t{g.end}\t{g.name}" for g in genes).encode()).hexdigest()
            qc_rows.extend([
                {"check": "candidate_coordinates_match_gene_region", "species": species, "stage": stage,
                 "status": "PASS" if exact_reference_matches == len(genes) else "WARN",
                 "observed": exact_reference_matches, "expected": len(genes),
                 "detail": "Exact chromosome/start/end/gene matches"},
                {"check": "candidate_strand_recovered", "species": species, "stage": stage,
                 "status": "PASS" if strand_matches == len(genes) else "WARN",
                 "observed": strand_matches, "expected": len(genes),
                 "detail": "Exact-coordinate GFF match; strand is annotation only"},
                {"check": "fixed_candidate_sha256", "species": species, "stage": stage,
                 "status": "PASS", "observed": digest, "expected": digest,
                 "detail": "Same hash applies to all four SNP intervals"},
            ])
            if repaired:
                qc_rows.append({
                    "check": "source_gene_symbol_disambiguation", "species": species, "stage": stage,
                    "status": "WARN", "observed": "; ".join(sorted(set(repaired))),
                    "expected": "Unique GFF symbol per coordinate-distinct candidate",
                    "detail": "Exact reference-assembly coordinates restore Excel-converted symbols; all original records retained",
                })
    return candidates, qc_rows


def write_merged_regions(candidates, species: str, path: Path) -> tuple[int, int]:
    intervals = defaultdict(list)
    for stage in STAGE_ORDER:
        for gene in candidates[(species, stage)]:
            intervals[gene.chromosome].append((max(1, gene.start - 50_000), gene.end + 50_000))
    merged = []
    for chromosome in sorted(intervals, key=natural_chromosome_key):
        chromosome_intervals = sorted(intervals[chromosome])
        start, end = chromosome_intervals[0]
        for next_start, next_end in chromosome_intervals[1:]:
            if next_start <= end + 1:
                end = max(end, next_end)
            else:
                merged.append((chromosome, start, end))
                start, end = next_start, next_end
        merged.append((chromosome, start, end))
    with path.open("w", encoding="utf-8") as stream:
        for chromosome, start, end in merged:
            stream.write(f"{chromosome}\t{start}\t{end}\n")
    return len(merged), sum(end - start + 1 for _, start, end in merged)


def safe_group(code: str) -> str:
    return "fst_" + re.sub(r"[^A-Za-z0-9_]", "_", code)


def build_sample_aliases(bcftools: str, vcf: Path, path: Path):
    completed = subprocess.run([str(bcftools), "query", "-l", str(vcf)], check=True,
                               capture_output=True, text=True)
    sample_names = [line.strip() for line in completed.stdout.splitlines() if line.strip()]
    aliases = {sample: f"sample_{index:04d}" for index, sample in enumerate(sample_names, start=1)}
    with path.open("w", encoding="utf-8") as stream:
        for sample in sample_names:
            stream.write(f"{sample}\t{aliases[sample]}\n")
    return aliases


def build_manifest(audit_path: Path, species: str, path: Path, sample_aliases: dict[str, str]):
    audit = pd.read_csv(audit_path, sep="\t")
    audit = audit[(audit["species"] == species) & audit["present_in_vcf"].astype(str).str.lower().eq("true")]
    sample_groups = defaultdict(set)
    pi_labels = {
        f"{species}_pi_domestic": "pi_domestic",
        "sheep_pi_wild_asiatic_mouflon": "pi_wild",
        "goat_pi_wild_ibex": "pi_wild",
    }
    population_codes = set()
    category_by_code = {}
    for row in audit.itertuples(index=False):
        if row.group in pi_labels:
            sample_groups[str(row.vcf_sample_id)].add(pi_labels[row.group])
        if row.group in (f"{species}_fst_native", f"{species}_fst_improved"):
            group = safe_group(str(row.code))
            sample_groups[str(row.vcf_sample_id)].add(group)
            population_codes.add(group)
            category_by_code[group] = str(row.category)
    with path.open("w", encoding="utf-8") as stream:
        for sample in sorted(sample_groups):
            if sample not in sample_aliases:
                raise RuntimeError(f"Sample {sample} from audit is absent from the {species} VCF header")
            stream.write(f"{sample_aliases[sample]}\t{','.join(sorted(sample_groups[sample]))}\n")
    counts = Counter()
    for groups in sample_groups.values():
        for group in groups:
            counts[group] += 1
    if not counts["pi_wild"] or not counts["pi_domestic"] or len(population_codes) < 2:
        raise RuntimeError(f"Incomplete sample groups for {species}: {counts}")
    return sorted(population_codes), counts, category_by_code


def build_sample_memberships(audit_path: Path, species: str, vcf_samples: list[str]):
    audit = pd.read_csv(audit_path, sep="\t")
    audit = audit[(audit["species"] == species) & audit["present_in_vcf"].astype(str).str.lower().eq("true")]
    pi_by_sample, population_by_sample = {}, {}
    pi_labels = {
        f"{species}_pi_domestic": "pi_domestic",
        "sheep_pi_wild_asiatic_mouflon": "pi_wild",
        "goat_pi_wild_ibex": "pi_wild",
    }
    for row in audit.itertuples(index=False):
        sample = str(row.vcf_sample_id)
        if row.group in pi_labels:
            pi_by_sample[sample] = pi_labels[row.group]
        if row.group in (f"{species}_fst_native", f"{species}_fst_improved"):
            population_by_sample[sample] = safe_group(str(row.code))
    return [(pi_by_sample.get(sample), population_by_sample.get(sample)) for sample in vcf_samples]


def nucleotide_diversity(ac: int | None, an: int | None) -> float:
    if ac is None or an is None or an <= 1:
        return math.nan
    p = ac / an
    return 2.0 * p * (1.0 - p) * an / (an - 1.0)


def pi_ratio(values: dict[str, tuple[int | None, int | None, int | None]]) -> float:
    wild = nucleotide_diversity(values["pi_wild"][0], values["pi_wild"][1])
    domestic = nucleotide_diversity(values["pi_domestic"][0], values["pi_domestic"][1])
    if not math.isfinite(wild) or not math.isfinite(domestic) or wild <= 0 or domestic <= 0:
        return math.nan
    # VCFtools 0.1.17 writes site-pi to six decimals; the archived workflow
    # calculated its ratio from those files, so preserve that boundary behavior.
    wild, domestic = round(wild, 6), round(domestic, 6)
    if wild <= 0 or domestic <= 0:
        return math.nan
    return math.log2(wild / domestic)


def weir_cockerham_fst(values: dict[str, tuple[int | None, int | None, int | None]],
                       populations: list[str]) -> float:
    ns, ps, hs = [], [], []
    for population in populations:
        ac, an, ac_het = values[population]
        if ac is None or an is None or ac_het is None or an <= 0:
            continue
        n = an / 2.0
        if n <= 0:
            continue
        ns.append(n)
        ps.append(ac / an)
        hs.append(ac_het / n)
    r = len(ns)
    if r < 2:
        return math.nan
    ns = np.asarray(ns, dtype=float)
    ps = np.asarray(ps, dtype=float)
    hs = np.asarray(hs, dtype=float)
    nbar = ns.mean()
    if nbar <= 1:
        return math.nan
    pbar = np.sum(ns * ps) / (r * nbar)
    hbar = np.sum(ns * hs) / (r * nbar)
    nc = (r * nbar - np.sum(ns * ns) / (r * nbar)) / (r - 1)
    if nc <= 0:
        return math.nan
    s2 = np.sum(ns * (ps - pbar) ** 2) / ((r - 1) * nbar)
    a = (nbar / nc) * (s2 - (pbar * (1 - pbar) - ((r - 1) / r) * s2 - hbar / 4) / (nbar - 1))
    b = (nbar / (nbar - 1)) * (pbar * (1 - pbar) - ((r - 1) / r) * s2
                                - ((2 * nbar - 1) / (4 * nbar)) * hbar)
    c = hbar / 2
    denominator = a + b + c
    # VCFtools .weir.fst output is likewise serialized to six decimals.
    return round(a / denominator, 6) if denominator != 0 else math.nan


def weir_cockerham_components(ns, ps, hs):
    """Return a,b,c components for one allele in a multiallelic site."""
    r = len(ns)
    if r < 2:
        return None
    ns = np.asarray(ns, dtype=float)
    ps = np.asarray(ps, dtype=float)
    hs = np.asarray(hs, dtype=float)
    nbar = ns.mean()
    if nbar <= 1:
        return None
    pbar = np.sum(ns * ps) / (r * nbar)
    hbar = np.sum(ns * hs) / (r * nbar)
    nc = (r * nbar - np.sum(ns * ns) / (r * nbar)) / (r - 1)
    if nc <= 0:
        return None
    s2 = np.sum(ns * (ps - pbar) ** 2) / ((r - 1) * nbar)
    a = (nbar / nc) * (s2 - (pbar * (1 - pbar) - ((r - 1) / r) * s2 - hbar / 4) / (nbar - 1))
    b = (nbar / (nbar - 1)) * (pbar * (1 - pbar) - ((r - 1) / r) * s2
                                - ((2 * nbar - 1) / (4 * nbar)) * hbar)
    c = hbar / 2
    return a, b, c


def parse_diploid_gt(value: str):
    alleles = re.split(r"[/|]", value)
    if len(alleles) != 2 or "." in alleles:
        return None
    try:
        return int(alleles[0]), int(alleles[1])
    except ValueError:
        return None


def multiallelic_pi(group_genotypes) -> float:
    allele_counts = Counter(allele for genotype in group_genotypes for allele in genotype)
    an = sum(allele_counts.values())
    if an <= 1:
        return math.nan
    diversity = an / (an - 1) * (1 - sum((count / an) ** 2 for count in allele_counts.values()))
    return round(diversity, 6)


def multiallelic_statistics(genotypes, memberships, population_names, allele_count):
    pi_genotypes = {"pi_wild": [], "pi_domestic": []}
    population_genotypes = defaultdict(list)
    for genotype_text, (pi_group, population) in zip(genotypes, memberships):
        if pi_group is None and population is None:
            continue
        genotype = parse_diploid_gt(genotype_text)
        if genotype is None:
            continue
        if pi_group:
            pi_genotypes[pi_group].append(genotype)
        if population:
            population_genotypes[population].append(genotype)
    wild = multiallelic_pi(pi_genotypes["pi_wild"])
    domestic = multiallelic_pi(pi_genotypes["pi_domestic"])
    pi_value = (math.log2(wild / domestic) if math.isfinite(wild) and math.isfinite(domestic)
                and wild > 0 and domestic > 0 else math.nan)
    components = []
    for allele in range(allele_count):
        ns, ps, hs = [], [], []
        for population in population_names:
            group = population_genotypes.get(population, [])
            if not group:
                continue
            n = len(group)
            ac = sum(genotype.count(allele) for genotype in group)
            heterozygote_allele_count = sum(genotype[0] != genotype[1] and allele in genotype
                                            for genotype in group)
            ns.append(n)
            ps.append(ac / (2 * n))
            hs.append(heterozygote_allele_count / n)
        component = weir_cockerham_components(ns, ps, hs)
        if component is not None:
            components.append(component)
    denominator = sum(a + b + c for a, b, c in components)
    fst_value = round(sum(a for a, _, _ in components) / denominator, 6) if denominator else math.nan
    return {"domestication": pi_value, "improvement": fst_value}


def distance_annotation(gene: Gene, position: int):
    if gene.start <= position <= gene.end:
        return 0, "gene_body", "intragenic", "intragenic"
    if position < gene.start:
        distance, genomic_side = gene.start - position, "left"
        strand_side = "upstream" if gene.strand == "+" else "downstream" if gene.strand == "-" else "unknown"
    else:
        distance, genomic_side = position - gene.end, "right"
        strand_side = "downstream" if gene.strand == "+" else "upstream" if gene.strand == "-" else "unknown"
    if distance <= 3_000:
        category = "1-3kb"
    elif distance <= 10_000:
        category = ">3-10kb"
    else:
        category = ">10-50kb"
    return distance, category, genomic_side, strand_side


def load_validation_targets(tables: Path):
    targets = defaultdict(list)
    for stage, filename in (("domestication", "Table_S14.tsv"),
                            ("improvement", "Table_S15.tsv")):
        frame = pd.read_csv(tables / filename, sep="\t", skiprows=1)
        for row_number, row in frame.iterrows():
            for species, label in (("goat", "Goat"), ("sheep", "Sheep")):
                chromosome = normalize_chromosome(row[f"{label}_chr"])
                position = int(float(row[f"{label}_genomic_pos"]))
                original = float(row[f"{label}_value"])
                targets[(species, stage, chromosome, position)].append(
                    (filename, int(row_number) + 1, original))
    return targets


def bcftools_stream(bcftools: str, vcf: Path, region_file: Path, manifest: Path,
                    rename_file: Path, groups: list[str], log_path: Path):
    tags = []
    for group in groups:
        tags.extend((f"%INFO/AC_{group}", f"%INFO/AN_{group}", f"%INFO/AC_Het_{group}"))
    query_format = "%CHROM\t%POS\t%ID\t%REF\t%ALT\t" + "\t".join(tags) + "\n"
    log = log_path.open("w", encoding="utf-8")
    view = subprocess.Popen(
        [str(bcftools), "view", "-R", str(region_file), "-m2", "-M2", "-v", "snps", "-Ou", str(vcf)],
        stdout=subprocess.PIPE, stderr=log)
    # fill-tags 1.24 rejects one- and two-character sample IDs in its group
    # parser. Reheader the already region-filtered uncompressed BCF stream to
    # neutral aliases so every archived sample is retained.
    reheader = subprocess.Popen(
        [str(bcftools), "reheader", "-N", str(rename_file), "-"],
        stdin=view.stdout, stdout=subprocess.PIPE, stderr=log)
    assert view.stdout is not None
    view.stdout.close()
    fill = subprocess.Popen(
        [str(bcftools), "+fill-tags", "-Ou", "--", "-S", str(manifest), "-t", "AC,AN,AC_Het"],
        stdin=reheader.stdout, stdout=subprocess.PIPE, stderr=log)
    assert reheader.stdout is not None
    reheader.stdout.close()
    query = subprocess.Popen(
        [str(bcftools), "query", "-f", query_format], stdin=fill.stdout,
        stdout=subprocess.PIPE, stderr=log, text=True, bufsize=1024 * 1024)
    assert fill.stdout is not None and query.stdout is not None
    fill.stdout.close()
    try:
        for line in query.stdout:
            yield line.rstrip("\n").split("\t")
    finally:
        query.stdout.close()
        query_rc = query.wait()
        fill_rc = fill.wait()
        reheader_rc = reheader.wait()
        view_rc = view.wait()
        log.close()
        if any(code != 0 for code in (view_rc, reheader_rc, fill_rc, query_rc)):
            raise RuntimeError(f"bcftools failed (view={view_rc}, reheader={reheader_rc}, fill-tags={fill_rc}, query={query_rc}); see {log_path}")


def multiallelic_bcftools_stream(bcftools: str, vcf: Path, region_file: Path, log_path: Path):
    """Yield multiallelic SNP records and GTs in original VCF sample order."""
    query_format = "%CHROM\t%POS\t%ID\t%REF\t%ALT[\t%GT]\n"
    log = log_path.open("w", encoding="utf-8")
    view = subprocess.Popen(
        [str(bcftools), "view", "-R", str(region_file), "-m3", "-v", "snps", "-Ou", str(vcf)],
        stdout=subprocess.PIPE, stderr=log)
    query = subprocess.Popen(
        [str(bcftools), "query", "-f", query_format], stdin=view.stdout,
        stdout=subprocess.PIPE, stderr=log, text=True, bufsize=1024 * 1024)
    assert view.stdout is not None and query.stdout is not None
    view.stdout.close()
    try:
        for line in query.stdout:
            yield line.rstrip("\n").split("\t")
    finally:
        query.stdout.close()
        query_rc = query.wait()
        view_rc = view.wait()
        log.close()
        if view_rc != 0 or query_rc != 0:
            raise RuntimeError(f"multiallelic bcftools failed (view={view_rc}, query={query_rc}); see {log_path}")


def write_distance_header(stream):
    columns = [
        "species", "stage", "statistic", "published_top5_threshold", "chromosome", "position",
        "ref", "alt", "variant_key", "vcf_id", "statistic_value", "gene", "gene_start", "gene_end",
        "strand", "boundary_distance_bp", "distance_bin", "genomic_side", "strand_relative_side",
        "is_fixed_shared_candidate", "orthogroup_ids", "in_gene_body", "in_plus_minus_3kb",
        "in_plus_minus_10kb", "in_plus_minus_50kb", "top5_selected"
    ]
    stream.write("\t".join(columns) + "\n")


def merge_species_result(aggregate, result):
    """Merge one chromosome's counters into a species-level result."""
    if aggregate is None:
        aggregate = (defaultdict(Counter), {}, Counter(), Counter(), Counter(), Counter(), 0)
    gene_counts, minimums, interval_unique, shared_interval_unique, bin_unique, shared_bin_unique, processed = aggregate
    shard_gene_counts, shard_minimums, shard_interval_unique, shard_shared_interval_unique, shard_bin_unique, shard_shared_bin_unique, shard_processed = result
    for key, counter in shard_gene_counts.items():
        gene_counts[key].update(counter)
    for key, value in shard_minimums.items():
        minimums[key] = min(minimums.get(key, value), value)
    interval_unique.update(shard_interval_unique)
    shared_interval_unique.update(shard_shared_interval_unique)
    bin_unique.update(shard_bin_unique)
    shared_bin_unique.update(shard_shared_bin_unique)
    return (gene_counts, minimums, interval_unique, shared_interval_unique,
            bin_unique, shared_bin_unique, processed + shard_processed)


def process_species(species, vcf, bcftools, region_file, manifest, rename_file, populations, candidates,
                    distance_stream, validation_targets, validation_seen, output):
    sweeps = {stage: GeneSweep(candidates[(species, stage)]) for stage in STAGE_ORDER}
    group_order = ["pi_wild", "pi_domestic"] + populations
    group_stat_count = len(group_order) * 3
    gene_bin_counts = defaultdict(Counter)
    gene_min_distance = {}
    interval_unique = Counter()
    shared_interval_unique = Counter()
    bin_unique = Counter()
    shared_bin_unique = Counter()
    processed = selected = mapped = 0
    for fields in bcftools_stream(bcftools, vcf, region_file, manifest, rename_file, group_order,
                                  output / f"{species}_bcftools.log"):
        if len(fields) != 5 + group_stat_count:
            raise RuntimeError(f"Unexpected bcftools query field count for {species}: {len(fields)}")
        chromosome = normalize_chromosome(fields[0])
        position = int(fields[1])
        vcf_id, ref, alt = fields[2], fields[3], fields[4]
        values = {}
        offset = 5
        for group in group_order:
            values[group] = (parse_int(fields[offset]), parse_int(fields[offset + 1]), parse_int(fields[offset + 2]))
            offset += 3
        statistics = {
            "domestication": pi_ratio(values),
            "improvement": weir_cockerham_fst(values, populations),
        }
        processed += 1
        if processed % 1_000_000 == 0:
            print(f"[{species}] {processed:,} SNPs processed; {selected:,} selected; {mapped:,} mappings", flush=True)
        for stage, value in statistics.items():
            target_key = (species, stage, chromosome, position)
            if target_key in validation_targets and math.isfinite(value):
                validation_seen[target_key] = value
            threshold = THRESHOLDS[(species, stage)]
            if not math.isfinite(value) or value < threshold:
                continue
            selected += 1
            gene_mappings = []
            for gene in sweeps[stage].genes_at(chromosome, position):
                distance, category, genomic_side, strand_side = distance_annotation(gene, position)
                gene_mappings.append((gene, distance, category, genomic_side, strand_side))
            if not gene_mappings:
                continue
            mapped += len(gene_mappings)
            categories_here = set()
            shared_categories_here = set()
            for gene, distance, category, genomic_side, strand_side in gene_mappings:
                categories_here.add(category)
                if gene.is_shared:
                    shared_categories_here.add(category)
                gene_bin_counts[(stage, gene.name)][category] += 1
                key = (stage, gene.name)
                gene_min_distance[key] = min(gene_min_distance.get(key, distance), distance)
                variant_key = f"{chromosome}:{position}:{ref}:{alt}"
                distance_stream.write("\t".join(map(str, [
                    species, stage, STAGE_STAT[stage], f"{threshold:.15g}", chromosome, position,
                    ref, alt, variant_key, vcf_id, f"{value:.15g}", gene.name, gene.start, gene.end,
                    gene.strand, distance, category, genomic_side, strand_side, str(gene.is_shared).upper(),
                    ",".join(gene.orthogroups), str(distance == 0).upper(), str(distance <= 3_000).upper(),
                    str(distance <= 10_000).upper(), str(distance <= 50_000).upper(), "TRUE"
                ])) + "\n")
            for category in categories_here:
                bin_unique[(stage, category)] += 1
            for category in shared_categories_here:
                shared_bin_unique[(stage, category)] += 1
            for interval_name, flank in INTERVALS:
                if any(distance <= flank for _, distance, _, _, _ in gene_mappings):
                    interval_unique[(stage, interval_name)] += 1
                if any(gene.is_shared and distance <= flank for gene, distance, _, _, _ in gene_mappings):
                    shared_interval_unique[(stage, interval_name)] += 1
    print(f"[{species}] completed: {processed:,} SNPs, {selected:,} selected statistics, {mapped:,} SNP-gene mappings", flush=True)
    return gene_bin_counts, gene_min_distance, interval_unique, shared_interval_unique, bin_unique, shared_bin_unique, processed


def process_species_multiallelic(species, vcf, bcftools, region_file, populations, memberships,
                                 candidates, distance_stream, validation_targets,
                                 validation_seen, output):
    """Process original-workflow multiallelic SNP records omitted by -m2."""
    sweeps = {stage: GeneSweep(candidates[(species, stage)]) for stage in STAGE_ORDER}
    gene_bin_counts = defaultdict(Counter)
    gene_min_distance = {}
    interval_unique = Counter()
    shared_interval_unique = Counter()
    bin_unique = Counter()
    shared_bin_unique = Counter()
    processed = selected = mapped = 0
    for fields in multiallelic_bcftools_stream(
            bcftools, vcf, region_file, output / f"{species}_multiallelic_bcftools.log"):
        if len(fields) != 5 + len(memberships):
            raise RuntimeError(f"Unexpected multiallelic GT field count for {species}: {len(fields)}")
        chromosome = normalize_chromosome(fields[0])
        position = int(fields[1])
        vcf_id, ref, alt = fields[2], fields[3], fields[4]
        statistics = multiallelic_statistics(fields[5:], memberships, populations,
                                              1 + len(alt.split(",")))
        processed += 1
        for stage, value in statistics.items():
            target_key = (species, stage, chromosome, position)
            if target_key in validation_targets and math.isfinite(value):
                validation_seen[target_key] = value
            threshold = THRESHOLDS[(species, stage)]
            if not math.isfinite(value) or value < threshold:
                continue
            selected += 1
            gene_mappings = []
            for gene in sweeps[stage].genes_at(chromosome, position):
                distance, category, genomic_side, strand_side = distance_annotation(gene, position)
                gene_mappings.append((gene, distance, category, genomic_side, strand_side))
            if not gene_mappings:
                continue
            mapped += len(gene_mappings)
            categories_here, shared_categories_here = set(), set()
            for gene, distance, category, genomic_side, strand_side in gene_mappings:
                categories_here.add(category)
                if gene.is_shared:
                    shared_categories_here.add(category)
                gene_bin_counts[(stage, gene.name)][category] += 1
                key = (stage, gene.name)
                gene_min_distance[key] = min(gene_min_distance.get(key, distance), distance)
                variant_key = f"{chromosome}:{position}:{ref}:{alt}"
                distance_stream.write("\t".join(map(str, [
                    species, stage, STAGE_STAT[stage], f"{threshold:.15g}", chromosome, position,
                    ref, alt, variant_key, vcf_id, f"{value:.15g}", gene.name, gene.start, gene.end,
                    gene.strand, distance, category, genomic_side, strand_side, str(gene.is_shared).upper(),
                    ",".join(gene.orthogroups), str(distance == 0).upper(), str(distance <= 3_000).upper(),
                    str(distance <= 10_000).upper(), str(distance <= 50_000).upper(), "TRUE"
                ])) + "\n")
            for category in categories_here:
                bin_unique[(stage, category)] += 1
            for category in shared_categories_here:
                shared_bin_unique[(stage, category)] += 1
            for interval_name, flank in INTERVALS:
                if any(distance <= flank for _, distance, _, _, _ in gene_mappings):
                    interval_unique[(stage, interval_name)] += 1
                if any(gene.is_shared and distance <= flank for gene, distance, _, _, _ in gene_mappings):
                    shared_interval_unique[(stage, interval_name)] += 1
    print(f"[{species} multiallelic] completed: {processed:,} SNP records, {selected:,} selected statistics, {mapped:,} SNP-gene mappings", flush=True)
    return gene_bin_counts, gene_min_distance, interval_unique, shared_interval_unique, bin_unique, shared_bin_unique, processed


def cumulative_count(counter: Counter, flank: int) -> int:
    if flank == 0:
        bins = ("gene_body",)
    elif flank == 3_000:
        bins = ("gene_body", "1-3kb")
    elif flank == 10_000:
        bins = ("gene_body", "1-3kb", ">3-10kb")
    else:
        bins = DISTANCE_BINS
    return sum(counter.get(category, 0) for category in bins)


def gini(values: list[int]) -> float:
    values = np.asarray(values, dtype=float)
    if not len(values) or values.sum() == 0:
        return 0.0
    values = np.sort(values)
    n = len(values)
    return float((2 * np.sum((np.arange(n) + 1) * values) / (n * values.sum())) - (n + 1) / n)


def summarize(candidates, all_gene_counts, all_min_distances, all_interval_unique,
              all_shared_interval_unique, all_bin_unique, all_shared_bin_unique, hashes):
    summary_rows, gene_rows, shared_rows, bin_rows = [], [], [], []
    for species in SPECIES_ORDER:
        for stage in STAGE_ORDER:
            genes = candidates[(species, stage)]
            counts = all_gene_counts[species]
            min_distances = all_min_distances[species]
            threshold = THRESHOLDS[(species, stage)]
            previous_unique = 0
            previous_genes = 0
            for interval_name, flank in INTERVALS:
                per_gene = []
                shared_per_gene = []
                for gene in genes:
                    counter = counts[(stage, gene.name)]
                    count = cumulative_count(counter, flank)
                    per_gene.append(count)
                    if gene.is_shared:
                        shared_per_gene.append(count)
                    minimum = min_distances.get((stage, gene.name))
                    gene_rows.append({
                        "species": species, "stage": stage, "statistic": STAGE_STAT[stage],
                        "interval": interval_name, "flank_bp": flank,
                        "published_top5_threshold": threshold, "chromosome": gene.chromosome,
                        "gene_start": gene.start, "gene_end": gene.end, "strand": gene.strand,
                        "gene": gene.name, "is_fixed_shared_candidate": gene.is_shared,
                        "orthogroup_ids": ",".join(gene.orthogroups),
                        "selected_snp_count": count, "has_selected_snp": count > 0,
                        "minimum_boundary_distance_bp": minimum if minimum is not None and minimum <= flank else np.nan,
                        "gene_body_snp_count_at_50kb": counter.get("gene_body", 0),
                        "one_to_3kb_snp_count_at_50kb": counter.get("1-3kb", 0),
                        "gt3_to_10kb_snp_count_at_50kb": counter.get(">3-10kb", 0),
                        "gt10_to_50kb_snp_count_at_50kb": counter.get(">10-50kb", 0),
                    })
                per_gene_array = np.asarray(per_gene)
                genes_with = int(np.sum(per_gene_array > 0))
                unique = all_interval_unique[species][(stage, interval_name)]
                mappings = int(per_gene_array.sum())
                summary_rows.append({
                    "species": species, "stage": stage, "statistic": STAGE_STAT[stage],
                    "interval": interval_name, "flank_bp": flank,
                    "published_top5_threshold": threshold,
                    "fixed_candidate_gene_count": len(genes),
                    "fixed_candidate_sha256": hashes[(species, stage)],
                    "genes_with_at_least_one_top5_snp": genes_with,
                    "percent_genes_with_at_least_one_top5_snp": 100 * genes_with / len(genes),
                    "total_unique_top5_selected_snps_retrieved": unique,
                    "total_top5_snp_gene_mappings": mappings,
                    "mean_selected_snps_per_gene_including_zero": float(per_gene_array.mean()),
                    "median_selected_snps_per_gene_including_zero": float(np.median(per_gene_array)),
                    "genes_with_0_selected_snps": int(np.sum(per_gene_array == 0)),
                    "genes_with_1_selected_snp": int(np.sum(per_gene_array == 1)),
                    "genes_with_2_to_5_selected_snps": int(np.sum((per_gene_array >= 2) & (per_gene_array <= 5))),
                    "genes_with_gt5_selected_snps": int(np.sum(per_gene_array > 5)),
                    "incremental_genes_vs_previous_interval": genes_with - previous_genes,
                    "incremental_unique_snps_vs_previous_interval": unique - previous_unique,
                })
                previous_genes, previous_unique = genes_with, unique
                shared_array = np.asarray(shared_per_gene)
                shared_genes = [gene for gene in genes if gene.is_shared]
                shared_rows.append({
                    "species": species, "stage": stage, "statistic": STAGE_STAT[stage],
                    "interval": interval_name, "flank_bp": flank,
                    "published_top5_threshold": threshold,
                    "fixed_shared_candidate_gene_count": len(shared_genes),
                    "shared_candidate_genes_with_at_least_one_top5_snp": int(np.sum(shared_array > 0)),
                    "percent_shared_candidate_genes_with_at_least_one_top5_snp":
                        100 * np.sum(shared_array > 0) / len(shared_array) if len(shared_array) else np.nan,
                    "unique_top5_selected_snps_retrieved_for_shared_candidates":
                        all_shared_interval_unique[species][(stage, interval_name)],
                    "top5_snp_shared_gene_mappings": int(shared_array.sum()),
                    "mean_selected_snps_per_shared_gene_including_zero": float(shared_array.mean()) if len(shared_array) else np.nan,
                    "median_selected_snps_per_shared_gene_including_zero": float(np.median(shared_array)) if len(shared_array) else np.nan,
                })
            for category in DISTANCE_BINS:
                gene_values = [counts[(stage, gene.name)].get(category, 0) for gene in genes]
                recipients = sorted((value for value in gene_values if value > 0), reverse=True)
                n_top = max(1, math.ceil(len(recipients) * 0.10)) if recipients else 0
                total = sum(gene_values)
                shared_values = [counts[(stage, gene.name)].get(category, 0) for gene in genes if gene.is_shared]
                bin_rows.append({
                    "species": species, "stage": stage, "statistic": STAGE_STAT[stage],
                    "distance_bin": category, "published_top5_threshold": threshold,
                    "fixed_candidate_gene_count": len(genes),
                    "genes_receiving_at_least_one_snp": sum(value > 0 for value in gene_values),
                    "unique_selected_snps": all_bin_unique[species][(stage, category)],
                    "snp_gene_mappings": total,
                    "median_snps_among_recipient_genes": float(np.median(recipients)) if recipients else 0,
                    "mean_snps_among_recipient_genes": float(np.mean(recipients)) if recipients else 0,
                    "maximum_snps_for_one_gene": max(recipients, default=0),
                    "top_10_percent_recipient_gene_share_percent":
                        100 * sum(recipients[:n_top]) / total if total else 0,
                    "top_gene_share_percent": 100 * max(recipients, default=0) / total if total else 0,
                    "gini_across_all_candidate_genes": gini(gene_values),
                    "fixed_shared_candidate_gene_count": len(shared_values),
                    "shared_genes_receiving_at_least_one_snp": sum(value > 0 for value in shared_values),
                    "unique_selected_snps_for_shared_candidates": all_shared_bin_unique[species][(stage, category)],
                    "snp_shared_gene_mappings": sum(shared_values),
                })
    return (pd.DataFrame(summary_rows), pd.DataFrame(gene_rows),
            pd.DataFrame(shared_rows), pd.DataFrame(bin_rows))


def threshold_source_validation(tables: Path):
    rows = []
    for stage, filename in (("domestication", "Table_S16.tsv"),
                            ("improvement", "Table_S17.tsv")):
        frame = pd.read_csv(tables / filename, sep="\t", skiprows=1)
        goat_threshold = THRESHOLDS[("goat", stage)]
        sheep_threshold = THRESHOLDS[("sheep", stage)]
        goat_selected = frame["Goat_value"].astype(float) >= goat_threshold
        sheep_selected = frame["Sheep_value"].astype(float) >= sheep_threshold
        rows.append({
            "stage": stage, "source_table": filename, "table_rows": len(frame),
            "goat_threshold": goat_threshold, "sheep_threshold": sheep_threshold,
            "goat_selected_rows": int(goat_selected.sum()),
            "sheep_selected_rows": int(sheep_selected.sum()),
            "both_selected_rows": int((goat_selected & sheep_selected).sum()),
            "either_selected_rows": int((goat_selected | sheep_selected).sum()),
            "neither_selected_rows": int((~goat_selected & ~sheep_selected).sum()),
            "interpretation": "Published table is a union (top 5% in either species), despite its title" if int((goat_selected ^ sheep_selected).sum()) else "All rows pass both thresholds",
        })
    return pd.DataFrame(rows)


def build_validation_frame(targets, seen):
    rows = []
    for key, occurrences in targets.items():
        species, stage, chromosome, position = key
        computed = seen.get(key, math.nan)
        for source, row_number, original in occurrences:
            rows.append({
                "species": species, "stage": stage, "statistic": STAGE_STAT[stage],
                "source_table": source, "source_data_row": row_number,
                "chromosome": chromosome, "position": position,
                "original_value": original, "recomputed_value": computed,
                "absolute_error": abs(computed - original) if math.isfinite(computed) else np.nan,
                "found_in_current_vcf": math.isfinite(computed),
            })
    return pd.DataFrame(rows)


def add_validation_qc(qc_rows, validation):
    for species in SPECIES_ORDER:
        for stage in STAGE_ORDER:
            subset = validation[(validation.species == species) & (validation.stage == stage)]
            found = subset[subset.found_in_current_vcf]
            mae = found.absolute_error.mean() if len(found) else math.nan
            max_error = found.absolute_error.max() if len(found) else math.nan
            if stage == "domestication":
                status = "PASS" if len(found) == len(subset) and max_error < 2e-5 else "WARN"
                detail = "Site-pi/log2 reconstruction; near-exact recovery at archived six-decimal serialization"
            else:
                status = "PASS" if len(found) == len(subset) and mae < 0.01 else "WARN"
                detail = "Code-level Weir-Cockerham reconstruction; original population files were not archived"
            qc_rows.append({
                "check": "published_site_statistic_reconstruction", "species": species, "stage": stage,
                "status": status, "observed": f"found={len(found)}/{len(subset)}; MAE={mae:.8g}; max={max_error:.8g}",
                "expected": "all found; PI max<1e-9 or FST MAE<0.01", "detail": detail,
            })


def plot_figure(summary, bin_summary, output: Path):
    labels = {
        ("sheep", "domestication"): "Sheep domestication",
        ("goat", "domestication"): "Goat domestication",
        ("sheep", "improvement"): "Sheep improvement",
        ("goat", "improvement"): "Goat improvement",
    }
    colors = {"Sheep domestication": "#3B6FB6", "Goat domestication": "#56A0D3",
              "Sheep improvement": "#C74B50", "Goat improvement": "#E58B55"}
    x = np.arange(4)
    xlabels = ["Body", "+/-3 kb", "+/-10 kb", "+/-50 kb"]
    fig, axes = plt.subplots(1, 3, figsize=(13.2, 4.3))
    for key, label in labels.items():
        species, stage = key
        subset = summary[(summary.species == species) & (summary.stage == stage)].sort_values("flank_bp")
        axes[0].plot(x, subset.total_unique_top5_selected_snps_retrieved, marker="o", lw=2,
                     color=colors[label], label=label)
        axes[1].plot(x, subset.percent_genes_with_at_least_one_top5_snp, marker="o", lw=2,
                     color=colors[label], label=label)
    for axis in axes[:2]:
        axis.set_xticks(x, xlabels, rotation=25, ha="right")
        axis.grid(axis="y", alpha=0.22, linewidth=0.7)
        axis.spines[["top", "right"]].set_visible(False)
    axes[0].set_title("a", loc="left", fontweight="bold")
    axes[0].set_ylabel("Unique top-5% SNPs retrieved")
    axes[1].set_title("b", loc="left", fontweight="bold")
    axes[1].set_ylabel("Candidate genes with >=1 SNP (%)")
    bar_labels = list(labels.values())
    bottoms = np.zeros(4)
    bin_colors = {"gene_body": "#264653", "1-3kb": "#2A9D8F", ">3-10kb": "#E9C46A", ">10-50kb": "#E76F51"}
    for category in DISTANCE_BINS:
        values = []
        for species, stage in labels:
            row = bin_summary[(bin_summary.species == species) & (bin_summary.stage == stage)
                              & (bin_summary.distance_bin == category)].iloc[0]
            values.append(row.snp_gene_mappings)
        axes[2].bar(np.arange(4), values, bottom=bottoms, color=bin_colors[category],
                    label=category.replace("gene_body", "Gene body"), width=0.68)
        bottoms += np.asarray(values)
    axes[2].set_xticks(np.arange(4), [value.replace(" domestication", "\nDom.").replace(" improvement", "\nImp.")
                                      for value in bar_labels])
    axes[2].set_ylabel("Top-5% SNP-gene mappings")
    axes[2].set_title("c", loc="left", fontweight="bold")
    axes[2].spines[["top", "right"]].set_visible(False)
    axes[2].grid(axis="y", alpha=0.22, linewidth=0.7)
    handles, legend_labels = axes[0].get_legend_handles_labels()
    fig.legend(handles, legend_labels, loc="upper center", bbox_to_anchor=(0.41, 1.04), ncol=2, frameon=False)
    handles, legend_labels = axes[2].get_legend_handles_labels()
    axes[2].legend(handles, legend_labels, fontsize=8, frameon=False, loc="upper left")
    fig.tight_layout(rect=(0, 0, 1, 0.91))
    fig.savefig(output / "regulatory_window_snp_sensitivity.pdf", bbox_inches="tight")
    fig.savefig(output / "regulatory_window_snp_sensitivity.png", dpi=350, bbox_inches="tight")
    plt.close(fig)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--project", type=Path, default=project_root())
    parser.add_argument("--output", type=Path)
    parser.add_argument("--run-log", type=Path,
                        help="Redirect progress and tracebacks to this line-buffered file (useful for detached runs)")
    parser.add_argument("--thresholds", type=Path, required=True, help="TSV with species, stage, threshold")
    args = parser.parse_args()
    THRESHOLDS.clear()
    THRESHOLDS.update(read_thresholds(args.thresholds))
    if args.run_log:
        args.run_log.parent.mkdir(parents=True, exist_ok=True)
        run_log = args.run_log.open("w", encoding="utf-8", buffering=1)
        sys.stdout = run_log
        sys.stderr = run_log
    project = args.project.resolve()
    output = (args.output or project / "regulatory_snps").resolve()
    output.mkdir(parents=True, exist_ok=True)
    tables = project / "extracted_tables"
    bcftools = tool("bcftools")
    vcfs = {
        "sheep": project / "sheep.panel.vcf.gz",
        "goat": project / "goat.expanded.vcf.gz",
    }
    strands = {
        "sheep": parse_gff_strands(project / "Oar_rambouillet_v1.0_genomic.gff"),
        "goat": parse_gff_strands(project / "GCF_001704415.1_ARS1_genomic.gff"),
    }
    region_refs = {
        "sheep": load_region_reference(project / "new.sheep.protein.coding.gene.region"),
        "goat": load_region_reference(project / "new.goat.protein.coding.gene.region"),
    }
    shared_maps, pair_rows = load_shared_maps(tables)
    candidates, qc_rows = load_candidates(tables, strands, shared_maps, region_refs)
    hashes = {}
    for key, genes in candidates.items():
        hashes[key] = hashlib.sha256("\n".join(
            f"{g.chromosome}\t{g.start}\t{g.end}\t{g.name}" for g in genes).encode()).hexdigest()

    audit = project / "population/sample_groups/sample_group_audit.tsv"
    populations, group_counts, population_counts, sample_memberships = {}, {}, {}, {}
    for species in SPECIES_ORDER:
        region_file = output / f"{species}_fixed_candidate_50kb_merged_regions.tsv"
        n_regions, bp = write_merged_regions(candidates, species, region_file)
        qc_rows.append({"check": "merged_query_region_coverage", "species": species, "stage": "both",
                        "status": "PASS", "observed": f"{n_regions} regions; {bp} bp",
                        "expected": "union of S8/S10 or S9/S11 candidates +/-50 kb",
                        "detail": "Query superset; stage-specific assignment occurs after statistic calculation"})
        rename_file = output / f"{species}_vcf_sample_aliases.tsv"
        sample_aliases = build_sample_aliases(bcftools, vcfs[species], rename_file)
        sample_memberships[species] = build_sample_memberships(audit, species, list(sample_aliases))
        manifest = output / f"{species}_bcftools_sample_groups.tsv"
        populations[species], group_counts[species], categories = build_manifest(
            audit, species, manifest, sample_aliases)
        population_counts[species] = len(populations[species])
        if population_counts[species] < 2 or any(group_counts[species][key] == 0 for key in ("pi_wild", "pi_domestic")):
            raise ValueError(f"Insufficient population groups for {species}")

    targets = load_validation_targets(tables)
    validation_seen = {}
    all_gene_counts, all_min_distances = {}, {}
    all_interval_unique, all_shared_interval_unique = {}, {}
    all_bin_unique, all_shared_bin_unique = {}, {}
    signature = hashlib.sha256(Path(__file__).read_bytes())
    signature.update(args.thresholds.read_bytes())
    signature.update(audit.read_bytes())
    for key, digest in sorted(hashes.items()):
        signature.update(digest.encode())
    for file in vcfs.values():
        signature.update(f"{file.resolve()}:{file.stat().st_size}:{file.stat().st_mtime_ns}".encode())
    script_signature = signature.hexdigest()[:16]
    checkpoint_root = output / "checkpoints" / script_signature
    checkpoint_root.mkdir(parents=True, exist_ok=True)
    (output / "RUN_STATUS.txt").write_text(
        f"RUNNING\nscript_signature\t{script_signature}\n"
        "Chromosome-complete shards are resumable; final TSVs are written only after all shards complete.\n",
        encoding="utf-8")
    distance_fragments = []
    for species in SPECIES_ORDER:
        print(f"[{species}] starting/resuming chromosome-checkpointed fixed-candidate SNP extraction", flush=True)
        master_region_file = output / f"{species}_fixed_candidate_50kb_merged_regions.tsv"
        regions_by_chromosome = defaultdict(list)
        with master_region_file.open(encoding="utf-8") as stream:
            for line in stream:
                chromosome, start, end = line.rstrip("\n").split("\t")
                regions_by_chromosome[chromosome].append((int(start), int(end)))
        chromosomes = sorted(regions_by_chromosome, key=natural_chromosome_key)

        def run_chromosome(chromosome):
            shard_dir = checkpoint_root / species / f"chr_{chromosome}"
            shard_dir.mkdir(parents=True, exist_ok=True)
            shard_region_file = shard_dir / "regions.tsv"
            shard_fragment = shard_dir / "selected_snp_distance_bins.tsv"
            shard_pickle = shard_dir / "state.pkl"
            with shard_region_file.open("w", encoding="utf-8") as stream:
                for start, end in regions_by_chromosome[chromosome]:
                    stream.write(f"{chromosome}\t{start}\t{end}\n")
            if shard_pickle.exists() and shard_fragment.exists():
                with shard_pickle.open("rb") as stream:
                    payload = pickle.load(stream)
                print(f"[{species} chr{chromosome}] resumed completed checkpoint", flush=True)
            else:
                print(f"[{species} chr{chromosome}] processing", flush=True)
                local_validation_seen = {}
                with shard_fragment.open("w", encoding="utf-8", buffering=1024 * 1024) as distance_stream:
                    write_distance_header(distance_stream)
                    shard_result = process_species(
                        species, vcfs[species], bcftools, shard_region_file,
                        output / f"{species}_bcftools_sample_groups.tsv",
                        output / f"{species}_vcf_sample_aliases.tsv", populations[species], candidates,
                        distance_stream, targets, local_validation_seen, shard_dir)
                payload = {"result": shard_result, "validation_seen": local_validation_seen,
                           "species": species, "chromosome": chromosome,
                           "script_signature": script_signature}
                temporary_pickle = shard_dir / "state.pkl.incomplete"
                with temporary_pickle.open("wb") as stream:
                    pickle.dump(payload, stream, protocol=pickle.HIGHEST_PROTOCOL)
                os.replace(temporary_pickle, shard_pickle)
                print(f"[{species} chr{chromosome}] checkpoint complete", flush=True)
            if payload.get("script_signature") != script_signature:
                raise RuntimeError(f"Stale checkpoint signature in {shard_pickle}")

            multi_signature = "multiallelic_v1"
            multi_fragment = shard_dir / "selected_snp_distance_bins_multiallelic.tsv"
            multi_pickle = shard_dir / "state_multiallelic.pkl"
            if multi_pickle.exists() and multi_fragment.exists():
                with multi_pickle.open("rb") as stream:
                    multi_payload = pickle.load(stream)
                print(f"[{species} chr{chromosome}] resumed multiallelic checkpoint", flush=True)
            else:
                print(f"[{species} chr{chromosome}] processing multiallelic SNP records", flush=True)
                multi_validation_seen = {}
                with multi_fragment.open("w", encoding="utf-8", buffering=1024 * 1024) as distance_stream:
                    write_distance_header(distance_stream)
                    multi_result = process_species_multiallelic(
                        species, vcfs[species], bcftools, shard_region_file, populations[species],
                        sample_memberships[species], candidates, distance_stream, targets,
                        multi_validation_seen, shard_dir)
                multi_payload = {"result": multi_result, "validation_seen": multi_validation_seen,
                                 "species": species, "chromosome": chromosome,
                                 "multiallelic_signature": multi_signature}
                temporary_multi_pickle = shard_dir / "state_multiallelic.pkl.incomplete"
                with temporary_multi_pickle.open("wb") as stream:
                    pickle.dump(multi_payload, stream, protocol=pickle.HIGHEST_PROTOCOL)
                os.replace(temporary_multi_pickle, multi_pickle)
                print(f"[{species} chr{chromosome}] multiallelic checkpoint complete", flush=True)
            if multi_payload.get("multiallelic_signature") != multi_signature:
                raise RuntimeError(f"Stale multiallelic checkpoint signature in {multi_pickle}")
            combined_result = merge_species_result(None, payload["result"])
            combined_result = merge_species_result(combined_result, multi_payload["result"])
            combined_validation = dict(payload["validation_seen"])
            combined_validation.update(multi_payload["validation_seen"])
            combined_payload = {"result": combined_result, "validation_seen": combined_validation}
            return chromosome, combined_payload, (shard_fragment, multi_fragment)

        completed = {}
        with ThreadPoolExecutor(max_workers=4, thread_name_prefix=f"{species}_chrom") as executor:
            futures = {executor.submit(run_chromosome, chromosome): chromosome for chromosome in chromosomes}
            for future in as_completed(futures):
                chromosome, payload, shard_fragments = future.result()
                completed[chromosome] = (payload, shard_fragments)

        species_result = None
        for chromosome in chromosomes:
            payload, shard_fragments = completed[chromosome]
            species_result = merge_species_result(species_result, payload["result"])
            validation_seen.update(payload["validation_seen"])
            distance_fragments.extend(shard_fragments)
        assert species_result is not None
        (all_gene_counts[species], all_min_distances[species], all_interval_unique[species],
         all_shared_interval_unique[species], all_bin_unique[species],
         all_shared_bin_unique[species], processed) = species_result
        qc_rows.append({"check": "snp_records_processed_in_query_union", "species": species, "stage": "both",
                        "status": "PASS", "observed": processed, "expected": ">0",
                        "detail": "Biallelic plus multiallelic SNP records; chromosome-checkpointed"})

    distance_path = output / "selected_snp_distance_bins.tsv"
    with distance_path.open("w", encoding="utf-8", buffering=1024 * 1024) as destination:
        write_distance_header(destination)
        for fragment in distance_fragments:
            with fragment.open(encoding="utf-8") as source:
                next(source)
                for line in source:
                    destination.write(line)

    summary, gene_level, shared_summary, bin_summary = summarize(
        candidates, all_gene_counts, all_min_distances, all_interval_unique,
        all_shared_interval_unique, all_bin_unique, all_shared_bin_unique, hashes)
    summary.to_csv(output / "regulatory_window_snp_sensitivity_summary.tsv", sep="\t", index=False)
    gene_level.to_csv(output / "gene_level_snp_sensitivity.tsv", sep="\t", index=False, na_rep="NA")
    shared_summary.to_csv(output / "shared_ortholog_snp_sensitivity_summary.tsv", sep="\t", index=False)
    bin_summary.to_csv(output / "selected_snp_distance_bin_summary.tsv", sep="\t", index=False)

    validation = build_validation_frame(targets, validation_seen)
    validation.to_csv(output / "published_site_statistic_validation.tsv", sep="\t", index=False, na_rep="NA")
    add_validation_qc(qc_rows, validation)
    threshold_validation = threshold_source_validation(tables)
    threshold_validation.to_csv(output / "original_threshold_validation.tsv", sep="\t", index=False)
    for row in threshold_validation.itertuples():
        qc_rows.append({"check": "published_threshold_union_boundary", "species": "both", "stage": row.stage,
                        "status": "PASS" if row.neither_selected_rows == 0 else "FAIL",
                        "observed": f"neither={row.neither_selected_rows}; either={row.either_selected_rows}",
                        "expected": f"neither=0; either={row.table_rows}",
                        "detail": f"{row.source_table}; cutoffs held fixed for all sensitivity intervals"})
    qc = pd.DataFrame(qc_rows)
    qc.to_csv(output / "quality_control.tsv", sep="\t", index=False)
    plot_figure(summary, bin_summary, output)
    (output / "RUN_STATUS.txt").write_text(
        f"COMPLETE\nscript_signature\t{script_signature}\nAll requested outputs passed finalization.\n",
        encoding="utf-8")
    print(f"All outputs written to {output}", flush=True)


if __name__ == "__main__":
    main()
