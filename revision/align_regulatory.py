#!/usr/bin/env python3
"""MAFFT alignment sensitivity for fixed sheep-goat ortholog candidate pairs.

For every authoritative pair row in Tables S12/S13, extract the gene body
plus 50 kb on each side, orient each locus in the gene's transcriptional
direction, align the two genomic sequences once with MAFFT FFT-NS-1, and
derive nested body/3/10/50-kb alignment and co-selected-SNP summaries.
"""

from __future__ import annotations

import argparse
import csv
import gzip
import hashlib
import json
import math
import os
import re
import subprocess
import tempfile
import time
from collections import Counter, defaultdict
from concurrent.futures import ThreadPoolExecutor, as_completed
from dataclasses import asdict, dataclass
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
CANONICAL = set("ACGT")
COMPLEMENT = str.maketrans("ACGTNacgtn", "TGCANtgcan")
STAGES = ("domestication", "improvement")
TABLES = {"domestication": "Table_S12.tsv", "improvement": "Table_S13.tsv"}
SOURCE_SNP_TABLES = {"domestication": "Table_S14.tsv", "improvement": "Table_S15.tsv"}


@dataclass(frozen=True, slots=True)
class Locus:
    species: str
    chromosome: str
    gene_start: int
    gene_end: int
    gene: str
    strand: str
    interval_start: int
    interval_end: int

    @property
    def sequence_length(self):
        return self.interval_end - self.interval_start + 1

    def genomic_position(self, oriented_index_zero_based: int) -> int:
        return (self.interval_start + oriented_index_zero_based if self.strand == "+"
                else self.interval_end - oriented_index_zero_based)

    def boundary_distance(self, genomic_position: int) -> int:
        if self.gene_start <= genomic_position <= self.gene_end:
            return 0
        if genomic_position < self.gene_start:
            return self.gene_start - genomic_position
        return genomic_position - self.gene_end


@dataclass(frozen=True, slots=True)
class Pair:
    pair_id: str
    stage: str
    source_row: int
    orthogroup: str
    goat_gene: str
    sheep_gene: str
    goat: Locus
    sheep: Locus
    alignment_id: str


def natural_chromosome_key(value: str):
    value = str(value).removeprefix("chr")
    return (0, int(value)) if value.isdigit() else (1, value)


def normalize_chromosome(value) -> str:
    value = str(value).strip().removeprefix("chr")
    return value[:-2] if re.fullmatch(r"\d+\.0", value) else value


def load_fai(path: Path):
    lengths = {}
    with path.open(encoding="utf-8") as stream:
        for line in stream:
            fields = line.split("\t")
            lengths[normalize_chromosome(fields[0])] = int(fields[1])
    return lengths


def load_gene_regions(path: Path):
    regions = defaultdict(list)
    with path.open(encoding="utf-8") as stream:
        for line in stream:
            chromosome, start, end, gene = line.rstrip("\n").split("\t")[:4]
            regions[gene].append((normalize_chromosome(chromosome), int(start), int(end)))
    return regions


def load_gff_strands(path: Path):
    strands = {}
    with path.open(encoding="utf-8") as stream:
        for line in stream:
            if line.startswith("#"):
                continue
            fields = line.rstrip("\n").split("\t")
            if len(fields) != 9 or fields[2] != "gene":
                continue
            attrs = {}
            for item in fields[8].split(";"):
                if "=" in item:
                    key, value = item.split("=", 1)
                    attrs[key] = value
            gene = attrs.get("gene") or attrs.get("Name")
            if gene:
                strands[(normalize_chromosome(fields[0]), int(fields[3]), int(fields[4]), gene)] = fields[6]
    return strands


def make_locus(species, gene, regions, strands, chromosome_lengths, flank=50_000):
    coordinates = regions.get(gene, [])
    if len(coordinates) != 1:
        raise RuntimeError(f"{species} gene {gene}: expected one coordinate, found {coordinates}")
    chromosome, start, end = coordinates[0]
    strand = strands.get((chromosome, start, end, gene))
    if strand not in ("+", "-"):
        raise RuntimeError(f"{species} gene {gene}: strand not found for {chromosome}:{start}-{end}")
    interval_start = max(1, start - flank)
    interval_end = min(chromosome_lengths[chromosome], end + flank)
    return Locus(species, chromosome, start, end, gene, strand, interval_start, interval_end)


def load_pairs(tables_dir, regions, strands, chromosome_lengths):
    pairs = []
    for stage in STAGES:
        with (tables_dir / TABLES[stage]).open(encoding="utf-8", newline="") as stream:
            rows = list(csv.reader(stream, delimiter="\t"))[3:]
        prefix = "D" if stage == "domestication" else "I"
        for source_row, row in enumerate(rows, start=1):
            row += [""] * (8 - len(row))
            goat_group, sheep_group = row[2].strip(), row[6].strip()
            goat_gene, sheep_gene = row[3].strip(), row[7].strip()
            if not goat_group or goat_group != sheep_group or not goat_gene or not sheep_gene:
                continue
            goat = make_locus("goat", goat_gene, regions["goat"], strands["goat"], chromosome_lengths["goat"])
            sheep = make_locus("sheep", sheep_gene, regions["sheep"], strands["sheep"], chromosome_lengths["sheep"])
            signature = (f"{goat.chromosome}:{goat.interval_start}-{goat.interval_end}:{goat.strand}|"
                         f"{sheep.chromosome}:{sheep.interval_start}-{sheep.interval_end}:{sheep.strand}")
            alignment_id = hashlib.sha256(signature.encode()).hexdigest()[:16]
            pairs.append(Pair(f"{prefix}{source_row:04d}", stage, source_row, goat_group,
                              goat_gene, sheep_gene, goat, sheep, alignment_id))
    return pairs


def reverse_complement(sequence: str) -> str:
    return sequence.translate(COMPLEMENT)[::-1]


def extract_sequence(samtools: str, fasta: Path, locus: Locus):
    region = f"{locus.chromosome}:{locus.interval_start}-{locus.interval_end}"
    completed = subprocess.run([str(samtools), "faidx", str(fasta), region],
                               check=True, capture_output=True, text=True)
    lines = completed.stdout.splitlines()
    sequence = "".join(lines[1:]).upper()
    if len(sequence) != locus.sequence_length:
        raise RuntimeError(f"{locus.species} {locus.gene}: extracted {len(sequence)}, expected {locus.sequence_length}")
    return reverse_complement(sequence) if locus.strand == "-" else sequence


def parse_fasta(text: str):
    sequences, name, chunks = {}, None, []
    for line in text.splitlines():
        if line.startswith(">"):
            if name is not None:
                sequences[name] = "".join(chunks)
            name, chunks = line[1:].split()[0], []
        elif name is not None:
            chunks.append(line.strip().upper())
    if name is not None:
        sequences[name] = "".join(chunks)
    return sequences


def write_alignment_gzip(path: Path, goat_sequence: str, sheep_sequence: str):
    with gzip.open(path, "wt", encoding="utf-8") as stream:
        for name, sequence in (("goat", goat_sequence), ("sheep", sheep_sequence)):
            stream.write(f">{name}\n")
            for start in range(0, len(sequence), 80):
                stream.write(sequence[start:start + 80] + "\n")


def read_alignment_gzip(path: Path):
    with gzip.open(path, "rt", encoding="utf-8") as stream:
        parsed = parse_fasta(stream.read())
    return parsed["goat"], parsed["sheep"]


def run_alignment(alignment_id, representative_pair, output, mafft, samtools, fastas, timeout,
                  retry_failed=False):
    alignment_dir = output / "alignments"
    metadata_dir = output / "alignment_metadata"
    tmp_dir = output / "tmp"
    for directory in (alignment_dir, metadata_dir, tmp_dir):
        directory.mkdir(parents=True, exist_ok=True)
    alignment_path = alignment_dir / f"{alignment_id}.fa.gz"
    metadata_path = metadata_dir / f"{alignment_id}.json"
    if alignment_path.exists() and metadata_path.exists():
        metadata = json.loads(metadata_path.read_text(encoding="utf-8"))
        if metadata.get("status") == "PASS":
            return metadata
    elif metadata_path.exists() and not retry_failed:
        metadata = json.loads(metadata_path.read_text(encoding="utf-8"))
        if metadata.get("status") == "FAIL":
            return metadata
    start_time = time.time()
    pair = representative_pair
    temp_path = None
    try:
        goat_sequence = extract_sequence(samtools, fastas["goat"], pair.goat)
        sheep_sequence = extract_sequence(samtools, fastas["sheep"], pair.sheep)
        with tempfile.NamedTemporaryFile("w", suffix=".fa", dir=tmp_dir, delete=False, encoding="utf-8") as temp:
            temp_path = Path(temp.name)
            temp.write(f">goat\n{goat_sequence}\n>sheep\n{sheep_sequence}\n")
        command = [str(mafft), "--quiet", "--nuc", "--retree", "1", "--maxiterate", "0",
                   "--memsave", "--thread", "1", str(temp_path)]
        environment = os.environ.copy()
        environment.pop("MAFFT_BINARIES", None)
        completed = subprocess.run(command, capture_output=True, text=True, env=environment,
                                   timeout=timeout if timeout and timeout > 0 else None)
        if completed.returncode != 0:
            raise RuntimeError(completed.stderr[-2000:])
        aligned = parse_fasta(completed.stdout)
        goat_aligned, sheep_aligned = aligned.get("goat"), aligned.get("sheep")
        if not goat_aligned or not sheep_aligned or len(goat_aligned) != len(sheep_aligned):
            raise RuntimeError("MAFFT output does not contain equal-length goat/sheep sequences")
        if len(goat_aligned.replace("-", "")) != len(goat_sequence):
            raise RuntimeError("Goat alignment does not preserve extracted sequence")
        if len(sheep_aligned.replace("-", "")) != len(sheep_sequence):
            raise RuntimeError("Sheep alignment does not preserve extracted sequence")
        write_alignment_gzip(alignment_path, goat_aligned, sheep_aligned)
        metadata = {
            "alignment_id": alignment_id, "status": "PASS",
            "goat_length": len(goat_sequence), "sheep_length": len(sheep_sequence),
            "alignment_length": len(goat_aligned), "runtime_seconds": time.time() - start_time,
            "mafft_command": " ".join(command[:-1] + ["INPUT_FASTA"]),
            "mafft_stderr_tail": completed.stderr[-1000:],
        }
    except Exception as error:
        metadata = {"alignment_id": alignment_id, "status": "FAIL",
                    "runtime_seconds": time.time() - start_time, "error": str(error)}
    finally:
        if temp_path is not None:
            temp_path.unlink(missing_ok=True)
    temporary = metadata_path.with_suffix(".json.incomplete")
    temporary.write_text(json.dumps(metadata, indent=2) + "\n", encoding="utf-8")
    os.replace(temporary, metadata_path)
    return metadata


def load_selected_snps(path: Path, shared_gene_sets):
    selected = defaultdict(dict)
    with path.open(encoding="utf-8", newline="") as stream:
        reader = csv.DictReader(stream, delimiter="\t")
        for row in reader:
            key = (row["species"], row["stage"])
            if row["gene"] not in shared_gene_sets[key]:
                continue
            position = int(row["position"])
            selected[(row["species"], row["stage"], row["gene"])][position] = {
                "chromosome": normalize_chromosome(row["chromosome"]),
                "position": position, "ref": row["ref"], "alt": row["alt"],
                "variant_key": row["variant_key"], "vcf_id": row["vcf_id"],
                "value": float(row["statistic_value"]),
            }
    return selected


def load_original_alignment_rows(tables_dir: Path):
    records = defaultdict(list)
    for stage, filename in SOURCE_SNP_TABLES.items():
        with (tables_dir / filename).open(encoding="utf-8", newline="") as stream:
            lines = stream.readlines()[1:]
        reader = csv.DictReader(lines, delimiter="\t")
        for source_row, row in enumerate(reader, start=1):
            goat_gene, sheep_gene = row["Goat_gene"].strip(), row["Sheep_gene"].strip()
            records[(stage, goat_gene, sheep_gene)].append({
                "source_table": filename, "source_row": source_row,
                "gene_pair": row["Gene_pair"], "original_alignment_pos": int(float(row["Alignment_pos"])),
                "goat_position": int(float(row["Goat_genomic_pos"])),
                "sheep_position": int(float(row["Sheep_genomic_pos"])),
            })
    return records


def oriented_alleles(record, strand):
    ref = record["ref"].upper()
    if len(ref) != 1 or ref not in CANONICAL:
        return None, None
    ref = ref.translate(COMPLEMENT) if strand == "-" else ref
    alts = [allele.upper() for allele in record["alt"].split(",")]
    if not all(len(allele) == 1 and allele in CANONICAL for allele in alts):
        return ref, None
    if strand == "-":
        alts = [allele.translate(COMPLEMENT) for allele in alts]
    return ref, set(alts)


def high_confidence_mask(callable_mask, match_mask, window=101, minimum_callable=50, minimum_identity=0.70):
    callable_array = np.frombuffer(callable_mask, dtype=np.uint8)
    match_array = np.frombuffer(match_mask, dtype=np.uint8)
    n = len(callable_array)
    prefix_callable = np.concatenate(([0], np.cumsum(callable_array, dtype=np.int64)))
    prefix_match = np.concatenate(([0], np.cumsum(match_array, dtype=np.int64)))
    indices = np.arange(n)
    half = window // 2
    starts = np.maximum(0, indices - half)
    ends = np.minimum(n, indices + half + 1)
    callable_counts = prefix_callable[ends] - prefix_callable[starts]
    match_counts = prefix_match[ends] - prefix_match[starts]
    identities = np.divide(match_counts, callable_counts, out=np.zeros(n, dtype=float), where=callable_counts > 0)
    return (callable_array.astype(bool) & (callable_counts >= minimum_callable)
            & (identities >= minimum_identity))


def analyze_pair(pair: Pair, alignment_path: Path, selected, original_rows):
    goat_aligned, sheep_aligned = read_alignment_gzip(alignment_path)
    length = len(goat_aligned)
    callable_mask, match_mask, interval_code = bytearray(length), bytearray(length), bytearray([4]) * length
    goat_selected = selected.get(("goat", pair.stage, pair.goat_gene), {})
    sheep_selected = selected.get(("sheep", pair.stage, pair.sheep_gene), {})
    originals = original_rows.get((pair.stage, pair.goat_gene, pair.sheep_gene), [])
    goat_targets = set(goat_selected) | {row["goat_position"] for row in originals}
    sheep_targets = set(sheep_selected) | {row["sheep_position"] for row in originals}
    goat_position_to_column, sheep_position_to_column = {}, {}
    both_selected_columns = []
    goat_index = sheep_index = 0
    raw_callable = raw_matches = 0
    for column, (goat_base, sheep_base) in enumerate(zip(goat_aligned, sheep_aligned)):
        goat_position = sheep_position = None
        if goat_base != "-":
            goat_position = pair.goat.genomic_position(goat_index)
            goat_index += 1
            if goat_position in goat_targets:
                goat_position_to_column[goat_position] = column
        if sheep_base != "-":
            sheep_position = pair.sheep.genomic_position(sheep_index)
            sheep_index += 1
            if sheep_position in sheep_targets:
                sheep_position_to_column[sheep_position] = column
        if goat_base in CANONICAL and sheep_base in CANONICAL:
            callable_mask[column] = 1
            raw_callable += 1
            if goat_base == sheep_base:
                match_mask[column] = 1
                raw_matches += 1
            goat_distance = pair.goat.boundary_distance(goat_position)
            sheep_distance = pair.sheep.boundary_distance(sheep_position)
            required = max(goat_distance, sheep_distance)
            interval_code[column] = (0 if required == 0 else 1 if required <= 3_000 else
                                     2 if required <= 10_000 else 3 if required <= 50_000 else 4)
            if goat_position in goat_selected and sheep_position in sheep_selected:
                both_selected_columns.append((column, goat_position, sheep_position,
                                              goat_distance, sheep_distance))
    if goat_index != pair.goat.sequence_length or sheep_index != pair.sheep.sequence_length:
        raise RuntimeError(f"{pair.pair_id}: coordinate walk does not match extracted lengths")
    high_confidence = high_confidence_mask(callable_mask, match_mask)
    callable_array = np.frombuffer(callable_mask, dtype=np.uint8).astype(bool)
    match_array = np.frombuffer(match_mask, dtype=np.uint8).astype(bool)
    codes = np.frombuffer(interval_code, dtype=np.uint8)
    pair_rows, selected_rows = [], []
    selected_cumulative = Counter()
    exact_cumulative = Counter()
    shared_alt_cumulative = Counter()
    raw_selected_cumulative = Counter()
    for column, goat_position, sheep_position, goat_distance, sheep_distance in both_selected_columns:
        goat_record, sheep_record = goat_selected[goat_position], sheep_selected[sheep_position]
        goat_ref, goat_alts = oriented_alleles(goat_record, pair.goat.strand)
        sheep_ref, sheep_alts = oriented_alleles(sheep_record, pair.sheep.strand)
        canonical_snv = (goat_ref is not None and sheep_ref is not None
                         and goat_alts is not None and sheep_alts is not None)
        goat_alignment_base, sheep_alignment_base = goat_aligned[column], sheep_aligned[column]
        reference_match = (goat_ref is not None and sheep_ref is not None
                           and goat_ref == goat_alignment_base
                           and sheep_ref == sheep_alignment_base)
        exact_alleles = (canonical_snv and reference_match and goat_ref == sheep_ref
                         and goat_alts == sheep_alts)
        shared_alt = canonical_snv and reference_match and bool(goat_alts & sheep_alts)
        required = max(goat_distance, sheep_distance)
        high = bool(high_confidence[column])
        for interval_name, flank in INTERVALS:
            if required <= flank:
                raw_selected_cumulative[interval_name] += 1
                if high:
                    selected_cumulative[interval_name] += 1
                    exact_cumulative[interval_name] += int(exact_alleles)
                    shared_alt_cumulative[interval_name] += int(shared_alt)
        selected_rows.append({
            "pair_id": pair.pair_id, "stage": pair.stage, "orthogroup": pair.orthogroup,
            "goat_gene": pair.goat_gene, "sheep_gene": pair.sheep_gene,
            "alignment_id": pair.alignment_id, "alignment_column_1based": column + 1,
            "high_confidence_column": high,
            "goat_chromosome": pair.goat.chromosome, "goat_position": goat_position,
            "sheep_chromosome": pair.sheep.chromosome, "sheep_position": sheep_position,
            "goat_boundary_distance_bp": goat_distance, "sheep_boundary_distance_bp": sheep_distance,
            "minimum_required_flank_bp": required,
            "in_gene_body_both": required == 0, "in_plus_minus_3kb_both": required <= 3_000,
            "in_plus_minus_10kb_both": required <= 10_000, "in_plus_minus_50kb_both": required <= 50_000,
            "goat_variant_key": goat_record["variant_key"], "sheep_variant_key": sheep_record["variant_key"],
            "goat_statistic_value": goat_record["value"], "sheep_statistic_value": sheep_record["value"],
            "goat_aligned_reference_base": goat_alignment_base,
            "goat_oriented_ref": goat_ref or "NA", "goat_oriented_alts": ",".join(sorted(goat_alts)) if goat_alts is not None else "NA",
            "sheep_aligned_reference_base": sheep_alignment_base,
            "sheep_oriented_ref": sheep_ref or "NA", "sheep_oriented_alts": ",".join(sorted(sheep_alts)) if sheep_alts is not None else "NA",
            "canonical_snv_in_both": canonical_snv,
            "vcf_ref_matches_aligned_reference_in_both": reference_match,
            "exact_oriented_allele_set_match": exact_alleles,
            "shared_oriented_alt_allele": shared_alt,
        })
    for interval_index, (interval_name, flank) in enumerate(INTERVALS):
        raw_interval = callable_array & (codes <= interval_index)
        high_interval = high_confidence & (codes <= interval_index)
        raw_count = int(raw_interval.sum())
        high_count = int(high_interval.sum())
        raw_identity = 100 * int((match_array & raw_interval).sum()) / raw_count if raw_count else math.nan
        high_identity = 100 * int((match_array & high_interval).sum()) / high_count if high_count else math.nan
        pair_rows.append({
            "pair_id": pair.pair_id, "stage": pair.stage, "source_pair_row": pair.source_row,
            "orthogroup": pair.orthogroup, "goat_gene": pair.goat_gene, "sheep_gene": pair.sheep_gene,
            "alignment_id": pair.alignment_id, "interval": interval_name, "flank_bp": flank,
            "raw_callable_aligned_bases": raw_count, "high_confidence_callable_aligned_bases": high_count,
            "raw_reference_identity_percent": raw_identity,
            "high_confidence_reference_identity_percent": high_identity,
            "raw_both_species_top5_aligned_snp_columns": raw_selected_cumulative[interval_name],
            "high_confidence_both_species_top5_aligned_snp_columns": selected_cumulative[interval_name],
            "high_confidence_exact_oriented_allele_matches": exact_cumulative[interval_name],
            "high_confidence_shared_oriented_alt_matches": shared_alt_cumulative[interval_name],
        })
    validation_rows = []
    for row in originals:
        goat_column = goat_position_to_column.get(row["goat_position"])
        sheep_column = sheep_position_to_column.get(row["sheep_position"])
        same_column = goat_column is not None and goat_column == sheep_column
        column_delta = (sheep_column - goat_column
                        if goat_column is not None and sheep_column is not None else None)
        absolute_delta = abs(column_delta) if column_delta is not None else None
        validation_rows.append({
            "pair_id": pair.pair_id, "stage": pair.stage, "source_table": row["source_table"],
            "source_row": row["source_row"], "gene_pair": row["gene_pair"],
            "goat_gene": pair.goat_gene, "sheep_gene": pair.sheep_gene,
            "original_alignment_pos": row["original_alignment_pos"],
            "goat_position": row["goat_position"], "sheep_position": row["sheep_position"],
            "new_goat_alignment_column_1based": goat_column + 1 if goat_column is not None else np.nan,
            "new_sheep_alignment_column_1based": sheep_column + 1 if sheep_column is not None else np.nan,
            "new_alignment_column_delta_sheep_minus_goat": column_delta if column_delta is not None else np.nan,
            "same_new_alignment_column": same_column,
            "within_1_new_alignment_column": absolute_delta is not None and absolute_delta <= 1,
            "within_5_new_alignment_columns": absolute_delta is not None and absolute_delta <= 5,
            "new_column_high_confidence": bool(high_confidence[goat_column]) if same_column else False,
            "both_new_columns_high_confidence": (
                bool(high_confidence[goat_column]) and bool(high_confidence[sheep_column])
                if column_delta is not None else False),
        })
    qc = {
        "pair_id": pair.pair_id, "stage": pair.stage, "source_pair_row": pair.source_row,
        "orthogroup": pair.orthogroup, "goat_gene": pair.goat_gene, "sheep_gene": pair.sheep_gene,
        "alignment_id": pair.alignment_id,
        "goat_chromosome": pair.goat.chromosome, "goat_gene_start": pair.goat.gene_start,
        "goat_gene_end": pair.goat.gene_end, "goat_strand": pair.goat.strand,
        "goat_interval_start": pair.goat.interval_start, "goat_interval_end": pair.goat.interval_end,
        "goat_sequence_length": pair.goat.sequence_length,
        "sheep_chromosome": pair.sheep.chromosome, "sheep_gene_start": pair.sheep.gene_start,
        "sheep_gene_end": pair.sheep.gene_end, "sheep_strand": pair.sheep.strand,
        "sheep_interval_start": pair.sheep.interval_start, "sheep_interval_end": pair.sheep.interval_end,
        "sheep_sequence_length": pair.sheep.sequence_length,
        "alignment_length": length, "raw_callable_aligned_bases_50kb": raw_callable,
        "raw_reference_identity_percent_50kb": 100 * raw_matches / raw_callable if raw_callable else math.nan,
        "high_confidence_callable_aligned_bases_50kb": int(high_confidence.sum()),
        "high_confidence_fraction_of_raw_callable_percent": 100 * high_confidence.sum() / raw_callable if raw_callable else math.nan,
    }
    return qc, pair_rows, selected_rows, validation_rows


def aggregate_nested(pair_frame):
    rows = []
    for (stage, interval, flank), group in pair_frame.groupby(["stage", "interval", "flank_bp"], sort=False):
        rows.append({
            "stage": stage, "interval": interval, "flank_bp": flank,
            "fixed_pair_rows": len(group),
            "pairs_with_high_confidence_callable_bases": int((group.high_confidence_callable_aligned_bases > 0).sum()),
            "total_raw_callable_aligned_bases": int(group.raw_callable_aligned_bases.sum()),
            "total_high_confidence_callable_aligned_bases": int(group.high_confidence_callable_aligned_bases.sum()),
            "pairs_with_at_least_one_high_confidence_both_selected_column":
                int((group.high_confidence_both_species_top5_aligned_snp_columns > 0).sum()),
            "high_confidence_both_species_top5_aligned_snp_columns":
                int(group.high_confidence_both_species_top5_aligned_snp_columns.sum()),
            "high_confidence_exact_oriented_allele_matches":
                int(group.high_confidence_exact_oriented_allele_matches.sum()),
            "high_confidence_shared_oriented_alt_matches":
                int(group.high_confidence_shared_oriented_alt_matches.sum()),
            "both_selected_columns_per_million_high_confidence_bases":
                1e6 * group.high_confidence_both_species_top5_aligned_snp_columns.sum()
                / group.high_confidence_callable_aligned_bases.sum()
                if group.high_confidence_callable_aligned_bases.sum() else math.nan,
        })
    return pd.DataFrame(rows)


def plot_summary(summary, output):
    labels = [name for name, _ in INTERVALS]
    display = ["Body", "+/-3 kb", "+/-10 kb", "+/-50 kb"]
    colors = {"domestication": "#3B6FB6", "improvement": "#C74B50"}
    fig, axes = plt.subplots(1, 2, figsize=(9.5, 4.1))
    for stage in STAGES:
        stage_summary = summary[summary.stage == stage]
        if stage_summary.empty:
            continue
        group = stage_summary.set_index("interval").loc[labels]
        axes[0].plot(display, group.high_confidence_both_species_top5_aligned_snp_columns,
                     marker="o", lw=2, color=colors[stage], label=stage.title())
        axes[1].plot(display, group.both_selected_columns_per_million_high_confidence_bases,
                     marker="o", lw=2, color=colors[stage], label=stage.title())
    axes[0].set_ylabel("Aligned columns with top-5% SNPs\nin both species")
    axes[1].set_ylabel("Both-selected columns per million\nhigh-confidence aligned bases")
    for index, axis in enumerate(axes):
        axis.set_title(chr(ord("a") + index), loc="left", fontweight="bold")
        axis.tick_params(axis="x", rotation=25)
        axis.spines[["top", "right"]].set_visible(False)
        axis.grid(axis="y", alpha=0.25)
    if axes[0].lines:
        axes[0].legend(frameon=False)
    fig.tight_layout()
    fig.savefig(output / "mafft_nested_window_convergent_snp_summary.pdf", bbox_inches="tight")
    fig.savefig(output / "mafft_nested_window_convergent_snp_summary.png", dpi=350, bbox_inches="tight")
    plt.close(fig)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--project", type=Path, default=project_root())
    parser.add_argument("--output", type=Path)
    parser.add_argument("--workers", type=int, default=4)
    parser.add_argument("--timeout-seconds", type=int, default=1800,
                        help="Per-alignment limit in seconds; use 0 for no time limit")
    parser.add_argument("--retry-failed", action="store_true",
                        help="Retry alignment IDs whose checkpoint metadata is already FAIL")
    parser.add_argument("--gene-pair", help="Run only GOAT_GENE__SHEEP_GENE for validation")
    args = parser.parse_args()
    project = args.project.resolve()
    output = (args.output or project / "regulatory_alignment").resolve()
    output.mkdir(parents=True, exist_ok=True)
    tables_dir = project / "extracted_tables"
    fastas = {"sheep": project / "Oar_rambouillet_v1.0_genomic.fna",
              "goat": project / "GCF_001704415.1_ARS1_genomic.fna"}
    chromosome_lengths = {species: load_fai(Path(str(path) + ".fai")) for species, path in fastas.items()}
    regions = {"sheep": load_gene_regions(project / "new.sheep.protein.coding.gene.region"),
               "goat": load_gene_regions(project / "new.goat.protein.coding.gene.region")}
    strands = {"sheep": load_gff_strands(project / "Oar_rambouillet_v1.0_genomic.gff"),
               "goat": load_gff_strands(project / "GCF_001704415.1_ARS1_genomic.gff")}
    pairs = load_pairs(tables_dir, regions, strands, chromosome_lengths)
    if args.gene_pair:
        pairs = [pair for pair in pairs if f"{pair.goat_gene}__{pair.sheep_gene}" == args.gene_pair]
        if not pairs:
            raise RuntimeError(f"Gene pair not found: {args.gene_pair}")
    manifest_rows = []
    for pair in pairs:
        row = {"pair_id": pair.pair_id, "stage": pair.stage, "source_pair_row": pair.source_row,
               "orthogroup": pair.orthogroup, "goat_gene": pair.goat_gene, "sheep_gene": pair.sheep_gene,
               "alignment_id": pair.alignment_id}
        for prefix, locus in (("goat", pair.goat), ("sheep", pair.sheep)):
            row.update({f"{prefix}_chromosome": locus.chromosome, f"{prefix}_gene_start": locus.gene_start,
                        f"{prefix}_gene_end": locus.gene_end, f"{prefix}_strand": locus.strand,
                        f"{prefix}_interval_start": locus.interval_start, f"{prefix}_interval_end": locus.interval_end,
                        f"{prefix}_sequence_length": locus.sequence_length})
        manifest_rows.append(row)
    manifest = pd.DataFrame(manifest_rows)
    manifest.to_csv(output / "pair_manifest.tsv", sep="\t", index=False)
    shared_gene_sets = {(species, stage): set() for species in ("goat", "sheep") for stage in STAGES}
    for pair in pairs:
        shared_gene_sets[("goat", pair.stage)].add(pair.goat_gene)
        shared_gene_sets[("sheep", pair.stage)].add(pair.sheep_gene)
    print("Loading selected SNP-gene mappings", flush=True)
    selected = load_selected_snps(project / "regulatory_snps/selected_snp_distance_bins.tsv",
                                  shared_gene_sets)
    original_rows = load_original_alignment_rows(tables_dir)
    mafft = tool("mafft")
    samtools = tool("samtools")
    unique = {}
    for pair in pairs:
        unique.setdefault(pair.alignment_id, pair)
    print(f"Aligning/resuming {len(unique):,} unique coordinate pairs with {args.workers} workers", flush=True)
    metadata = {}
    ordered_unique = sorted(
        unique.items(),
        key=lambda item: max(item[1].goat.sequence_length, item[1].sheep.sequence_length),
    )
    with ThreadPoolExecutor(max_workers=args.workers, thread_name_prefix="mafft_pair") as executor:
        futures = {executor.submit(run_alignment, alignment_id, pair, output, mafft, samtools,
                                   fastas, args.timeout_seconds, args.retry_failed): alignment_id
                   for alignment_id, pair in ordered_unique}
        for completed_count, future in enumerate(as_completed(futures), start=1):
            result = future.result()
            metadata[result["alignment_id"]] = result
            if completed_count % 10 == 0 or result.get("status") != "PASS":
                print(f"Alignment checkpoints {completed_count:,}/{len(unique):,}; latest {result['alignment_id']} {result.get('status')}", flush=True)
    metadata_frame = pd.DataFrame(metadata.values()).sort_values("alignment_id")
    # When every alignment passes, no metadata record has an ``error`` key and
    # pandas therefore omits that column.  Keep a stable schema so the empty
    # failed-alignment table can still be constructed and the successful run
    # can proceed to QC/report generation.
    if "error" not in metadata_frame.columns:
        metadata_frame["error"] = pd.NA
    metadata_frame.to_csv(output / "unique_alignment_metadata.tsv", sep="\t", index=False)
    failed_ids = set(metadata_frame.loc[metadata_frame.status != "PASS", "alignment_id"])
    failed_alignment_pairs = manifest[manifest.alignment_id.isin(failed_ids)].merge(
        metadata_frame[["alignment_id", "status", "runtime_seconds", "error"]],
        on="alignment_id", how="left",
    )
    failed_alignment_pairs.to_csv(output / "failed_alignment_pairs.tsv", sep="\t", index=False)
    qc_rows, pair_rows, selected_rows, validation_rows = [], [], [], []
    analyzable = [pair for pair in pairs if pair.alignment_id not in failed_ids]
    print(f"Analyzing {len(analyzable):,} successful pair rows", flush=True)
    for index, pair in enumerate(analyzable, start=1):
        qc, nested, aligned_selected, validation = analyze_pair(
            pair, output / "alignments" / f"{pair.alignment_id}.fa.gz", selected, original_rows)
        qc.update({"mafft_runtime_seconds": metadata[pair.alignment_id]["runtime_seconds"],
                   "mafft_status": metadata[pair.alignment_id]["status"]})
        qc_rows.append(qc)
        pair_rows.extend(nested)
        selected_rows.extend(aligned_selected)
        validation_rows.extend(validation)
        if index % 25 == 0:
            print(f"Analyzed pair rows {index:,}/{len(analyzable):,}", flush=True)
    qc_frame = pd.DataFrame(qc_rows)
    pair_frame = pd.DataFrame(pair_rows)
    selected_frame = pd.DataFrame(selected_rows)
    validation_frame = pd.DataFrame(validation_rows)
    qc_frame.to_csv(output / "alignment_qc.tsv", sep="\t", index=False)
    pair_frame.to_csv(output / "pair_nested_window_summary.tsv", sep="\t", index=False)
    selected_frame.to_csv(output / "aligned_top5_snp_pairs.tsv", sep="\t", index=False)
    validation_frame.to_csv(output / "original_3kb_alignment_validation.tsv", sep="\t", index=False)
    nested_summary = aggregate_nested(pair_frame)
    nested_summary.to_csv(output / "nested_window_alignment_summary.tsv", sep="\t", index=False)
    plot_summary(nested_summary, output)
    status = "COMPLETE" if not failed_ids else "COMPLETE_WITH_ALIGNMENT_FAILURES"
    (output / "RUN_STATUS.txt").write_text(
        f"{status}\nunique_alignments\t{len(unique)}\npassed\t{len(unique)-len(failed_ids)}\nfailed\t{len(failed_ids)}\n",
        encoding="utf-8")
    print(f"{status}: outputs written to {output}", flush=True)


if __name__ == "__main__":
    main()
