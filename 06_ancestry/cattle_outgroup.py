import argparse
import csv
import hashlib
import itertools
import json
import math
import os
import re
import shutil
import subprocess
import sys
import time
from collections import Counter
from pathlib import Path
BASES = 'ACGT'
COMP = str.maketrans('ACGTacgt', 'TGCAtgca')
DECODE = tuple(bytes((x >> (2*j)) & 3 for j in range(4)) for x in range(256))


def need(test, message):
    if not test:
        raise ValueError(message)


def sha(path):
    h = hashlib.sha256()
    with Path(path).open('rb') as f:
        for block in iter(lambda: f.read(1048576), b''):
            h.update(block)
    return h.hexdigest()


def save(path, data):
    Path(path).write_text(json.dumps(data, indent=2) + '\n')


def build_input(species, chrom, raw_contig, maf_path, inp, qc):
    prefix = args.panel
    with Path(str(prefix) + '.fam').open() as f:
        samples = [line.split()[1] for line in f if line.strip()]
    source_samples = args.samples.read_text().splitlines()
    need(len(samples) == len(set(samples)) and set(samples) == set(source_samples), 'FAM and verified VCF sample identities differ')
    n, c, sample_sizes = len(samples), Counter(), Counter()
    variants, ambiguous = {}, set()
    with Path(str(prefix) + '.bim').open() as f:
        for index, line in enumerate(f):
            fields = line.split()
            if fields[0] != chrom:
                continue
            c['native_bim_rows'] += 1
            a1, a2, pos = fields[4], fields[5], int(fields[3])
            if len(a1) != 1 or len(a2) != 1 or a1 not in BASES or a2 not in BASES or a1 == a2:
                c['native_non_biallelic_acgt_rows_excluded'] += 1
                continue
            if pos in variants:
                ambiguous.add(pos)
            variants[pos] = {'index': index, 'a1': a1, 'a2': a2, 'rows': [],
                             'legacy': None, 'refmask': 0, 'cowmask': 0}
    for pos in ambiguous:
        del variants[pos]
    c['ambiguous_native_positions_excluded'] = len(ambiguous)
    c['native_unambiguous_variant_positions'] = len(variants)
    legacy_ref, legacy_unique, invalid_ref = {}, set(), set()
    base = args.legacy
    with (base / ('chr' + chrom + '.estsfs-input.txt')).open() as fi, (base / ('chr' + chrom + '.tsv')).open() as ft:
        for row, pair in enumerate(itertools.zip_longest(fi, ft), 1):
            line, record = pair
            need(line is not None and record is not None, 'Legacy input and TSV row counts differ')
            c['legacy_rows'] += 1
            tokens, fields = line.split(), record.split()
            need(len(fields) == 11, 'Unrecognized legacy TSV layout')
            need(fields[0] == chrom and int(fields[2]) == int(fields[1])+1, 'Legacy chromosome/coordinate layout differs')
            ref, alt, pos = fields[3], fields[4], int(fields[2])
            ac, an = int(fields[5]), int(fields[6])
            need(len(tokens) > 0, 'Empty legacy focal count group')
            focal = tuple(map(int, tokens[0].split(',')))
            need(len(focal) == 4 and min(focal) >= 0, 'Invalid legacy focal vector')
            need(sum(focal) <= 2*n, 'Legacy focal copy count exceeds verified native cohort')
            sample_sizes[sum(focal)] += 1
            if len(tokens) != 4:
                c['invalid_legacy_group_count_rows'] += 1
            else:
                try:
                    vectors = [tuple(map(int, t.split(','))) for t in tokens]
                    if any(len(v) != 4 or min(v) < 0 for v in vectors):
                        c['invalid_legacy_outgroup_vectors'] += 1
                except ValueError:
                    c['invalid_legacy_outgroup_vectors'] += 1
            if len(ref) != 1 or len(alt) != 1 or ref not in BASES or alt not in BASES or ref == alt:
                c['legacy_non_biallelic_alleles_excluded'] += 1
                continue
            need(0 <= ac <= an, 'Invalid legacy AC/AN')
            expected = [0, 0, 0, 0]
            expected[BASES.index(ref)] = an-ac
            expected[BASES.index(alt)] = ac
            need(tuple(expected) == focal, 'Legacy focal vector disagrees with TSV AC/AN')
            legacy_unique.add((pos, ref, alt))
            if pos in legacy_ref and legacy_ref[pos] != ref:
                invalid_ref.add(pos)
            legacy_ref[pos] = ref
            v = variants.get(pos)
            if v is None or {v['a1'], v['a2']} != {ref, alt}:
                c['legacy_rows_not_in_native_biallelic_universe'] += 1
                continue
            observation = (ref, alt, focal)
            if v['legacy'] is not None:
                need(v['legacy'] == observation, 'Duplicate legacy variant has conflicting focal data')
            v['legacy'] = observation
            v['rows'].append(row)
    c['legacy_unique_variant_keys'] = len(legacy_unique)
    del legacy_unique
    strands, tested_positions, wrong_ref_positions = Counter(), set(), set()
    target_name = 'Goat' if species == 'goat' else 'Oar_rambouillet_v1_0_addY'

    def process(block):
        if not block:
            return
        target = next((x for x in block if x[1].split('.', 1)[0] == target_name), None)
        if target is None:
            c['maf_blocks_without_target'] += 1
            return
        target_chr = target[1].split('.', 1)[1]
        if target_chr not in (raw_contig, 'chr' + raw_contig):
            c['maf_other_contig_blocks'] += 1
            return
        strand, sequence = target[4], target[6]
        need(strand in ('+', '-'), 'Invalid MAF target strand')
        strands[strand] += 1
        cattle = next((x for x in block if x[1].split('.', 1)[0] == 'Cattle'), None)
        need(cattle is None or len(cattle[6]) == len(sequence), 'MAF alignment sequence-length mismatch')
        start, length, offset = int(target[2]), int(target[5]), 0
        for column, nucleotide in enumerate(sequence):
            if nucleotide == '-':
                continue
            pos = start+offset+1 if strand == '+' else length-start-offset
            offset += 1
            v, old_ref = variants.get(pos), legacy_ref.get(pos)
            if v is None and old_ref is None:
                continue
            raw = nucleotide.upper()
            if raw not in BASES:
                continue
            oriented = raw if strand == '+' else raw.translate(COMP)
            if old_ref is not None:
                tested_positions.add(pos)
                c['legacy_ref_observations_tested_' + strand] += 1
                if raw != old_ref:
                    c['uncomplemented_legacy_ref_mismatches_' + strand] += 1
                if oriented != old_ref:
                    c['oriented_legacy_ref_mismatches_' + strand] += 1
                    wrong_ref_positions.add(pos)
            if v is None:
                continue
            v['refmask'] |= 1 << BASES.index(oriented)
            if cattle is not None:
                cow = cattle[6][column].upper()
                if cow in BASES:
                    if strand == '-':
                        cow = cow.translate(COMP)
                    v['cowmask'] |= 1 << BASES.index(cow)
    block = []
    with maf_path.open() as handle:
        for line in handle:
            if line.startswith(('a ', 'a\t')):
                process(block)
                block = []
            elif line.startswith(('s ', 's\t')):
                f = line.split()
                need(len(f) == 7, 'Invalid MAF s-line')
                block.append(f)
            elif not line.strip():
                process(block)
                block = []
        process(block)
    need(sum(strands.values()) > 0, 'No expected reference contig found in original MAF')
    c['unique_legacy_positions_tested_in_original_maf'] = len(tested_positions)
    c['unique_legacy_ref_mismatch_positions'] = len(wrong_ref_positions)
    c['conflicting_legacy_reference_labels'] = len(invalid_ref)
    selected = []
    nbytes = (n+3)//4
    with Path(str(prefix) + '.bed').open('rb') as bed:
        need(bed.read(3) == b'\x6c\x1b\x01', 'BED is not SNP-major')
        for pos, v in variants.items():
            refmask, cowmask = v['refmask'], v['cowmask']
            if pos in invalid_ref or pos in wrong_ref_positions:
                c['variants_excluded_reference_disagreement'] += 1
                continue
            if not refmask:
                c['variants_excluded_no_maf_reference'] += 1
                continue
            if refmask & (refmask-1) or cowmask & (cowmask-1):
                c['variants_excluded_conflicting_observed_bases'] += 1
                continue
            if not cowmask:
                c['variants_excluded_no_cattle'] += 1
                continue
            ref = BASES[(1, 2, 4, 8).index(refmask)]
            if ref not in (v['a1'], v['a2']):
                c['variants_excluded_maf_ref_outside_genotype_alleles'] += 1
                continue
            legacy = v['legacy']
            if legacy is not None and sum(legacy[2]) != 2*n:
                c['variants_excluded_incomplete_legacy_focal_copies'] += 1
                continue
            bed.seek(3 + v['index']*nbytes)
            packed = bed.read(nbytes)
            need(len(packed) == nbytes, 'Truncated native BED')
            genotype = b''.join(DECODE[x] for x in packed)[:n]
            if genotype.count(1):
                c['variants_excluded_incomplete_native_genotypes'] += 1
                continue
            het = genotype.count(2)
            ac = {v['a1']: 2*genotype.count(0)+het, v['a2']: 2*genotype.count(3)+het}
            if min(ac.values()) <= 0:
                c['variants_excluded_not_segregating'] += 1
                continue
            vector = tuple(ac.get(base, 0) for base in BASES)
            if legacy is not None:
                need(ref == legacy[0], 'Retained reference label mismatch')
                need(vector == legacy[2], 'Retained legacy focal counts do not match actual native genotypes')
                alt = legacy[1]
            else:
                alt = v['a2'] if ref == v['a1'] else v['a1']
                c['additional_full_cohort_sites_retained'] += 1
            cow = BASES[(1, 2, 4, 8).index(cowmask)]
            selected.append((min(v['rows']) if v['rows'] else 10**20+v['index'], pos, ref, alt, vector, cow, v['rows'], v['index']))
    selected.sort(key=lambda x: x[0])
    need(selected, 'No complete-cohort cattle-callable sites remain')
    with (inp / 'data.estsfs-input.txt').open('w') as fi, (inp / 'site_mapping.tsv').open('w') as fm:
        writer = csv.writer(fm, delimiter='\t', lineterminator='\n')
        writer.writerow(['new_row', 'chromosome', 'position_1based', 'REF', 'ALT', 'n_A', 'n_C', 'n_G', 'n_T', 'cattle_base', 'original_input_rows', 'BIM_row_1based', 'origin'])
        for row, item in enumerate(selected, 1):
            first, pos, ref, alt, vector, cow, original_rows, index = item
            cattle_vector = tuple(int(b == cow) for b in BASES)
            fi.write(','.join(map(str, vector)) + ' ' + ','.join(map(str, cattle_vector)) + '\n')
            writer.writerow([row, chrom, pos, ref, alt, *vector, cow,
                             ','.join(map(str, original_rows)) if original_rows else 'NA', index+1,
                             'legacy_complete' if original_rows else 'additional_native_complete'])
    c['retained_unique_sites'] = len(selected)
    report = {'species': species, 'chromosome': chrom, 'raw_contig': raw_contig,
        'sample_count': n, 'focal_copies': 2*n, 'counts': dict(c),
        'legacy_focal_copy_count_distribution': dict(sample_sizes), 'maf_target_strands': dict(strands),
        'source_maf': str(maf_path), 'source_genotype_prefix': str(prefix),
        'regenerated_from_original_MAF_and_native_genotypes': True,
        'legacy_vectors_preserved_where_retained': True, 'native_genotype_counts_verified': True,
        'policy': 'Complete-cohort, single callable cattle base, unique biallelic sites; legacy first-occurrence order retained; additional sites appended in native genotype order.',
        'independent_reference_fasta_checked': False,
        'sex_chromosome_note': 'Sheep 27 is X; counts use original called diploid genotype representation, not a sex-adjusted biological dosage.' if species == 'sheep' and chrom == '27' else 'As-called genotypes; no sex labels inferred.'}
    save(inp / 'input_manifest.json', report)
    save(qc / 'input_and_orientation_qc.json', report)
    return report


def infer_and_validate(species, chrom, run_id, inp, anc, report):
    expected, n = report['counts']['retained_unique_sites'], report['focal_copies']
    dataset = inp / 'data.estsfs-input.txt'
    input_hash = sha(dataset)
    (anc / 'config.txt').write_text('n_outgroup 1\nmodel 2\nnrandom 10\n')
    seed = int(hashlib.sha256((run_id+'|'+species+'|'+chrom).encode()).hexdigest()[:8], 16) % 2147483646 + 1
    (anc / 'seed.initial.txt').write_text(str(seed)+'\n')
    shutil.copyfile(anc / 'seed.initial.txt', anc / 'run1.seed.txt')
    command = [args.est_sfs, str(anc / 'config.txt'), str(dataset), str(anc / 'run1.seed.txt'),
               str(anc / 'run1.sfs.txt'), str(anc / 'run1.pvalues.txt')]
    if shutil.which('stdbuf'):
        command = ['stdbuf', '-oL', '-eL'] + command
    with (anc / 'run1.stdout.log').open('w') as out, (anc / 'run1.stderr.log').open('w') as err:
        subprocess.run(command, stdout=out, stderr=err, check=True)
    errors, headers, count, high95, high99 = [], [], 0, 0, 0
    with (inp / 'site_mapping.tsv').open() as fm, (anc / 'run1.pvalues.txt').open() as fp:
        mapping = csv.DictReader(fm, delimiter='\t')
        for line in fp:
            tokens = line.split()
            if not tokens:
                continue
            if tokens[0] == '0':
                if len(tokens) >= 3 and tokens[1] == 'sites':
                    headers.append(int(tokens[2]))
                continue
            count += 1
            row = next(mapping)
            p, tree = float(tokens[2]), float(tokens[3])
            need(len(tokens) == 4 and int(tokens[0]) == count and int(row['new_row']) == count, 'Output/mapping order or field count failed')
            need(math.isfinite(p) and 0 <= p <= 1 and math.isfinite(tree) and abs(tree-1) <= 1e-6, 'Invalid cattle-only posterior')
            high95 += int(max(p, 1-p) >= 0.95)
            high99 += int(max(p, 1-p) >= 0.99)
        need(next(mapping, None) is None, 'Trailing unmatched mapping rows')
    need(count == expected and headers == [expected], 'Output/input/header site counts differ')
    sfs = [float(x) for x in (anc / 'run1.sfs.txt').read_text().split(',') if x.strip()]
    need(len(sfs) == n+1 and all(math.isfinite(x) and x >= 0 for x in sfs), 'Invalid spectrum')
    result = {'species': species, 'chromosome': chrom, 'validated': True, 'output_sites': count,
              'high_confidence_0.95': high95, 'high_confidence_0.99': high99,
              'input_sha256': input_hash, 'posterior_sha256': sha(anc / 'run1.pvalues.txt'),
              'sfs_sha256': sha(anc / 'run1.sfs.txt'), 'n_outgroup': 1, 'model': 2, 'nrandom': 10,
              'initial_seed': (anc / 'seed.initial.txt').read_text().strip()}
    save(anc / 'validation.json', result)
    return result

if __name__ == "__main__":
    parser = argparse.ArgumentParser(description="Fit and validate a single-outgroup est-sfs model per chromosome.")
    parser.add_argument("species", choices=("goat", "sheep"))
    parser.add_argument("chromosome")
    parser.add_argument("contig", help="Reference contig as used in the MAF, without chr")
    parser.add_argument("panel", type=Path, help="PLINK binary prefix")
    parser.add_argument("samples", type=Path, help="One VCF sample ID per line")
    parser.add_argument("maf", type=Path)
    parser.add_argument("legacy", type=Path, help="Directory with paired chromosome input and TSV files")
    parser.add_argument("out", type=Path)
    parser.add_argument("--est-sfs", default="est-sfs")
    parser.add_argument("--seed-tag", default="default")
    args = parser.parse_args()
    args.out.mkdir()
    report = build_input(args.species, args.chromosome, args.contig, args.maf, args.out, args.out)
    infer_and_validate(args.species, args.chromosome, args.seed_tag, args.out, args.out, report)
