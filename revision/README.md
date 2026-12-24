# Revision workflows

These scripts reuse the table layout and population definitions of the comparative study. Supply all workbooks, sample identifiers, genotypes, thresholds, candidate sets and reference files locally. The commands below are separate analysis paths. Run them from the repository root on Linux with the [Python dependencies](../requirements.txt) installed and Python assertions enabled.

```bash
export SHEEP_GOAT_PROJECT=/absolute/path/to/external/project
P="$SHEEP_GOAT_PROJECT"
mkdir -p "$P"
```

Use a fresh project directory for each input set. Some long-running jobs reuse completed files. Resume only your own trusted checkpoints, including Python pickle files. Outputs, reports and intermediate files stay in the project directory. Use executables on PATH or set the corresponding overrides in the scripts, including `BCFTOOLS`, `SAMTOOLS`, `MAFFT`, `PLINK2`, `POPLDDECAY` and `PYTHON`.

## Inputs by workflow

| Workflow | Files under the project directory |
| --- | --- |
| Genotypes | Indexed, bgzip-compressed VCFs with numeric autosomal contigs. Use `sheep.panel.vcf.gz` and `goat.panel.vcf.gz` for the base panels. The extended panels are `sheep.expanded.vcf.gz` and `goat.expanded.vcf.gz`. Keep variant IDs unique for PLINK extraction. |
| Breed LD | Tab-separated `Ovis_sample.info` and `Capra_sample.info` with a title line and headers on line two. The required fields are listed in [the manifest script](prepare_breed_ld_manifest.py). |
| Population and candidate analyses | `SP.xlsx` in the original supplementary sheet layout. Retain title rows, column order and duplicate labels. Introgression also uses the first sheet of `wild_metadata.xlsx`. |
| Orthology and flanks | `new.sheep.protein.coding.gene.region` and `new.goat.protein.coding.gene.region` with chromosome, start, end and gene symbol. Use the same reference coordinates as the VCFs. |
| Regulatory alignments | Prefixes `Oar_rambouillet_v1.0_genomic` and `GCF_001704415.1_ARS1_genomic`, each with `.gff`, `.fna` and `.fna.fai`. Index the FASTAs with SAMtools faidx or [build_fai.py](build_fai.py). |
| Polarization | `chrall.sheep.ref.alt.aa.snp` and `chrall.goat.ref.alt.aa.snp` with four tab-separated fields in order, chromosome_position, REF, ALT and ancestral allele. |

## Breed-level LD

Use BCFtools, PLINK 2, PopLDdecay and zstdcat. This workflow starts from unpruned biallelic SNPs. It applies within-breed QC and uses three seeded replicates, each capped at 500,000 markers. The summary weights LD by pair counts. [The original LD wrapper](../05_ld/legacy_by_population.sh) remains available separately.

```bash
python revision/prepare_breed_ld_manifest.py
for sp in sheep goat; do
  bash revision/prepare_whole_breed_ld_pgen.sh "$sp"
done
JOBS=2 THREADS=4 bash revision/launch_breed_ld_unpruned.sh
python revision/summarize_breed_ld_unpruned.py
```

## Population groups, orthology and paired sites

Extract the sheets needed for your modules. Use BCFtools with the fill-tags plugin. Check the sample audit before continuing. The regulatory code uses the sheep panel and expanded goat panel.

```bash
T="$P/extracted_tables"
A="$P/population"
python revision/extract_xlsx_sheets.py "$P/SP.xlsx" "$T" "Table S"{5..18} "Table S21"
bcftools query -l "$P/sheep.panel.vcf.gz" > "$P/sheep.ids"
bcftools query -l "$P/goat.expanded.vcf.gz" > "$P/goat.ids"
python revision/prepare_sample_groups.py --workbook "$P/SP.xlsx" \
  --sheep-vcf-samples "$P/sheep.ids" --goat-vcf-samples "$P/goat.ids" \
  --output-directory "$A/sample_groups"
python revision/ortholog_overlap_enrichment.py --tables "$T" \
  --sheep-genes "$P/new.sheep.protein.coding.gene.region" \
  --goat-genes "$P/new.goat.protein.coding.gene.region" --output "$A/ortholog_enrichment"
python revision/prepare_candidate_pairs.py --tables-directory "$T" --output-directory "$A/candidates"
```

For allele audits, supply one frequency TSV per group listed in [merge_candidate_frequencies.py](merge_candidate_frequencies.py) under `population/frequencies/`. Name each file after the group with a `.tsv` suffix. Provide headers `CHROM`, `POS`, `REF`, `ALT`, `AN`, `AC`, `AF`, `NS` and one record per chromosome and one-based position. The group frequency tables are external inputs. The site preparation step produces stage-specific and combined BED files.

```bash
python revision/merge_candidate_frequencies.py --candidate-pairs "$A/candidates/candidate_pairs.tsv" \
  --frequencies-directory "$A/frequencies" --output "$A/candidate_pairs_with_alleles_and_frequencies.tsv"
```

- [Candidate concordance](candidate_snp_concordance.py) uses the merged table and Tables S14–S15. [Evidence classification](classify_candidate_evidence.py) also requires wild frequencies for the improvement sites.
- [Breeding objectives and pleiotropy](pleiotropy_breeding_objectives.py) uses the workbook and Tables S18 and S21.
- For local PCA, run `python revision/prepare_local_pca_samples.py "$A/sample_groups/sample_group_audit.tsv" "$A/local_pca"`. Run `bash revision/run_local_pca_region.sh SPECIES GENE CHROM START END` once per species and locus. Use a common label for paired loci. Run `python revision/summarize_local_pca.py --results "$A/local_pca/results" --metadata "$A/local_pca/local_pca_sample_metadata.tsv" --output "$A/local_pca/summary"` after both species finish.

## Polarized D, fd and divergence

Prepare the population groups above. Confirm that the supplementary metadata maps to the expanded panels. The core scans use 5 Mb jackknife blocks and 50 kb windows stepped by 25 kb. Interpret dXY as a relative measure over retained variant sites. The overlap and downstream audit steps depend on the ortholog, site and frequency tables above.

```bash
python revision/extract_and_audit_related_wild_samples.py
python revision/prepare_goat_introgression_groups.py
python revision/prepare_sheep_introgression_groups.py
python revision/goat_polarized_d_fd.py
bash revision/run_goat_nubian_dxy_parallel.sh
bash revision/run_sheep_core_parallel.sh
python revision/goat_candidate_introgression_overlap.py
python revision/goat_fd_robustness_continuity.py
python revision/goat_integrate_fd_dxy_fst.py
python revision/goat_candidate_snp_allele_audit.py
bash revision/run_sheep_post.sh
```

The optional goat sensitivity analysis reconstructs the control, uses a caller-defined Siberian ibex subset, then excludes that population. Supply one retained VCF ID per independent animal in `retained_ids.txt`. Run after the goat baseline and robustness jobs. Use a C++17 compiler, HTSlib, zlib and pkg-config.

```bash
run="$P/population/goat_sensitivity"
mkdir -p "$run/checkpoints"
c++ -std=c++17 -O3 revision/goat_siberian_scan.cpp $(pkg-config --cflags --libs htslib) -lz -o "$P/scan"
"$P/scan" "$P" "$run/checkpoints" "$P/retained_ids.txt" 1 29 4
python revision/goat_siberian_summarize.py --output "$run"
```

## Nested regulatory windows and alignments

Keep the candidate definitions fixed. Supply a tab-separated `thresholds.tsv` with headers `species`, `stage`, `threshold`. Use one finite, full-precision genome-wide cutoff for each combination of `goat` or `sheep` with `domestication` (π ratio) or `improvement` (FST). The scripts read the sample audit and extracted tables prepared above. BCFtools, SAMtools and MAFFT must be available.

```bash
python revision/regulatory_snps.py --thresholds "$P/thresholds.tsv"
python revision/align_regulatory.py --workers 4 --timeout-seconds 0
```

The first step assigns SNPs to the gene body and nested ±3, ±10 and ±50 kb intervals. The second uses the selected sites and strand-aware alignments. A zero timeout disables the time limit. Use `--retry-failed` to revisit failed alignments. The separate [interval sensitivity script](regulatory_window_sensitivity.py) operates on tables and gene regions.
