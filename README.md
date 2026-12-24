# Sheep and goat comparative genomics

Reusable methods for population structure, ancestral-state inference, genetic burden, homozygosity, selection scans, orthology and enrichment. This repository contains code and documentation only. All sample lists, annotations, reference files and candidate sets are supplied by the person running the analyses.

The scripts are adapted from archived analyses. Repeated jobs have been consolidated into parameterized commands. The archive included checks against specific observed values. This version uses input and consistency checks instead. The modules are independent and require intermediate files.

The [revision workflows](revision/README.md) cover breed-level LD, local PCA, ortholog overlap, allele concordance, polarized D and fd, divergence statistics and nested regulatory alignments up to ±50 kb. Start there for the updated analyses.

## Getting started

Use Linux with Bash, Python 3.10 or newer, Perl and R. Install only the external tools needed for your modules. Run from the repository root with input and output directories outside the checkout. Some scripts require a new output directory. Keep Python assertions enabled.

```bash
python3 -m venv ../methods-env
source ../methods-env/bin/activate
python3 -m pip install -r requirements.txt
python3 06_ancestry/cattle_outgroup.py --help
python3 10_permutation/matched_overlap.py --help
python3 11_enrichment/backgrounds.py --help
```

## Module guide

| Module | Main entry points | Input and purpose |
| --- | --- | --- |
| [01 Samples](01_samples) | `subset.sh` | Extract samples from a compressed VCF with VCFtools. Use one sample identifier per line. |
| [02 Quality control](02_qc) | `filter.sh` | Filter biallelic SNPs on call rate and minor allele frequency. Create a PLINK 1.9 panel. |
| [03 Annotation](03_annotation) | `annotate.sh`, `set_variant_ids.pl` | Supply Java, a SnpEff JAR and a prepared database. The Perl filter replaces VCF IDs with chromosome and position. Both commands write to stdout. |
| [04 Structure](04_structure) | `admixture.sh`, `pca.R`, `umap_projection.py` | Run ADMIXTURE with cross-validation. Pass a headerless numeric sample-by-marker matrix to R and its tab-separated PC scores to UMAP. |
| [05 LD](05_ld) | `legacy_by_population.sh` | Historical PopLDdecay job for one population. Replicate marker subsampling is outside this script. |
| [06 Ancestry](06_ancestry) | `cattle_outgroup.py` | Build single-outgroup counts and run est-sfs per chromosome using MAF alignments and a PLINK panel. |
| [07 Burden and ROH](07_load_roh) | `project_scores.sh`, `burden.py`, `aggregate.py`, `roh.sh` | Project conservation scores with swiftover. Compute burden and marker-accessible ROH fractions. The ROH wrapper needs PLINK 1.9 and BCFtools. Source `rank_tests.R` for group comparisons and stratified statistics. |
| [08 Orthology](08_orthology) | `longest_transcript.py`, `orthogroups.sh`, `align_pair.sh`, `alignment_columns.py` | Inspect transcript spans, use prepared protein FASTAs with OrthoFinder, and map offsets in a MAFFT DNA alignment. Transcript span alone cannot establish protein length. |
| [09 Sweeps](09_sweeps) | `windows.sh`, `log2_ratio.pl`, `calc_pi_ratio_95pct.py`, `filter_top5_fst.py`, `annotate_windows.sh` | Compute window and site diversity and windowed FST with VCFtools. The historical ratio script takes the denominator first and uses log base two. Supply zero-based half-open BED intervals to BEDTools. |
| [10 Permutation](10_permutation) | `matched_overlap.py` | Compare cross-species intersections with independent draws matched on gene length, with optional chromosome strata in the sensitivity design. |
| [11 Enrichment](11_enrichment) | `backgrounds.py`, `enrichment.py` | Construct eligible gene backgrounds, parse eggNOG-mapper annotations and perform right-tailed hypergeometric tests. |

## Input contracts

Use tab-separated tables with headers unless specified otherwise. Run the following examples with your own paths and new destination directories.

### Ancestry, burden and ROH

- The ancestry script expects a binary PLINK prefix, a list of VCF sample IDs, one uncompressed MAF and a directory containing paired historical inputs named `chrN.estsfs-input.txt` and `chrN.tsv`. The first vector contains A,C,G,T counts. The headerless companion table has eleven fields, beginning with chromosome, zero-based start, one-based position, REF, ALT, AC and AN. The MAF prefixes are `Goat` or `Oar_rambouillet_v1_0_addY` and `Cattle`.
- The sample table has `species`, `sample_id` and `category`. Use `sheep` or `goat` and categories starting with wild, native or improved. The manifest has `species`, `chromosome`, `input_dir` and `ancestry_dir`. Both directories may point to the same chromosome run. The score file has five whitespace-separated columns with a duplicated chromosome_position key, chromosome, position and score. The CDS file contains chromosome_position keys. Use the same genome-wide score file for all runs of each species.
- Aggregation checks full autosomal coverage for both species. The independent ROH workflow requires a matching VCF header and a reference FASTA with chromosome numbers in the sequence descriptions. It uses marker-accessible intervals as a proxy for callability. The R functions expect a `breed_unit` field and caller-supplied numeric endpoints. Set the R random seed before resampling.

### Matched overlap

```bash
python3 10_permutation/matched_overlap.py ../inputs/background.tsv ../runs/overlap
```

Supply one row per eligible one-to-one orthogroup. Include `orthogroup` and each of the following fields with both `goat_` and `sheep_` prefixes.

- `ncbi_gene_id`, `chromosome`, `start_1based`, `end_1based`, `gene_body_bp`
- `eligible_pi_windows`, `eligible_fst_windows`, `selected_pi_windows`, `selected_fst_windows`

The script verifies coordinate lengths and eligibility, draws without replacement within strata and adjusts the six tests together using Benjamini–Hochberg. The default is 20,000 draws per test. A smaller `--replicates` value is useful for testing.

### Functional enrichment

```bash
python3 11_enrichment/backgrounds.py sheep ../inputs/pairs.tsv ../inputs/genes.tsv \
  ../inputs/windows.tsv ../inputs/queries.emapper.annotations ../inputs/mapping.tsv \
  ../inputs/candidates.txt ../runs/enrichment
```

Run each species and selection stage separately. Use `goat` and `sheep` symbol columns in the pairs table. Supply `symbol, chrom, start, end` for genes and `chrom, start, end, score` for windows with consistent inclusive coordinates. The mapping uses `query, ncbi_gene_id, symbol`. Keep the original eggNOG-mapper 2.1.13 header and trailer. Supply one candidate symbol per line. The optional `--strict` file supplies an independently validated list of single-copy symbols.

The background requires unique identifiers, coordinates, scored-window coverage and an annotation record. The archived enrichment routine adjusts terms with foreground hits separately for each library and background. Equivalent KEGG pathway IDs are collapsed after adjustment.

## Scope

Raw-read processing and transcriptome workflows are outside this collection. No observations, candidate identifiers, study figures, job logs or analysis outputs are included. Method parameters remain in the source. Scripts that generate tables write them locally when run.
