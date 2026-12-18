# Autosomal post-filter candidates across 26 strains

All 72 tasks in the three 24-strain arrays (`6744397`–`6744399`) completed successfully. Together with the two pilot strains, the collection contains 26 strains. For each strain, the collector checked the indexed VCF against the candidate table for each caller set, verified that the concordant VCF is the exact allele-level intersection of the two filtered call sets, and reconciled mapping and gene-overlap counts.

## 1. Candidate calls

| Call set | Post-filter SNPs across strains | Eligible for GRCr8 annotation | Candidate table |
| --- | ---: | ---: | --- |
| **DeepVariant (primary)** | **17,037** | 16,676 | [DeepVariant candidates](../results/autosomal_cohort/deepvariant_candidates.tsv) |
| bcftools (separate) | 18,494 | 17,698 | [bcftools candidates](../results/autosomal_cohort/bcftools_candidates.tsv) |
| Concordant (passed in both) | 16,988 | 16,638 | [Concordant candidates](../results/autosomal_cohort/concordant_candidates.tsv) |

[Assembly VCF and index locations on ISAAC](../results/autosomal_cohort/assembly_vcf_manifest.tsv). Filtered candidates that cannot be placed confidently on GRCr8 stay in the assembly VCF and table with a mapping status. For the DeepVariant set, 330 were unmapped, 16 had multiple destinations, and 15 had a GRCr8 base matching neither oriented assembly allele. The `variant_id` is local to each strain and caller set; use strain, contig, 1-based position, REF and ALT to identify a call across sets.

The callers were filtered separately, with their own allele balances and shared genomic masks and BAM depth. After filtering, 49 SNPs passed in DeepVariant only, 1,506 passed in bcftools only, and 16,988 passed in both (99.7% of the primary calls). Counts sum strain–SNP observations, not unique loci across rats. Both callers used the same reads; agreement is not independent confirmation.

| Stage | DeepVariant total | bcftools total | Concordant |
| --- | ---: | ---: | ---: |
| PASS autosomal het SNPs | 143,675 | 349,108 | 111,924 |
| Flagger | 115,360 | 313,430 | 88,722 |
| Segmental duplications | 62,916 | 222,659 | 59,061 |
| Allele balance | 56,253 | 101,355 | 54,192 |
| RepeatMasker | 17,372 | 20,259 | 17,253 |
| Depth | 17,037 | 18,494 | 16,988 |

[Per-strain filter counts](../results/autosomal_cohort/caller_waterfall.tsv), [call rates and mapping counts](../results/autosomal_cohort/per_strain_call_sets.tsv), and [depth denominators](../results/autosomal_cohort/depth_summary.tsv). The median strain had 181 primary candidates and a rate of 0.135 candidates per depth-callable Mb (range 0.061–6.442). `FXLE12_StmMcwi` contributed 8,574 calls (50.3% of the pooled DeepVariant count), so pooled counts should not be interpreted as a typical strain. RepeatMasker removed 69.1% of the DeepVariant calls entering that step; exclusion of annotated repeats does not establish that those variants were artifacts.

## 2. Overlapping genes

| Call set | Mapped SNPs overlapping a gene | Distinct GRCr8 genes across strains | Per-strain gene list |
| --- | ---: | ---: | --- |
| **DeepVariant (primary)** | **8,106** | **2,110** | [DeepVariant genes](../results/autosomal_cohort/deepvariant_overlapping_genes.tsv) |
| bcftools | 8,617 | 2,249 | [bcftools genes](../results/autosomal_cohort/bcftools_overlapping_genes.tsv) |
| Concordant | 8,093 | 2,103 | [Concordant genes](../results/autosomal_cohort/concordant_overlapping_genes.tsv) |

These are RefSeq gene-span overlaps (including introns and pseudogenes), not tests of functional impact or enrichment. Counts of distinct genes across strains are deduplicated by GFF gene ID; the tables retain strain-level occurrences.

## Figure and scope

[Figure PDF](../figures/autosomal_cohort_summary.pdf) · [PNG](../figures/autosomal_cohort_summary.png). Panel A compares rates using each strain's autosomal target bases that remain after genomic masks and meet the depth bounds. Panel B shows summed counts after each stage. Both count only the reported autosomal targets, not the entire assembly. This is not a chromosome-density plot.

The outputs are post-filter **autosomal candidates**, not independently confirmed sites. The [three-strain sensitivity test](centromere_sensitivity.md) found that a mask of detected satellite arrays overlapping centromere search windows would remove 1 of 9,081 primary candidates in the tested strains and none in `FXLE12_StmMcwi`. The baseline mask was retained, so no cohort counts changed. Sex-chromosome QC remains unresolved and Nanopore is on hold.

## Reproduce

```bash
module load bcftools/1.19-gcc
python3 scripts/collect_autosomal_cohort.py \
  /lustre/isaac24/scratch/fsalehi1/out/rat_autosomal_cohort.yrdHav NEW_OUTPUT_DIR
module load Python/3.14.7-gcc13 Python/3.14-gcc13/numpy Python/3.14-gcc13/matplotlib
python3 scripts/plot_autosomal_cohort_summary.py NEW_OUTPUT_DIR figures/autosomal_cohort_summary
```
