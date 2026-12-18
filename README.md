# Residual heterozygosity in 26 inbred rat strains

This project identifies high-confidence heterozygous SNPs in male rats using PacBio HiFi reads aligned to each strain's own primary assembly. The primary and alternate assemblies are not phased haplotypes. Filtering stays in primary-assembly contig coordinates; GRCr8 coordinates are added only after filtering.

## Deliverables

1. Per-strain VCF and table of high-confidence het SNPs with assembly and GRCr8 positions, assembly REF/ALT, and caller support. Retain calls without a unique GRCr8 mapping in the assembly VCF and mark their mapping status in the table.
2. GRCr8 gene-overlap table for the sites that map uniquely.

## Status

- **Input audit complete.** Indexed primary assemblies and BAMs, DeepVariant VCFs, and existing Flagger outputs are present for all 26 strains. The existing post-filter results are preliminary. See the [workflow audit](docs/workflow_audit.md).
- **BN_Lx_Cub PAR check complete:** The tested chrY windows were unmasked; the alignments did not establish a unique PAR boundary. See the [PAR check](docs/bn_lx_cub_par_check.md). Sex-chromosome QC is unresolved; no mask was applied.
- **BN_Lx_Cub bcftools pilot complete:** Of 5,430 DeepVariant and 13,758 bcftools PASS autosomal het SNPs, 3,996 matched by position and alleles before downstream filtering (73.6% of DeepVariant calls). See the [pilot results](docs/bn_lx_cub_bcftools_pilot.md). Agreement on the same reads is caller concordance, not independent validation.
- **BN_Lx_Cub filtering pilot:** 3,452 concordant candidates remain after Flagger and 2,145 after the corrected segdup mask (`asm20`, non-diagonal coverage ≥1). See the [filtering pilot](docs/bn_lx_cub_segdup_pilot.md).
- **BN_Lx_Cub allele balance:** 1,938 concordant candidates also pass the 0.25–0.75 threshold in both callers. See the [allele balance pilot](docs/bn_lx_cub_allele_balance.md).
- **BN_Lx_Cub RepeatMasker complete:** 292 of 1,938 concordant candidates remain outside annotated repeats. See the [RepeatMasker pilot](docs/bn_lx_cub_repeatmasker.md).
- **BN_Lx_Cub depth filter complete:** 279 concordant autosomal candidates passed the 21–71× depth bounds; 1.334 Gb met the pilot's mask and depth criteria. See the [depth results](docs/bn_lx_cub_depth.md).
- **BN_Lx_Cub GRCr8 liftOver:** 278 of the 279 filtered autosomal candidates map to one distinct autosomal position and strand in the existing chain. The unmapped candidate remains in the assembly-coordinate VCF. See the [liftOver results](docs/bn_lx_cub_liftover.md).
- **BN_Lx_Cub caller report:** [DeepVariant primary, bcftools separately, and concordant](docs/bn_lx_cub_caller_report.md), with per-filter counts and an indexed assembly VCF for each set. After all autosomal pilot filters: 285 DeepVariant candidates (151 overlapping genes), 319 bcftools candidates (169 genes), and 279 concordant candidates (149 genes).
- **BXH6_CubMcwi autosomal test complete:** 222 DeepVariant candidates (114 overlapping genes), 290 bcftools candidates (117 genes), and 221 concordant candidates (113 genes). See the [verified stage counts and call/gene tables](docs/autosomal_rollout.md).
- **26-strain autosomal run complete:** [Verified results and summary figure](docs/autosomal_cohort_results.md). The primary [DeepVariant candidate table](results/autosomal_cohort/deepvariant_candidates.tsv) has 17,037 strain–SNP observations; the [gene list](results/autosomal_cohort/deepvariant_overlapping_genes.tsv) covers 2,110 distinct GRCr8 genes. The report also gives separate bcftools and concordant outputs and links the per-strain VCFs.
- **Centromere sensitivity complete:** The added centromere-window mask would exclude 1 of 9,081 primary candidates in the three tested strains, and none in `FXLE12_StmMcwi`. See the [sensitivity report](docs/centromere_sensitivity.md). The cohort call lists are unchanged.
- **Sex-chromosome QC:** [Restricted male X/Y negative-control pilots](docs/sex_chromosome_qc.md) submitted for `BN_Lx_Cub` and `BXH6_CubMcwi` (`6806182`, `6806183`). The PAR positive control remains unresolved; the autosomal results are unchanged.
- **Pending:** Evaluate the sex-chromosome controls and make chromosome-level distribution figures. Dipcall is optional supporting evidence; graph callers are lower priority. Nanopore concordance is on hold and will not change the 26 HiFi results.

After the call and gene tables are ready, generate per-strain filter counts and callable-base rates, chromosome density plots, and manuscript results. No SLURM jobs or variant calls were run for the input and PAR audits.
