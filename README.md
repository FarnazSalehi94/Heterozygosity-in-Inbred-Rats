# Residual heterozygosity in 26 inbred rat strains

This project identifies high-confidence heterozygous SNPs in male rats using PacBio HiFi reads aligned to each strain's own primary assembly. The primary and alternate assemblies are not phased haplotypes. Filtering stays in primary-assembly contig coordinates; GRCr8 coordinates are added only after filtering.

## Deliverables

1. Per-strain VCF and table of high-confidence het SNPs with assembly and GRCr8 positions, assembly REF/ALT, and caller support. Retain calls without a unique GRCr8 mapping in the assembly VCF and mark their mapping status in the table.
2. GRCr8 gene-overlap table for the sites that map uniquely.

## Status

- **Input audit complete.** Indexed primary assemblies and BAMs, DeepVariant VCFs, and existing Flagger outputs are present for all 26 strains. The existing post-filter results are preliminary. See the [workflow audit](docs/workflow_audit.md).
- **Next:** Verify the X/Y PAR coordinates and masking provenance for `BN_Lx_Cub`, then pilot bcftools on the existing BAM for autosomal confirmation and use a chrY-PAR-masked alignment for sex-chromosome QC if needed. Agreement on the same reads is caller concordance, not independent validation.
- **Pending:** Corrected segdup masking (`asm20`, non-diagonal coverage ≥1), allele balance, assembly RepeatMasker, depth filtering, sex-chromosome controls, liftOver, and gene overlap. Dipcall is optional supporting evidence; graph callers are lower priority. Nanopore concordance is on hold and will not change the 26 HiFi results.

After the call and gene tables are ready, generate per-strain filter counts and callable-base rates, chromosome density plots, and manuscript results. No new SLURM jobs were submitted for the audit.
