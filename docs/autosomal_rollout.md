# Autosomal rollout: second-strain test

The tested `BN_Lx_Cub` scripts now accept `STRAIN` from the environment. Old pilot commands still default to `BN_Lx_Cub`. The rollout uses the same autosomal target policy, exact biallelic SNP matching, masks, and per-strain depth rule. A strain with an uncompressed DeepVariant VCF can use it directly. The caller job verifies that BAM and primary FASTA contig names, lengths, and order agree.

The full 26-strain input preflight found an indexed primary FASTA and BAM, a DeepVariant VCF, the ratty partition files, an HMM-Flagger BED and a minimap2 assembly-to-GRCr8 chain for every strain. The chain header names, lengths, and direction passed the FASTA-index checks for all 26. This preflight does not substitute for validating each run's outputs.

## BXH6_CubMcwi

The 250 kb caller smoke test ran successfully using the uncompressed DeepVariant VCF. There were zero DeepVariant PASS het SNPs and one bcftools PASS het SNP in that small window; this is a plumbing check, not an estimate of strain concordance. The generalized liftOver code also reproduced the existing `BN_Lx_Cub` DeepVariant table exactly.

The full second-strain run uses three automatically chained SLURM jobs:

| Phase | Job ID | Work |
| --- | --- | --- |
| Calling | `6721422` | bcftools, DeepVariant extraction and initial support |
| Segdup | `6721423` | `asm20 -X` whole-primary self-alignment, Flagger then segdup filtering |
| Finish | `6721424` | Allele balance, RepeatMasker, depth, separate and concordant call sets, liftOver, gene lists |

Run directory: `/lustre/isaac24/scratch/fsalehi1/out/BXH6_CubMcwi_autosomal.JBJAAH/`. Jobs use snapshotted scripts. `jobs.tsv` records job IDs; each phase only starts after the preceding phase succeeds. The last phase publishes `deliverables/` only after all three call sets are assembled. For each set it writes an indexed assembly VCF, a candidate table with GRCr8 mapping and support, and gene overlap tables. `caller_waterfall.tsv` compares the caller sets at every stage. DeepVariant is primary; its candidates do not require a matching bcftools call.

```bash
sacct -j 6721422,6721423,6721424 -X -o JobID,State,Elapsed,ExitCode
```

The [submission script](../scripts/submit_autosomal_strain.sh) takes one strain name. Validate the complete second-strain outputs before deploying the remaining 24 strains as a throttled SLURM array. No new callers, sex-chromosome QC, or Nanopore analysis were added in this step.
