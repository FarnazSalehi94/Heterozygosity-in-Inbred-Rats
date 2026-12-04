# Autosomal rollout: second-strain test

The tested `BN_Lx_Cub` scripts now accept `STRAIN` from the environment. Old pilot commands still default to `BN_Lx_Cub`. The rollout uses the same autosomal target policy, exact biallelic SNP matching, masks, and per-strain depth rule. A strain with an uncompressed DeepVariant VCF can use it directly. The caller job verifies that BAM and primary FASTA contig names, lengths, and order agree.

The full 26-strain input preflight found an indexed primary FASTA and BAM, a DeepVariant VCF, the ratty partition files, an HMM-Flagger BED and a minimap2 assembly-to-GRCr8 chain for every strain. The chain header names, lengths, and direction passed the FASTA-index checks for all 26. This preflight does not substitute for validating each run's outputs.

## BXH6_CubMcwi

The 250 kb caller smoke test ran successfully using the uncompressed DeepVariant VCF. There were zero DeepVariant PASS het SNPs and one bcftools PASS het SNP in that small window; this is a plumbing check, not an estimate of strain concordance. The generalized liftOver code also reproduced the existing `BN_Lx_Cub` DeepVariant table exactly.

The full second-strain run uses three automatically chained SLURM jobs:

| Phase | Job ID | Status | Work |
| --- | --- | --- | --- |
| Calling | `6721422` | Completed, 22 min 09 s | bcftools, DeepVariant extraction and initial support |
| Segdup | `6721423` | Completed, 16 h 19 min 48 s | `asm20 -X` whole-primary self-alignment, Flagger then segdup filtering |
| Finish | `6721424` | Queued (priority) | Allele balance, RepeatMasker, depth, separate and concordant call sets, liftOver, gene lists |

| Verified stage | DeepVariant total | bcftools total | Exact overlap | DeepVariant only | bcftools only |
| --- | ---: | ---: | ---: | ---: | ---: |
| PASS autosomal het SNPs | 4,356 | 12,214 | 3,389 | 967 | 8,825 |
| After Flagger | 3,648 | 11,517 | 2,858 | 790 | 8,659 |
| After segdup | 1,840 | 8,583 | 1,755 | 85 | 6,828 |

The indexed VCF counts, exact `bcftools isec` overlap and both BED exclusions were verified. Flagger and segdup together exclude 527,320,561 of 2,589,165,824 target bases (20.4%); that is masked span, not callable length. See the [caller summary](../results/BXH6_CubMcwi.autosomal_caller_concordance.tsv), [filter counts](../results/BXH6_CubMcwi.autosomal_flagger_segdup.tsv), and [mask spans](../results/BXH6_CubMcwi.autosomal_mask_summary.tsv). These are interim counts before allele balance, RepeatMasker and depth filtering.

Run directory: `/lustre/isaac24/scratch/fsalehi1/out/BXH6_CubMcwi_autosomal.JBJAAH/`. Jobs use snapshotted scripts. `jobs.tsv` records job IDs; each phase only starts after the preceding phase succeeds. The last phase publishes `deliverables/` only after all three call sets are assembled. For each set it writes an indexed assembly VCF, a candidate table with GRCr8 mapping and support, and gene overlap tables. `caller_waterfall.tsv` compares the caller sets at every stage. DeepVariant is primary; its candidates do not require a matching bcftools call.

```bash
sacct -j 6721422,6721423,6721424 -X -o JobID,State,Elapsed,ExitCode
```

The [submission script](../scripts/submit_autosomal_strain.sh) takes one strain name. Validate the complete second-strain outputs before deploying the remaining 24 strains as a throttled SLURM array. No new callers, sex-chromosome QC, or Nanopore analysis were added in this step.
