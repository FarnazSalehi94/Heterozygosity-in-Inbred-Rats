# Autosomal rollout

The tested `BN_Lx_Cub` scripts now accept `STRAIN` from the environment. Old pilot commands still default to `BN_Lx_Cub`. The rollout uses the same autosomal target policy, exact biallelic SNP matching, masks, and per-strain depth rule. A strain with an uncompressed DeepVariant VCF can use it directly. The caller job verifies that BAM and primary FASTA contig names, lengths, and order agree.

The full 26-strain input preflight found an indexed primary FASTA and BAM, a DeepVariant VCF, the ratty partition files, an HMM-Flagger BED and a minimap2 assembly-to-GRCr8 chain for every strain. The chain header names, lengths, and direction passed the FASTA-index checks for all 26. This preflight does not substitute for validating each run's outputs.

## BXH6_CubMcwi

The 250 kb caller smoke test ran successfully using the uncompressed DeepVariant VCF. There were zero DeepVariant PASS het SNPs and one bcftools PASS het SNP in that small window; this is a plumbing check, not an estimate of strain concordance. The generalized liftOver code also reproduced the existing `BN_Lx_Cub` DeepVariant table exactly.

The full second-strain run uses three automatically chained SLURM jobs:

| Phase | Job ID | Status | Work |
| --- | --- | --- | --- |
| Calling | `6721422` | Completed, 22 min 09 s | bcftools, DeepVariant extraction and initial support |
| Segdup | `6721423` | Completed, 16 h 19 min 48 s | `asm20 -X` whole-primary self-alignment, Flagger then segdup filtering |
| Finish | `6721424` | Completed, 4 h 20 min 05 s | Allele balance, RepeatMasker, depth, separate and concordant call sets, liftOver, gene lists |

| Verified stage | DeepVariant total | bcftools total | Concordant | DeepVariant only | bcftools only |
| --- | ---: | ---: | ---: | ---: | ---: |
| PASS autosomal het SNPs | 4,356 | 12,214 | 3,389 | 967 | 8,825 |
| After Flagger | 3,648 | 11,517 | 2,858 | 790 | 8,659 |
| After segdup | 1,840 | 8,583 | 1,755 | 85 | 6,828 |
| After allele balance | 1,660 | 3,509 | 1,586 | 74 | 1,923 |
| After RepeatMasker | 233 | 323 | 227 | 6 | 96 |
| After depth (22–77×) | **222** | **290** | **221** | **1** | **69** |

The separate caller totals include the concordant subset. “Only” means the allele did not pass the other caller's filters through that stage. At each step, the [TSV](../results/BXH6_CubMcwi.autosomal_caller_waterfall.tsv) counts exact assembly position and allele keys. The indexed VCF counts, matching candidate tables and exact final `bcftools isec` overlap were verified. The median depth was 44× and 1,342,712,167 autosomal bases were depth-callable after masks ([depth summary](../results/BXH6_CubMcwi.autosomal_depth_summary.tsv)).

| Set | Candidate table | Eligible for GRCr8 gene overlap | Gene list |
| --- | --- | ---: | --- |
| DeepVariant primary | [222 SNPs](../results/BXH6_CubMcwi.autosomal_deepvariant_candidates.tsv) | 216 | [114 genes](../results/BXH6_CubMcwi.autosomal_deepvariant_genes.tsv) |
| bcftools separately | [290 SNPs](../results/BXH6_CubMcwi.autosomal_bcftools_candidates.tsv) | 234 | [117 genes](../results/BXH6_CubMcwi.autosomal_bcftools_genes.tsv) |
| Concordant subset | [221 SNPs](../results/BXH6_CubMcwi.autosomal_concordant_candidates.tsv) | 215 | [113 genes](../results/BXH6_CubMcwi.autosomal_concordant_genes.tsv) |

The [output summary](../results/BXH6_CubMcwi.autosomal_caller_set_outputs.tsv) preserves the reasons why calls did not enter gene annotation. In the bcftools set, 54 were unmapped, one had multiple destinations and one had a GRCr8 base matching neither oriented allele. All remain in the assembly-coordinate outputs.

Run directory: `/lustre/isaac24/scratch/fsalehi1/out/BXH6_CubMcwi_autosomal.JBJAAH/`. Jobs use snapshotted scripts. `jobs.tsv` records job IDs; each phase only starts after the preceding phase succeeds. The last phase publishes `deliverables/` only after all three call sets are assembled. For each set it writes an indexed assembly VCF, a candidate table with GRCr8 mapping and support, and gene overlap tables. `caller_waterfall.tsv` compares the caller sets at every stage. DeepVariant is primary; its candidates do not require a matching bcftools call.

```bash
sacct -j 6721422,6721423,6721424 -X -o JobID,State,Elapsed,ExitCode
```

## Remaining 24 strains

After verifying the second-strain outputs, submitted three arrays using the same [strain manifest](../scripts/cohort_remaining_strains.txt) and snapshotted scripts. Dependencies are per array index (`aftercorr`): each strain proceeds as soon as its preceding phase succeeds, without waiting for the other strains. A failed dependency does not start that strain's downstream task.

| Phase | Array ID | Max concurrent tasks |
| --- | --- | ---: |
| Calling | `6744397` | 4 |
| Flagger / segdup | `6744398` | 4 |
| Allele balance through gene lists | `6744399` | 3 |

Run directory: `/lustre/isaac24/scratch/fsalehi1/out/rat_autosomal_cohort.yrdHav/`. `strains.txt` maps zero-based array indices to strains (first line is index 0), `jobs.tsv` records array IDs, and `logs/` holds SLURM logs. Each successful task chain publishes its outputs under `STRAIN/deliverables/`. Track status with `sacct -j 6744397,6744398,6744399 -X -o JobID,State,Elapsed,ExitCode`. The [cohort submission script](../scripts/submit_autosomal_cohort.sh) accepts a strain manifest; do not resubmit the active cohort.

All 72 array tasks completed successfully (`0:0`). The [26-strain report](autosomal_cohort_results.md) combines the verified array outputs and both pilots. These runs cover autosomes only. No new callers, sex-chromosome QC, or Nanopore analysis were added.
