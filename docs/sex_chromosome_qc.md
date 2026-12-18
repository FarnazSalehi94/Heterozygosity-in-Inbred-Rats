# Sex-chromosome QC: male non-PAR negative-control pilot

This step assesses spurious heterozygous calls at positions expected to be hemizygous. It does not change the 26-strain autosomal calls. The earlier [BN_Lx_Cub PAR check](bn_lx_cub_par_check.md) found X–Y homology but did not establish a clean PAR boundary or a callable X PAR counterpart. No chrY hard mask is being inferred from those hits, and no PAR positive-control result is reported.

## Restricted negative-control targets

For each pilot assembly and chromosome, select the chain-aligned blocks in the GRCr8 chrX or chrY interior, excluding 5 Mb at **each end** as a guard band around potentially ambiguous terminal homology. Keep only blocks on contigs that the ratty partitions assign to the same chromosome. Exclude assembly spans with a chain to a different GRCr8 sequence, except unlocalized scaffolds assigned to the same sex chromosome. Use GRCr8 only to define and project the control windows; all calls, filters and coverage are evaluated in primary-assembly coordinates. These are conservative presumptive non-PAR controls, not a complete map of sex-chromosome hemizygosity or a PAR boundary annotation.

Reuse the existing HiFi BAM and DeepVariant output to ask whether the original pipeline emits hets in these regions; verify that the target contains diploid genotype records. A haploid-only run would force the answer to zero. Start with PASS biallelic heterozygous SNPs and apply Flagger, segdup, DeepVariant allele balance (0.25–0.75), RepeatMasker and BAM depth. Count depth-callable bases after removing genomic masks and non-ACGT sequence and use separate median depth estimates for X and Y. Bounds are the same relative rule as the autosomal analyses (0.5–1.75× the local chromosome median, rounded inward), using MAPQ and base quality ≥20 with supplementary reads excluded. Report surviving calls per depth-callable Mb. This is a diagnostic false-het rate in the restricted targets, not an estimate of the autosomal false-positive rate, and does not validate individual autosomal variants.

## Run status

The target projection preflight confirmed a nonempty control on both sex chromosomes of each pilot strain. These spans precede Flagger, segdup, RepeatMasker and depth filtering.

| Strain | SLURM job | Internal chrX target bp | Internal chrY target bp |
| --- | ---: | ---: | ---: |
| `BN_Lx_Cub` | `6806182` | 147,390,874 | 48,696,400 |
| `BXH6_CubMcwi` | `6806183` | 147,459,418 | 45,351,739 |

Results are pending. Jobs report their output location in `sex_qc_<jobID>.o` in scratch. Expect a `summary.tsv` with filter counts, depth bounds, denominators and per-Mb rates, plus the surviving X and Y calls for review. The original BAMs and VCFs are not modified.

```bash
sbatch scripts/pilot_sex_chromosome_qc.sh BN_Lx_Cub "$PWD"
sbatch scripts/pilot_sex_chromosome_qc.sh BXH6_CubMcwi "$PWD"
sacct -j 6806182,6806183 -X -o JobID,State,Elapsed,ExitCode
```

## Positive control remains separate

To interpret a PAR positive control, first identify a defensible Y masking interval and its X counterpart in assembly coordinates. If validated, hard-mask Y PAR and realign before any new PAR calling; the existing BAM cannot be redirected by changing the FASTA alone. Compare the X PAR and the non-PAR targets only if the X PAR is demonstrably callable. A callable PAR is not guaranteed to contain informative heterozygous sites in a highly inbred animal.
