# BN_Lx_Cub: autosomal depth pilot

Starting from the 292 concordant post-RepeatMasker candidates, count coverage from the original HiFi BAM with `samtools depth` 1.16.1. Require MAPQ and base quality ≥20, exclude supplementary alignments in addition to samtools defaults (unmapped, secondary, QC failed and duplicate reads), and do not count deletions. Do not use old segdup alignment coverage, caller FORMAT/DP, or a pileup cap as a substitute for this measurement.

Estimate the median from all A/C/G/T bases remaining in the autosomal targets after the union of Flagger, segdup, and RepeatMasker intervals is removed. Include zero-depth bases in the baseline. Retain sites with coverage from `ceil(0.5 × median)` through `floor(1.75 × median)`, inclusive. This is a pilot threshold: the upper bound targets sites approaching twice normal depth, while the lower bound excludes poorly covered positions. Report low- and high-depth exclusions separately. The callable denominator here is the number of unmasked autosomal bases within those two depth bounds.

The smoke test included 71,526 unmasked bases around one concordant candidate. An independent regional scan reproduced the histogram (median 43×, bounds 22–75×); the candidate passed. These are smoke-window results, not full autosomal estimates.

SLURM job `6721109` was submitted for the full pilot. It writes `depth_hist.tsv`, `depth_summary.tsv`, `depth_counts.tsv`, `post_depth.tsv`, and an indexed `concordant_post_depth.deepvariant.vcf.gz` in a new scratch directory identified in `bn_depth_6721109.o`. Full counts are pending.

```bash
scratch=/lustre/isaac24/scratch/fsalehi1/out
sbatch scripts/pilot_bn_lx_cub_depth.sh "$scratch/BN_Lx_Cub_RepeatMasker_6713384.QA6Ivb"
```

All filtering remains in assembly coordinates. Sex-chromosome QC and Nanopore are outside this pilot.
