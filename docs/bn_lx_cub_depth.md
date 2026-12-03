# BN_Lx_Cub: autosomal depth pilot

Starting from the 292 concordant post-RepeatMasker candidates, count coverage from the original HiFi BAM with `samtools depth` 1.16.1. Require MAPQ and base quality ≥20, exclude supplementary alignments in addition to samtools defaults (unmapped, secondary, QC failed and duplicate reads), and do not count deletions. Do not use old segdup alignment coverage, caller FORMAT/DP, or a pileup cap as a substitute for this measurement.

Estimate the median from all A/C/G/T bases remaining in the autosomal targets after the union of Flagger, segdup, and RepeatMasker intervals is removed. Include zero-depth bases in the baseline. Retain sites with coverage from `ceil(0.5 × median)` through `floor(1.75 × median)`, inclusive. This is a pilot threshold: the upper bound targets sites approaching twice normal depth, while the lower bound excludes poorly covered positions. Report low- and high-depth exclusions separately. The callable denominator here is the number of unmasked autosomal bases within those two depth bounds.

The smoke test included 71,526 unmasked bases around one concordant candidate. An independent regional scan reproduced the histogram (median 43×, bounds 22–75×); the candidate passed. These are smoke-window results, not full autosomal estimates.

SLURM job `6721109` completed in 12 min 32 s (exit `0:0`). The median was **41×**, giving inclusive bounds of **21–71×**. Of 1,349,280,902 unmasked autosomal bases, 12,176,211 were below the lower bound and 3,265,257 were above the upper bound, leaving **1,333,839,434 depth-callable bases** in the pilot target.

| Support | Before | Kept | Low depth | High depth |
| --- | ---: | ---: | ---: | ---: |
| Both | 292 | 279 | 12 | 1 |
| DeepVariant only | 3 | 0 | 3 | 0 |
| bcftools only | 67 | 40 | 27 | 0 |

This is **0.209 concordant candidates per depth-callable Mb**. A separate recalculation from the histogram and candidate depths reproduced the thresholds, callable-base count, and survivor counts; the indexed VCF contains 279 records. These are autosomal pilot results, not a whole-genome rate or independently validated calls. The [filter counts](../results/BN_Lx_Cub.autosomal_depth_counts.tsv) and [denominator](../results/BN_Lx_Cub.autosomal_depth_summary.tsv) are tracked in Git. Full outputs (`depth_hist.tsv`, `depth_summary.tsv`, `depth_counts.tsv`, `post_depth.tsv`, indexed VCF) are in `/lustre/isaac24/scratch/fsalehi1/out/BN_Lx_Cub_depth_6721109.lh4QLS/`.

```bash
scratch=/lustre/isaac24/scratch/fsalehi1/out
sbatch scripts/pilot_bn_lx_cub_depth.sh "$scratch/BN_Lx_Cub_RepeatMasker_6713384.QA6Ivb"
```

All filtering remains in assembly coordinates. Sex-chromosome QC and Nanopore are outside this pilot.
