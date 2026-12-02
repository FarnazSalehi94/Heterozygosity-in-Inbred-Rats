# BN_Lx_Cub: allele balance pilot

Applied the existing inclusive 0.25–0.75 threshold to the [post-segdup candidates](bn_lx_cub_segdup_pilot.md). For each caller that reported a candidate, calculate `ALT_AD / (REF_AD + ALT_AD)` from its `FORMAT/AD`. Missing, malformed, or zero-total depth fails, and a shared call must pass in both callers to enter the concordant candidate VCF. Unshared calls are counted separately; they are not promoted to the concordant set.

| Support | Before allele balance | Kept | Removed |
| --- | ---: | ---: | ---: |
| Both | 2,145 | 1,938 | 207 |
| DeepVariant only | 139 | 76 | 63 |
| bcftools only | 7,395 | 2,255 | 5,140 |

No calls were removed for missing AD. Of the 207 rejected shared calls, 98 failed in both callers, 45 failed in DeepVariant alone, and 64 failed in bcftools alone. Independent recalculation from the AD values reproduced the counts. The concordant candidate VCF was checked against the exact contig, position, REF and ALT keys. [Machine-readable counts](../results/BN_Lx_Cub.autosomal_allele_balance.tsv) are tracked in Git.

## Reproduce

```bash
scratch=/lustre/isaac24/scratch/fsalehi1/out
bash scripts/pilot_bn_lx_cub_allele_balance.sh \
  "$scratch/BN_Lx_Cub_bcftools_6706579.qhV8dw" \
  "$scratch/BN_Lx_Cub_segdup_6706744.DtegYY"
```

This run wrote `allele_balance.tsv`, `post_ab.tsv`, `ab_counts.tsv`, and `concordant_post_ab.deepvariant.vcf.gz` (with index) to `/lustre/isaac24/scratch/fsalehi1/out/BN_Lx_Cub_AB_local.wVp5HQ/`. The 1,938 survivors remain preliminary. Assembly RepeatMasker and depth filtering are next; no liftOver, sex-chromosome QC, or Nanopore work was run here.
