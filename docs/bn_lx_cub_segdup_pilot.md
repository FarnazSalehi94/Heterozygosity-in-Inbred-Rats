# BN_Lx_Cub: Flagger and corrected segmental-duplication pilot

## Filter results

Intersected the autosomal [caller-support table](bn_lx_cub_bcftools_pilot.md) with the existing HMM-Flagger `Err`, `Dup`, and `Col` intervals in primary-assembly coordinates. Flagger excluded 12,767,116 target bases and removed 544 of the 3,996 concordant calls, leaving **3,452 concordant candidates** before segdup and other filters.

| Stage | DeepVariant total | bcftools total | Both | DeepVariant only | bcftools only |
| --- | ---: | ---: | ---: | ---: | ---: |
| PASS autosomal het SNPs | 5,430 | 13,758 | 3,996 | 1,434 | 9,762 |
| After Flagger | 4,633 | 12,961 | 3,452 | 1,181 | 9,509 |
| After segdup | 2,284 | 9,540 | 2,145 | 139 | 7,395 |

“Both” is the exact position-and-allele overlap. For each caller, its total is “both” plus its caller-only subset. The [filter counts](../results/BN_Lx_Cub.autosomal_flagger_segdup.tsv) are tracked in Git. Segdup removed 1,307 concordant calls (37.9% of the post-Flagger set) and masked 557,213,773 of the 2,617,438,651 autosomal target bases (21.3%). The union of Flagger and segdup covered 560,267,002 target bases; these are mask spans, not callable-base counts.

## Corrected segdup job

[scripts/pilot_bn_lx_cub_segdup.sh](../scripts/pilot_bn_lx_cub_segdup.sh) self-aligns the **whole** primary assembly with minimap2 `-cx asm20 -X`; an autosomal target can have a duplicate outside the target set. The mask is the union of **both** copies from qualifying off-diagonal alignments (≥90% PAF identity and ≥1 kb alignment block length). This implements coverage **≥1**: a single qualifying alignment is enough to exclude an interval. Flagger is applied first, then segdup, without liftOver. The job preserves caller-support labels and writes new outputs without touching legacy masks or VCFs.

The synthetic smoke test checked single-hit masking of both copies, finding a same-contig duplication, leaving unrelated sequence unmasked, and serial filtering. SLURM job `6706744` completed in 12 h 22 min (exit `0:0`). An independent BED intersection reproduced the survivor counts and masked autosomal spans. Outputs (`segdup.bed`, `post_segdup.bed`, `filter_counts.tsv`, `mask_summary.tsv`) are in `/lustre/isaac24/scratch/fsalehi1/out/BN_Lx_Cub_segdup_6706744.DtegYY/`.
