# BN_Lx_Cub: Flagger and corrected segmental-duplication pilot

## Interim result: Flagger

Intersected the autosomal [caller-support table](bn_lx_cub_bcftools_pilot.md) with the existing HMM-Flagger `Err`, `Dup`, and `Col` intervals in primary-assembly coordinates. Flagger excluded 12,767,116 target bases and removed 544 of the 3,996 concordant calls, leaving **3,452 concordant candidates** before segdup and other filters.

| Stage | DeepVariant total | bcftools total | Both | DeepVariant only | bcftools only |
| --- | ---: | ---: | ---: | ---: | ---: |
| PASS autosomal het SNPs | 5,430 | 13,758 | 3,996 | 1,434 | 9,762 |
| After Flagger | 4,633 | 12,961 | 3,452 | 1,181 | 9,509 |

“Both” is the exact position-and-allele overlap. For each caller, its total is “both” plus its caller-only subset. The [interim TSV](../results/BN_Lx_Cub.autosomal_post_flagger.tsv) is tracked in Git.

## Corrected segdup job

[scripts/pilot_bn_lx_cub_segdup.sh](../scripts/pilot_bn_lx_cub_segdup.sh) self-aligns the **whole** primary assembly with minimap2 `-cx asm20 -X`; an autosomal target can have a duplicate outside the target set. The mask is the union of **both** copies from qualifying off-diagonal alignments (≥90% PAF identity and ≥1 kb alignment block length). This implements coverage **≥1**: a single qualifying alignment is enough to exclude an interval. Flagger is applied first, then segdup, without liftOver. The job preserves caller-support labels and writes new outputs without touching legacy masks or VCFs.

The synthetic smoke test verified that one qualifying alignment masks both copies, that a same-contig duplication is found, that unrelated sequence is not masked, and that serial filters remove the expected SNPs. The full run is SLURM job `6706744`. Its output directory is printed in `bn_segdup_6706744.o` in scratch. Expected outputs are `segdup.bed`, `post_segdup.bed`, `filter_counts.tsv`, and `mask_summary.tsv`. The latter reports masked span, not callable bases.
