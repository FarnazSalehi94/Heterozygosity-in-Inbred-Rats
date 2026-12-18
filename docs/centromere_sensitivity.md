# Centromere and satellite-mask sensitivity pilot

The current RepeatMasker run already used Tandem Repeats Finder (TRF) and filtered its reported simple repeats and satellites. It did not define chromosome-specific centromeres. This pilot asks how much an **additional assembly-specific satellite mask** would change the results, without altering the published cohort call sets.

## Method

1. Run KMC 3.2.1 (`k=151`, minimum 20 occurrences) and SRF (`e54ca8c`) on the exact **primary assembly** of each pilot strain. Align repeated copies of the discovered motifs back to that assembly using minimap2 2.30 with CIGAR output. Retain matches with at least 85% PAF identity, at least 1 kb of assembly span, and at least two repeat units on the motif target. Merge overlapping or adjacent hits without bridging uncovered gaps; retain contiguous intervals of at least 10 kb. These thresholds define a sensitivity test, not a comprehensive satellite annotation.
2. Compare two masks: **all detected satellite arrays**, and the subset overlapping a projected legacy centromere search window. The [reference windows](../scripts/centromere_reference_windows.bed) are the autosomal intervals from the existing ISAAC scratch `centros.sh`, converted from 1-based query regions to BED. Project only aligned chain blocks onto the primary assembly. The windows supply context, not experimentally validated centromere boundaries. Arrays away from the windows may be non-centromeric or reflect incomplete reference projection. Neither scenario establishes a functional centromere or can identify missing or unassembled repeats.
3. For each mask, report excluded DeepVariant, bcftools, and concordant SNPs separately. Intersect the added mask with already-unmasked autosomal sequence, then recompute depth only in this intersection using the original BAM, MAPQ ≥20, base quality ≥20, the same read flags, and the original strain-specific depth bounds. This counts newly excluded **depth-callable** bases rather than subtracting the entire satellite-mask span from the rate denominator.

## Tests and run status

A synthetic tandem array recovered the expected 200 bp motif and produced qualifying array hits without hits on the unrelated control sequence. Forward and reverse chain block projection passed a toy test, and the BED windows match the autosomal queries in `centros.sh`.

| Strain | SLURM job | DeepVariant candidates entering sensitivity test |
| --- | ---: | ---: |
| `BN_Lx_Cub` | `6804148` | 285 |
| `BXH6_CubMcwi` | `6804149` | 222 |

Output paths are printed in `centromere_<jobID>.o` in scratch. Each run writes `sensitivity.tsv`, the candidate satellite masks, and excluded-site BEDs. Full results are pending. No source FASTAs, published VCFs, or cohort masks were changed.

```bash
sbatch scripts/pilot_centromere_sensitivity.sh BN_Lx_Cub "$PWD"
sbatch scripts/pilot_centromere_sensitivity.sh BXH6_CubMcwi "$PWD"
sacct -j 6804148,6804149 -X -o JobID,State,Elapsed,ExitCode
```
