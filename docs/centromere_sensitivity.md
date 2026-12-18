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
| `BN_Lx_Cub` | `6804148` (completed) | 285 |
| `BXH6_CubMcwi` | `6804149` (completed) | 222 |
| `FXLE12_StmMcwi` | `6805139` (completed) | 8,574 |

## Verified results for the three pilots

| Strain | Added mask | Additional DeepVariant SNPs excluded | Additional depth-callable bases excluded |
| --- | --- | ---: | ---: |
| `BN_Lx_Cub` | All detected satellite arrays | 1 of 285 | 351,411 (0.0263%) |
| `BN_Lx_Cub` | Arrays overlapping centromere search windows | 0 of 285 | 68,542 (0.0051%) |
| `BXH6_CubMcwi` | All detected satellite arrays | 2 of 222 | 356,741 (0.0266%) |
| `BXH6_CubMcwi` | Arrays overlapping centromere search windows | 1 of 222 | 67,360 (0.0050%) |
| `FXLE12_StmMcwi` | All detected satellite arrays | 0 of 8,574 | 327,731 (0.0246%) |
| `FXLE12_StmMcwi` | Arrays overlapping centromere search windows | 0 of 8,574 | 62,566 (0.0047%) |

The same excluded SNPs were present in all three call sets within each strain. The [full sensitivity TSV](../results/centromere_sensitivity_pilot.tsv) includes all caller counts and mask spans. Repeating the intersections and BAM depth counts reproduced the outputs. Neither mask removed any calls in `FXLE12_StmMcwi`, which contributes 50.3% of the cohort's primary calls. The detected arrays do not explain that strain's high count.

**Decision:** Keep the current autosomal mask and report this as a sensitivity analysis. Across the three tested strains, the broader mask would remove 3 of 9,081 primary candidates and 0.02585% of the pooled callable bases; the centromere-window subset would remove 1 of 9,081 candidates and 0.00495% of pooled callable bases. This is a small effect for the detected arrays, not evidence that all centromeres are covered or that every other strain would have the same result.

Output paths are printed in `centromere_<jobID>.o` in scratch. Each run writes `sensitivity.tsv`, the candidate satellite masks, and excluded-site BEDs. No source FASTAs, published VCFs, or cohort masks were changed.

```bash
sbatch scripts/pilot_centromere_sensitivity.sh BN_Lx_Cub "$PWD"
sbatch scripts/pilot_centromere_sensitivity.sh BXH6_CubMcwi "$PWD"
sbatch scripts/pilot_centromere_sensitivity.sh FXLE12_StmMcwi "$PWD"
sacct -j 6804148,6804149,6805139 -X -o JobID,State,Elapsed,ExitCode
```
