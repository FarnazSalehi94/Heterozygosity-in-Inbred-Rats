# BN_Lx_Cub: chrY PAR check

**Result:** The primary FASTA and existing HiFi BAM are unmasked in the tested chrY windows. The comparison did not establish a unique X–Y PAR boundary. No hard-mask BED or positive-control interval was accepted, and no variant calls were rerun.

## What was checked

Use the ratty chromosome partitions and mapping PAF to choose the two ends of GRCr8 Y and nearby X sequence represented in the strain assembly. The high-coordinate GRCr8 Y end aligns near 3.59 Mb on `ptg000035l`, which is an internal position on this 6.66 Mb contig. GRCr8 itself has multiple X–Y hits near that end, so a simple projection of the prior candidate intervals would not define a reliable strain PAR.

The script directly aligned the selected BN_Lx_Cub Y windows to the selected X-assigned contigs with minimap2 2.30 `asm20`. Representative matches and legacy BAM coverage are below. Match intervals are 0-based, half-open assembly coordinates. Identity is PAF matching bases divided by alignment block length. Depth is from reads with MAPQ ≥20.

| chrY interval (`ptg000035l`) | Match in X-assigned contig | PAF identity | Mean Y depth |
|---|---|---:|---:|
| 3,537,586–3,911,732 | `ptg000283l:8–378,451` | 96.49% | 22.12× |
| 3,905,962–3,983,776 | `ptg000136l:762,016–839,904` | 98.14% | 23.26× |
| 4,047,028–4,114,353 | `ptg000136l:840,590–909,576` | 91.98% | 20.85× |

- Both tested Y windows (`ptg000035l:2,780,000–4,300,000` and all of `ptg000093l`) were identical between the local and source FASTAs and contained zero `N` bases. The old BAM header records mapping to the local `BN_Lx_Cub.pri.fa`, and reads cover 100% of the three Y intervals above. This supports treating the old alignment as unmasked in these regions.
- Several hits overlap in Y and hit different parts of X-assigned contigs; some of the matching portions of those contigs map to GRCr8 Y-unlocalized sequence in the ratty partition PAF. Whole-contig labels do not resolve those local assignments. The ratty telomere track did not mark ends on the selected contigs. These data support shared sequence but do not distinguish PAR from repeats, paralogs, or ambiguous contig assignment.
- [Li et al. (2024)](https://doi.org/10.1101/gr.279292.124), in the GRCr8 paper's PAR section, discuss the absence of tested human PAR-gene orthologs from the proximal rat sex chromosomes. This does not define a rat recombination boundary; X–Y homology alone should not be used as a validated positive control.

## Reproduce

```bash
sbatch scripts/check_bn_lx_cub_par.sh
```

The script writes a new scratch directory with the targeted alignment, assembly-coordinate matches, masking check, and BAM coverage. The bounded audit was tested directly on ISAAC with two threads; its output is in `/lustre/isaac24/scratch/fsalehi1/out/BN_Lx_Cub_PAR_check.9CvrDK/`. Source files were not edited.

## Decision

Proceed with the autosomal bcftools pilot using the existing BAM and primary FASTA; keep all ambiguous sex-chromosome homology out of that pilot. For the separate sex-chromosome QC, first resolve local X/Y assignments and identify a defensible Y masking interval and its callable X counterpart. Realign reads to the masked assembly if a mask is accepted. Changing only the pileup FASTA cannot redirect existing BAM alignments. Until then, report PAR QC as unresolved rather than interpreting the absence of hets as a failed positive control.
