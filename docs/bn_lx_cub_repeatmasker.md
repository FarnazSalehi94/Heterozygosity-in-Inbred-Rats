# BN_Lx_Cub: assembly RepeatMasker pilot

No completed RepeatMasker output was found for this primary assembly. The existing GRCr8 annotation uses a different coordinate system and is not used for filtering.

Run RepeatMasker 4.1.5 at default sensitivity on the exact primary FASTA used for the HiFi mapping, with Dfam 3.7 for *Rattus norvegicus* (taxon 10116) and RMBlast 2.14.1. Use the ISAAC-compatible RMBlast from the project Conda directory and a private library cache. The annotated FASTA is a separate output; the original FASTA and BAM are unchanged.

Merge all RepeatMasker `.out` intervals, including interspersed repeats, simple repeats, low complexity and satellites. Convert from 1-based inclusive to 0-based half-open coordinates and validate contig IDs and bounds. Exclude SNPs that overlap the mask in primary-assembly coordinates. Keep caller-support and allele-depth columns on surviving candidates and write an indexed VCF for exact concordant survivors. Report autosomal mask coverage separately; it is not yet a callable-base denominator.

## Test and run status

The end-to-end smoke test on `ptg000096l:1–250,000` produced 58,142 masked bases. The one concordant candidate in that window (`ptg000096l:67742 G>C`) overlapped a repeat and was removed. This window tests coordinate conversion and exclusion, not a genome-wide removal rate.

The full-assembly job is **`6713384`** and starts with **1,938** concordant post-allele-balance candidates. Full results are pending. The job prints its output directory to `/lustre/isaac24/scratch/fsalehi1/out/bn_repeatmasker_6713384.o` and writes `repeats.bed`, `combined_masks.bed`, `repeat_counts.tsv`, `mask_summary.tsv`, `post_repeat.tsv`, and `concordant_post_repeat.deepvariant.vcf.gz` with an index.

```bash
scratch=/lustre/isaac24/scratch/fsalehi1/out
sbatch scripts/pilot_bn_lx_cub_repeatmasker.sh \
  "$scratch/BN_Lx_Cub_AB_local.wVp5HQ" \
  "$scratch/BN_Lx_Cub_segdup_6706744.DtegYY"
```

Depth filtering follows RepeatMasker. Sex-chromosome QC and Nanopore are not part of this step.
