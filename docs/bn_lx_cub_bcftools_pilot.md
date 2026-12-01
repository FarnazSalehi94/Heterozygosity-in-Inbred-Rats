# BN_Lx_Cub: autosomal bcftools pilot

Run [the pilot script](../scripts/pilot_bn_lx_cub_bcftools.sh) on ISAAC:

```bash
sbatch scripts/pilot_bn_lx_cub_bcftools.sh
```

## Comparison

- Use the existing HiFi BAM and its own primary FASTA. Retain contigs labeled chr1–chr20 in the ratty partition table, excluding any with X/Y hits in the accompanying mapping PAF. This selects 275 contigs and 2,617,438,651 target bases; target span is not callable length. Non-autosomal and unassigned contigs are excluded.
- bcftools 1.19 calls diploid SNPs using the `pacbio-ccs` profile with BAQ disabled, MAPQ and base quality ≥20, and a pileup cap of 250 reads. Assign `PASS` if site QUAL and sample GQ are each ≥20; missing scores fail. These are pilot thresholds, not the final depth or allele-balance filters.
- Compare existing DeepVariant `PASS` and bcftools `PASS` biallelic A/C/G/T heterozygous SNPs by exact assembly contig, 1-based position, REF and ALT. Multiallelic calls and indels are outside this pilot. Counts refer to unique alleles. The shared calls use the same reads and alignments, so agreement is caller concordance, not independent validation.

## Run status and smoke test

The full autosomal pilot was submitted as SLURM job `6706579`. Check it with `sacct -j 6706579 -X -o JobID,State,Elapsed,ExitCode`. The output directory is printed at the start of `bn_bcftools_6706579.o` in scratch. Main outputs are `summary.tsv`, `caller_support.tsv`, and indexed PASS het VCFs from both callers. Full-run counts are not yet available.

The `--smoke` test on the first 250 kb of `ptg000001l` completed end-to-end. Each caller found one qualifying SNP, and both called the same `G>C` het at position 175,734. `bcftools isec -c none` independently reproduced the exact match. This only checks that calling, filtering, indexing, and comparison work; it is not a genome-wide concordance estimate.

No new masks, liftOver, or Nanopore work are part of the pilot. Sex-chromosome QC remains [unresolved](bn_lx_cub_par_check.md).
