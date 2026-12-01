# BN_Lx_Cub: autosomal bcftools pilot

Run [the pilot script](../scripts/pilot_bn_lx_cub_bcftools.sh) on ISAAC:

```bash
sbatch scripts/pilot_bn_lx_cub_bcftools.sh
```

## Comparison

- Use the existing HiFi BAM and its own primary FASTA. Retain contigs labeled chr1–chr20 in the ratty partition table, excluding any with X/Y hits in the accompanying mapping PAF. This selects 275 contigs and 2,617,438,651 target bases; target span is not callable length. Non-autosomal and unassigned contigs are excluded.
- bcftools 1.19 calls diploid SNPs using the `pacbio-ccs` profile with BAQ disabled, MAPQ and base quality ≥20, and a pileup cap of 250 reads. Assign `PASS` if site QUAL and sample GQ are each ≥20; missing scores fail. These are pilot thresholds, not the final depth or allele-balance filters.
- Compare existing DeepVariant `PASS` and bcftools `PASS` biallelic A/C/G/T heterozygous SNPs by exact assembly contig, 1-based position, REF and ALT. Multiallelic calls and indels are outside this pilot. Counts refer to unique alleles. The shared calls use the same reads and alignments, so agreement is caller concordance, not independent validation.

## Results

SLURM job `6706579` completed in 25 min 51 s (exit `0:0`).

| PASS het SNPs before downstream filters | Count |
| --- | ---: |
| DeepVariant | 5,430 |
| bcftools | 13,758 |
| Exact agreement | 3,996 |
| DeepVariant only | 1,434 |
| bcftools only | 9,762 |

bcftools supported **73.6%** of DeepVariant calls; **29.0%** of bcftools calls matched DeepVariant. `bcftools isec -c none` reproduced the three support categories. Both indexed VCFs contained only PASS biallelic het SNPs within the target intervals. Discordance alone does not tell us which caller is right; the shared set is a candidate set, not a final call list.

The [summary TSV](../results/BN_Lx_Cub.autosomal_caller_concordance.tsv) is tracked in Git. The full `caller_support.tsv`, `summary.tsv`, and indexed VCFs are in `/lustre/isaac24/scratch/fsalehi1/out/BN_Lx_Cub_bcftools_6706579.qhV8dw/`.

## Smoke test

The `--smoke` test on the first 250 kb of `ptg000001l` completed end-to-end. Each caller found one qualifying SNP, and both called the same `G>C` het at position 175,734. `bcftools isec -c none` independently reproduced the exact match. This only checks that calling, filtering, indexing, and comparison work; it is not a genome-wide concordance estimate.

No new masks, liftOver, or Nanopore work are part of the pilot. Sex-chromosome QC remains [unresolved](bn_lx_cub_par_check.md).
