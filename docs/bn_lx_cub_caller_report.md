# BN_Lx_Cub autosomal pilot: separate callers and concordance

**DeepVariant is the primary caller.** bcftools is analyzed separately and used to label support, not to discard a DeepVariant candidate. Both callers use the same HiFi BAM. Concordance is agreement on a PASS heterozygous SNP with the same assembly contig, position, REF and ALT; it is not independent validation.

## Calls after each filter

| Stage | DeepVariant total | bcftools total | Concordant | DeepVariant only | bcftools only |
| --- | ---: | ---: | ---: | ---: | ---: |
| PASS autosomal het SNPs | 5,430 | 13,758 | 3,996 | 1,434 | 9,762 |
| Flagger | 4,633 | 12,961 | 3,452 | 1,181 | 9,509 |
| Segmental duplications | 2,284 | 9,540 | 2,145 | 139 | 7,395 |
| Allele balance | 2,078 | 4,238 | 1,938 | 140 | 2,300 |
| RepeatMasker | 303 | 359 | 292 | 11 | 67 |
| Depth (21–71×) | **285** | **319** | **279** | **6** | **40** |

The [waterfall TSV](../results/BN_Lx_Cub.autosomal_caller_waterfall.tsv) distinguishes each caller's total from its exclusive count. “Only” means that an allele did **not pass the other caller's filters through that stage**. The six final DeepVariant-only calls were originally called by both but failed bcftools allele balance. Each caller's allele balance was applied to its own allele depths; genomic masks and BAM depth were shared. At the end, 279/285 (97.9%) of the DeepVariant candidates also pass in bcftools. An exact `bcftools isec -c none` check reproduced the 279-allele intersection.

## Outputs

| Set | Candidate table | GRCr8 mapped | Mapped candidates in genes | Gene list |
| --- | --- | ---: | ---: | --- |
| DeepVariant primary | [285 SNPs](../results/BN_Lx_Cub.autosomal_deepvariant_candidates.tsv) | 284 | 152 | [151 genes](../results/BN_Lx_Cub.autosomal_deepvariant_genes.tsv) |
| bcftools separately | [319 SNPs](../results/BN_Lx_Cub.autosomal_bcftools_candidates.tsv) | 317 | 170 | [169 genes](../results/BN_Lx_Cub.autosomal_bcftools_genes.tsv) |
| Concordant subset | [279 SNPs](../results/BN_Lx_Cub.autosomal_concordant_candidates.tsv) | 278 | 150 | [149 genes](../results/BN_Lx_Cub.autosomal_concordant_genes.tsv) |

[Output counts TSV](../results/BN_Lx_Cub.autosomal_caller_set_outputs.tsv). Gene counts include overlapping gene and pseudogene spans in GRCr8 RefSeq `RS_2024_02`; they are not tests of enrichment. A separate interval check reproduced the SNP–gene pairs for all three sets. Unmapped sites stay in the assembly VCF and candidate table but do not enter gene overlap. The `callers` column in the candidate tables lists callers that **passed all filters** for that allele.

The indexed assembly VCFs (`deepvariant.vcf.gz`, `bcftools.vcf.gz`, and `concordant.vcf.gz`, the latter using DeepVariant records) are under `/lustre/isaac24/scratch/fsalehi1/out/BN_Lx_Cub_caller_sets.ULsvmG/`. The same directory retains the per-set `*.depth.tsv` files with pre-filter support labels. The older `autosomal_pilot_*` tables describe the concordant subset.

## Reproduce

```bash
s=/lustre/isaac24/scratch/fsalehi1/out
bash scripts/report_bn_lx_cub_caller_sets.sh \
  "$s/BN_Lx_Cub_bcftools_6706579.qhV8dw" \
  "$s/BN_Lx_Cub_segdup_6706744.DtegYY" \
  "$s/BN_Lx_Cub_AB_local.wVp5HQ" \
  "$s/BN_Lx_Cub_RepeatMasker_6713384.QA6Ivb" \
  "$s/BN_Lx_Cub_depth_6721109.lh4QLS"
# For each set (deepvariant, bcftools, concordant), use the resulting directory:
bash scripts/pilot_bn_lx_cub_liftover.sh CALLER_SETS_DIR SET
bash scripts/pilot_bn_lx_cub_gene_overlap.sh LIFTOVER_OUTPUT_DIR
```

These are one-strain autosomal pilot results. Sex-chromosome QC and Nanopore were not included.
