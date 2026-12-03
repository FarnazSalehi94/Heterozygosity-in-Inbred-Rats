# BN_Lx_Cub: DeepVariant-primary audit

The [279-site concordant pilot](bn_lx_cub_gene_overlap.md) required exact DeepVariant/bcftools agreement and allele balance in both callers. That subset is useful as a stricter tier but should not replace the main DeepVariant set. bcftools is supporting evidence from the same BAM, not an independent validation.

The audit instead starts with the 5,430 DeepVariant PASS autosomal het SNPs. It applies Flagger, segdup, **DeepVariant's** allele balance, the whole-primary RepeatMasker mask, and the same 21–71× BAM depth bounds, without making bcftools a gate.

| Stage | DeepVariant-primary count |
| --- | ---: |
| PASS | 5,430 |
| Flagger | 4,633 |
| Segdup | 2,284 |
| DeepVariant allele balance | 2,078 |
| RepeatMasker | 303 |
| Depth | 285 |

Of the 285, **279** also pass bcftools allele balance; **6** were called by both but failed bcftools allele balance. No DeepVariant-only call survived all filters in this pilot (three reached the depth step, and all were low-depth). The exact 279-call subset matches the original concordant set.

The [audit script](../scripts/audit_bn_lx_cub_deepvariant_primary.sh) produced the primary autosomal VCF and `deepvariant_candidates.tsv` in `/lustre/isaac24/scratch/fsalehi1/out/BN_Lx_Cub_DV_primary.1LoMuW/`. [Audit counts](../results/BN_Lx_Cub.autosomal_deepvariant_primary_audit.tsv) are tracked. The previously published GRCr8 and gene tables still describe the stricter 279-site subset, not the 285-site DeepVariant-primary set.
