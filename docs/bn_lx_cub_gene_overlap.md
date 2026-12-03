# BN_Lx_Cub: pilot gene list

Intersected 278 uniquely lifted autosomal SNP positions with the NCBI RefSeq GRCr8 GFF3 (`GCF_036323735.1`, annotation `RS_2024_02`). The script used GFF sequence-region chromosome assignments and checked their lengths against the GRCr8 FASTA index. It counted overlap with gene and pseudogene spans, including introns; overlap does not imply a coding or regulatory effect.

**150 of 278** mapped candidates overlap **149 distinct annotated genes**, yielding **157 SNP–gene pairs**. The remaining 128 mapped candidates do not overlap a gene span. An independent interval check in Python reproduced all 157 pairs. The one unmapped candidate was retained in the assembly VCF and was not annotated.

1. [Pilot candidate table](../results/BN_Lx_Cub.autosomal_pilot_candidates.tsv). The indexed assembly VCF is in `/lustre/isaac24/scratch/fsalehi1/out/BN_Lx_Cub_liftover_local.sUS0s8/`.
2. [Gene list](../results/BN_Lx_Cub.autosomal_pilot_genes.tsv) and [counts](../results/BN_Lx_Cub.autosomal_gene_overlap_counts.tsv). Full SNP–gene pairs are in `/lustre/isaac24/scratch/fsalehi1/out/BN_Lx_Cub_genes_local.08NMNj/candidate_gene_overlaps.tsv`.

Reproduce with `bash scripts/pilot_bn_lx_cub_gene_overlap.sh LIFTOVER_PILOT_DIR`. These outputs are for one autosomal pilot. They are not a final 26-strain call set and do not resolve sex-chromosome QC.
