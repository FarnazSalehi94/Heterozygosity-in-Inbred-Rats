# BN_Lx_Cub: GRCr8 coordinates for filtered autosomal candidates

The [liftOver script](../scripts/pilot_bn_lx_cub_liftover.sh) reused the existing minimap2 assembly-to-GRCr8 chain after validating its sequence IDs and lengths against both FASTA indexes. It tracked one-base BED records by ID and requested all chain hits, then checked strand and the base in GRCr8. The assembly `REF` and `ALT` are unchanged; on reverse hits the script compares their complements to the destination base. Holding variants in assembly coordinates avoids writing invalid GRCr8 VCF records when GRCr8 carries the assembly ALT allele.

- **279** filtered candidates in the assembly VCF and table.
- **278** mapped to one distinct autosomal position and strand in the supplied chain set; **1** did not map and remains in the VCF and table.
- Of the mapped sites, **76** are reverse-strand hits. GRCr8 matches the oriented assembly REF at 133 sites and the oriented assembly ALT at 145. None match neither.

One candidate on the mainly chr14-assigned contig `ptg000071l` mapped locally to chr18. The matching chr18 block is present in both the ratty partition PAF and the minimap2 alignment; gene overlap uses the local liftOver position, not the majority label of the contig.

The [counts](../results/BN_Lx_Cub.autosomal_liftover.tsv) are tracked in Git. The indexed assembly VCF, `candidate_calls.tsv` (positions are 1-based), and `grcr8_gene_targets.bed` are in `/lustre/isaac24/scratch/fsalehi1/out/BN_Lx_Cub_liftover_local.sUS0s8/`. These are **autosomal pilot candidates**. PAR QC remains unresolved, and these results do not cover the other 25 strains.
