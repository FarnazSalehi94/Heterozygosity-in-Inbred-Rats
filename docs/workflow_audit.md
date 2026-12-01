# Step 0: Input and workflow audit

## Inputs available

| Input or existing output | Nonempty / present |
| --- | ---: |
| Primary FASTA and index; coordinate IDs and lengths agree with the source primary FASTA index | 26/26 |
| Alternate FASTA and HiFi FASTQ at source | 26/26 |
| Sorted HiFi BAM and index | 26/26 |
| Assembly-coordinate DeepVariant VCF and preliminary PASS het SNP VCF | 26/26 |
| Legacy and final HMM-Flagger prediction BEDs | 26/26 |
| Legacy post-Flagger, post-segdup, and post-allele-balance VCFs | 26/26 |

Matching FASTA index names and lengths does not establish sequence identity or masking. The `BN_Lx_Cub` BAM header records minimap2 `map-hifi` against `BN_Lx_Cub.pri.fa`; it does not establish that the supplied FASTA was hard-masked. The current X/Y QC script derives candidate intervals from GRCr8 X–Y alignments, not from each strain's primary-assembly contigs. Use the candidates as anchors, not as masking coordinates or proof that every X–Y alignment is PAR.

## Segmental-duplication audit

| Script | What it currently does |
| --- | --- |
| `segdup_removal_minimap2.sh` | Uses `asm5` for self-alignment, retains PAF alignments at ≥90% identity and ≥1 kb, selects target coverage `> 1`, then lifts both masks and calls before filtering. Unmapped calls do not enter its keep list. |
| `segdup_removal.sh` | Uses FastGA/sweepga, selects coverage `> 1`, then attempts to intersect an assembly VCF with a lifted BED. |
| `step3_segdup_removal.sh` | Correctly intersects in assembly coordinates, but reads the legacy root `segdup_removal/` BED, not a corrected minimap2 mask. |

Neither available `BN_Lx_Cub` mask meets the requested coverage rule: in both BEDs the smallest reported coverage is 2. Reuse Step 3's contig-space intersection, but generate a new mask with minimap2 `asm20`. Exclude exact self-diagonal hits before counting; one qualifying off-diagonal alignment is enough to mask a base. Include both aligned copies, including intrachromosomal duplications, and verify mask/VCF contig names and interval bounds. Write new outputs separately from legacy results.

## Next run: one-strain calling pilot

1. Start with `BN_Lx_Cub`. Verify sample and assembly provenance, assign X/Y contigs, and check candidate PAR intervals against terminal X–Y homology in the assembly. Hard-mask the validated chrY PAR with `N`s without changing contig lengths. If the original BAM was aligned to an unmasked primary assembly, use it for autosomal caller concordance only; changing the FASTA for pileup cannot redirect the reads already mapped to chrY PAR. For PAR QC, use reads aligned against the masked primary assembly, retaining a callable PAR copy on X.
2. Compare PASS diploid biallelic het SNPs from DeepVariant and bcftools by exact assembly contig, position, REF and ALT. Keep support labels on the candidate set and count both concordant and discordant calls. Dipcall can add support where the alternate assembly covers the locus; absence of alternate coverage is not disagreement. Do not treat primary and alternate as phased haplotypes.
3. Scale the pilot to the other 25 strains after checking results. Reuse Flagger and apply the remaining requested filters serially, with per-strain counts and callable-base denominators that account for genomic masks and depth. Set depth limits relative to each strain's baseline; male non-PAR depth should be evaluated separately from diploid autosomal/PAR depth.

## Reporting safeguards

- Use a diploid diagnostic run for non-PAR X/Y; a haploid caller forces zero hets and cannot measure false het calls. Compare callable-base rates in X PAR and non-PAR X/Y, excluding the masked Y PAR from the denominator. A PAR with no callable bases is not an interpretable positive control; diploidy alone does not guarantee polymorphism in an inbred individual.
- Reserve “high-confidence” for calls that pass the agreed filters and caller-support rule. These are calls in the sequenced animal; they do not establish within-strain prevalence or selection. The future Nanopore analysis is separate cross-platform concordance, not a filter on these 26 strains.
- Treat earlier filter counts, rates, and gene lists in the proposal, talk, and draft as preliminary. Recompute before quoting them. Use “primary/alternate,” not “haplotype-resolved,” for this cohort; verify assembly software and version from run provenance before writing Methods. A strain-specific assembly avoids using a common reference for calling, but does not remove all mapping or allelic bias.
