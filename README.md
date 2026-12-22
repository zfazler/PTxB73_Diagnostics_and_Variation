# PT × B73 diagnostics and variation

Diagnostics of expression measurement in the B73 × Palomero Toluqueño (PT) BC1S5 RILs (leaf 3′ BRB-seq), and
structural / gene-content variation between B73 v5 and PT HiLo.

Related repositories: [b73xpt-ril-genotyping](https://github.com/zfazler/b73xpt-ril-genotyping) (dkHMM genotypes,
requant runs) and [PTxB73xBRBseq](https://github.com/zfazler/PTxB73xBRBseq) (BRB-seq pipeline, eQTL).

| Folder | What |
|---|---|
| [`pt_kmer_check/`](pt_kmer_check/README.md) | Does the RILs' PT parent match the PT HiLo assembly? Reads matching neither parent, by divergence, in PT/PT vs B73/B73 regions. |
| [`count_bias/`](count_bias/README.md) | Is the PT-lower cis bias in the counts? Genotype-split expression (PT/PT vs B73/B73 plants per gene) by divergence, and allele-agnostic counts from k-mers shared by both alleles. |
| [`eqtl_kmer/`](eqtl_kmer/README.md) | The cis/trans eQTL rerun on the allele-agnostic (shared k-mer) counts, side by side with the B73-only STARsolo counts on the same plants and scan. |
| [`eqtl_map/`](eqtl_map/README.md) | The same eQTL scan on the population's genetic map (cM): interval mapping, support intervals and hotspots per cM, next to the physical-position scan. |
| [`gene_catalog/`](gene_catalog/README.md) | Gene-content catalog: every B73 v5 and PT HiLo gene as shared, B73-only, PT-only or uncertain, from a whole-genome alignment, gene-to-genome mapping and the Pan-Zea pan-genes, checked against expression in the B73 checks and RILs. |
| [`pt_3prime_ends/`](pt_3prime_ends/README.md) | Where PT and B73 transcripts end, called from poly-A reads with each allele on its own genome, and whether different 3′ ends explain the PT-lower bias that is left. |
| `envs/` | Conda environment files. |
