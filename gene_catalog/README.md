# Gene-content catalog: B73 v5 vs PT HiLo

**Question.** Which genes are present in both parents of the B73 × PT RILs, which are present in only one, and which
cannot be called yet? A PT-only gene that looks "higher in PT carriers" in an eQTL scan may reflect gene content, not
regulation, and trans-eQTL targets should be genes that both parents have. This catalog sorts every gene of
B73 v5 (Zm00001eb.1) and PT HiLo (Zm00109aa.1) into four classes, with a confidence level, and records how each class
is represented in the count matrices.

| Class | Rule (same for both genomes; "other" = the other parent's genome) |
|---|---|
| `shared` | The gene's coding sequence aligns inside its syntenic window in the other genome over ≥ 80% of its length at ≥ 90% identity, an annotated gene sits there (the partner), and there is no second equally good copy. |
| `B73_only` / `PT_only` | Nothing aligns in the syntenic window, the window has no assembly gap, and expression does not contradict it (below). `reason` says which kind:<br>• `no_hit`: no alignment anywhere in the other genome covers ≥ 30% of the coding sequence.<br>• `paralog_elsewhere`: the only hits are paralogs elsewhere, meaning diverged copies (< 90% identity) or genes already paired one-to-one with a different gene. |
| `uncertain` | Everything else, with a reason (table below). |

| `reason` (uncertain genes) | Meaning |
|---|---|
| `no_synteny_anchor` | No synteny anchors on the gene's sequence (mostly unplaced scaffolds), so its expected position is unknown. |
| `assembly_gap` | No hit, but the expected interval contains an N run: absence can't be told from a gap in the assembly. |
| `partial` | Syntenic hit covering < 80% of the coding sequence (fragment or partial deletion). |
| `divergent` | Syntenic hit with enough coverage but identity < 90%. |
| `non_syntenic` | Good hits only outside the syntenic window, at least one of them to something other than a known paralog (a transposed or dispersed copy). |
| `multicopy` | Two or more hits as good as the syntenic one (duplication; reads would be ambiguous). |
| `unannotated_in_other` | A good syntenic hit, but no gene model there (an annotation problem, not absence). |
| `pangene_conflict` | No hit, but the pan-gene table puts a gene of the other genome in the same pan-gene. |
| `expressed_in_absent_parent` | Called one-parent from the genomes, but expressed in plants that lack it (below). |

**Confidence.** A `shared` gene is `high` when its partner is reciprocal (the partner's own syntenic partner is the
gene) or both are in the same pan-gene, else `medium`. A one-parent gene is `high` when the other genome's interval
at that locus is shorter than half the gene (the locus itself is deleted), else `medium` (the locus is there, but holds
unrelated sequence).

## Results (run of 22 Dec 2026)

**About 70% of genes are shared one-to-one; about 600 genes per genome are found in only one parent.**

![Gene-content catalog](results/gene_catalog.png)

| | B73 v5 | PT HiLo |
|---|---|---|
| shared | 27,882 (24,699 high confidence) | 26,697 (24,699 high confidence) |
| one-parent (`B73_only` / `PT_only`) | 602 (146 no hit, 456 paralog elsewhere) | 587 (110 no hit, 477 paralog elsewhere) |
| uncertain | 11,272 | 13,073 |

- Synteny is anchored on 24,671 mutual, unique gene pairs.
- The main uncertain reasons in B73 are `non_syntenic` (5,276), `multicopy` (3,107) and `unannotated_in_other`
  (1,804).
- One-parent genes are short (median coding sequence 492 bp in B73 and 726 bp in PT, against about 1,100 bp for
  shared genes). Most are not expressed in leaf. Of those that are, 12 B73-only and 19 PT-only genes pass the
  expression check and one fails.
- 309 B73-only genes are in the shared k-mer count matrix, mostly through windows shared with a paralog.
- Gene order shows 21 inverted segments covering 54.7 Mb. The largest are chr8 6.7–30.1 Mb, chr4 172.9–188.1 Mb
  (Inv4m, with PT carrying the highland arrangement), chr10 85.7–92.1 Mb and chr9 110.7–113.3 Mb.
- chr1 225–250 Mb, where the genetic map shows no recombination, is collinear between the two genomes.

![Synteny dotplot](results/synteny_dotplot.png)

All output files are in [`results/`](results/) and are described under Outputs below.

## How it works

1. **Gene sequences** (`01_genes`, `scripts/prepare_genes.py`). One representative transcript per gene: the one
   flagged `canonical_transcript=1`, else the longest CDS. Its spliced coding sequence is used for both genomes,
   because the PT annotation has no UTRs. N runs of ≥ 100 bp are recorded as assembly gaps.
2. **Whole-genome alignment** (`02_wga`, array of 10). Each PT chromosome is aligned to the same B73 chromosome with
   minimap2 `-x asm10 -c --eqx` (primary alignments only). The PT chromosome is aligned in 1 Mb pieces, which keeps
   memory low, and the coordinates are put back on the chromosome.
3. **Gene-to-genome mapping** (`03_gene_map`). Each gene's coding sequence is spliced-aligned to the whole other
   genome (minimap2 `-x splice -uf`, up to 20 hits). Each hit records:
   - coverage of the coding sequence;
   - identity (1 − gap-compressed divergence);
   - the annotated gene of the other genome that it overlaps.
4. **Synteny from gene order** (`scripts/classify_genes.py`). Anchor pairs are B73–PT gene pairs that meet all of
   these:
   - each gene's best hit is strong (≥ 80% coverage, ≥ 90% identity);
   - the best hit is unique (no second strong copy within 2% identity);
   - each gene's best hit lands on the other gene.

   Anchors off a chromosome's collinear backbone (more than 2 Mb from the running median of 21 neighbours) are
   dropped. A gene's **syntenic window** in the other genome runs between the partners of its two flanking anchors,
   ± 250 kb. Whole-genome alignment blocks are kept only where they agree with this backbone. They give a gene's exact
   interval in the other genome: its start and end mapped base by base through the block's alignment. A short
   interval for a gene with no hit means the locus itself is deleted. Runs of ≥ 4 anchors in reverse order are
   listed as inversions.

   A first version placed genes with the alignment blocks alone. Repeats in the blocks put about 8,000 genes per
   genome outside their syntenic position, so synteny is now taken from gene order.
5. **Pan-genes.** MaizeGDB Pan-Zea v4 (`pan-zea.v4.pan-genes_hash.tsv.gz`) gives each gene's pan-gene, how many
   annotations share it (core vs dispensable across maize), and whether partners share a pan-gene. If PT HiLo is not
   among the table's annotations, the report says so, and the table is used only on the B73 side.
6. **Classes** (`04_classify`, `scripts/classify_genes.py`), as above.
7. **Expression check** (`scripts/expression_check.py`). A gene missing from one parent should have almost no reads in
   plants that carry only that parent's allele:
   - `PT_only`: the 26 B73 check plants, and RILs that are B73/B73 at the gene.
   - `B73_only`: RILs that are PT/PT at the gene.

   The genotype at a gene is the dkHMM call of the nearest called B73 gene. PT genes are placed on B73 through the
   alignment. `pass` means the mean CPM in each group lacking the gene is ≤ 10% of the mean CPM in the group that has
   it. `fail` moves the gene to `uncertain` (`expressed_in_absent_parent`). Genes with < 1 mean UMI in their own group
   are `low_expression` (not testable). B73 genes use the corrected B73-only STARsolo counts. PT genes use the B73+PT
   augmented requant, which counted the PT-only gene models (its merged, unfiltered `Zea_mays_counts.txt`).
8. **Summary** (`scripts/summarize_catalog.py`): tables, figures and report.

## Folder layout

| Path | What it is |
|---|---|
| `config.sh` | All paths and settings. The only file to edit. |
| `00_setup_env.sh` | Adds minimap2 to the existing pt_kmer_check env if it is missing. No new env is built. |
| `run_all.sh` | Downloads the pan-gene table if needed; submits 01 → 02 (array) + 03 → 04. |
| `batch/` | The SLURM jobs, steps 01–04. |
| `scripts/` | The Python code. `prepare_genes.py` imports `kmerlib.py` from `pt_kmer_check/scripts`. |
| `logs/` | SLURM logs. |

## Running on Hazel

```bash
cd PTxB73_Diagnostics_and_Variation          # every command runs from the repository root
git pull
bash gene_catalog/00_setup_env.sh            # once; adds minimap2 to the pt_kmer_check env
bash gene_catalog/run_all.sh                 # 01 -> 02 (array 1-10) + 03 -> 04
```

Each step skips outputs that already exist, so a failed step can be resubmitted alone. Logs go to
`gene_catalog/logs/`. If the login node can't download the pan-gene table, put the file at the `PANGENE` path in
`config.sh`, or run with `PANGENE=none`.

Expected cost (estimates, not yet measured on Hazel):
- Step 01: under an hour.
- Step 02: under an hour per chromosome, 16 cores, 48 GB.
- Step 03: about an hour.
- Step 04: under an hour.
- Disk: about 15 GB, mostly the per-chromosome FASTAs and alignments.

## Outputs (`$GC_WORK/results/`, also `results.tar.gz`)

| File | Contents |
|---|---|
| `catalog.tsv.gz` | **The catalog.** One row per gene of each genome. Columns:<br>• `class`, `reason`, `confidence`; `class_draft` is the class before the expression check.<br>• Expected position (`proj_seq`, `proj_pos`, `anchor_dist`) and interval (`int_*`, `int_gap_bp`) in the other genome.<br>• Best and syntenic hits (`*_qcov`, `*_id`, `*_hit`); `partner`, `reciprocal`, `n_equal_copies`.<br>• Pan-gene columns.<br>• `geno_anchor`; per-group expression (`ctrl_*`, `BB_*`, `PP_*`, `het_*`); `expr_check`.<br>• `in_count_matrix`, `in_kmer_shared`, `dkhmm_called`. |
| `class_summary.tsv` | Genes per genome × class × reason × confidence. |
| `representation.tsv` | Per genome × class: genes in the count matrix, in the shared k-mer matrix, called by dkHMM, expressed. |
| `one_parent_genes.tsv` | The `B73_only` and `PT_only` genes with position, interval, pan-gene and expression. |
| `gene_catalog.png/.pdf` | The figure, in five panels:<br>• **A:** classes per genome.<br>• **B:** reasons for `uncertain`.<br>• **C:** one-parent genes along the B73 chromosomes.<br>• **D:** expression check.<br>• **E:** coverage × identity of the B73 genes' syntenic hits in PT. |
| `synteny_dotplot.png/.pdf` | Anchor gene pairs per chromosome (B73 vs PT position); inverted runs shaded red. |
| `synteny_anchors.tsv`, `inversions.tsv`, `wga_blocks.tsv` | The anchor pairs, the inverted runs, and the collinear alignment blocks. |
| `gene_catalog_report.txt` | The numbers above in text. |

## Caveats

- **"Absent" means absent from this assembly and annotation.** An assembly gap, a collapsed duplicate, or a gene
  model that was never annotated can look like absence. The `uncertain` reasons and the expression check catch the
  common cases, but not all.
- **Coding sequence only.** Genes are compared on their coding sequence, so a gene whose 3′ UTR differs between the
  parents can still be `shared`. Different 3′ ends are the subject of the PT 3′-end step.
- **Per-chromosome alignment.** Each PT chromosome is aligned only to the same B73 chromosome, so the alignment is used
  only for exact intervals. Synteny comes from the gene anchors, and moves between chromosomes show up as
  `non_syntenic` gene hits.
- **Thresholds are first-pass choices.** All of them are in `config.sh`. `catalog.tsv.gz` keeps the underlying
  coverage and identity values, so classes can be redrawn without rerunning the alignments.
- **The expression check needs expression.** Leaf-silent genes are `low_expression` and keep their genome-based
  class.
