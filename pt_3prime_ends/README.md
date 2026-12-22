# PT and B73 3′ ends from BRB-seq reads

**Question.** Counting reads by k-mers that both alleles share removed most of the PT-lower cis bias
([`eqtl_kmer/`](../eqtl_kmer/README.md)), but 52.7% of cis-eGenes are still PT-lower, where 50% is expected. All
counting so far looks for PT reads where the *B73* 3′ end projects onto PT. The PT annotation has no UTRs, so nobody has
checked where PT transcripts really end. Do some end elsewhere, and does that explain what is left of the bias?

**Design.** 3′ ends are called from the reads themselves, and each allele is read on its own genome:

| Group | Plants (genotype at the gene, from dkHMM) | Genome |
|---|---|---|
| `PP` | RILs that are PT/PT | PT HiLo |
| `BB` | RILs that are B73/B73 | B73 v5 |
| `ctrl` | the B73 checks | B73 v5 |

No read has to align across B73–PT differences, so reference bias cannot create a shift. `ctrl` vs `BB` compares B73 with
B73 and gives the false-positive rate.

| Result | Meaning |
|---|---|
| The PT-lower excess sits in genes that lose PT molecules, and genes with balanced capture are at 50% | **3′ ends explain the residual.** Count over the data-driven ends. |
| The excess is just as large in genes with the same end and balanced capture, and in the own-genome counts | Not a 3′-end effect. A real PT-lower tendency, or another cause, is left. |
| Own-genome counts are at 50%, but end classes and capture do not separate the genes | Technical, but not from 3′ ends (for example read mapping). |

## How it works

1. **Loci** (`01_loci`, `make_loci.py`). Every B73 gene gets the same wide locus in both genomes: from the start of its
   coding sequence to at least 5 kb past the stop codon, or up to the next gene on the same strand. The PT copy is found
   by the gene's coding sequence (from `gene_catalog` step 03) next to its projected 3′ window. Genes without a projected
   window can be placed this way too. The two loci are aligned (minimap2), so any position can be moved between genomes.
2. **PT alignment** (`02_star_index`, `03_align`). The trimmed pools are aligned to PT HiLo alone, with the settings of
   the B73-only STARsolo run. The existing B73-only BAMs are reused for B73.
3. **Where molecules end** (`04_collect`, `collect_ends.py`). Reads that run into the poly-A tail end in ≥ 8 A's that do
   not match the genome, which marks the exact end of the transcript. One molecule = plant × gene × UMI. The raw barcode and
   UMI tags are used, so that reads inside and outside annotated genes are treated the same way.
4. **3′ end calls** (`05_call_ends`, `call_ends.py`).
   - Poly-A sites within 24 bp are one site.
   - Sites followed by A-rich sequence in either genome are dropped, since oligo-dT can prime there.
   - Sites past the annotated end are accepted in steps of at most 1.5 kb.
   - Genes need ≥ 20 tail molecules in both groups. Each is put in a class:

   | Class | Meaning |
   |---|---|
   | `same_end` | Same main site, or no clear change |
   | `usage_shift` | PT prefers another site that B73 also uses (≥ 10%) |
   | `new_site` | The PT main site is hardly used in B73, though the sequence is there |
   | `novel_sequence` | The main site lies in sequence that the other genome lacks at that locus |

   A changed end needs a different main site, a total variation distance ≥ 0.2 between the site-use profiles, and
   FDR < 0.05.
5. **Counts on matched regions** (`06_count`, `count_regions.py`). The region runs from the coding start to the furthest
   accepted end of either allele, at the matching base in both genomes. For each gene the step also records the
   **capture** of the earlier methods: what share of the gene's molecules the shared k-mers, the B73 k-mers and the
   padded 3′ window can see. The capture ratio PT/B73 is the bias a method must have at that gene.
6. **Tests** (`07_compare`, `compare_ends.py`).
   - End classes and capture ratios by divergence bin.
   - PT-lower share of cis-eGenes by end class and by capture.
   - PT/PT vs B73/B73 on own-genome counts vs the k-mer and STARsolo counts, on the same genes.
   - The genes that had no PT window or no shared k-mers.

## Folder layout

| Path | What it is |
|---|---|
| `config.sh` | All paths and settings, and the only file to edit. It reads `eqtl_kmer/config.sh` first, so earlier outputs are shared. |
| `00_setup_env.sh` | Checks the existing envs and lists every input as found or MISSING. Nothing is installed. |
| `run_all.sh` | Submits 01 → 07. |
| `batch/` | SLURM jobs 01–07. |
| `scripts/` | Python code. |
| `results/` | Figures, reports and tables of the final run, copied here by step 07. |
| `logs/` | SLURM logs. |

## Running on Hazel

```bash
cd PTxB73_Diagnostics_and_Variation          # every command runs from the repository root
git pull
bash pt_3prime_ends/00_setup_env.sh          # checks only
bash pt_3prime_ends/run_all.sh               # 01 -> 07
START=05 bash pt_3prime_ends/run_all.sh      # restart the chain at a step
```

The chain uses at most 12 cores at once. `ALIGN_JOBS=2` runs two alignments at a time (24 cores), and `COUNT_JOBS=1`
runs steps 04 and 06 one task at a time (4 cores). Finished alignments and
collections are skipped on a rerun. After changing `TAIL_MIN`, delete `$TE_WORK/collected` first.

Expected cost (estimates, not yet measured on Hazel):
- Step 03: 2–6 hours per pool, one at a time, so up to a day.
- Steps 04 and 06: up to a few hours per task.
- Other steps: under an hour or two each.
- Disk: about 150 GB of scratch, nearly all in `star_pt/` and `ref/STAR_PT/`. Both can be deleted once the results are final.

## Outputs (`$TE_WORK/results/`, packed in `$TE_WORK/pt_3prime_ends_results.tar.gz`)

| File | Contents |
|---|---|
| `call_ends_report.txt`, `ends_report.txt` | The numbers in text. |
| `pt_3prime_ends.png/.pdf` | **A:** size of the 3′ end shifts, with the null. **B:** end classes by divergence. **C:** capture ratio by method. **D:** PT-lower share by end class and capture. **E, F:** own-genome vs earlier counts on the same genes. |
| `ends.tsv.gz` | One row per gene: main sites, `shift_bp` (positive = longer in PT), class, the same for the null, and the counting region ends. Positions are bp from the stop codon. |
| `sites.tsv.gz` | Every poly-A site with its use per group. |
| `B73_3prime_ends.bed`, `PT_3prime_ends.bed` | Accepted 3′ ends in genome coordinates, for a browser or a new counting annotation. |
| `gene_table.tsv.gz` | Everything per gene: class, capture, eQTL effects, genotype-split differences. |
| `class_by_bin.tsv`, `capture_by_bin.tsv`, `ptlower_by_group.tsv`, `split_by_bin.tsv`, `uncounted_genes.tsv` | The tables behind the report. |

`$TE_WORK/matrices/counts_own_genome.tsv.gz` holds the own-genome counts, genes × plants. It stays on
scratch, where files are deleted after 30 days, so copy it to permanent storage.

## Caveats

- **Expressed genes only.** Few reads reach the poly-A tail, so low-expressed genes stay `not_called`. The capture and
  own-genome tests do not need tail reads and cover more genes.
- **Capture and k-mer effects share reads.** Counting noise alone ties them together a little. The balanced group and the
  own-genome comparison are the safer tests.
- **Own-genome counts compare two alignments.** A gene with a close paralog in only one assembly loses reads in that
  genome alone, because only uniquely mapped reads count.
- **Het plants** are counted on B73 in the own-genome matrix. It is made for PT/PT vs B73/B73, not for an eQTL scan yet.
- **Far 3′ ends** more than 1.5 kb past the last known end are not linked to the gene.
- **Leaf tissue under cold.** Other tissues may use other ends.
