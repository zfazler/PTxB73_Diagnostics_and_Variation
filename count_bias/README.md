# Count bias: genotype-split and allele-agnostic counts

**Question.** In the B73 × PT eQTL scans, the share of cis effects where the PT allele is lower rises with B73–PT
divergence. That is the signature of a counting bias: reads from divergent PT alleles map or count worse and look
under-expressed. Is the bias in the counts, and does counting only sequence that both alleles share remove it?

**Two parts, same reads.**

1. **Genotype split** (`batch/00_split_existing.slurm`). For every gene, compare expression in plants that dkHMM
   calls PT/PT *at that gene* with plants it calls B73/B73, using the existing UMI matrices. Each RIL is PT/PT at
   some genes and B73/B73 at others, so both groups come from the same libraries. True cis effects go both ways,
   so the median PT/PT − B73/B73 difference should be about 0 at every level of divergence. A counting bias makes
   it fall as divergence rises.
2. **Allele-agnostic counts** (`batch/01`–`03`). Recount every library, placing reads on genes only by 31-mers that
   are **identical in the B73 v5 3′ region and in its projected PT HiLo window**. A read from either allele at the
   same position carries the same shared k-mers, so both alleles are counted the same way. If the bias flattens in
   this matrix, it was technical, and `counts_shared.tsv.gz` becomes the expression matrix for the eQTL rerun.

| Result | Meaning |
|---|---|
| Existing matrices fall with divergence; `kmer_shared` is flat | **The bias is technical** (mapping/counting). Use the shared-k-mer matrix. |
| `kmer_shared` falls as much as the existing matrices | Not a counting artifact of allele sequence. Look at 3′-end differences (PT transcripts ending elsewhere) or real regulation. |
| `kmer_b73` falls, `kmer_pt` rises by a similar amount | Expected reference effect, a built-in positive control: each single-allele reference favours its own allele. |
| Panel D (B73/B73 RILs vs B73 checks) moves with divergence | Something other than the allele at the gene differs between groups; treat all results with care. |

## Results (run of 18 Dec 2026)

**The PT-lower bias is a counting artifact. Allele-agnostic (shared k-mer) counting removes it.**

![Count bias by divergence, all five count tables](results/all_tables/count_bias.png)

On the 6,488 divergent genes that every table covers (PT/PT vs B73/B73 RILs; `results/all_tables/`):

| Count table | Median log2FC PT/PT vs B73/B73 | PT-lower share of genes with a genotype effect | div0 → top bin | Spearman ρ with divergence |
|---|---|---|---|---|
| `star_b73` (B73-only STARsolo, re-merged with the corrected barcode maps) | −0.102 | 65.9% | +0.001 → −0.259 | −0.19 |
| `star_aug` (augmented requant) | −0.203 | 69.7% | −0.164 → −0.293 | −0.12 |
| `star_matched` (matched-window requant) | −0.223 | 71.7% | −0.064 → −0.252 | −0.07 |
| `kmer_b73` (B73 k-mers only) | −0.089 | 64.6% | +0.008 → −0.235 | −0.17 |
| `kmer_shared` (k-mers shared by both parents) | −0.003 | 50.5% | +0.010 → −0.012 | −0.01 (p 0.29) |

- The B73-only counts are unbiased where the 3′ ends are identical and grow more PT-lower with divergence.
  Counting only B73 k-mers reproduces this, so it is the allele sequence that is being counted against.
- Both STAR requants add an offset of about −0.1 to −0.2 even at identical 3′ ends.
- The 48 genes the requant gives no PT copy are badly undercounted in the requants (median −4.0); shared k-mers
  bring them to −0.10.

Folders: `all_tables/` is the five-table comparison above; `existing/` compares the three STAR tables alone on
their 7,298 common genes; `kmer_modes/` compares the four k-mer modes on 9,487 genes. Each has the figure
(`count_bias.png/.pdf`, `count_bias_by_copy.png/.pdf`), the report, bins, tests and per-gene tables.
`gene_info.tsv` holds per-gene k-mer counts and divergence; `library_summary.tsv` the per-library read and UMI
counts; `count_bias_tables.pdf` is a printable summary.

## How it works

**Part 1: genotype split** (`scripts/genotype_split.py`, `scripts/compare_bias.py`)
- Plants are joined to dkHMM units through `plant_metadata.csv` (the eqtl_01 rule: plate-3 expression SID *n* is
  genotype SID 481 − *n*). B73 check plants (`class == b73`) form the `ctrl` group.
- Each plant's group at a gene comes from `individual_call.tsv.gz`: PT/PT (2), B73/B73 (0), het (1); uncertain
  calls (−1) are left out.
- Size factors use the median of ratios over genes whose 3′ end is identical in B73 and HiLo (`kmer_div = 0`). A
  loss of PT reads at divergent genes therefore can't shift them. Expression is log2((UMIs + 0.5) / size factor).
- Per gene: `log2fc_PP_BB` (PT/PT − B73/B73) with a Welch t-test, and `log2fc_BB_ctrl` (B73/B73 RILs − B73 checks).

**Part 2: allele-agnostic counts** (`scripts/build_shared_index.py`, `count_reads.py`, `merge_counts.py`)
- Per-gene 3′ sequences come from `gene_windows.fa`, which pt_kmer_check step 01 writes. They are reused from
  `$PTK_WORK/ref` when present; otherwise step 01 here builds them with the same script. For each gene:
  - B73 allele: the last 1,500 exonic bp, spliced and genomic, plus 300 bp downstream.
  - PT allele: the dkHMM 3′ window projected onto HiLo, padded 1 kb upstream and 300 bp downstream.
  - No identity filter.
- Each k-mer is flagged as B73, PT or shared (in both). k-mers in more than one gene, and poly-A k-mers, are
  dropped.
- Reads are cut at their poly-A tail, then placed on a gene in **four modes from one pass**:
  - `shared`: the allele-agnostic counts.
  - `b73`: B73 k-mers only, as a B73-only reference would count.
  - `pt`: PT k-mers only.
  - `union`: either allele.

  In each mode a read needs at least 5 hits on its gene and at least 80% of its hits in that mode. UMIs are
  deduplicated per gene.
- `kmer_b73` and `kmer_pt` are the positive controls: on the same reads they should show the bias in opposite
  directions.

**Comparison.** `compare_bias.py` bins genes by `kmer_div`: `div0` (identical 3′ end) and then quintiles. It uses the
same genes and the same bin edges for every count table. For each table and bin it reports:
- the median `log2fc_PP_BB` with a bootstrap CI;
- the PT-lower share among genes with a genotype effect (FDR < 0.05), which is the eQTL quantity, 50% without bias;
- the per-gene change against the reference table;
- the B73/B73-vs-checks control.

Tests are the Spearman correlation and the OLS slope of `log2fc_PP_BB` on divergence, with a bootstrap CI.

**Split by PT copy in the requant.** The B73 + PT requant (b73xpt-ril-genotyping `requant/01b`, `03`, `06`) made a PT
feature only for genes whose 3′ window projected onto HiLo with identity ≥ 0.90 and coverage ≥ 0.50. Genes below
that were counted on the B73 model alone, so their PT reads, which align better to the unannotated PT locus, can be
lost. `bias_by_copy.tsv` and `count_bias_by_copy.png` repeat the comparison in three groups:
- `pt_copy`: genes that got a PT copy.
- `no_pt_copy`: genes with a PT window below the threshold.
- `no_pt_window`: genes with no usable projection, summarized over all of them, since they have no divergence value.

If the requant's PT-lower excess sits mainly in `no_pt_copy` and `no_pt_window`, the identity filter is the cause.
The threshold can be changed with `--copy-min-id` and `--copy-min-cov`.

## Folder layout

| Path | What it is |
|---|---|
| `config.sh` | All paths and settings. The only file to edit. |
| `00_setup_env.sh` | Checks the conda env. It is the same env as pt_kmer_check, so nothing new is built if that exists. |
| `run_all.sh` | Submits 00 at once (if gene windows exist), and 01 → 02 (array) → 03. |
| `batch/` | The SLURM jobs, steps 00–03. |
| `scripts/` | The Python code. It imports `kmerlib.py` from `pt_kmer_check/scripts`. |
| `logs/` | SLURM logs. |

## Running on Hazel

Check the paths in `config.sh` first, especially `EXISTING`: the UMI matrices to split. Each can be an ML_export
`plant_counts_raw_UMI.csv.gz` (with `plant_metadata.csv` in the same folder) or the merged
`data/processed/Zea_mays_counts.txt` from `04_merge_pools.R`, which needs no edgeR. With the second, B73 checks are
taken from `units.tsv`.

```bash
cd PTxB73_Diagnostics_and_Variation          # every command runs from the repository root
git pull
bash count_bias/00_setup_env.sh              # once; reuses the pt_kmer_check env
bash count_bias/run_all.sh                   # 00 now; 01 -> 02 (array) -> 03
ONLY_EXISTING=1 bash count_bias/run_all.sh   # part 1 only (minutes)
MAX_READS=500000 bash count_bias/run_all.sh  # quick first pass of part 2
```

Each step skips outputs that already exist, so a failed step can be resubmitted. Logs go to `count_bias/logs/`.

Expected cost (estimates, not measured on Hazel):
- Step 00: minutes.
- Step 01: under an hour when the gene windows are reused. The index build needs tens of GB; the job asks for 96 GB.
- Step 02: tens of minutes per array task.
- Step 03: minutes.
- Disk: a few GB.

Part 1 needs only the count matrices, the dkHMM export and `gene_windows.tsv`, so it also runs on a laptop:

```bash
python count_bias/scripts/genotype_split.py --counts plant_counts_raw_UMI.csv.gz \
  --export results/export --windows gene_windows.tsv --name star_b73 --out split/star_b73.genes.tsv.gz
python count_bias/scripts/compare_bias.py star_b73=split/star_b73.genes.tsv.gz [other=...] --out results/
```

## Outputs (`$WORK`)

A permanent copy of `matrices/` from the 18 Dec 2026 run is at `/rsstu/users/r/rrellan/CERCA-Cold/ptxb73_diagnostics_archive_2026-12/count_bias/matrices/` (the `/share` copy is purged after 30 days). The B73-only re-merge and the augmented and matched requant counts it read are archived there too, under `PTxB73xBRBseq_b73only/`, `PTxB73xBRBseq_b73pt_aug/` and `PTxB73xBRBseq_b73pt_matched/` (`data/processed/`).

| Path | Contents |
|---|---|
| `matrices/counts_shared.tsv.gz` | **The allele-agnostic matrix.** Genes × dkHMM units (the genotype plant IDs that eqtl_01 joins to), UMIs. Genes without a PT window are left out. |
| `matrices/counts_{b73,pt,union}.tsv.gz` | The same reads counted in the other modes. |
| `results/gene_info.tsv` | Per gene: B73, PT and shared k-mer counts, `shared_frac`, divergence, and total UMIs per mode. |
| `results/library_summary.tsv` | Reads and UMIs per library in each mode. |
| `split/<table>.genes.tsv.gz` | Per-gene genotype split of each count table. |
| `results/existing/` | Part 1: the existing matrices side by side. |
| `results/kmer_modes/` | The four k-mer modes on the same reads (reference: `kmer_b73`). |
| `results/all_tables/` | Existing matrices plus `kmer_b73` and `kmer_shared` (reference: the first `EXISTING` entry). |

Each results folder has `count_bias.png/.pdf`, `count_bias_report.txt`, `bias_bins.tsv`, `bias_tests.tsv`,
`bias_genes.tsv.gz`, and the PT-copy split in `bias_by_copy.tsv` and `count_bias_by_copy.png/.pdf`. The figure panels are:
- **A:** median `log2fc_PP_BB` by divergence bin.
- **B:** PT-lower share among genes with a genotype effect.
- **C:** per-gene change against the reference table.
- **D:** the B73/B73-vs-checks control.

## Caveats

- **Shared counting drops reads, symmetrically.** At very divergent genes few shared k-mers remain, so both alleles
  lose reads. The fold change stays fair, but the counts are lower. `shared_frac` in `gene_info.tsv` shows how much
  of each gene is countable.
- **Different 3′ ends are not fixed by this.** If PT transcripts end somewhere else (a different poly-A site or a
  longer UTR), PT reads fall outside the shared sequence. That is a real structural difference. It is the subject
  of the PT 3′-end step, not a counting artifact.
- **Genes without a projected PT window are not in the shared matrix**, and k-mers shared by several genes
  (paralogs) are not used.
- **Only plants in the dkHMM export are in the k-mer matrices.** The existing matrices may contain more plants. The
  genotype split uses only plants with a genotype call.
- **Homozygous groups include trans effects of the whole region**, not only cis effects. Those go both ways and
  don't depend on 3′ divergence, so they widen the spread without shifting the median.
