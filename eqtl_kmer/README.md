# eQTL rerun on allele-agnostic (shared k-mer) counts

**Question.** The earlier B73 × PT cis/trans eQTL scans found that most cis-eGenes had a lower PT allele, and that
this share rose with B73–PT 3′ divergence. [`count_bias/`](../count_bias/README.md) showed that this is a counting
artifact: B73-only counts lose PT reads at divergent genes, while counts from k-mers that both alleles share are
flat across divergence. What do the cis and trans results look like when the same scan is run on the shared k-mer
counts?

**Design.** The same scan runs on two count matrices, with the same plants, genotypes, covariates and expression
processing. Only the read counting differs.

| Run | Counts |
|---|---|
| `star_b73` | The original STARsolo counts on B73 v5 alone, re-merged with the corrected barcode maps. This is the baseline: the counts behind the original eQTL. |
| `kmer_shared` | Allele-agnostic counts from `count_bias` (`counts_shared.tsv.gz`), plus the NIL and NIL-DH libraries counted the same way here (step 01). |

The scan is the original one, `PTxB73xBRBseq/scripts/08b_eqtl_scan.py`, run unchanged:
- Model: y = session + PT dosage + u, with u from LOCO kinship (EMMAX-style variance ratio).
- Markers: 1-Mb PT-dosage bins from the dkHMM VCF.
- cis: markers within 1.5 Mb of the gene. Gene-level Bonferroni, then BH FDR 0.05.
- trans: other chromosomes, or the same chromosome > 10 Mb away and r² < 0.1 with the gene's locus. Beta-fitted
  genome-wide null, BH FDR 0.05.
- Hotspots: Poisson excess of trans peaks per marker.

## Results (run of 22 Dec 2026)

**Shared k-mer counts remove most of the PT-lower cis bias.**

![eQTL on star_b73 vs kmer_shared counts](results/eqtl_compare.png)

On the 13,112 genes tested in both runs (318 plants):

| Run | PT-lower share of cis-eGenes | div0 → top divergence bin | Spearman ρ, effect vs divergence |
|---|---|---|---|
| `star_b73` | 66.5% | 46.0% → 78.2% | −0.24 |
| `kmer_shared` | 52.9% | 47.0% → 53.5% | −0.03 |
| `star_aug` | 74.9% | 44.8% → 84.0% | −0.31 |
| `star_matched` | 76.2% | 44.7% → 82.9% | −0.27 |

- Per-gene cis effects agree well between `star_b73` and `kmer_shared` (r 0.86). They differ mainly in the most
  divergent genes, where the k-mer effect is less PT-lower (+0.15 log2 in the top bin, 0 at identical ends).
- 6,750 cis-eGenes are found by both runs. Of the 1,338 found only on `star_b73`, 89% are PT-lower.
- A small residual remains: 52.7% PT-lower on all 14,566 `kmer_shared` genes (binomial p 8e-7).
- Of the 15,302 `star_b73` genes, 866 lack a PT window or shared k-mers and drop out of `kmer_shared`. They are the
  most biased in `star_b73` (76–78% PT-lower).
- Trans: 545 peaks and 13 hotspots on `kmer_shared` vs 376 and 5 on `star_b73`. The chr1:218 and chr1:257
  hotspots are found in every run.

Files: `comparison_report.txt` (all numbers), `eqtl_compare.png/.pdf`, `cis_genes_compared.tsv.gz` (per-gene
effects in both runs), `gene_accounting.tsv` (why each gene is or isn't in each run), the per-bin and test tables,
the trans and hotspot comparisons, `plants_used.tsv`, `build_report.txt`, and each run's own
`cis_eqtl.tsv`, `trans_eqtl.tsv`, `hotspots.tsv` and `summary.txt` in `kmer_shared/` and `star_b73/`.

## How it works

**Expression processing** (`scripts/build_inputs.py`). The original R steps (`06_export_plant_matrices.R` and
`08a_eqtl_build_inputs.py`), redone in Python because edgeR is not in the Hazel env:
1. Normalization plants: the QC-passed plants in the sample key (`plant_metadata_corrected.csv`, all classes) that
   are present in both matrices.
2. Gene filter: edgeR `filterByExpr(design = ~ 0 + class, min.count = 10)`.
3. TMM normalization, then log2-CPM with prior count 2.
4. M5 nuisance terms (session + plate + row + natural spline of column, 3 df) removed as limma
   `removeBatchEffect`, keeping class.
5. Scan plants: `eqtl_include == 1` (genotyped RILs, NILs and NIL-DHs, minus B73 checks, low-UMI libraries and the
   four lines that disagree with SNP capture). Rank inverse-normal transform per gene.
6. Genotypes, kinship and session covariates exactly as in `08a`.

On simulated data, steps 2–4 match edgeR 4.10 / limma 3.68 to machine precision. Step 02 also compares the
`star_b73` matrix with the original R output when that is available (`ORIG_ML` in `config.sh`).

**Joining plants.** Count columns are matched to plants by `geno_plant_id` (the dkHMM `unit_id`) for the k-mer
matrix and by expression `sample_id` for the STARsolo matrix. The two IDs differ on plate 3, where the sample IDs
run in reverse, so they are never mixed. `line_corrected` holds the true line, including the two relabels.

**Comparison** (`scripts/compare_runs.py`):
- **Divergence bins.** Genes tested in both runs that have a projected PT window, binned as in count_bias:
  `div0` (identical 3′ end), then quintiles of `kmer_div`.
- **Per bin:** cis-eGenes, the PT-lower share of cis-eGenes (50% without bias) with a 95% CI, and the median cis
  effect.
- **Tests:** Spearman of the cis effect on divergence, and a Fisher test of the PT-lower share in the top bin vs
  `div0`.
- **Agreement:** per-gene effects side by side, and which cis-eGenes are found by both runs or by only one.
- **Trans:** peaks and hotspots in each run.
- **Gene accounting:** which baseline genes are not tested in the k-mer run, and why:

| Reason | Meaning |
|---|---|
| `no_pt_window` | The gene's 3′ window has no projection onto PT HiLo, so it has no shared k-mers. |
| `no_shared_kmers` | It has a PT window, but no 31-mer is identical in both alleles. |
| `low_expression` | It has shared k-mers, but the shared counts fail the expression filter. |
| `no_kmers` | No B73 k-mers are left: all of them are shared with another gene. |

Earlier scans listed in `EXTRA_EQTL` (by default the two B73 + PT requant scans, augmented GTF and matched windows)
are shown next to the two runs, on whichever of the common genes they tested. Their plants and processing may differ
slightly, so they are context rather than a controlled comparison.

## Folder layout

| Path | What it is |
|---|---|
| `config.sh` | All paths and settings, and the only file to edit. It reads `count_bias/config.sh` first, so the env, the dkHMM export and the k-mer settings are shared. |
| `00_setup_env.sh` | Checks the env (the pt_kmer_check env), clones PTxB73xBRBseq at a pinned commit for the scan script, and lists every input as found or MISSING. |
| `run_all.sh` | Submits 01 (array) → 02 → 03 (array of 2) → 04. |
| `batch/` | SLURM jobs 01–04. |
| `scripts/` | Python code. |
| `logs/` | SLURM logs. |

## Running on Hazel

```bash
cd PTxB73_Diagnostics_and_Variation          # every command runs from the repository root
git pull
bash eqtl_kmer/00_setup_env.sh               # once: env check, scan script, input check
bash eqtl_kmer/run_all.sh                    # 01 -> 02 -> 03 -> 04
SKIP_EXTRA=1 bash eqtl_kmer/run_all.sh       # RILs only (no NIL / NIL-DH counting)
```

Each step can be resubmitted on its own. Step 01 skips libraries that are already counted. Logs go to
`eqtl_kmer/logs/`.

Expected cost (estimates):
- Step 01: tens of minutes per array task (about 50 libraries, 10 per task).
- Step 02: under 30 minutes.
- Step 03: 1–3 hours per matrix.
- Step 04: minutes.
- Disk: about 2 GB, mostly the scan matrices (`scan_*.npy`).

## Outputs (`$EQ_WORK`)

A permanent copy of `counts_extra/`, `extra_libraries.tsv`, `inputs/` and `matrices/` from the 22 Dec 2026 run is at `/rsstu/users/r/rrellan/CERCA-Cold/ptxb73_diagnostics_archive_2026-12/eqtl_kmer/` (the `/share` copy is purged after 30 days). `scans/` was not kept; step 02 rebuilds it in a few minutes.

| Path | Contents |
|---|---|
| `matrices/counts_shared_plus.tsv.gz` | The shared k-mer matrix with the NIL and NIL-DH libraries added. |
| `inputs/<run>/` | `eqtl_inputs.npz`, `markers.tsv`, `gene_filter.tsv`, `plant_log2CPM_M5_adjusted.tsv.gz`. |
| `inputs/build_report.txt`, `plants_used.tsv` | Plants and genes per run, and the check against the original R output. |
| `scans/<run>/` | Scan output: `cis_eqtl.tsv`, `trans_eqtl.tsv`, `hotspots.tsv`, `summary.txt`, `scan_*.npy`. |
| `results/` | `comparison_report.txt`, `eqtl_compare.png/.pdf`, `cis_by_bin.tsv`, `cis_tests.tsv`, `cis_calls_by_bin.tsv`, `cis_genes_compared.tsv.gz`, `gene_accounting.tsv`, `trans_compared.tsv`, `hotspots_compared.tsv`, and each run's scan tables. |
| `results.tar.gz` | `results/`, packed for copying off Hazel. |

Figure panels:
- **A:** PT-lower share of cis-eGenes by divergence bin.
- **B:** median cis effect by bin.
- **C:** cis-eGenes per bin.
- **D:** per-gene cis effect, k-mer vs baseline.
- **E:** trans peaks along the genome.
- **F:** baseline genes in the k-mer run, by reason.

## Caveats

- **Fewer genes.** Genes without a projected PT window or without shared k-mers can't be counted
  allele-agnostically. `gene_accounting.tsv` lists them with their baseline results. Genes that are absent from
  PT, or very divergent, need the PT 3′-end and gene-content work.
- **Lower counts at divergent genes.** Shared counting drops reads from both alleles alike. The effect estimates
  stay fair, but power falls as `shared_frac` falls, so fewer cis-eGenes in the top bins is expected even without
  bias.
- **3′ ends outside the window** are not fixed by this. If PT transcripts end elsewhere, their reads fall outside the
  shared sequence for both counting methods.
- **Library source.** The k-mer counts come from the genotyping demultiplex (per-library clean FASTQs), and the
  STARsolo counts from the expression pipeline. Both cover the same wells, but read filtering differs.
