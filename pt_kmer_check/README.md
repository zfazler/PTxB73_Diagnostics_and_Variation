# PT parent vs PT HiLo k-mer check

**Background.** The PT parent of this population is the same PT individual that was sequenced to build the PT HiLo
reference genome (Zm-PT-REFERENCE-HiLo-1.0). The PT alleles in the RILs should therefore match HiLo, apart from
assembly errors and residual heterozygosity in that one plant.

**Question.** In the B73 × PT eQTL scans, the share of cis effects where PT is lower rises with B73–PT divergence,
whichever reference is used (B73-only, augmented, matched windows). One explanation would be a mismatch between the
PT alleles in the RILs and the PT reference. Palomero Toluqueño is a genetically diverse highland landrace, so one
might suspect that the RILs carry PT haplotypes the HiLo assembly doesn't represent. In that case, PT-allele reads
at divergent genes would differ from *both* references, map worse and be undercounted.

**Purpose.** Because the RILs' PT parent is the HiLo individual, this check is meant to **demonstrate that the bias
is not a PT reference-genome or alignment problem**, that is, not a consequence of PT's genetic diversity as a
landrace. If the RILs' PT reads match HiLo as well as their B73 reads match B73 v5, the PT-lower bias has to come
from somewhere else (read mapping and counting at divergent 3′ ends, annotation, or real regulation).

**Test.** In each plant, at genes where dkHMM calls the plant PT/PT, count the reads that carry 31-mers found in
**neither** B73 v5 nor PT HiLo. Do the same at B73/B73 genes and in the 26 B73 check plants. Then ask whether
the PT/PT "neither" share rises with B73–HiLo divergence while the B73/B73 share stays flat.

| Result | Meaning |
|---|---|
| PT/PT neither share is flat and close to B73/B73 | **Expected result.** HiLo matches the RILs' PT parent, as it should, so the bias is not a PT reference problem. Look for it in mapping and counting instead. |
| PT/PT rises with divergence and B73/B73 stays flat | Unexpected, given the shared individual. PT sequence in the RILs differs from HiLo where B73 and HiLo differ most. Check for HiLo assembly errors at those genes and for residual heterozygosity in the PT parent. |
| Both groups rise | A shared technical cause, not the PT parent. |

## Results (run of 18 Dec 2026)

**The PT HiLo assembly matches the RILs' PT parent. The PT-lower bias is not a PT reference problem.**

![PT parent vs PT HiLo k-mer check](results/pt_kmer_check.png)

The analysis covers 16,087 genes that have a PT window and at least 20 UMIs in both PT/PT and B73/B73 plants.

- **No difference between genotypes.** In every divergence bin (panel A), PT/PT plants have the same share of
  UMIs matching neither genome as B73/B73 plants and the 26 B73 check plants. In the most divergent fifth of genes
  it is 10.7% in PT/PT and 10.8% in B73/B73; the difference has a 95% CI of −1.1 to +0.7 percentage points.
- **No rise with divergence.** The extra PT/PT slope with divergence (quasi-binomial GLM) is 0.026 log-odds per SD,
  p = 0.06. The per-gene PT/PT − B73/B73 difference doesn't correlate with divergence (Spearman ρ = −0.001; panel C).
- **No unusual plants.** Per plant, PT/PT minus B73/B73 has a median of −0.6 points, and no line stands out
  (panel D).
- **Genotype calls agree with the reads.** In PT/PT plants, reads carrying parent-specific k-mers are
  overwhelmingly PT; B73-only reads are only 2–4% (panel B).
- **The ~10% background is the same in all three groups,** so it is technical, not PT-specific. It is
  concentrated in a few genes: the top 1% of genes hold 71% of all "neither" UMIs, and the per-gene median is about
  2%.
- **The identical-3′-end bin (`div0`) is thin.** Only 30 of its 2,922 genes reach 20 UMIs in both groups, so that
  point in panel A is noisy.

All output files are in [`results/`](results/): the per-gene table `gene_summary.tsv.gz`, per-plant and
per-library summaries, the bins and tests tables, the report, and the figure as PNG and PDF.

## How it works

1. **Reference k-mers** (`batch/01_references.slurm`).
   - KMC databases of every 31-mer in each parent's genome plus its spliced transcripts. Transcripts are included
     so that splice-junction reads aren't called "neither".
   - Per gene, the B73 3′ region (spliced and genomic) and the dkHMM 3′ window projected onto HiLo
     (`projection_audit.tsv`, padded 1 kb upstream and 300 bp downstream, as in `requant/01b`).
   - **No identity filter** on the projection, so divergent genes are kept.
   - **Divergence (`kmer_div`)**: the share of the B73 500-bp window's 31-mers missing from the PT window.
     0 means an identical 3′ end. `1 - projection identity` is also kept.
2. **Parent k-mer sets** (`batch/02_parent_kmers.slurm`).
   - Each parent's KMC database is dumped and stored as a sorted array: about 0.8 billion 31-mers, roughly 6.6 GB
     each.
3. **Classify reads** (`batch/03_classify.slurm`, an array job).
   - Each read is cut at its poly-A tail, then assigned to a gene through a gene-specific k-mer index built from
     the B73 and PT windows. No alignment is used, so reads too divergent for STAR are still counted.
   - Each read k-mer is looked up in both parents: B73-only, PT-only, both, or neither.
   - **Error filter.** One sequencing error makes up to 31 "neither" k-mers, and at this sequencing depth the same
     error recurs many times across the data set. A neither k-mer therefore counts only if at least `MIN_MOL` (2)
     distinct molecules (gene × UMI) in the same library carry it. A real difference from both references is on
     every molecule of that allele, while a random error is on one molecule. PCR duplicates share a UMI, so they
     can't support each other.
   - Reads are classified as `neither` (at least 5 supported neither k-mers), `pt`, `b73`, `mixed` or `shared`.
     `neither_any` gives the unfiltered count alongside.
   - Counts are kept both as raw reads and deduplicated by UMI.
4. **Merge and analyze** (`batch/04_merge_analyze.slurm`).
   - Counts are summed per gene by the plant's dkHMM call at that gene (from `individual_call.tsv.gz`): PT/PT,
     B73/B73, het, or B73 check plant.
   - The analysis then runs on the summed table.

## Folder layout

| Path | What it is |
|---|---|
| `config.sh` | All paths and settings. The only file to edit. |
| `00_setup_env.sh` | Builds the conda env (run once). |
| `run_all.sh` | Submits the four batch jobs as a chain. |
| `batch/` | The SLURM jobs, steps 01-04. |
| `scripts/` | The Python code the jobs call. `analyze_pt_kmer_check.py` can also be run on its own. |
| `logs/` | SLURM logs. |

## Running on Hazel

Set the paths in `config.sh` first; it is the only file to edit.

```bash
git clone https://github.com/zfazler/PTxB73_Diagnostics_and_Variation.git
cd PTxB73_Diagnostics_and_Variation           # every command runs from here
bash pt_kmer_check/00_setup_env.sh            # once: conda env with KMC 3.2.4 + Python packages
bash pt_kmer_check/run_all.sh                 # submits 01 -> 02 -> 03 (array) -> 04 with dependencies
# quick first pass, 500k reads per library in step 3:
MAX_READS=500000 bash pt_kmer_check/run_all.sh
```

You can also submit the jobs one at a time: `sbatch pt_kmer_check/batch/01_references.slurm`, and so on. Step 3 needs
`--array=1-N`; `run_all.sh` prints N. Each step skips outputs that already exist, so a failed step can simply be
resubmitted. Logs go to `pt_kmer_check/logs/`.

Expected cost (estimates, not measured on Hazel):
- Step 1: under 10 minutes on Hazel.
- Step 2: under 1 h. It writes a temporary 30 GB text dump per parent.
- Step 3: each task holds both parent sets in memory (about 15 GB) and requests 48 GB.
- Peak disk: about 60 GB in `$WORK`.

## Outputs

Step 04 writes these to `$WORK/results/` (also packed as `$WORK/results.tar.gz`):

| File | Contents |
|---|---|
| `gene_summary.tsv.gz` | **The main table.** One row per gene: divergence (`kmer_div`, `identity`, `div_bin`); then for each group (`PP` = PT/PT, `BB` = B73/B73, `ctrl` = B73 checks, `het`): `n_units`, `n_units_neither`, `reads_*` and `umis_*` by class (`shared b73 pt mixed neither neither_any total`), and `kmers_*`. |
| `unit_summary.tsv` | UMIs by class per plant, genotype group and divergence bin. Shows whether some lines' PT segments differ more from HiLo than others, which would point to residual heterozygosity in the PT parent. |
| `library_summary.tsv` | Read accounting per library: reads, reads assigned to genes, and ambiguous reads. |
| `pt_kmer_check.png/.pdf`, `_bins.tsv`, `_tests.tsv`, `_report.txt` | The analysis below. |

## Analysis

```bash
python pt_kmer_check/scripts/analyze_pt_kmer_check.py gene_summary.tsv.gz --units unit_summary.tsv --out results/
# options: --div identity (1 - projection identity instead of kmer_div), --min-umis 20, --nbins 5
```

The script needs numpy, pandas, scipy and matplotlib; statsmodels is optional and adds the GLM. It runs on a laptop.

Genes enter the analysis when they have a PT window and at least `--min-umis` UMIs in both PT/PT and B73/B73
plants. They are binned as `div0` (identical 3′ end) plus quantile bins of divergence.

The script reports:
- The neither share per bin and group, with 95% bootstrap CIs over genes (panel A).
- The read-class mix in PT/PT plants (panel B).
- The per-gene PT/PT − B73/B73 excess against divergence (panel C).
- Per-plant neither shares (panel D).
- Spearman correlations, and a quasi-binomial GLM `neither ~ group × divergence`. The **key test** is the extra
  PT/PT slope.

## Caveats

- **The B73/B73 group is the baseline, not zero.** Leftover adapter sequence, RNA editing, and differences between
  B73 v5 and the lab's B73 seed stock all add "neither" reads in every group.
- **Unannotated PT splice junctions and PT-specific poly-A sites** also count as "neither". Both are real
  differences from HiLo, but they aren't base-level divergence. A 3′-end or junction effect would show as a step at
  the highest-divergence genes rather than a smooth rise.
- **Genes without a projected PT window**, and k-mers shared by several genes (paralogs), are left out.
