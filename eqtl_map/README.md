# eQTL scan on the B73 × PT genetic map

**Question.** The eQTL scan in [`eqtl_kmer/`](../eqtl_kmer/README.md) places markers, windows and hotspots by physical
position (1-Mb bins). Recombination is very uneven along maize chromosomes, so 1 Mb can be several cM near a chromosome
end and almost nothing near a centromere. What do the cis eQTL, trans eQTL and hotspots look like when the scan is done in
cM on the population's own genetic map?

This is a second version, not a replacement. It reads the `eqtl_kmer` inputs and results and writes to its own folder, so
the physical-position scan stays as it is.

**Map.** `genetic_map/results/b73xpt_genetic_map.tsv` in
[b73xpt-ril-genotyping](https://github.com/zfazler/b73xpt-ril-genotyping): R/qtl `est.map`, BC1S5 cross type, Kosambi,
1,584 markers in physical order, 1,554 cM.

## What changes and what does not

| | `eqtl_kmer` (physical) | `eqtl_map` (genetic) |
|---|---|---|
| Expression, plants, covariates, mixed model | shared k-mer counts, 318 plants | the same |
| Scan positions | mean PT dosage in 1-Mb bins | expected PT dosage every 1 cM (interval mapping, R/qtl `calc.genoprob`) |
| Kinship | every 1-Mb bin weighs the same, so centromeres count most | every cM weighs the same |
| cis | within 1.5 Mb of the gene | within 2 cM of the gene |
| Same-chromosome trans | > 10 Mb away, r² < 0.1 | ≥ 20 cM away, r² < 0.1, **and** tested with the gene's own genotype as a covariate |
| Peak intervals | none | 1.5-LOD and 95% Bayes, in cM and Mb |
| Hotspots | trans peaks per 1-Mb marker, Poisson | trans peaks per sliding 2-cM window, Poisson and permutation |

- **cis effects should barely change.** Each position is tested directly, so putting the same genotypes on another scale does
  not change their p-values.
- **Hotspots can merge.** Markers inside a block without recombination carry the same genotypes, and peaks there land on
  any of them. In cM they are one position.
- **Same-chromosome trans peaks can drop out.** At r² just under 0.1, a very strong cis effect can still be significant
  tens of cM away. The cis covariate removes that.

## Running on Hazel

```bash
cd PTxB73_Diagnostics_and_Variation     # every command runs from the repository root
git pull
bash eqtl_map/00_setup_env.sh           # checks both envs and every input
bash eqtl_map/run_all.sh                # 01 genoprob -> 02 scan -> 03 compare
```

It needs a finished `eqtl_kmer` run (`$EQ_WORK/inputs/` and `$EQ_WORK/scans/`). Python is the pt_kmer_check env and R/qtl
is the env that made the map, so nothing new is installed. Another count matrix can be scanned into its own folder, for
example `RUN=star_b73 EM_WORK=/share/maize/zglover/eqtl_map_star_b73 bash eqtl_map/run_all.sh`.

## Folder layout

| Path | What it is |
|---|---|
| `config.sh` | Paths and settings (reads `eqtl_kmer/config.sh` first). The only file to edit. |
| `00_setup_env.sh`, `run_all.sh` | Input check; job submission. |
| `batch/` | SLURM jobs 01–03. |
| `scripts/make_calls.py`, `genoprob.R` | Genotype calls at the map markers, then genotype probabilities every 1 cM. |
| `scripts/scan_map.py` | The scan, intervals and hotspots. |
| `scripts/compare_physical.py` | Comparison with the physical-position scan, and the figure. |
| `scripts/mapcoord.py` | bp ↔ cM conversion. |

## Outputs (`$EM_WORK/results`, packed without the `.npy` files in `$EM_WORK/eqtl_map_results.tar.gz`)

| File | Contents |
|---|---|
| `kmer_shared/cis_eqtl.tsv` | One row per gene: position in Mb and cM, best cis position, effect, q, 1.5-LOD interval. |
| `kmer_shared/trans_eqtl.tsv` | Significant trans peaks with intervals in cM and Mb. |
| `kmer_shared/distal_dropped.tsv` | Same-chromosome peaks that disappear given the cis genotype. |
| `kmer_shared/hotspots.tsv`, `hotspot_windows.tsv` | Hotspots with their genes and physical span; counts for every window. |
| `kmer_shared/scan_*.npy`, `positions.tsv`, `genes.tsv` | The full scan (genes × positions) and its axes. |
| `comparison_report.txt`, `eqtl_map_compare.png/.pdf` | Summary and figure. |
| `cis_compared.tsv.gz`, `trans_compared.tsv`, `hotspots_compared.tsv` | The two scans side by side. |
| `no_recombination_blocks.tsv` | Map stretches of 5 Mb or more without crossovers. |

## Checks on simulated expression

3,000 simulated genes on the real genotypes of the 318 plants, with cis effects and three trans hotspots of 40 genes each,
one of them inside the chr1 block without recombination (225–250 Mb):

- The cM scan found the three hotspots, each within 1 cM. The 1.5-LOD intervals held the true position for 98–100% of
  their genes.
- The 1-Mb scan split the hotspot in the block over four markers.
- With no other trans effects simulated, the 1-Mb rule called 14 same-chromosome trans peaks, all false. The cM scan
  called none.

## Caveats

- **NILs and NIL-DHs** are scanned with the RILs, as in `eqtl_kmer`. The BC1S5 model is not their pedigree, but it only
  matters between markers and at missing calls (0.5%).
- **A map interval is not a gene list.** Inside a block without recombination no position is better supported than another.
- **Gene order is B73's.** A block without recombination away from the centromere can mean an inversion between the
  parents, which the map alone cannot show.
