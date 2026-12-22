# ---------------------------------------------------------------------------------------------------------------------
# genoprob.R
# Genotype probabilities on an even cM grid with R/qtl, with the settings of the anthocyanin rescan on the same map
# (b73xpt-ril-genotyping genetic_map/05_rescan_qtl.R): cross type BCsFt (BC = 1, F = 5), Kosambi, genotyping error 0.01.
# Between markers this is interval mapping: the probability of each genotype given the flanking calls and their cM.
# Reads <dir>/calls.tsv and map_markers.tsv; writes <dir>/grid.tsv (chr, cM) and <dir>/dosage.tsv.gz
# (plants x positions, expected number of PT alleles, 0-2).
# Run: Rscript genoprob.R <dir> [step in cM]
# ---------------------------------------------------------------------------------------------------------------------
suppressMessages(library(qtl))
args <- commandArgs(trailingOnly = TRUE); dir <- args[1]
step <- if (length(args) >= 2) as.numeric(args[2]) else 1
mk <- read.delim(file.path(dir, "map_markers.tsv"), stringsAsFactors = FALSE)
g <- read.delim(file.path(dir, "calls.tsv"), check.names = FALSE, row.names = 1)
stopifnot(identical(colnames(g), mk$marker))
g <- as.matrix(g)
geno <- lapply(split(mk, mk$chr), function(m) {
  d <- list(data = g[, m$marker, drop = FALSE], map = setNames(m$cM, m$marker)); class(d) <- "A"; d })
names(geno) <- as.character(sort(unique(mk$chr)))
cross <- list(geno = geno, pheno = data.frame(id = rownames(g)))
class(cross) <- c("f2", "cross")
cross <- convert2bcsft(cross, BC.gen = 1, F.gen = 5, estimate.map = FALSE)
cross <- calc.genoprob(cross, step = step, off.end = 0, error.prob = 0.01, map.function = "kosambi", stepwidth = "fixed")
cross <- reduce2grid(cross)                                    # keep the evenly spaced positions only
grid <- NULL; dos <- NULL
for (ch in names(cross$geno)) {
  p <- cross$geno[[ch]]$prob
  stopifnot(dim(p)[3] == 3, all(abs(apply(p, 1:2, sum) - 1) < 1e-6))
  grid <- rbind(grid, data.frame(chr = as.integer(ch), cM = as.numeric(attr(p, "map"))))
  dos <- cbind(dos, p[, , 2] + 2 * p[, , 3])
}
stopifnot(ncol(dos) == nrow(grid))
write.table(grid, file.path(dir, "grid.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
colnames(dos) <- sprintf("c%d_%.2f", grid$chr, grid$cM)
con <- gzfile(file.path(dir, "dosage.tsv.gz"), "w")
write.table(data.frame(unit_id = rownames(g), round(dos, 5), check.names = FALSE), con, sep = "\t", quote = FALSE, row.names = FALSE)
close(con)
cat(sprintf("%d plants x %d positions every %g cM; total %.0f cM\n", nrow(dos), nrow(grid), step,
            sum(tapply(grid$cM, grid$chr, function(x) diff(range(x))))))
