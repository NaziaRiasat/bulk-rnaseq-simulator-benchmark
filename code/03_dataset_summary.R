# =============================================================================
# 03_dataset_summary.R — dataset summary table for Paper 1, on the CORRECTED
# references. Columns: samples, group balance, median library size, zero
# fraction, genes after selection, and min/median log-CPM variance. Genes-before
# selection is only known if the full filtered matrix is available; reported
# where possible, else marked NA with a note.
# =============================================================================
suppressPackageStartupMessages({ library(edgeR); library(matrixStats) })
source("code/01_core.R")

DSETS <- c("BRCA","LUAD","TEP","AD","NSCLC")
rows <- list()
for (ds in DSETS) {
  D <- load_dataset(ds); ref <- D$ref; storage.mode(ref) <- "integer"
  lc <- edgeR::cpm(ref, log=TRUE)
  v  <- matrixStats::rowVars(lc)
  gb <- paste(paste0(levels(D$cov$condition), "=", as.integer(table(D$cov$condition))), collapse=", ")
  rows[[ds]] <- data.frame(
    Dataset          = ds,
    Samples          = ncol(ref),
    Group_balance    = gb,
    Median_libsize   = round(median(colSums(ref))),
    Zero_fraction    = round(mean(ref == 0), 3),
    Genes_selected   = nrow(ref),
    Var_min          = round(min(v), 2),
    Var_median       = round(median(v), 2),
    Var_max          = round(max(v), 2),
    stringsAsFactors = FALSE)
}
tab <- do.call(rbind, rows); rownames(tab) <- NULL
print(tab, row.names=FALSE)
write.csv(tab, "results/S1_dataset_summary_corrected.csv", row.names=FALSE)
cat("\n[done] S1_dataset_summary_corrected.csv written to results\n")
cat("note: genes-before-selection is not stored per dataset; the selected count is 3000 for all.\n")
