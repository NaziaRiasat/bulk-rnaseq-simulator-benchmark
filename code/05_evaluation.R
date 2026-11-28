# =============================================================================
# 05_evaluation.R  — Paper 1, stage 2
# Load the saved simulations, compute Categories A-E for each, save raw results.
# =============================================================================
source("code/01_core.R")
cat("\n===== STAGE 02: EVALUATE (existing simulators) =====\n")
all_raw <- list()
for (ds_name in names(DATASETS)) {
  D  <- load_dataset(ds_name)
  de <- get_de_genes(D$ref, D$cov, D$de)
  cat(sprintf("\n==== %s | G=%d n=%d DE=%d | %s ====\n",
      ds_name, nrow(D$ref), ncol(D$ref), length(de),
      paste(table(D$cov$condition), collapse = " vs ")))
  ds_res <- list()
  for (sim_name in names(SIM_FNS)) {
    sim_file <- file.path("intermediate", sprintf("sim_%s_%s.rds", ds_name, sim_name))
    if (!file.exists(sim_file)) { cat(sprintf("  %-12s: no file\n", sim_name)); next }
    sim_counts <- readRDS(sim_file)
    t0  <- proc.time()["elapsed"]
    res <- evaluate_one(D$ref, sim_counts, de, D$cov, ds_name, sim_name, sim_file)
    if (!is.null(res)) {
      res$Runtime <- round(proc.time()["elapsed"] - t0, 1)
      ds_res[[sim_name]] <- res
      cat(sprintf("  %-12s: done (%.1fs)\n", sim_name, res$Runtime[1]))
    }
  }
  all_raw[[ds_name]] <- do.call(rbind, ds_res)
  saveRDS(all_raw[[ds_name]], sprintf("bench_%s_existing.rds", ds_name))
  rm(D); gc()
}
combined <- do.call(rbind, all_raw)
saveRDS(combined, "intermediate/bench_existing_all.rds")
write.csv(combined, "bench_existing_all.csv", row.names = FALSE)
cat(sprintf("\n[done] %d rows | simulators: %s\n",
    nrow(combined), paste(unique(combined$Simulator), collapse = ", ")))



combined <- readRDS("intermediate/bench_existing_all.rds")

cat("\n=== 1. DATASET DIMENSIONS & GROUP BALANCE ===\n")
for (ds in names(DATASETS)) {
  D <- load_dataset(ds)
  cat(sprintf("%-6s genes=%d samples=%d | %s\n", ds, nrow(D$ref), ncol(D$ref),
              paste(names(table(D$cov$condition)), table(D$cov$condition), sep="=", collapse=" ")))
  rm(D); gc()
}

cat("\n=== 2. COVERAGE: cells per dataset x simulator ===\n")
print(table(combined$Dataset, combined$Simulator))

cat("\n=== 3. ROWS PER CATEGORY ===\n")
print(table(combined$Category))

cat("\n=== 4. TOTAL NAs ===\n")
cat(sum(is.na(combined$Value)), "\n")

cat("\n=== 5. WHERE THE NAs FALL (Simulator x Category) ===\n")
print(aggregate(is.na(Value) ~ Simulator + Category, data = combined, sum))
