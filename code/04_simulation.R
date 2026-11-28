# =============================================================================
# 04_simulation.R  — Paper 1, stage 1
# Run the 7 existing simulators on every dataset; save one .rds per cell.
# Re-running skips any cell whose file already exists. Slow step — run once.
# =============================================================================
source("code/01_core.R")
cat("\n===== STAGE 01: SIMULATE (existing simulators) =====\n")
for (ds_name in names(DATASETS)) {
  D <- load_dataset(ds_name)
  cat(sprintf("\n-- %s: %d genes x %d samples --\n", ds_name, nrow(D$ref), ncol(D$ref)))
  for (sim_name in names(SIM_FNS)) {
    out_file <- file.path("intermediate", sprintf("sim_%s_%s.rds", ds_name, sim_name))
    if (file.exists(out_file)) { cat(sprintf("  %-12s: exists\n", sim_name)); next }
    t0 <- proc.time()["elapsed"]
    m  <- tryCatch(SIM_FNS[[sim_name]](D$ref, D$cov),
                   error = function(e) { cat("  error:", conditionMessage(e), "\n"); NULL })
    saveRDS(m, out_file)
    status <- if (!is.null(m) && prod(dim(m)) > 0) sprintf("OK %dx%d", nrow(m), ncol(m)) else "NULL"
    cat(sprintf("  %-12s: %s (%.1fs)\n", sim_name, status, proc.time()["elapsed"] - t0))
  }
  rm(D); gc()
}
cat("\n[done] sim_<DATASET>_<METHOD>.rds written\n")


################################################################################


# =============================================================================
# audit_simulations.R  — check every saved simulation before evaluating.
# Source after 01_core.R. For each dataset x simulator prints:
#   ref genes/samples, group balance, sim genes/samples, NA count,
#   whether the sim sample count matches the reference (so condition maps),
#   and a FLAG column for anything that needs attention.
# =============================================================================

METHODS <- c(names(SIM_FNS))            # 7 existing
rows <- list()

for (ds in names(DATASETS)) {
  D    <- load_dataset(ds)
  tg   <- table(D$cov$condition)
  ng   <- nlevels(droplevels(factor(D$cov$condition)))
  refN <- ncol(D$ref)
  bal  <- paste(names(tg), tg, sep = "=", collapse = " ")
  
  files <- setNames(file.path("intermediate", sprintf("sim_%s_%s.rds", ds, METHODS)), METHODS)
  for (nm in names(files)) {
    f <- files[[nm]]
    if (!file.exists(f)) {
      rows[[length(rows) + 1]] <- data.frame(Dataset = ds, Simulator = nm,
                                             sim_genes = NA, sim_samples = NA, NAs = NA, matches_ref_n = NA,
                                             groups = ng, balance = bal, FLAG = "missing file", stringsAsFactors = FALSE)
      next
    }
    m <- tryCatch(readRDS(f), error = function(e) NULL)
    if (is.null(m) || !is.matrix(m) || prod(dim(m)) == 0) {
      rows[[length(rows) + 1]] <- data.frame(Dataset = ds, Simulator = nm,
                                             sim_genes = NA, sim_samples = NA, NAs = NA, matches_ref_n = NA,
                                             groups = ng, balance = bal, FLAG = "NULL/empty", stringsAsFactors = FALSE)
      next
    }
    na_n  <- sum(is.na(m))
    match <- ncol(m) == refN
    flag  <- c(if (ng < 2) "ref has <2 groups",
               if (na_n > 0) sprintf("%d NAs", na_n),
               if (!match) sprintf("n=%d != ref %d (condition won't map)", ncol(m), refN),
               if (nrow(m) != nrow(D$ref)) sprintf("genes %d != ref %d", nrow(m), nrow(D$ref)))
    rows[[length(rows) + 1]] <- data.frame(Dataset = ds, Simulator = nm,
                                           sim_genes = nrow(m), sim_samples = ncol(m), NAs = na_n, matches_ref_n = match,
                                           groups = ng, balance = bal,
                                           FLAG = if (length(flag) == 0) "ok" else paste(flag, collapse = "; "),
                                           stringsAsFactors = FALSE)
  }
  rm(D); gc()
}

audit <- do.call(rbind, rows)
write.csv(audit, "simulation_audit.csv", row.names = FALSE)
cat("\n================ SIMULATION AUDIT ================\n")
print(audit[, c("Dataset","Simulator","sim_genes","sim_samples","NAs","matches_ref_n","FLAG")],
      row.names = FALSE)
cat("\nGroup balance per dataset:\n")
print(unique(audit[, c("Dataset","groups","balance")]), row.names = FALSE)
cat("\nRows needing attention:\n")
bad <- audit[audit$FLAG != "ok" & !is.na(audit$FLAG), ]
if (nrow(bad) == 0) cat("  none — all simulations clean\n") else
  print(bad[, c("Dataset","Simulator","sim_samples","FLAG")], row.names = FALSE)
cat("\nSaved -> simulation_audit.csv\n")






# ---- paste after sourcing 01_core.R: re-make ALL SimBU files with the
# library-size rescaling, so SimBU is consistent across datasets ----

