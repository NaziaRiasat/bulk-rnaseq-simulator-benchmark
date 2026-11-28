# =============================================================================
# 07_repeated_simulation.R  — statistical-rigor stage 1
# Re-run each simulator B times with different seeds, score A/B/C/E each time,
# and bootstrap each single run for robustness. Produces the per-replicate
# metric values that stage 12 turns into mean+/-SD, rank CIs, and tests.
#
#   D1 (reproducibility) = CV across these B independent re-simulations (stage 12)
#   D2 (robustness)      = CV across bootstrap resamples of one run (here)
#
# Seeds are deterministic, so the whole thing reproduces exactly.
# =============================================================================
source("code/01_core.R")

B_FAST <- 10                       # seqgendiff, SPsimSeq, Splatter, SimSeq
B_SLOW <- 10                        # powsimR, SimBU, compcodeR 
SLOW   <- c("powsimR","SimBU","compcodeR")
B_BOOT <- 500                      # bootstrap resamples for D2

reps <- list(); boot <- list(); downstream <- list()
cat("\n===== STAGE 11: REPEATED SIMULATION =====\n")
for (di in seq_along(DATASETS)) {
  ds_name <- names(DATASETS)[di]
  D  <- load_dataset(ds_name)
  de <- get_de_genes(D$ref, D$cov, D$de)
  cat(sprintf("\n-- %s --\n", ds_name))
  for (mi in seq_along(SIM_FNS)) {
    m  <- names(SIM_FNS)[mi]
    Bm <- if (m %in% SLOW) B_SLOW else B_FAST
    last_sim <- NULL
    for (r in seq_len(Bm)) {
      set.seed(1000 * di + 10 * mi + r)              # deterministic, distinct
      sim <- tryCatch(SIM_FNS[[m]](D$ref, D$cov), error = function(e) NULL)
      if (is.null(sim) || !is.matrix(sim)) next
      rr <- evaluate_rep(D$ref, sim, de, D$cov, ds_name, m)
      if (!is.null(rr)) { rr$Rep <- r; reps[[length(reps) + 1]] <- rr }
      # repeated clustering ARI (cheap; tagged DOWNSTREAM so it is reported but
      # NOT scored into the A-E composite)
      Nu <- min(ncol(sim), ncol(D$ref))
      ari <- clustering_ari(sim[seq_len(min(nrow(sim), nrow(D$ref))), seq_len(Nu), drop = FALSE],
                            D$cov$condition[seq_len(Nu)])
      reps[[length(reps) + 1]] <- data.frame(Category = "DOWNSTREAM", Dataset = ds_name,
        Simulator = m, Metric = "Clustering ARI", Value = ari, Lower_better = FALSE,
        Rep = r, stringsAsFactors = FALSE)
      last_sim <- sim
    }
    if (!is.null(last_sim)) {
      Gu <- min(nrow(last_sim), nrow(D$ref)); Nu <- min(ncol(last_sim), ncol(D$ref))
      rb <- D$ref[seq_len(Gu), seq_len(Nu), drop = FALSE]
      sb <- last_sim[seq_len(Gu), seq_len(Nu), drop = FALSE]
      boot[[length(boot) + 1]] <- eval_D_bootstrap(rb, sb, B = B_BOOT, ds = ds_name, sm = m)
      downstream[[length(downstream) + 1]] <- data.frame(Dataset = ds_name, Simulator = m,
        Network_module_ARI = module_preservation(rb, sb), stringsAsFactors = FALSE)
    }
    cat(sprintf("  %-12s: B=%d reps + bootstrap + module ARI\n", m, Bm))
  }
  rm(D); gc()
}

reps_all <- do.call(rbind, reps)
boot_all <- do.call(rbind, boot)
saveRDS(reps_all, "intermediate/bench_reps_all.rds"); write.csv(reps_all, "intermediate/bench_reps_all.csv", row.names = FALSE)
saveRDS(boot_all, "intermediate/bench_boot_robustness.rds"); write.csv(boot_all, "intermediate/bench_boot_robustness.csv", row.names = FALSE)
down_all <- do.call(rbind, downstream)
saveRDS(down_all, "intermediate/bench_downstream_validation.rds"); write.csv(down_all, "intermediate/bench_downstream_validation.csv", row.names = FALSE)
cat(sprintf("\n[done] %d replicate rows, %d bootstrap-robustness rows\n",
    nrow(reps_all), nrow(boot_all)))




####################################


# test run: NSCLC only, confirm it completes and Rep column is right
DATASETS_FULL <- DATASETS
DATASETS <- DATASETS["NSCLC"]
# inspect:
r <- readRDS("intermediate/bench_reps_all.rds")
"Rep" %in% names(r)                 # must be TRUE after the rename
table(r$Category)                   # A,B,C,E plus DOWNSTREAM present
head(stability_by_category(r))      # per-category CV table builds
DATASETS <- DATASETS_FULL           # restore before the full run



#################################


#######For 10 replicates

source("code/01_core.R")
stopifnot("na_worst_cats" %in% names(formals(compute_scores)))

run_one_dataset_reps <- function(ds_name, B = 10) {
  D  <- load_dataset(ds_name)
  de <- get_de_genes(D$ref, D$cov, D$de)
  reps <- list()
  for (mi in seq_along(SIM_FNS)) {
    m <- names(SIM_FNS)[mi]
    for (r in seq_len(B)) {
      set.seed(1000 + 10*mi + r)
      sim <- tryCatch(SIM_FNS[[m]](D$ref, D$cov), error=function(e) NULL)
      if (is.null(sim) || !is.matrix(sim)) next
      rr <- evaluate_rep(D$ref, sim, de, D$cov, ds_name, m)
      if (!is.null(rr)) { rr$Rep <- r; reps[[length(reps)+1]] <- rr }
    }
    cat(sprintf("  %s done\n", m))
  }
  out <- do.call(rbind, reps)
  saveRDS(out, sprintf("reps_%s.rds", ds_name))
  cat(sprintf("SAVED reps_%s.rds (%d rows)\n", ds_name, nrow(out)))
  rm(D); gc()
}

run_one_dataset_reps("NSCLC")
run_one_dataset_reps("TEP")
run_one_dataset_reps("LUAD")
run_one_dataset_reps("AD")
run_one_dataset_reps("BRCA")




