# =============================================================================
# 18_bootstrap_rank_uncertainty.R — dataset-level bootstrap of the FINALISED ranking.
# Reads the finalised penalised per-dataset category scores (the single source
# of truth), so the bootstrap is guaranteed consistent with the reported ranking.
# Resamples the 5 datasets with replacement, recomputes each simulator's overall
# score (mean of per-category medians), ranks, and reports median + 2.5/97.5%
# rank CIs. Addresses the reviewer request for uncertainty quantification.
# =============================================================================
set.seed(1)
FIN <- "results/FINAL"
t3 <- read.csv(file.path(FIN,"FINAL_category_scores_per_dataset_Cpenalised.csv"))
cats <- c("Cat_A","Cat_B","Cat_C","Cat_D","Cat_E")
sims <- sort(unique(t3$Simulator))
datasets <- unique(t3$Dataset)

overall_from <- function(df){
  # per simulator: median across datasets within each category, then mean across categories
  o <- sapply(sims, function(s){
    sub <- df[df$Simulator==s,]
    cm <- sapply(cats, function(c) median(sub[[c]], na.rm=TRUE))
    mean(cm, na.rm=TRUE)
  })
  o
}

B <- 2000
rank_mat <- matrix(NA, nrow=B, ncol=length(sims), dimnames=list(NULL, sims))
for (b in 1:B){
  ds <- sample(datasets, length(datasets), replace=TRUE)
  dfb <- do.call(rbind, lapply(ds, function(d) t3[t3$Dataset==d,]))
  ov <- overall_from(dfb)
  rank_mat[b,] <- rank(ov, ties.method="average")
}

# point estimate from the full (unresampled) data
ov_full <- overall_from(t3)
res <- data.frame(
  Simulator = sims,
  Overall   = round(ov_full[sims],3),
  Median_rank = apply(rank_mat, 2, median),
  Lower_rank  = apply(rank_mat, 2, quantile, 0.025),
  Upper_rank  = apply(rank_mat, 2, quantile, 0.975)
)
res <- res[order(res$Overall),]
rownames(res) <- NULL
write.csv(res, file.path(FIN,"FINAL_bootstrap_rank_CIs.csv"), row.names=FALSE)
cat("=== dataset-bootstrap rank CIs (from FINALISED penalised scores) ===\n")
print(res, row.names=FALSE)
cat("\n[done] FINAL_bootstrap_rank_CIs.csv written\n")
