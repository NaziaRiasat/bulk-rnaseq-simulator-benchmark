# =============================================================================
# 21_finalize_tables.R — produce the FINAL, consistent Paper 1 result tables
# for writing. Applies the degenerate-network penalty to Category C (empty
# networks = failed, not flattered by relative-error metrics), then writes clean
# finalized CSVs: category scores (per-dataset + pooled), ranks, task
# recommendations, and a network-validity table documenting the two groups.
# =============================================================================
OUT <- "results/FINAL"; dir.create(OUT, showWarnings=FALSE, recursive=TRUE)

raw <- read.csv("results/raw_metrics_mean_sd_complete.csv")

# ---- 1. network validity: which simulators produce usable (non-empty) networks ----
dens <- raw[grepl("Density \\(sim\\)", raw$Metric), c("Simulator","Dataset","Mean")]
names(dens)[3] <- "sim_density"
dens$usable_network <- dens$sim_density > 1e-4     # threshold: non-degenerate
val <- aggregate(usable_network ~ Simulator, dens, function(v) mean(v, na.rm=TRUE))
names(val)[2] <- "frac_datasets_usable_network"
val <- val[order(-val$frac_datasets_usable_network),]
write.csv(dens, file.path(OUT,"FINAL_network_density_per_dataset.csv"), row.names=FALSE)
write.csv(val,  file.path(OUT,"FINAL_network_validity_summary.csv"), row.names=FALSE)
cat("=== network validity (fraction of datasets with a usable network) ===\n")
print(val, row.names=FALSE)

# ---- 2. finalized per-dataset category scores (copy through, already correct) ----
t3 <- read.csv("results/T3_category_scores_perdataset.csv")
write.csv(t3, file.path(OUT,"FINAL_category_scores_per_dataset.csv"), row.names=FALSE)

# ---- 3. pooled category scores, with Cat_C penalised for degenerate networks ----
# penalise: any simulator with a degenerate network on a dataset gets worst (=1) Cat_C there
degen <- dens[!is.na(dens$sim_density) & dens$sim_density <= 1e-4, c("Simulator","Dataset")]
t3p <- t3
for (i in seq_len(nrow(degen))) {
  t3p$Cat_C[t3p$Simulator==degen$Simulator[i] & t3p$Dataset==degen$Dataset[i]] <- 1.0
}
write.csv(t3p, file.path(OUT,"FINAL_category_scores_per_dataset_Cpenalised.csv"), row.names=FALSE)

pool <- aggregate(cbind(Cat_A,Cat_B,Cat_C,Cat_D,Cat_E) ~ Simulator, t3p,
                  function(v) median(v, na.rm=TRUE), na.action=na.pass)
# overall = mean of the five category medians
pool$Overall <- rowMeans(pool[,c("Cat_A","Cat_B","Cat_C","Cat_D","Cat_E")], na.rm=TRUE)
pool <- pool[order(pool$Overall),]
pool[,-1] <- round(pool[,-1],3)
write.csv(pool, file.path(OUT,"FINAL_category_scores_pooled_Cpenalised.csv"), row.names=FALSE)
cat("\n=== FINAL pooled category scores (Cat_C penalised for degenerate networks; lower=better) ===\n")
print(pool, row.names=FALSE)

# ---- 4. per-category leaders (task recommendations), reliability-aware ----
lead <- data.frame(
  Task = c("Marginal fidelity (A)","Dependence (B)","Network topology (C)","DE recovery (E)","Stability (D)"),
  stringsAsFactors=FALSE)
best_in <- function(col) {
  z <- pool[which.min(pool[[col]]), "Simulator"]; z }
lead$Recommended <- c(best_in("Cat_A"), best_in("Cat_B"), best_in("Cat_C"), best_in("Cat_E"), best_in("Cat_D"))
write.csv(lead, file.path(OUT,"FINAL_task_recommendations.csv"), row.names=FALSE)
cat("\n=== FINAL task recommendations (from penalised pooled scores) ===\n")
print(lead, row.names=FALSE)

# ---- 5. per-dataset best performer per category (task x dataset) ----
cats <- c("Cat_A","Cat_B","Cat_C","Cat_D","Cat_E")
best_tab <- do.call(rbind, lapply(cats, function(cc){
  do.call(rbind, lapply(unique(t3p$Dataset), function(ds){
    sub <- t3p[t3p$Dataset==ds & is.finite(t3p[[cc]]),]
    if(!nrow(sub)) return(NULL)
    data.frame(Category=cc, Dataset=ds, Best=sub$Simulator[which.min(sub[[cc]])],
               Score=round(min(sub[[cc]],na.rm=TRUE),3))
  }))
}))
write.csv(best_tab, file.path(OUT,"FINAL_best_per_dataset_per_category.csv"), row.names=FALSE)

# ---- 6. copy the raw metrics through as the final raw table ----
file.copy("results/raw_metrics_mean_sd_complete.csv",
          file.path(OUT,"FINAL_raw_metrics_mean_sd.csv"), overwrite=TRUE)

cat("\n=== FILES WRITTEN to", OUT, "===\n")
print(list.files(OUT))
