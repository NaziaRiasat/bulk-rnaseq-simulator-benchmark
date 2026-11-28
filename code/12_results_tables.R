# =============================================================================
# 12_results_tables.R — generate all results tables for Paper 1 writing,
# from the CORRECTED 7-simulator data (bench_existing_all.rds). Outputs CSVs:
#   T1_raw_metrics_long.csv       : every metric value, per simulator x dataset
#   T2_raw_metrics_wide.csv       : same, wide (metric x simulator) per dataset
#   T3_category_scores_perdataset.csv : per-dataset category score (0-1) per sim
#   T4_category_ranks_perdataset.csv  : per-dataset category RANK per sim
#   T5_category_scores_pooled.csv     : category score pooled (median across datasets)
# All scored on the corrected SCORE_METRICS, lower=better convention noted.
# =============================================================================
source("code/01_core.R")
OUT <- "results"; dir.create(OUT, showWarnings=FALSE, recursive=TRUE)

b <- readRDS("intermediate/bench_existing_all.rds")
scored <- unlist(SCORE_METRICS, use.names=FALSE)

# ---- T1: raw metric values (long) ----
t1 <- b[, intersect(c("Category","Dataset","Simulator","Metric","Value","Lower_better"), colnames(b))]
write.csv(t1, file.path(OUT,"T1_raw_metrics_long.csv"), row.names=FALSE)

# ---- T2: raw metric values (wide: metric x simulator), one CSV per dataset ----
# (datasets differ in which simulators succeed, so write separately, not rbind)
for (ds in unique(b$Dataset)) {
  x <- b[b$Dataset==ds, c("Metric","Simulator","Value")]
  w <- reshape(x, idvar="Metric", timevar="Simulator", direction="wide")
  colnames(w) <- sub("Value\\.","",colnames(w))
  write.csv(w, file.path(OUT, sprintf("T2_raw_metrics_wide_%s.csv", ds)), row.names=FALSE)
}

# ---- per-dataset category score: mean of rank-normalised scored metrics ----
bs <- b[b$Metric %in% scored & is.finite(b$Value), ]
# rank-normalise each metric within dataset (0=best,1=worst), respecting direction
score_one <- function(df){
  do.call(rbind, by(df, list(df$Dataset, df$Metric), function(g){
    lb <- isTRUE(g$Lower_better[1]); v <- g$Value
    r  <- rank(if(lb) v else -v, ties.method="average")
    g$score <- (r-1)/(length(r)-1+1e-9); g
  }))
}
bsr <- score_one(bs)
# category score = mean metric score per sim x dataset x category
cat_sc <- aggregate(score ~ Simulator+Dataset+Category, bsr, mean)
t3 <- reshape(cat_sc, idvar=c("Simulator","Dataset"), timevar="Category", direction="wide")
colnames(t3) <- sub("score\\.","Cat_",colnames(t3))
write.csv(t3, file.path(OUT,"T3_category_scores_perdataset.csv"), row.names=FALSE)

# ---- per-dataset category RANK (1=best) ----
cat_sc$rank <- ave(cat_sc$score, cat_sc$Dataset, cat_sc$Category,
                   FUN=function(x) rank(x, ties.method="min"))
t4 <- reshape(cat_sc[,c("Simulator","Dataset","Category","rank")],
              idvar=c("Simulator","Dataset"), timevar="Category", direction="wide")
colnames(t4) <- sub("rank\\.","Rank_",colnames(t4))
write.csv(t4, file.path(OUT,"T4_category_ranks_perdataset.csv"), row.names=FALSE)

# ---- pooled category score (median across datasets) ----
pool <- aggregate(score ~ Simulator+Category, cat_sc, median)
t5 <- reshape(pool, idvar="Simulator", timevar="Category", direction="wide")
colnames(t5) <- sub("score\\.","Cat_",colnames(t5))
t5$pooled_rank_meanCat <- rank(rowMeans(t5[,grep("Cat_",colnames(t5))], na.rm=TRUE), ties.method="min")
write.csv(t5, file.path(OUT,"T5_category_scores_pooled.csv"), row.names=FALSE)

cat("Wrote to", OUT, ":\n  T1_raw_metrics_long, T2_raw_metrics_wide,\n",
    "  T3_category_scores_perdataset, T4_category_ranks_perdataset,\n",
    "  T5_category_scores_pooled\n\n")
cat("=== Per-dataset category RANKS (1=best) ===\n"); print(t4, row.names=FALSE)
cat("\n=== Pooled category scores (median across datasets, lower=better) ===\n"); print(t5, row.names=FALSE)
