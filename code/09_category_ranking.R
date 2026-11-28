# =============================================================================
# 09_category_ranking.R — TASK-SPECIFIC ranking on TWO REPORTED AXES
# No hard exclusion threshold. For each category we report, side by side:
#   (1) RECOVERY % : how often the simulator produces valid output in that
#       category (mean across datasets, with min-max range). A fact about
#       reliability, computed per dataset then averaged.
#   (2) PERFORMANCE rank : quality of the output, ranked ONLY among the cases
#       where the simulator succeeded (rank-normalised metrics, lower = better).
# A simulator is "recommended" for a task only if it both performs well AND
# recovers reliably (REC_OK default 0.80). A top performer with low recovery is
# reported as "best-performing but unreliable", not crowned. Sample-mismatch
# simulators are still excluded from Category B (dependence needs matched n).
# Robust performance score = mean of per-replicate metric values.
# =============================================================================
source("code/01_core.R")

REC_OK     <- 0.80     # recovery needed to be a clean recommendation (reported, not a hard filter)
SAMPLE_TOL <- 0.20     # Category B sample-match tolerance
scored_metrics <- unlist(SCORE_METRICS, use.names = FALSE)
cats <- c("A","B","C","E")
labs <- c(A="Marginal fidelity", B="Dependence structure", C="Network topology", E="DE recovery")

reps <- readRDS("intermediate/bench_reps_all.rds")
reps <- reps[reps$Metric %in% scored_metrics, , drop = FALSE]
lb_map <- unique(reps[, c("Metric","Lower_better")])

agg <- aggregate(Value ~ Simulator + Dataset + Metric + Category,
                 data = reps[is.finite(reps$Value),], FUN = mean)
agg$Lower_better <- lb_map$Lower_better[match(agg$Metric, lb_map$Metric)]

# sim_n from the simulation files (for Category B sample-match)
refn <- sapply(names(DATASETS), function(d){ D<-load_dataset(d); n<-ncol(D$ref); rm(D); n })
simn <- do.call(rbind, lapply(names(DATASETS), function(d) do.call(rbind, lapply(
  sort(unique(reps$Simulator)), function(s){
    f <- file.path("intermediate", sprintf("sim_%s_%s.rds", d, s)); if(!file.exists(f)) return(NULL)
    m <- tryCatch(readRDS(f), error=function(e) NULL); if(is.null(m)||!is.matrix(m)) return(NULL)
    data.frame(Simulator=s, Dataset=d, sim_n=ncol(m)) }))))
b_excluded <- {
  mm <- merge(simn, data.frame(Dataset=names(refn), refn=as.integer(refn)), by="Dataset")
  mm$mis <- abs(mm$sim_n-mm$refn)/mm$refn
  a <- aggregate(mis ~ Simulator, mm, function(x) mean(x > SAMPLE_TOL))
  a$Simulator[a$mis > 0.5] }

# ---- RECOVERY % per simulator per category: per-dataset then mean + range ----
recovery <- function(cc) {
  mets <- SCORE_METRICS[[cc]]
  do.call(rbind, lapply(sort(unique(reps$Simulator)), function(s){
    per_ds <- sapply(names(DATASETS), function(d){
      sub <- agg[agg$Simulator==s & agg$Category==cc & agg$Dataset==d, ]
      sum(is.finite(sub$Value)) / length(mets)
    })
    data.frame(Simulator=s, rec_mean=round(mean(per_ds),2),
               rec_min=round(min(per_ds),2), rec_max=round(max(per_ds),2))
  }))
}

# ---- PERFORMANCE score among valid outputs ----------------------------------
perf_score <- function(df_cat) {
  metr <- unique(df_cat$Metric)
  pm <- lapply(metr, function(mt){
    x <- df_cat[df_cat$Metric==mt,]; m <- aggregate(Value~Simulator,x,mean)
    v <- setNames(m$Value,m$Simulator); lb <- isTRUE(x$Lower_better[1])
    rk <- rank(if(lb) v else -v, ties.method="average"); setNames((rk-1)/max(length(v)-1,1),names(v))
  })
  sims <- unique(unlist(lapply(pm,names)))
  sapply(sims, function(s) mean(sapply(pm,function(p) p[s]), na.rm=TRUE))
}

per_cat <- list()
for (cc in cats) {
  dfc <- agg[agg$Category==cc, , drop=FALSE]
  if (cc=="B") dfc <- dfc[!dfc$Simulator %in% b_excluded, ]
  sc  <- perf_score(dfc)
  rec <- recovery(cc)
  d <- data.frame(Category=cc, Simulator=names(sc), Performance=round(as.numeric(sc),3))
  d <- merge(d, rec, by="Simulator")
  d <- d[order(d$Performance), ]
  d$Perf_rank <- seq_len(nrow(d))
  d$recommend <- ifelse(d$rec_mean >= REC_OK, "yes",
                 ifelse(d$Perf_rank==1, "best-performing but UNRELIABLE", "no"))
  per_cat[[cc]] <- d[, c("Category","Perf_rank","Simulator","Performance","rec_mean","rec_min","rec_max","recommend")]
}
out <- do.call(rbind, per_cat)
write.csv(out, "per_category_ranking.csv", row.names=FALSE)

cat("===== PER-CATEGORY: PERFORMANCE rank + RECOVERY % (no hard threshold) =====\n")
for (cc in cats) {
  cat(sprintf("\n-- Category %s: %s --\n", cc, labs[cc]))
  p <- per_cat[[cc]]
  colnames(p)[colnames(p)=="rec_mean"] <- "recovery"
  print(p[, c("Perf_rank","Simulator","Performance","recovery","rec_min","rec_max","recommend")], row.names=FALSE)
  if (cc=="B" && length(b_excluded)) cat(sprintf("   (excluded from B for sample-mismatch: %s)\n", paste(b_excluded,collapse=", ")))
}

# ---- task recommendations: best performer that is ALSO reliable -------------
cat("\n===== TASK RECOMMENDATIONS (best reliable performer) =====\n")
rec_tab <- do.call(rbind, lapply(cats, function(cc){
  p <- per_cat[[cc]]; reli <- p[p$rec_mean >= REC_OK, ]
  best_reliable <- if (nrow(reli)) reli$Simulator[which.min(reli$Performance)] else NA
  top_perf <- p$Simulator[1]
  data.frame(Task=labs[cc], Best_reliable=best_reliable,
             Top_performer=top_perf,
             Top_recovery=p$rec_mean[1],
             note=if(!is.na(best_reliable) && best_reliable==top_perf) "" else
                  sprintf("top performer %s recovers only %.0f%%", top_perf, 100*p$rec_mean[1]))
}))
print(rec_tab, row.names=FALSE)
write.csv(rec_tab, "task_recommendations.csv", row.names=FALSE)

# ---- per-category ranking heatmap (simulators x categories) -----------------
suppressPackageStartupMessages({ library(ggplot2) })
ht <- do.call(rbind, lapply(cats, function(cc) per_cat[[cc]]))
ht$Task <- labs[ht$Category]
ht$Task <- factor(ht$Task, levels = labs[cats])
ht$Simulator <- factor(ht$Simulator, levels = rev(sort(unique(ht$Simulator))))
ht$lab <- sprintf("%d\n%.0f%%", ht$Perf_rank, 100*ht$rec_mean)   # rank + recovery
p <- ggplot(ht, aes(Task, Simulator, fill = Perf_rank)) +
  geom_tile(color = "white") +
  geom_text(aes(label = lab), size = 3, lineheight = 0.85) +
  scale_fill_gradient(low = "#2ca02c", high = "#d62728", name = "Perf rank\n(1=best)") +
  labs(title = "Task-specific simulator ranking (pooled across datasets)",
       subtitle = "Cell shows performance rank and recovery % | blank = excluded (sample-mismatch)",
       x = "", y = "") +
  theme_bw(12) + theme(axis.text.x = element_text(angle = 15, hjust = 1))
tryCatch(ggplot2::ggsave("per_category_rank_heatmap.png", p, width = 9, height = 5, dpi = 150),
         error = function(e) cat("plot:", conditionMessage(e), "\n"))
cat("\n[done] performance+recovery ranking, recommendations, and heatmap written\n")

# ---- Category B per-metric breakdown (averaged B can mask gene-gene result) --
# The single averaged B score can be misleading: metrics differ in how directly
# they capture gene-gene dependence. Report B1..B5 separately so the reader sees
# which simulator wins on each. Gene-gene Frobenius (B1) is the most direct.
bsub <- agg[agg$Category=="B" & !agg$Simulator %in% b_excluded, ]
bmean <- aggregate(Value ~ Simulator + Metric, bsub, mean)
bwide <- reshape(bmean, idvar="Simulator", timevar="Metric", direction="wide")
colnames(bwide) <- gsub("Value\\.", "", colnames(bwide))
cat("\n===== CATEGORY B per-metric raw means (lower better: B1,B2,B4; higher: B3,B5) =====\n")
print(bwide, row.names=FALSE)
write.csv(bwide, "categoryB_per_metric_in13.csv", row.names=FALSE)
