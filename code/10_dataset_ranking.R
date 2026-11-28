# =============================================================================
# 10_dataset_ranking.R — PER-DATASET ranking (regime view), two axes
# For each (Dataset x Category): PERFORMANCE rank among valid outputs, plus the
# RECOVERY % for that dataset shown alongside. No hard threshold. Category B
# still drops sample-mismatched simulators. Datasets ordered by sample size so
# the regime trend is visible. Heatmap fill = performance rank; cell label shows
# rank and recovery.
# =============================================================================
source("code/01_core.R")
suppressPackageStartupMessages({ library(ggplot2) })

SAMPLE_TOL <- 0.20
scored_metrics <- unlist(SCORE_METRICS, use.names = FALSE)
cats <- c("A","B","C","E")
labs <- c(A="Marginal fidelity", B="Dependence", C="Network topology", E="DE recovery")

reps <- readRDS("intermediate/bench_reps_all.rds")
reps <- reps[reps$Metric %in% scored_metrics, , drop = FALSE]
lb_map <- unique(reps[, c("Metric","Lower_better")])
agg <- aggregate(Value ~ Simulator + Dataset + Metric + Category,
                 data = reps[is.finite(reps$Value),], FUN = mean)
agg$Lower_better <- lb_map$Lower_better[match(agg$Metric, lb_map$Metric)]

refn <- sapply(names(DATASETS), function(d){ D<-load_dataset(d); n<-ncol(D$ref); rm(D); n })
ord_ds <- names(sort(refn))
simn <- do.call(rbind, lapply(names(DATASETS), function(d) do.call(rbind, lapply(
  sort(unique(reps$Simulator)), function(s){
    f <- file.path("intermediate", sprintf("sim_%s_%s.rds", d, s)); if(!file.exists(f)) return(NULL)
    m <- tryCatch(readRDS(f), error=function(e) NULL); if(is.null(m)||!is.matrix(m)) return(NULL)
    data.frame(Simulator=s, Dataset=d, sim_n=ncol(m)) }))))

rank_one <- function(df_one){
  metr <- unique(df_one$Metric)
  pm <- lapply(metr, function(mt){ x<-df_one[df_one$Metric==mt,]; v<-setNames(x$Value,x$Simulator)
    lb<-isTRUE(x$Lower_better[1]); rk<-rank(if(lb) v else -v,ties.method="average")
    setNames((rk-1)/max(length(v)-1,1),names(v)) })
  sims <- unique(unlist(lapply(pm,names)))
  sort(sapply(sims,function(s) mean(sapply(pm,function(p) p[s]),na.rm=TRUE)))
}

out <- list()
for (d in names(DATASETS)) for (cc in cats) {
  sub <- agg[agg$Dataset==d & agg$Category==cc, , drop=FALSE]
  if (nrow(sub)==0) next
  total_m <- length(SCORE_METRICS[[cc]])
  rec <- sapply(unique(sub$Simulator), function(s) sum(is.finite(sub$Value[sub$Simulator==s]))/total_m)
  if (cc=="B") {                                # sample-match exclusion for B
    mm <- simn[simn$Dataset==d,]; mm$mis <- abs(mm$sim_n-refn[d])/refn[d]
    sub <- sub[!sub$Simulator %in% mm$Simulator[mm$mis > SAMPLE_TOL], ]
  }
  if (nrow(sub)==0) next
  sc <- rank_one(sub)
  out[[paste(d,cc)]] <- data.frame(Dataset=d, n=refn[d], Category=cc, Task=labs[cc],
    Perf_rank=seq_along(sc), Simulator=names(sc), Performance=round(as.numeric(sc),3),
    recovery=round(rec[names(sc)],2), row.names=NULL)
}
tab <- do.call(rbind, out)
write.csv(tab, "per_dataset_category_ranking.csv", row.names=FALSE)

cat("===== PER-DATASET: top performer per task (recovery in brackets) =====\n")
best <- tab[tab$Perf_rank==1, ]
best$cell <- sprintf("%s (%.0f%%)", best$Simulator, 100*best$recovery)
best <- best[order(best$n), ]
print(reshape(best[,c("Dataset","Task","cell")], idvar="Task", timevar="Dataset", direction="wide"), row.names=FALSE)

# heatmap: fill = performance rank; label = rank + recovery%
tab$Dataset <- factor(tab$Dataset, levels=ord_ds)
tab$dlab <- factor(sprintf("%s\n(n=%d)", tab$Dataset, tab$n),
                   levels=sprintf("%s\n(n=%d)", ord_ds, refn[ord_ds]))
tab$Simulator <- factor(tab$Simulator, levels=rev(sort(unique(reps$Simulator))))
tab$lab <- sprintf("%d\n%.0f%%", tab$Perf_rank, 100*tab$recovery)
p <- ggplot(tab, aes(dlab, Simulator, fill=Perf_rank)) +
  geom_tile(color="white") + geom_text(aes(label=lab), size=2.6, lineheight=0.85) +
  facet_wrap(~Task, nrow=1) +
  scale_fill_gradient(low="#2ca02c", high="#d62728", name="Perf rank\n(1=best)") +
  labs(title="Per-dataset performance rank by task (cell shows rank and recovery %)",
       subtitle="Datasets ordered by sample size | blank = no valid output / excluded",
       x="", y="") + theme_bw(11)
tryCatch(ggplot2::ggsave("per_dataset_rank_heatmap.png", p, width=14, height=5, dpi=150),
         error=function(e) cat("plot:", conditionMessage(e), "\n"))
cat("\n[done] per-dataset performance+recovery table and heatmap written\n")
