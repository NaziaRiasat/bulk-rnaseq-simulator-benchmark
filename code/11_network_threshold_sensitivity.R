# =============================================================================
# 11_network_threshold_sensitivity.R
# The benchmark eval_C used corr threshold 0.85 -> networks degenerate for ALL
# simulators AND real data (real density ~0.0004), making Category C
# uninformative. This script:
#  (1) shows network metrics vs threshold (0.2-0.5) for REAL data per dataset,
#  (2) picks the threshold where the REAL network is non-degenerate (set by the
#      REAL data, not by any simulator),
#  (3) re-scores network density/modularity/clustering for ALL 8 simulators at
#      that principled threshold, on top-500 variable genes (co-expression
#      convention), consistently.
# Honest framing: threshold is chosen from real data; we report whatever the
# simulators produce at that threshold.
# =============================================================================
source("code/01_core.R")
suppressPackageStartupMessages({library(igraph)})

TOPG    <- 500
THRS    <- c(0.2, 0.3, 0.4, 0.5)
SIMS    <- c("compcodeR","powsimR","SimSeq","seqgendiff","SPsimSeq","Splatter","SimBU")

lcpm <- function(m) edgeR::cpm(edgeR::calcNormFactors(edgeR::DGEList(m)), log=TRUE, prior.count=1)
net_stats <- function(lc, genes_idx, thr) {
  C <- cor(t(lc[genes_idx,,drop=FALSE]))
  a <- (C > thr)*1; diag(a) <- 0
  g <- igraph::graph_from_adjacency_matrix(a, mode="undirected")
  list(density   = igraph::edge_density(g),
       modularity= tryCatch(igraph::modularity(igraph::cluster_louvain(g)), error=function(e) NA),
       clustering= igraph::transitivity(g, type="global"))
}

# ---- (1)+(2): REAL network vs threshold, choose principled threshold ----
cat("===== REAL network density vs threshold (top-500 genes) =====\n")
real_dens <- list(); chosen <- c()
for (ds in names(DATASETS)) {
  D <- load_dataset(ds); lr <- lcpm(D$ref)
  idx <- order(apply(lr,1,var), decreasing=TRUE)[seq_len(min(TOPG,nrow(lr)))]
  ds_row <- sapply(THRS, function(t) net_stats(lr, idx, t)$density)
  real_dens[[ds]] <- ds_row
  # principled: lowest threshold giving real density in a sensible band (0.02-0.20)
  ok <- which(ds_row >= 0.02 & ds_row <= 0.20)
  chosen[ds] <- if (length(ok)) THRS[ok[1]] else THRS[which.min(abs(ds_row-0.05))]
  cat(sprintf("  %-6s density: %s  -> chosen thr=%.2f (real dens %.3f)\n",
      ds, paste(sprintf("%.3f",ds_row),collapse=" "), chosen[ds],
      net_stats(lr, idx, chosen[ds])$density))
  rm(D); gc()
}

# ---- (3): re-score all simulators at the chosen per-dataset threshold ----
cat("\n===== Network metrics at principled threshold (all simulators) =====\n")
rows <- list()
for (ds in names(DATASETS)) {
  D <- load_dataset(ds); lr <- lcpm(D$ref)
  idx <- order(apply(lr,1,var), decreasing=TRUE)[seq_len(min(TOPG,nrow(lr)))]
  thr <- chosen[ds]
  rn  <- net_stats(lr, idx, thr)
  rows[[paste0(ds,"_real")]] <- data.frame(Dataset=ds, Simulator="REAL", thr=thr,
    density=rn$density, modularity=rn$modularity, clustering=rn$clustering)
  for (s in SIMS) {
    f <- file.path("intermediate", sprintf("sim_%s_%s.rds", ds, s))
    if (!file.exists(f)) next
    sm <- tryCatch(readRDS(f), error=function(e) NULL)
    if (is.null(sm) || !is.matrix(sm)) next
    ls <- lcpm(sm)
    gi <- idx[idx <= nrow(ls)]
    sn <- tryCatch(net_stats(ls, gi, thr), error=function(e) list(density=NA,modularity=NA,clustering=NA))
    rows[[paste0(ds,"_",s)]] <- data.frame(Dataset=ds, Simulator=s, thr=thr,
      density=sn$density, modularity=sn$modularity, clustering=sn$clustering)
  }
  rm(D); gc()
}
res <- do.call(rbind, rows)
res$RelErr_density <- NA
for (ds in names(DATASETS)) {
  rd <- res$density[res$Dataset==ds & res$Simulator=="REAL"]
  res$RelErr_density[res$Dataset==ds] <- abs(res$density[res$Dataset==ds]-rd)/rd
}
write.csv(res, "results/network_threshold_rescored.csv", row.names=FALSE)
cat("\nPer-dataset network density (real vs sims) at principled threshold:\n")
w <- reshape(res[,c("Dataset","Simulator","density")], idvar="Simulator", timevar="Dataset", direction="wide")
print(w, row.names=FALSE)
cat("\n[done] network_threshold_rescored.csv written\n")
cat("NOTE: threshold chosen per dataset from REAL network density (0.02-0.20 band),\n",
    "not from any simulator. Report whatever simulators produce at that threshold.\n")
