# =============================================================================
# 16_power_analysis.R — power / sample-size sweep for the EXISTING generative
# simulators (compcodeR, powsimR, Splatter). Serves both papers:
#   Paper 1: "which existing simulator supports experimental design?" — these
#            three can scale; the reference-based ones (SimSeq, seqgendiff,
#            SPsimSeq) cannot generate beyond their reference and are reported
#            as a limitation, not swept.
# For each simulator we resize the reference to n_per_group/condition, simulate,
# then score DE power (TPR at FDR<0.05) and ROC AUC under DESeq2/edgeR/limma,
# against the simulator's planted truth. Sizes 10,15,25,50,100 (below 10 skipped:
# powsimR floor and compcodeR small-n failures). Datasets BRCA, TEP, AD.
# =============================================================================
source("code/01_core.R")
suppressPackageStartupMessages({
  library(DESeq2); library(edgeR); library(limma); library(ROCR)
})

N_PER_GROUP  <- c(10, 15, 25, 50, 100)
SEEDS        <- 1:5
DATASETS_USE <- c("BRCA", "TEP", "AD")
SIMS_USE     <- c("compcodeR", "powsimR", "Splatter")
FDR          <- 0.05

# Build a reference + covariate frame of the requested size by sampling columns
# from the real reference (balanced 2-group). Existing simulators estimate their
# parameters from this resized reference, so the simulated study has size 2*n.
make_ref_sized <- function(D, n_per_group, seed) {
  ref <- D$ref; storage.mode(ref) <- "integer"
  cond <- factor(D$cov$condition); lv <- levels(cond)
  i1 <- which(cond == lv[1]); i2 <- which(cond == lv[2])
  set.seed(seed)
  s1 <- sample(i1, n_per_group, replace = length(i1) < n_per_group)
  s2 <- sample(i2, n_per_group, replace = length(i2) < n_per_group)
  cols <- c(s1, s2)
  cv <- data.frame(condition = factor(rep(lv, each = n_per_group), levels = lv))
  rownames(cv) <- paste0("S", seq_len(2 * n_per_group))
  rr <- ref[, cols, drop = FALSE]; colnames(rr) <- rownames(cv)
  list(ref = rr, cov = cv)
}

# truth extraction: each wrapper returns a matrix with attr or a list carrying
# the planted DE genes. We standardise: expect either rownames flagged or an
# attribute "de_genes". Fall back to the dataset's DE set used by Paper 1.
get_truth <- function(sim_out, D) {
  if (!is.null(attr(sim_out, "de_genes"))) return(attr(sim_out, "de_genes"))
  if (is.list(sim_out) && !is.null(sim_out$de_genes)) return(sim_out$de_genes)
  unique(unlist(D$de))   # fallback: same planted set Paper 1 scores against
}
get_counts <- function(sim_out) {
  if (is.matrix(sim_out)) return(sim_out)
  if (is.list(sim_out) && !is.null(sim_out$counts)) return(sim_out$counts)
  if (is.list(sim_out) && !is.null(sim_out$Counts)) return(sim_out$Counts)
  NULL
}

score_padj <- function(padj, truth_idx) {
  if (sum(truth_idx) == 0) return(c(power = NA, auc = NA))
  called <- !is.na(padj) & padj < FDR
  power  <- mean(called[truth_idx == 1])
  sc <- -log10(padj + 1e-300); sc[is.na(sc)] <- 0
  auc <- tryCatch(ROCR::performance(ROCR::prediction(sc, truth_idx), "auc")@y.values[[1]],
                  error = function(e) NA)
  c(power = power, auc = auc)
}

detect_all <- function(counts, cond, de_genes) {
  zv <- which(apply(counts, 1, var) == 0)
  if (length(zv)) counts[zv, ] <- counts[zv, ] +
    matrix(rpois(length(zv) * ncol(counts), 0.1), nrow = length(zv))
  truth <- as.integer(rownames(counts) %in% de_genes)
  out <- list()
  out$DESeq2 <- tryCatch({
    dds <- DESeq(DESeqDataSetFromMatrix(counts, data.frame(condition = cond), ~condition), quiet = TRUE)
    score_padj(as.data.frame(results(dds))$padj, truth)
  }, error = function(e) c(power = NA, auc = NA))
  out$edgeR <- tryCatch({
    dge <- calcNormFactors(DGEList(counts, group = cond)); dge <- estimateDisp(dge)
    score_padj(topTags(exactTest(dge), n = nrow(counts), sort.by = "none")$table$FDR, truth)
  }, error = function(e) c(power = NA, auc = NA))
  out$`limma-voom` <- tryCatch({
    dge <- calcNormFactors(DGEList(counts)); des <- model.matrix(~cond)
    fit <- eBayes(lmFit(voom(dge, des), des))
    score_padj(topTable(fit, coef = 2, number = nrow(counts), sort.by = "none")$adj.P.Val, truth)
  }, error = function(e) c(power = NA, auc = NA))
  out
}

rows <- list()
for (ds in DATASETS_USE) {
  D <- load_dataset(ds)
  cat(sprintf("\n=== %s ===\n", ds))
  for (sm in SIMS_USE) {
    fn <- SIM_FNS[[sm]]
    if (is.null(fn)) { cat("  no wrapper for", sm, "\n"); next }
    cat(sprintf(" -- %s --\n", sm))
    for (n in N_PER_GROUP) {
      for (sd in SEEDS) {
        rs <- make_ref_sized(D, n, 2000 * sd + n)
        so <- tryCatch(fn(rs$ref, rs$cov), error = function(e) { cat("   ", sm, "n", n, "err:", conditionMessage(e), "\n"); NULL })
        if (is.null(so)) next
        cnt <- get_counts(so); if (is.null(cnt) || ncol(cnt) < 4) next
        if (is.null(rownames(cnt))) rownames(cnt) <- rownames(rs$ref)[seq_len(nrow(cnt))]
        # condition vector for the simulated matrix (so may be an atomic matrix)
        so_cond <- if (is.list(so) && !is.null(so$cond)) so$cond else NULL
        cond_sim <- if (!is.null(so_cond)) factor(so_cond) else
                    factor(rep(levels(rs$cov$condition), each = ncol(cnt) %/% 2L, length.out = ncol(cnt)))
        if (length(cond_sim) != ncol(cnt))
          cond_sim <- factor(rep(levels(rs$cov$condition), length.out = ncol(cnt)))
        de_g <- get_truth(so, D)
        dd <- detect_all(cnt, cond_sim, de_g)
        for (mn in names(dd)) rows[[length(rows)+1]] <- data.frame(
          Dataset = ds, Simulator = sm, n_per_group = n, seed = sd, DE_method = mn,
          power = as.numeric(dd[[mn]]["power"]), auc = as.numeric(dd[[mn]]["auc"]))
      }
      sub <- do.call(rbind, rows)
      s2 <- sub[sub$Dataset==ds & sub$Simulator==sm & sub$n_per_group==n & sub$DE_method=="DESeq2", ]
      cat(sprintf("    n=%-3d  power(DESeq2)=%.2f  (cells=%d)\n", n,
                  mean(s2$power, na.rm = TRUE), nrow(s2)))
    }
  }
  rm(D); gc()
}

res <- do.call(rbind, rows)
OUT <- "results/power_sensitivity"
dir.create(OUT, showWarnings = FALSE, recursive = TRUE)
if (is.null(res) || nrow(res) == 0) stop("No rows produced — check simulator wrappers / sizes.")
saveRDS(res, file.path(OUT, "power_existing.rds"))
write.csv(res, file.path(OUT, "power_existing.csv"), row.names = FALSE)

summ <- do.call(rbind, lapply(
  split(res, list(res$Dataset, res$Simulator, res$n_per_group, res$DE_method), drop = TRUE), function(s)
    data.frame(Dataset=s$Dataset[1], Simulator=s$Simulator[1], n_per_group=s$n_per_group[1], DE_method=s$DE_method[1],
      power_mean=mean(s$power,na.rm=TRUE), power_sd=sd(s$power,na.rm=TRUE),
      auc_mean=mean(s$auc,na.rm=TRUE), auc_sd=sd(s$auc,na.rm=TRUE))))
write.csv(summ, file.path(OUT, "power_existing_summary.csv"), row.names = FALSE)

library(ggplot2)
mk <- function(yc, ys, ylab, fn, hl=NULL) {
  summ$y <- summ[[yc]]; summ$ys <- summ[[ys]]
  p <- ggplot(summ, aes(n_per_group, y, color=Simulator, fill=Simulator)) +
    geom_ribbon(aes(ymin=pmax(0,y-ys), ymax=pmin(1,y+ys)), alpha=0.10, color=NA) +
    geom_line(linewidth=0.9) + geom_point(size=1.7) +
    facet_grid(DE_method ~ Dataset) +
    scale_x_continuous(trans="log10", breaks=N_PER_GROUP) +
    labs(x="samples per group (log scale)", y=ylab,
         title=sprintf("%s vs sample size — existing generative simulators", ylab),
         subtitle="rows = DE method; shaded = +/-1 SD over 5 replicates") + theme_bw(11)
  if (!is.null(hl)) p <- p + geom_hline(yintercept=hl, linetype="dashed", color="grey50")
  ggsave(file.path(OUT, fn), p, width=11, height=8, dpi=140)
}
mk("power_mean","power_sd","DE detection power (TPR at FDR<0.05)","fig_power_existing_vs_n.png", 0.8)
mk("auc_mean","auc_sd","DE detection ROC AUC","fig_auc_existing_vs_n.png")

cat("\n===== EXISTING-SIM POWER SWEEP SUMMARY (DESeq2 shown) =====\n")
ps <- summ[summ$DE_method=="DESeq2", c("Dataset","Simulator","n_per_group","power_mean","auc_mean")]
print(ps[order(ps$Dataset, ps$Simulator, ps$n_per_group), ], row.names = FALSE)
cat("\n[done] power_existing.* + fig_power_existing_vs_n.png + fig_auc_existing_vs_n.png\n")
cat("\nReference-based simulators (SimSeq, seqgendiff, SPsimSeq) are NOT swept:\n")
cat("they cannot generate beyond their reference, so enlarging n repeats samples;\n")
cat("report this as a limitation in Paper 1's experimental-design section.\n")
