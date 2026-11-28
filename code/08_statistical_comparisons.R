# =============================================================================
# 08_statistical_comparisons.R  — statistical-rigor stage 2
# Consumes the repeated-simulation output (stage 11) and produces the rigor
# evidence the reviewer asked for:
#   - mean +/- SD per metric                         metric_summary.csv
#   - Category D: PER-CATEGORY reproducibility CV     category_D_stability.csv
#   - bootstrap 95% CI on ranks                       rank_confidence_intervals.csv (+ plot)
#   - pairwise Mann-Whitney tests (BH adjusted)       pairwise_tests.csv
#   - effect sizes (Cliff's delta)                    (in pairwise_tests.csv)
#   - paired signed-rank across datasets              pairwise_signedrank_across_datasets.csv
#   - within-category weight sensitivity              weight_sensitivity.csv
#   - dissociability of category rankings             dissociability.csv
#   - trustworthy-AI dimension mapping                trustworthy_ai_map.csv
# Reads bench_reps_all.rds (from stage 11 / per-dataset reps combined).
# =============================================================================
source("code/01_core.R")

NBOOT <- 1000
reps  <- readRDS("intermediate/bench_reps_all.rds")
boot  <- if (file.exists("intermediate/bench_boot_robustness.rds")) readRDS("intermediate/bench_boot_robustness.rds") else NULL
cats  <- c("A","B","C","D","E")

# ---- self-contained scorer (reads Lower_better from the table) ---------------
rigor_score <- function(tbl) {
  tbl <- tbl[is.finite(tbl$Value), , drop = FALSE]
  pd  <- list()
  for (d in unique(tbl$Dataset)) {
    sub  <- tbl[tbl$Dataset == d, , drop = FALSE]
    sims <- unique(sub$Simulator)
    cs   <- matrix(NA_real_, length(sims), length(cats),
                   dimnames = list(sims, paste0("Cat_", cats)))
    for (cc in cats) {
      cm <- sub[sub$Category == cc, , drop = FALSE]
      mets <- unique(cm$Metric); if (length(mets) == 0) next
      pm <- sapply(mets, function(mt) {
        x  <- cm[cm$Metric == mt, , drop = FALSE]
        v  <- setNames(x$Value, x$Simulator)
        lb <- isTRUE(x$Lower_better[1])
        rk <- rank(if (lb) v else -v, ties.method = "average", na.last = "keep")
        nn <- (rk - 1) / max(1, length(v) - 1)
        nn[match(sims, names(v))]
      })
      pm <- matrix(pm, nrow = length(sims))
      cs[, paste0("Cat_", cc)] <- rowMeans(pm, na.rm = TRUE)
    }
    pd[[d]] <- data.frame(Simulator = sims, cs, Dataset = d,
                          check.names = FALSE, row.names = NULL)
  }
  pd <- do.call(rbind, pd)
  ccl <- paste0("Cat_", cats)
  fin <- aggregate(pd[, ccl], list(Simulator = pd$Simulator), median, na.rm = TRUE)
  fin$Combined <- rowMeans(fin[, ccl], na.rm = TRUE)
  list(per_dataset = pd, final = fin[order(fin$Combined), , drop = FALSE])
}

cliffs_delta <- function(a, b) {
  a <- a[is.finite(a)]; b <- b[is.finite(b)]
  if (length(a) < 1 || length(b) < 1) return(NA_real_)
  (sum(outer(a, b, ">")) - sum(outer(a, b, "<"))) / (length(a) * length(b))
}

# ---- 1. mean +/- SD per metric ----------------------------------------------
ms <- aggregate(Value ~ Simulator + Dataset + Metric + Category, data = reps,
                FUN = function(v) c(mean = mean(v, na.rm = TRUE), sd = sd(v, na.rm = TRUE),
                                    n = sum(is.finite(v))))
metric_summary <- data.frame(ms[, c("Simulator","Dataset","Metric","Category")],
                             Mean = ms$Value[, "mean"], SD = ms$Value[, "sd"], n = ms$Value[, "n"])
write.csv(metric_summary, "metric_summary.csv", row.names = FALSE)

# ---- 2. Category D stability: PER-CATEGORY CV across replicates --------------
# Uses stability_by_category() (mean CV across each category's metrics over the
# 10 replicates) instead of the old A1-only CV, so reproducibility spans A,B,C,E.
stabcat <- stability_by_category(reps)
write.csv(stabcat, "category_D_stability.csv", row.names = FALSE)

stab_cols <- c("stab_A","stab_B","stab_C","stab_E")
d1 <- data.frame(
  Simulator = stabcat$Simulator, Dataset = stabcat$Dataset,
  D1_reproducibility_CV = rowMeans(stabcat[, stab_cols], na.rm = TRUE),
  stringsAsFactors = FALSE)

# CAUTION FLAG: exactly-zero CV everywhere => fixed internal seed (deterministic
# output), NOT measured reproducibility. Flag rather than report as "most stable".
zero_flag <- aggregate(D1_reproducibility_CV ~ Simulator, data = d1,
                       FUN = function(x) all(x == 0 | is.na(x)))
det_sims <- zero_flag$Simulator[zero_flag$D1_reproducibility_CV == 1]
if (length(det_sims) > 0)
  cat(sprintf("\n[flag] deterministic (fixed-seed) simulators, zero variance is an artifact: %s\n",
              paste(det_sims, collapse = ", ")))

d2 <- if (!is.null(boot)) data.frame(Simulator = boot$Simulator, Dataset = boot$Dataset,
                                     D2_robustness_CV = boot$Value) else NULL

Drows <- rbind(
  data.frame(Category = "D", Dataset = d1$Dataset, Simulator = d1$Simulator,
             Metric = "D1: Reproducibility CV", Value = d1$D1_reproducibility_CV,
             Lower_better = TRUE, stringsAsFactors = FALSE),
  if (!is.null(d2)) data.frame(Category = "D", Dataset = d2$Dataset, Simulator = d2$Simulator,
             Metric = "D2: Bootstrap robustness CV", Value = d2$D2_robustness_CV,
             Lower_better = TRUE, stringsAsFactors = FALSE))

# ---- 3. bootstrap 95% CI on ranks -------------------------------------------
abce <- reps[reps$Category %in% c("A","B","C","E") & is.finite(reps$Value), , drop = FALSE]
key  <- paste(abce$Dataset, abce$Simulator, abce$Metric, sep = "||")
vlist <- split(abce$Value, key)
skel  <- unique(abce[, c("Category","Dataset","Simulator","Metric","Lower_better")])
skel_key <- paste(skel$Dataset, skel$Simulator, skel$Metric, sep = "||")
allsims <- sort(unique(reps$Simulator))
rmat <- matrix(NA_real_, NBOOT, length(allsims), dimnames = list(NULL, allsims))
set.seed(20260612)
for (b in seq_len(NBOOT)) {
  skel$Value <- vapply(skel_key, function(k) { v <- vlist[[k]]; v[sample.int(length(v), 1)] }, numeric(1))
  tbl <- rbind(skel[, c("Category","Dataset","Simulator","Metric","Value","Lower_better")], Drows)
  fin <- rigor_score(tbl)$final
  r   <- rank(fin$Combined, ties.method = "min")
  rmat[b, match(fin$Simulator, allsims)] <- r
}
rank_ci <- data.frame(
  Simulator = allsims,
  Rank_median = apply(rmat, 2, median, na.rm = TRUE),
  Rank_lo = apply(rmat, 2, quantile, 0.025, na.rm = TRUE),
  Rank_hi = apply(rmat, 2, quantile, 0.975, na.rm = TRUE))
rank_ci <- rank_ci[order(rank_ci$Rank_median), ]
write.csv(rank_ci, "rank_confidence_intervals.csv", row.names = FALSE)

p_ci <- ggplot(rank_ci, aes(x = Rank_median, y = reorder(Simulator, -Rank_median))) +
  geom_errorbarh(aes(xmin = Rank_lo, xmax = Rank_hi), height = 0.25, color = "grey50") +
  geom_point(size = 3, color = "#E63946") +
  labs(title = "Overall rank with 95% bootstrap CI", subtitle = "Rank 1 = best",
       x = "rank", y = "") + theme_bw(12)
tryCatch(ggplot2::ggsave("rank_confidence_intervals.png", p_ci, width = 9, height = 6, dpi = 150),
         error = function(e) cat("CI plot:", conditionMessage(e), "\n"))

# ---- 4. pairwise Mann-Whitney + Cliff's delta, per metric per dataset --------
pairs_out <- list()
for (d in unique(reps$Dataset)) for (mt in unique(reps$Metric)) {
  sub  <- reps[reps$Dataset == d & reps$Metric == mt, , drop = FALSE]
  sims <- unique(sub$Simulator); if (length(sims) < 2) next
  for (i in 1:(length(sims) - 1)) for (j in (i + 1):length(sims)) {
    a <- sub$Value[sub$Simulator == sims[i]]; b <- sub$Value[sub$Simulator == sims[j]]
    p <- tryCatch(suppressWarnings(wilcox.test(a, b)$p.value), error = function(e) NA_real_)
    pairs_out[[length(pairs_out) + 1]] <- data.frame(
      Dataset = d, Metric = mt, Sim1 = sims[i], Sim2 = sims[j],
      p_value = p, cliffs_delta = cliffs_delta(a, b), stringsAsFactors = FALSE)
  }
}
pairwise <- do.call(rbind, pairs_out)
pairwise$p_adj_BH <- p.adjust(pairwise$p_value, method = "BH")
write.csv(pairwise, "pairwise_tests.csv", row.names = FALSE)

# ---- 4b. paired Wilcoxon SIGNED-RANK across datasets -------------------------
sr_out <- list()
for (mt in unique(metric_summary$Metric)) {
  sub  <- metric_summary[metric_summary$Metric == mt, , drop = FALSE]
  sims <- unique(sub$Simulator); if (length(sims) < 2) next
  mean_by <- function(s) { x <- sub[sub$Simulator == s, c("Dataset","Mean")]; setNames(x$Mean, x$Dataset) }
  for (i in 1:(length(sims) - 1)) for (j in (i + 1):length(sims)) {
    a <- mean_by(sims[i]); b <- mean_by(sims[j])
    dd <- intersect(names(a), names(b)); if (length(dd) < 2) next
    p <- tryCatch(suppressWarnings(wilcox.test(a[dd], b[dd], paired = TRUE)$p.value),
                  error = function(e) NA_real_)
    sr_out[[length(sr_out) + 1]] <- data.frame(
      Metric = mt, Sim1 = sims[i], Sim2 = sims[j], n_datasets = length(dd),
      signedrank_p = p, stringsAsFactors = FALSE)
  }
}
signedrank <- do.call(rbind, sr_out)
if (!is.null(signedrank)) {
  signedrank$p_adj_BH <- p.adjust(signedrank$signedrank_p, method = "BH")
  write.csv(signedrank, "pairwise_signedrank_across_datasets.csv", row.names = FALSE)
}

# ---- 5. within-category weight sensitivity (leave-one-metric-out) ------------
base_tbl  <- rbind(abce[, c("Category","Dataset","Simulator","Metric","Value","Lower_better")], Drows)
base_rank <- rigor_score(base_tbl)$final
base_ord  <- setNames(rank(base_rank$Combined, ties.method = "min"), base_rank$Simulator)
sens <- list()
for (mt in unique(base_tbl$Metric)) {
  loo <- rigor_score(base_tbl[base_tbl$Metric != mt, , drop = FALSE])$final
  loo_ord <- setNames(rank(loo$Combined, ties.method = "min"), loo$Simulator)
  common  <- intersect(names(base_ord), names(loo_ord))
  rho <- suppressWarnings(cor(base_ord[common], loo_ord[common], method = "spearman"))
  sens[[length(sens) + 1]] <- data.frame(
    Dropped_metric = mt, Spearman_vs_full = round(rho, 3),
    Top1_changed = names(which.min(base_ord)) != names(which.min(loo_ord)),
    stringsAsFactors = FALSE)
}
write.csv(do.call(rbind, sens), "weight_sensitivity.csv", row.names = FALSE)

# ---- 6. dissociability: all category pairs ----------------------------------
pdz <- rigor_score(base_tbl)$per_dataset
catpairs <- combn(cats, 2, simplify = FALSE)
diss <- list()
for (d in unique(pdz$Dataset)) {
  s <- pdz[pdz$Dataset == d, , drop = FALSE]
  for (cp in catpairs) {
    ca <- paste0("Cat_", cp[1]); cb <- paste0("Cat_", cp[2])
    
    ok <- !is.na(s[[ca]]) & !is.na(s[[cb]])
    if (sum(ok) < 3) next
    va <- s[[ca]][ok]; vb <- s[[cb]][ok]
    ra <- rank(va, ties.method = "average")
    rb <- rank(vb, ties.method = "average")
    
    tau <- suppressWarnings(cor(ra, rb, method = "kendall"))
    tau <- as.numeric(tau)[1]
    if (length(tau) != 1 || !is.finite(tau)) next
    
    perm <- replicate(2000, {
      cv <- suppressWarnings(cor(ra, sample(rb), method = "kendall"))
      if (length(cv) == 1) as.numeric(cv) else NA_real_
    })
    perm <- as.numeric(perm)
    perm <- perm[is.finite(perm)]
    
    pp <- if (length(perm) > 0) round(mean(abs(perm) >= abs(tau)), 4) else NA_real_
    diss[[length(diss) + 1]] <- data.frame(
      Dataset = d, Pair = paste(cp[1], "vs", cp[2]),
      Kendall_tau = round(tau, 3), perm_p = pp,
      n_sim = sum(ok), stringsAsFactors = FALSE)
  }
}
diss <- do.call(rbind, diss)
write.csv(diss, "dissociability.csv", row.names = FALSE)
pooled <- aggregate(cbind(Kendall_tau, perm_p) ~ Pair, data = diss,
                    FUN = function(x) round(mean(x, na.rm = TRUE), 3))
write.csv(pooled, "dissociability_pooled.csv", row.names = FALSE)
ab <- diss[diss$Pair == "A vs B", , drop = FALSE]
cat(sprintf("\nDissociability A vs B (low |tau| supports the principle):\n"))
if (nrow(ab) > 0) print(ab[, c("Dataset","Kendall_tau","perm_p")], row.names = FALSE)

# ---- 6b. repeated clustering ARI summary (downstream validation) ------------
dsn <- reps[reps$Category == "DOWNSTREAM" & reps$Metric == "Clustering ARI", , drop = FALSE]
if (nrow(dsn) > 0) {
  cl <- aggregate(Value ~ Simulator + Dataset, data = dsn,
                  FUN = function(v) c(mean = mean(v, na.rm = TRUE), sd = sd(v, na.rm = TRUE)))
  clustering_summary <- data.frame(cl[, c("Simulator","Dataset")],
    ARI_mean = cl$Value[, "mean"], ARI_sd = cl$Value[, "sd"])
  write.csv(clustering_summary, "clustering_ari_repeated.csv", row.names = FALSE)
}

# ---- 7. trustworthy-AI dimension mapping ------------------------------------
worst_f1 <- {
  f <- metric_summary[metric_summary$Metric == "E1: F1", ]
  if (nrow(f) > 0) f$Simulator[which.min(f$Mean)] else NA }
mean_d1 <- mean(d1$D1_reproducibility_CV, na.rm = TRUE)
tai <- data.frame(
  Dimension = c("Reliability","Transparency","Reproducibility","Risk mitigation"),
  Mapped_to = c("Category D1 (per-category reproducibility CV across re-simulations)",
                "Full open scoring pipeline + documented protocols",
                "Deterministic seeds; D1 reported per simulator",
                "Category E downstream failures (DE recovery)"),
  Evidence  = c(sprintf("mean D1 CV = %.3f", mean_d1),
                "code released",
                "stage 11 seeds fixed",
                sprintf("weakest DE recovery: %s (lowest mean F1)", worst_f1)),
  stringsAsFactors = FALSE)
write.csv(tai, "trustworthy_ai_map.csv", row.names = FALSE)

cat("\n[done] statistics written: metric_summary, category_D_stability,\n",
    "rank_confidence_intervals(.png), pairwise_tests, signedrank, weight_sensitivity,\n",
    "dissociability, trustworthy_ai_map\n")
