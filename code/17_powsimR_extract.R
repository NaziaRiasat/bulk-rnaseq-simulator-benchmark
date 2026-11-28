# =============================================================================
# 17_powsimR_extract.R — pull powsimR's native power curve (TPR + FDR at each
# sample size) from the saved simulation objects, for BRCA and TEP. This is
# powsimR's own power estimate and is kept separate from the compcodeR/Splatter
# scored curves. Reads powsimR_native_<DS>.rds written by stage 30.
# Output: results/powsimR_power_curve.csv + figure.
# =============================================================================
source("code/01_core.R")
suppressPackageStartupMessages({ library(powsimR); library(ggplot2) })

OUT   <- "results"
DSETS <- c("BRCA", "TEP")
N_GRID <- c(10, 15, 25, 50, 100)

rows <- list()
for (ds in DSETS) {
  f <- file.path(OUT, sprintf("powsimR_native_%s.rds", ds))
  if (!file.exists(f)) { cat("missing:", f, "\n"); next }
  pr <- readRDS(f)
  ev <- powsimR::evaluateDE(simRes = pr$sim, alpha.type = "adjusted",
          MTC = "BH", alpha.nominal = 0.05, stratify.by = "mean",
          target.by = "lfc", delta = 0)
  # marginal TPR / FDR are reported per sample-size setting
  tpr <- as.numeric(ev$TPR.marginal); fdr <- as.numeric(ev$FDR.marginal)
  n1  <- as.numeric(ev$n1)
  k   <- min(length(n1), length(tpr), length(fdr))
  rows[[ds]] <- data.frame(Dataset = ds, n_per_group = n1[seq_len(k)],
                           power = tpr[seq_len(k)], FDR = fdr[seq_len(k)])
  cat(sprintf("%s: ", ds)); cat(sprintf("n=%d p=%.2f ", n1[seq_len(k)], tpr[seq_len(k)])); cat("\n")
}
res <- do.call(rbind, rows)
write.csv(res, file.path(OUT, "powsimR_power_curve.csv"), row.names = FALSE)

p <- ggplot(res, aes(n_per_group, power, color = Dataset)) +
  geom_line() + geom_point(size = 2) +
  geom_hline(yintercept = 0.8, linetype = "dashed", color = "grey50") +
  scale_x_continuous(trans = "log10", breaks = N_GRID) +
  labs(x = "samples per group (log scale)", y = "power (TPR, BH-adjusted)",
       title = "powsimR native power estimate",
       subtitle = "powsimR's own evaluation; shown separately from the scored simulators") +
  theme_bw(11)
ggsave(file.path(OUT, "fig_powsimR_power_curve.png"), p, width = 6, height = 4, dpi = 140)

cat("\n[done] powsimR_power_curve.csv + fig_powsimR_power_curve.png\n")
