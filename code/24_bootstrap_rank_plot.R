# =============================================================================
# 24_bootstrap_rank_plot.R — rank uncertainty under two bootstraps.
#  dataset bootstrap  : resamples datasets -> how well a simulator does across
#                       different reference data (accuracy)
#  replicate bootstrap: resamples the 10 runs -> how consistently a simulator
#                       repeats itself (self-consistency)
# The two give different orderings, which is the point of showing both.
# Reads rank_ci_comparison.csv.
# =============================================================================
suppressPackageStartupMessages({ library(ggplot2); library(dplyr) })
OUT <- "results"
d <- read.csv(file.path(OUT,"rank_ci_comparison.csv"))

METHODS <- c("seqgendiff","SimSeq","SPsimSeq","powsimR","compcodeR","Splatter","SimBU")
pal <- c(seqgendiff="#2a78d6", SimSeq="#1baf7a", SPsimSeq="#eda100",
         powsimR="#4a3aa7", compcodeR="#e34948", Splatter="#e87ba4", SimBU="#eb6834")

long <- rbind(
  data.frame(Simulator=d$Simulator, type="Dataset bootstrap\n(accuracy across datasets)",
             med=d$dataset_median, lo=d$dataset_lo, hi=d$dataset_hi),
  data.frame(Simulator=d$Simulator, type="Replicate bootstrap\n(consistency across runs)",
             med=d$replicate_median, lo=d$replicate_lo, hi=d$replicate_hi))
long$Simulator <- factor(long$Simulator, levels=rev(METHODS))

p <- ggplot(long, aes(med, Simulator, colour=Simulator)) +
  geom_errorbarh(aes(xmin=lo, xmax=hi), height=0.25, linewidth=0.5) +
  geom_point(size=2.6) +
  facet_wrap(~ type, nrow=1) +
  scale_x_continuous(breaks=1:7, limits=c(0.7,7.3)) +
  scale_colour_manual(values=pal, guide="none") +
  labs(x="rank (1 = best)", y=NULL,
       title="Rank uncertainty under two bootstraps",
       subtitle="Left: how a simulator ranks across different datasets. Right: how consistently it repeats across its own runs.",
       caption="Replicate-bootstrap intervals have zero width because the resampled ranks did not vary; they show ordering, not uncertainty.") +
  theme_bw(9) +
  theme(strip.background=element_rect(fill="grey95", colour=NA),
        strip.text=element_text(size=8.5),
        panel.grid.minor=element_blank(),
        plot.title=element_text(size=11), plot.subtitle=element_text(size=8),
        plot.caption=element_text(size=7, hjust=0, colour="grey30"))
ggsave(file.path(OUT,"bootstrap_rank_uncertainty.png"), p, width=9, height=4.2, dpi=300)
ggsave(file.path(OUT,"bootstrap_rank_uncertainty.pdf"), p, width=9, height=4.2)

# slope view: how each simulator moves between the two criteria
sl <- data.frame(Simulator=d$Simulator,
                 Accuracy=d$dataset_median, Consistency=d$replicate_median)
sl2 <- rbind(data.frame(Simulator=sl$Simulator, x="Accuracy", rank=sl$Accuracy),
             data.frame(Simulator=sl$Simulator, x="Consistency", rank=sl$Consistency))
sl2$Simulator <- factor(sl2$Simulator, levels=METHODS)
p2 <- ggplot(sl2, aes(x, rank, colour=Simulator, group=Simulator)) +
  geom_line(linewidth=0.8) + geom_point(size=2.4) +
  scale_y_reverse(breaks=1:7) +
  scale_colour_manual(values=pal, name="simulator") +
  labs(x=NULL, y="rank (1 = best, at top)",
       title="Accuracy against self-consistency",
       subtitle="Lines crossing show that a simulator's standing depends on which criterion is used") +
  theme_bw(10) +
  theme(panel.grid.minor=element_blank(), legend.position="right",
        plot.title=element_text(size=11), plot.subtitle=element_text(size=8))
ggsave(file.path(OUT,"bootstrap_rank_slope.png"), p2, width=7, height=4.5, dpi=300)
ggsave(file.path(OUT,"bootstrap_rank_slope.pdf"), p2, width=7, height=4.5)
cat("saved bootstrap_rank_uncertainty and bootstrap_rank_slope (png + pdf)\n")
