# =============================================================================
# 13_category_lineplots.R — "zigzag" line plots: per-category score across
# datasets, one facet per category, lines connecting each simulator. Clearer than
# the bubble chart for showing regime-dependence within each category.
# Uses the per-dataset category scores (T3) from the corrected data.
# =============================================================================
source("code/01_core.R")
suppressPackageStartupMessages(library(ggplot2))
OUT <- "results"; dir.create(OUT, showWarnings=FALSE, recursive=TRUE)

t3 <- read.csv(file.path(OUT,"T3_category_scores_perdataset.csv"), check.names=FALSE)
# long format: Simulator, Dataset, Category, score
long <- reshape(t3, varying=grep("Cat_", colnames(t3), value=TRUE),
                v.names="score", timevar="Category",
                times=sub("Cat_","",grep("Cat_",colnames(t3),value=TRUE)),
                direction="long")
long$Category <- factor(long$Category, levels=c("A","B","C","D","E"),
  labels=c("A: Marginals","B: Dependence","C: Networks","D: Stability","E: DE recovery"))
# order datasets by sample size
ds_order <- c("NSCLC","TEP","LUAD","AD","BRCA")
long$Dataset <- factor(long$Dataset, levels=ds_order)

p <- ggplot(long, aes(Dataset, score, color=Simulator, group=Simulator)) +
  geom_line(linewidth=0.8, na.rm=TRUE) +
  geom_point(size=2, na.rm=TRUE) +
  facet_wrap(~Category, nrow=1) +
  labs(title="Per-category performance across datasets",
       subtitle="Lower = better | each panel a category | lines connect a simulator across datasets",
       x="Dataset (by sample size)", y="Category score (lower=better)") +
  theme_bw(11) +
  theme(axis.text.x=element_text(angle=45, hjust=1),
        legend.position="right",
        panel.grid.minor=element_blank())

ggsave(file.path(OUT,"fig_paper1_category_lineplots.png"), p, width=14, height=4.2, dpi=150)
cat("[done] fig_paper1_category_lineplots.png written to", OUT, "\n")

# also a per-dataset RANK version (1=best) for clarity
t4 <- read.csv(file.path(OUT,"T4_category_ranks_perdataset.csv"), check.names=FALSE)
longr <- reshape(t4, varying=grep("Rank_", colnames(t4), value=TRUE),
                 v.names="rank", timevar="Category",
                 times=sub("Rank_","",grep("Rank_",colnames(t4),value=TRUE)),
                 direction="long")
longr$Category <- factor(longr$Category, levels=c("A","B","C","D","E"),
  labels=c("A: Marginals","B: Dependence","C: Networks","D: Stability","E: DE recovery"))
longr$Dataset <- factor(longr$Dataset, levels=ds_order)
pr <- ggplot(longr, aes(Dataset, rank, color=Simulator, group=Simulator)) +
  geom_line(linewidth=0.8, na.rm=TRUE) + geom_point(size=2, na.rm=TRUE) +
  facet_wrap(~Category, nrow=1) + scale_y_reverse(breaks=1:7) +
  labs(title="Per-category RANK across datasets (1=best, top)",
       subtitle="Lines connect a simulator across datasets | shows regime-dependence",
       x="Dataset (by sample size)", y="Rank (1=best)") +
  theme_bw(11) + theme(axis.text.x=element_text(angle=45,hjust=1),
                        panel.grid.minor=element_blank())
ggsave(file.path(OUT,"fig_paper1_category_rank_lineplots.png"), pr, width=14, height=4.2, dpi=150)
cat("[done] fig_paper1_category_rank_lineplots.png written\n")
