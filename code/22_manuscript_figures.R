# =============================================================================
# 22_manuscript_figures.R — Paper 1 figures matching the three-view results:
#  Fig1: per-category per-metric (grouped bars, one panel per category)
#  Fig2: dataset-wise category ranks (heatmap; winner varies by dataset)
#  Fig3: overall pooled category scores (heatmap, Cat_C penalised)
#  Fig4: network validity (two groups: produces networks vs degenerate)
# All from the FINAL CSVs so figures and tables are consistent.
# =============================================================================
suppressPackageStartupMessages({ library(ggplot2); library(reshape2) })
F <- "results/FINAL"
OUT <- file.path(F,"figures"); dir.create(OUT, showWarnings=FALSE, recursive=TRUE)

sim_cols <- c(seqgendiff="#e07b39", SimSeq="#2a9d5c", SPsimSeq="#c7a30a",
              powsimR="#6c5ce7", compcodeR="#c0392b", Splatter="#d63384", SimBU="#8a6d3b")
th <- theme_minimal(base_size=11) +
  theme(panel.grid.minor=element_blank(), axis.text.x=element_text(angle=40,hjust=1,size=8),
        legend.position="bottom", legend.title=element_blank(),
        plot.title=element_text(face="bold",size=12), strip.text=element_text(face="bold",size=9))

## Fig 2: dataset-wise category scores heatmap
t3 <- read.csv(file.path("results/FINAL/FINAL_category_scores_per_dataset_Cpenalised.csv"))
m <- melt(t3, id.vars=c("Simulator","Dataset"), variable.name="Category", value.name="Score")
m$Category <- sub("Cat_","",m$Category)
p2 <- ggplot(m, aes(Category, Simulator, fill=Score)) +
  geom_tile(colour="white") + facet_wrap(~Dataset, nrow=1) +
  scale_fill_gradient(low="#1a9850", high="#d73027", na.value="grey85", name="score (low=better)") +
  geom_text(aes(label=ifelse(is.na(Score),"-",sprintf("%.2f",Score))), size=2.4) +
  labs(title="Category scores by dataset (lower = better)", x="category", y=NULL) + th
ggsave(file.path(OUT,"Fig2_datasetwise_heatmap.png"), p2, width=12, height=3.6, dpi=200)
cat("Fig2 done\n")

## Fig 3: overall pooled scores heatmap
pool <- read.csv(file.path("results/FINAL/FINAL_category_scores_pooled_Cpenalised.csv"))
pm <- melt(pool[,c("Simulator","Cat_A","Cat_B","Cat_C","Cat_D","Cat_E")],
           id.vars="Simulator", variable.name="Category", value.name="Score")
pm$Category <- sub("Cat_","",pm$Category)
ord <- pool$Simulator[order(pool$Overall)]
pm$Simulator <- factor(pm$Simulator, levels=rev(ord))
p3 <- ggplot(pm, aes(Category, Simulator, fill=Score)) +
  geom_tile(colour="white") +
  scale_fill_gradient(low="#1a9850", high="#d73027", name="score (low=better)") +
  geom_text(aes(label=sprintf("%.2f",Score)), size=3) +
  labs(title="Pooled category scores (median across datasets; Cat C penalised)", x="category", y=NULL) + th
ggsave(file.path(OUT,"Fig3_overall_heatmap.png"), p3, width=6.5, height=3.8, dpi=200)
cat("Fig3 done\n")

## Fig 4: network validity two-group bar
val <- read.csv(file.path("results/FINAL/FINAL_network_validity_summary.csv"))
val$Simulator <- factor(val$Simulator, levels=val$Simulator[order(val$frac_datasets_usable_network)])
val$grp <- ifelse(val$frac_datasets_usable_network>=0.8,"produces networks","degenerate / empty")
p4 <- ggplot(val, aes(Simulator, frac_datasets_usable_network, fill=grp)) +
  geom_col(width=0.7) + coord_flip() +
  scale_fill_manual(values=c("produces networks"="#1a9850","degenerate / empty"="#d73027")) +
  scale_y_continuous(limits=c(0,1.02), expand=c(0,0)) +
  labs(title="Which simulators produce usable co-expression networks",
       y="fraction of datasets with a non-degenerate network", x=NULL) + th
ggsave(file.path(OUT,"Fig4_network_validity.png"), p4, width=7, height=3.2, dpi=200)
cat("Fig4 done\n")

## Fig 1: per-category per-metric (one file per category, grouped bars)
for (cc in c("A","B","C","E")) {
  d <- read.csv(sprintf("results/FINAL/FINAL_permetric_pooled_cat%s.csv", cc))
  dm <- melt(d, id.vars="Metric", variable.name="Simulator", value.name="Value")
  dm <- dm[dm$Simulator %in% names(sim_cols),]
  dm$Simulator <- factor(dm$Simulator, levels=names(sim_cols))
  p <- ggplot(dm, aes(Simulator, Value, fill=Simulator)) +
    geom_col(width=0.75) + facet_wrap(~Metric, scales="free_y", ncol=3) +
    scale_fill_manual(values=sim_cols) +
    labs(title=sprintf("Category %s - per-metric pooled values (across datasets)", cc), x=NULL, y="value") +
    th + theme(legend.position="none", axis.text.x=element_text(angle=90,hjust=1,vjust=0.5,size=7))
  nm <- length(unique(dm$Metric)); h <- max(3.4, ceiling(nm/3)*2.1)
  ggsave(file.path(OUT, sprintf("Fig1_permetric_cat%s.png", cc)), p, width=10, height=h, dpi=200)
  cat("Fig1 cat", cc, "done\n")
}
cat("\nall Paper 1 figures written to", OUT, "\n")
