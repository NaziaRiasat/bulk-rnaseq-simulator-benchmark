# =============================================================================
# 23_stability_and_ranking_plots.R — corrected Category D plot + updated overall
# ranking plot, using the FIXED powsimR stability (degenerate stab_C excluded).
# Writes to results/FINAL/.
# =============================================================================
suppressPackageStartupMessages({ library(ggplot2); library(dplyr) })
source("code/01_core.R")
FIN <- "results/FINAL"
pal <- c(seqgendiff="#2a78d6", SimSeq="#1baf7a", SPsimSeq="#eda100",
         compcodeR="#d1495b", powsimR="#8a5fbf", Splatter="#e07b39", SimBU="#5aa9a2")

# ---- corrected Category D (degenerate stab_C excluded) ----
reps <- readRDS("intermediate/bench_reps_all_powsimR_fixed.rds")
stabcat <- stability_by_category(reps)
val <- read.csv(file.path(FIN,"FINAL_network_validity_summary.csv"))
degen <- val$Simulator[val$frac_datasets_usable_network < 0.5]
stabcat$stab_C[stabcat$Simulator %in% degen] <- NA
stab_cols <- c("stab_A","stab_B","stab_C","stab_E")
stabcat$meanCV <- rowMeans(stabcat[,stab_cols], na.rm=TRUE)
# per-dataset mean CV (raw, for the boxplot) + pooled normalized Cat_D
catD_pooled <- stabcat %>% filter(is.finite(meanCV)) %>% group_by(Dataset) %>%
  mutate(N=n(), NormD=if(N[1]>=2)(rank(meanCV,ties.method="average")-1)/(N-1) else NA_real_) %>%
  ungroup() %>% group_by(Simulator) %>%
  summarise(Cat_D=mean(NormD,na.rm=TRUE), .groups="drop") %>% arrange(Cat_D)
catD_pooled$Simulator <- factor(catD_pooled$Simulator, levels=catD_pooled$Simulator)

# PLOT 1: Category D bar (lower = more stable)
p1 <- ggplot(catD_pooled, aes(Simulator, Cat_D, fill=Simulator)) +
  geom_col(width=0.7) + geom_text(aes(label=sprintf("%.3f",Cat_D)), vjust=-0.4, size=3.4) +
  scale_fill_manual(values=pal, guide="none") + ylim(0,1) +
  labs(title="Category D: run-to-run stability (corrected)",
    subtitle="Rank-normalized replicate CV (lower = more reproducible). Degenerate-network stability excluded. powsimR re-run with varying seeds.",
    x=NULL, y="Category D score (lower = more stable)") +
  theme_bw(base_size=13) + theme(plot.title=element_text(face="bold"),
    plot.subtitle=element_text(size=9,colour="grey40"), axis.text.x=element_text(angle=25,hjust=1))
ggsave(file.path(FIN,"FINAL_CatD_corrected.png"), p1, width=8, height=5, dpi=200)
ggsave(file.path(FIN,"FINAL_CatD_corrected.pdf"), p1, width=8, height=5)

# ---- updated overall ranking (with corrected Cat_D) ----
comp <- read.csv(file.path(FIN,"FINAL_composite_ranking_correctedCatD.csv"))
if(!file.exists(file.path(FIN,"FINAL_composite_ranking_correctedCatD.csv"))){
  # rebuild if not saved
  t3 <- read.csv(file.path(FIN,"FINAL_category_scores_per_dataset_Cpenalised.csv"))
  pa <- t3 %>% group_by(Simulator) %>% summarise(across(c(Cat_A,Cat_B,Cat_C,Cat_E), ~median(.,na.rm=TRUE)), .groups="drop")
  comp <- merge(pa, catD_pooled, by="Simulator")
  comp$Combined <- rowMeans(comp[,c("Cat_A","Cat_B","Cat_C","Cat_D","Cat_E")], na.rm=TRUE)
  comp <- comp[order(comp$Combined),]; comp$Rank <- seq_len(nrow(comp))
}
comp$Simulator <- factor(comp$Simulator, levels=comp$Simulator[order(comp$Combined)])

# PLOT 2: overall ranking bar (Combined, lower = better)
p2 <- ggplot(comp, aes(Simulator, Combined, fill=Simulator)) +
  geom_col(width=0.7) + geom_text(aes(label=sprintf("%.3f",Combined)), vjust=-0.4, size=3.4) +
  scale_fill_manual(values=pal, guide="none") + ylim(0, max(comp$Combined)*1.12) +
  labs(title="Overall simulator ranking (corrected Category D)",
    subtitle="Composite of Categories A-E (lower = better). Ranking unchanged; only the stability column is corrected.",
    x=NULL, y="Combined score (lower = better)") +
  theme_bw(base_size=13) + theme(plot.title=element_text(face="bold"),
    plot.subtitle=element_text(size=9,colour="grey40"), axis.text.x=element_text(angle=25,hjust=1))
ggsave(file.path(FIN,"FINAL_overall_ranking_correctedCatD.png"), p2, width=8, height=5, dpi=200)
ggsave(file.path(FIN,"FINAL_overall_ranking_correctedCatD.pdf"), p2, width=8, height=5)

cat("[done] wrote FINAL_CatD_corrected.png and FINAL_overall_ranking_correctedCatD.png\n")
cat("\nCategory D order (most->least stable):\n"); print(catD_pooled)
cat("\nOverall ranking:\n"); print(comp[order(comp$Combined),c("Simulator","Combined")])



# ============================================================
# Supplementary Figure S1
# Dataset-specific simulator rankings across all categories
# (Updated with corrected Category D)
# ============================================================

library(tidyverse)

FIN <- "results/FINAL"

# ------------------------------------------------------------
# Original category scores
# ------------------------------------------------------------

base_scores <- read_csv(
  file.path(FIN,
            "FINAL_category_scores_per_dataset_Cpenalised.csv"),
  show_col_types = FALSE
)

# ------------------------------------------------------------
# Corrected Category D
# ------------------------------------------------------------

Dnew <- read_csv(
  file.path(FIN,
            "FINAL_CatD_per_dataset_corrected.csv"),
  show_col_types = FALSE
) %>%
  transmute(
    Dataset,
    Simulator,
    Cat_D = NormD
  )

# ------------------------------------------------------------
# Replace old Category D
# ------------------------------------------------------------

scores <- base_scores %>%
  select(-Cat_D) %>%
  left_join(
    Dnew,
    by = c("Dataset","Simulator")
  )

# ------------------------------------------------------------
# Long format
# ------------------------------------------------------------

rank_dat <- scores %>%
  pivot_longer(
    cols = starts_with("Cat_"),
    names_to = "Category",
    values_to = "Score"
  ) %>%
  mutate(
    
    Category = str_remove(Category,"Cat_"),
    
    # AD excluded from Category C
    Score = if_else(
      Dataset=="AD" &
        Category=="C",
      NA_real_,
      Score
    )
  )

# ------------------------------------------------------------
# Compute ranks
# ------------------------------------------------------------

rank_dat <- rank_dat %>%
  group_by(Dataset,Category) %>%
  mutate(
    
    Rank = if_else(
      is.na(Score),
      NA_real_,
      min_rank(Score)
    )
    
  ) %>%
  ungroup()

# ------------------------------------------------------------
# Factor ordering
# ------------------------------------------------------------

dataset_order <- c(
  "TEP",
  "NSCLC",
  "BRCA",
  "AD",
  "LUAD"
)

sim_order <- c(
  "seqgendiff",
  "SimSeq",
  "SPsimSeq",
  "powsimR",
  "compcodeR",
  "Splatter",
  "SimBU"
)

rank_dat <- rank_dat %>%
  mutate(
    
    Dataset=factor(
      Dataset,
      levels=dataset_order
    ),
    
    Simulator=factor(
      Simulator,
      levels=rev(sim_order)
    ),
    
    Category=factor(
      Category,
      levels=c("A","B","C","D","E"),
      labels=c(
        "A\nMarginal",
        "B\nDependence",
        "C\nNetwork",
        "D\nStability",
        "E\nDE recovery"
      )
    )
    
  )

# ------------------------------------------------------------
# Heatmap
# ------------------------------------------------------------

pS1 <- ggplot(
  rank_dat,
  aes(
    Dataset,
    Simulator,
    fill=Rank
  )
)+
  
  geom_tile(
    colour="white",
    linewidth=0.5
  )+
  
  geom_text(
    aes(
      label=ifelse(
        is.na(Rank),
        "",
        Rank
      )
    ),
    size=4.2,
    fontface="bold"
  )+
  
  facet_wrap(
    ~Category,
    nrow=1
  )+
  
  scale_fill_gradientn(
    
    colours=c(
      "#0B6E4F",
      "#74C476",
      "#FEE08B",
      "#F46D43",
      "#A50026"
    ),
    
    limits=c(1,7),
    
    breaks=1:7,
    
    name="Rank"
    
  )+
  
  labs(
    
    title="Dataset-specific simulator rankings across evaluation categories",
    
    subtitle="Rank 1 indicates the strongest performance within each dataset and category. AD was not evaluated for Category C.",
    
    x=NULL,
    y=NULL
    
  )+
  
  theme_bw(base_size=12)+
  
  theme(
    
    plot.title=element_text(face="bold"),
    
    plot.subtitle=element_text(size=10),
    
    strip.text=element_text(face="bold"),
    
    panel.grid=element_blank(),
    
    axis.text.x=element_text(
      angle=35,
      hjust=1
    )
    
  )

print(pS1)

ggsave(
  file.path(
    FIN,
    "FigS1_dataset_heatmap_corrected.pdf"
  ),
  pS1,
  width=14,
  height=5
)

ggsave(
  file.path(
    FIN,
    "FigS1_dataset_heatmap_corrected.png"
  ),
  pS1,
  width=14,
  height=5,
  dpi=600
)




# =============================================================================
# FINAL FIGURE 10 — corrected replicate stability
# =============================================================================


source("code/01_core.R")

library(tidyverse)

# -------------------------------------------------------------------------
# 1. Corrected replicate object
# -------------------------------------------------------------------------

reps <- readRDS(
  "intermediate/bench_reps_all_powsimR_fixed.rds"
)

# -------------------------------------------------------------------------
# 2. Metrics that contribute to A, B, C, E stability
# -------------------------------------------------------------------------

metric_keep <- unlist(
  SCORE_METRICS[c("A", "B", "C", "E")],
  use.names = FALSE
)

# -------------------------------------------------------------------------
# 3. CV for each dataset × simulator × category × metric
# -------------------------------------------------------------------------

stab <- reps %>%
  filter(
    Category %in% c("A", "B", "C", "E"),
    Metric %in% metric_keep
  ) %>%
  group_by(
    Dataset,
    Simulator,
    Category,
    Metric
  ) %>%
  summarise(
    n_defined = sum(is.finite(Value)),
    
    cv = ifelse(
      n_defined >= 3 &&
        is.finite(mean(Value, na.rm = TRUE)) &&
        mean(Value, na.rm = TRUE) != 0,
      
      sd(Value, na.rm = TRUE) /
        abs(mean(Value, na.rm = TRUE)),
      
      NA_real_
    ),
    
    .groups = "drop"
  )

# -------------------------------------------------------------------------
# 4. Apply final Category C evaluability rule
#    density <= 1e-4 -> no interpretable network stability
# -------------------------------------------------------------------------

net_status <- reps %>%
  filter(Metric == "C1: Density (sim)") %>%
  group_by(Dataset, Simulator) %>%
  summarise(
    sim_density = mean(Value, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  mutate(
    usable_C =
      is.finite(sim_density) &
      sim_density > 1e-4
  )

stab <- stab %>%
  left_join(
    net_status,
    by = c("Dataset", "Simulator")
  ) %>%
  mutate(
    cv = if_else(
      Category == "C" & !(usable_C %in% TRUE),
      NA_real_,
      cv
    ),
    
    CategoryLab = recode(
      Category,
      A = "A: Marginals",
      B = "B: Dependence",
      C = "C: Network topology",
      E = "E: DE recovery"
    )
  )

# -------------------------------------------------------------------------
# 5. Plot ordering and colours
# -------------------------------------------------------------------------

sim_order <- c(
  "seqgendiff",
  "SimSeq",
  "SPsimSeq",
  "powsimR",
  "compcodeR",
  "Splatter",
  "SimBU"
)

sim_cols <- c(
  "seqgendiff" = "#07889B",
  "SimSeq"     = "#428ECC",
  "SPsimSeq"   = "#59A653",
  "powsimR"    = "#E89C2E",
  "compcodeR"  = "#CF7137",
  "Splatter"   = "#9364B5",
  "SimBU"      = "#747D8C"
)

stab <- stab %>%
  mutate(
    Simulator = factor(
      Simulator,
      levels = sim_order
    ),
    
    CategoryLab = factor(
      CategoryLab,
      levels = c(
        "A: Marginals",
        "B: Dependence",
        "C: Network topology",
        "E: DE recovery"
      )
    )
  )

# -------------------------------------------------------------------------
# 6. Figure
# -------------------------------------------------------------------------

p_stability <- ggplot(
  stab,
  aes(
    x = Simulator,
    y = cv,
    fill = Simulator
  )
) +
  geom_boxplot(
    width = 0.70,
    linewidth = 0.45,
    outlier.alpha = 0.55,
    outlier.size = 1.5,
    na.rm = TRUE
  ) +
  facet_wrap(
    ~ CategoryLab,
    nrow = 1,
    scales = "free_y"
  ) +
  scale_fill_manual(
    values = sim_cols,
    drop = FALSE
  ) +
  labs(
    title =
      "Replicate-to-replicate variability differs across simulators and evaluation categories",
    subtitle =
      "Lower coefficients of variation indicate less variation across repeated simulations",
    x = NULL,
    y = "Coefficient of variation"
  ) +
  theme_minimal(base_size = 11) +
  theme(
    plot.title = element_text(
      face = "bold",
      size = 14
    ),
    
    plot.subtitle = element_text(
      size = 10,
      margin = margin(b = 8)
    ),
    
    strip.text = element_text(
      face = "bold",
      size = 10.5
    ),
    
    strip.background = element_rect(
      fill = "grey96",
      color = NA
    ),
    
    axis.text.x = element_text(
      angle = 45,
      hjust = 1,
      color = "black",
      size = 8
    ),
    
    axis.text.y = element_text(
      color = "black"
    ),
    
    panel.grid.minor = element_blank(),
    
    legend.position = "none"
  )

print(p_stability)

# -------------------------------------------------------------------------
# 7. Save
# -------------------------------------------------------------------------

ggsave(
  "figures/Fig10_stability_boxplots_corrected.pdf",
  p_stability,
  width = 13,
  height = 4.8,
  units = "in"
)

ggsave(
  "figures/Fig10_stability_boxplots_corrected.png",
  p_stability,
  width = 13,
  height = 4.8,
  units = "in",
  dpi = 600,
  bg = "white"
)

cat("\nFinal corrected Figure 10 saved.\n")
