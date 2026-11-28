# =============================================================================
# Paper I: publication-quality manuscript and supplementary figures
# =============================================================================
#
# Repository-facing figure-generation script for:
# "A multidimensional benchmark of bulk RNA-seq simulators for task-specific
#  evaluation of simulation fidelity"
#
# Run from anywhere inside the repository. The script automatically locates the
# repository root, reads only repository-relative inputs, and writes figures to
# the top-level figures/ directory.
#
# Required packages:
#   tidyverse, patchwork, ggrepel, scales
#
# Main outputs retained from the final plotting workflow:
#   Figure2_category_rank_lineplots_FINAL.{pdf,png}
#   Fig3_category_bubble.{pdf,png}
#   Fig4_network_usability.{pdf,png}
#   Fig6_category_dissociability.{pdf,png}
#   Fig7_overall_rank_uncertainty_FINAL.{pdf,png}
#   Fig9_metric_level_atlas_FINAL.{pdf,png}
#   Fig10_stability_boxplots_corrected.{pdf,png}
#   Fig11_sample_size_power.{pdf,png}
#
# Supplementary outputs:
#   FigS_functional_coherence.{pdf,png}
#   SuppFig_Category_A_metrics.{pdf,png}
#   SuppFig_Category_B_metrics.{pdf,png}
#   SuppFig_Category_C_metrics.{pdf,png}
#   SuppFig_Category_E_metrics.{pdf,png}
#
# Notes:
#   * Simulator identifiers are kept exactly as stored in the benchmark files
#     (including "SimBU") so joins and factor ordering remain unchanged.
#   * This script does not rerun the benchmark simulations.
#   * Obsolete/duplicate plotting blocks from the working script were removed.
# =============================================================================

# ---- Packages ----------------------------------------------------------------
required_packages <- c("tidyverse", "patchwork", "ggrepel", "scales")
missing_packages <- required_packages[
  !vapply(required_packages, requireNamespace, logical(1), quietly = TRUE)
]

if (length(missing_packages) > 0) {
  stop(
    "Missing required package(s): ",
    paste(missing_packages, collapse = ", "),
    ". Install them before running this script."
  )
}

suppressPackageStartupMessages({
  library(tidyverse)
  library(patchwork)
  library(ggrepel)
  library(scales)
})

# ---- Repository paths ---------------------------------------------------------
find_repo_root <- function(start = getwd()) {
  current <- normalizePath(start, winslash = "/", mustWork = TRUE)

  repeat {
    if (
      file.exists(file.path(current, "run_all.R")) &&
      dir.exists(file.path(current, "code")) &&
      dir.exists(file.path(current, "results"))
    ) {
      return(current)
    }

    parent <- dirname(current)
    if (identical(parent, current)) {
      stop(
        "Could not locate repository root. Run this script from inside the ",
        "bulk-rnaseq-simulator-benchmark repository."
      )
    }
    current <- parent
  }
}

repo_root  <- find_repo_root()
results_dir <- file.path(repo_root, "results", "FINAL")
figures_dir <- file.path(repo_root, "figures")

dir.create(figures_dir, showWarnings = FALSE, recursive = TRUE)

# Search preferred repository locations for an input file. Canonical final
# results are preferred over broader results/intermediate/data directories.
resolve_input <- function(filename, alternatives = character()) {
  names_to_try <- unique(c(filename, alternatives))
  preferred_dirs <- c(
    results_dir,
    file.path(repo_root, "results"),
    file.path(repo_root, "intermediate"),
    file.path(repo_root, "data"),
    file.path(repo_root, "frozen_inputs"),
    repo_root
  )

  for (nm in names_to_try) {
    candidates <- file.path(preferred_dirs, nm)
    hit <- candidates[file.exists(candidates)]
    if (length(hit) > 0) {
      return(normalizePath(hit[[1]], winslash = "/", mustWork = TRUE))
    }
  }

  # Last resort: recursive repository search by exact basename.
  all_files <- list.files(
    repo_root,
    recursive = TRUE,
    full.names = TRUE,
    include.dirs = FALSE
  )

  for (nm in names_to_try) {
    hit <- all_files[basename(all_files) == nm]
    if (length(hit) == 1) {
      return(normalizePath(hit, winslash = "/", mustWork = TRUE))
    }
    if (length(hit) > 1) {
      stop(
        "Multiple copies of required input '", nm,
        "' were found. Keep one canonical copy or specify the path explicitly.\n",
        paste(hit, collapse = "\n")
      )
    }
  }

  stop(
    "Required input file not found: ", filename,
    if (length(alternatives) > 0) {
      paste0(" (alternatives checked: ", paste(alternatives, collapse = ", "), ")")
    } else {
      ""
    }
  )
}

read_required_csv <- function(filename, alternatives = character()) {
  path <- resolve_input(filename, alternatives)
  message("Reading: ", sub(paste0("^", repo_root, "/?"), "", path))
  readr::read_csv(path, show_col_types = FALSE)
}

# ---- Shared plotting definitions ---------------------------------------------
sim_cols <- c(
  "seqgendiff" = "#007C91",
  "SimSeq"     = "#3A86C8",
  "SPsimSeq"   = "#59A14F",
  "powsimR"    = "#E6A23C",
  "compcodeR"  = "#C76D3A",
  "Splatter"   = "#9B6FB6",
  "SimBU"      = "#6B7280"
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

dataset_order <- c("TEP", "NSCLC", "BRCA", "AD", "LUAD")

paper_theme <- theme_minimal(base_size = 12) +
  theme(
    plot.title = element_text(face = "bold", size = 14, margin = margin(b = 8)),
    plot.subtitle = element_text(size = 10.5, margin = margin(b = 12)),
    axis.title = element_text(face = "bold"),
    axis.text = element_text(color = "black"),
    strip.text = element_text(face = "bold", size = 11),
    strip.background = element_blank(),
    panel.grid.minor = element_blank(),
    panel.grid.major.x = element_blank(),
    legend.title = element_text(face = "bold"),
    legend.position = "bottom",
    plot.margin = margin(8, 12, 8, 8)
  )

save_figure <- function(plot, name, width, height, dpi = 600) {
  pdf_path <- file.path(figures_dir, paste0(name, ".pdf"))
  png_path <- file.path(figures_dir, paste0(name, ".png"))

  ggsave(
    filename = pdf_path,
    plot = plot,
    width = width,
    height = height,
    units = "in",
    device = "pdf"
  )

  ggsave(
    filename = png_path,
    plot = plot,
    width = width,
    height = height,
    units = "in",
    dpi = dpi,
    bg = "white"
  )

  message("Saved: ", basename(pdf_path), " and ", basename(png_path))
}

# =============================================================================
# Figure 2: per-category simulator ranks across datasets
# =============================================================================
base_scores <- read_required_csv("FINAL_category_scores_per_dataset_Cpenalised.csv")
Dnew <- read_required_csv("FINAL_CatD_per_dataset_corrected.csv") %>%
  transmute(Dataset, Simulator, Cat_D = NormD)

scores <- base_scores %>%
  select(-Cat_D) %>%
  left_join(Dnew, by = c("Dataset", "Simulator"))

rank_dat <- scores %>%
  pivot_longer(
    cols = all_of(c("Cat_A", "Cat_B", "Cat_C", "Cat_D", "Cat_E")),
    names_to = "Category",
    values_to = "Score"
  ) %>%
  mutate(
    Category = str_remove(Category, "^Cat_"),
    # AD remains outside the primary Category C evaluation.
    Score = if_else(Dataset == "AD" & Category == "C", NA_real_, Score)
  ) %>%
  group_by(Dataset, Category) %>%
  mutate(
    Rank = if_else(
      is.na(Score),
      NA_real_,
      as.numeric(min_rank(Score))
    )
  ) %>%
  ungroup() %>%
  mutate(
    Dataset = factor(Dataset, levels = dataset_order),
    Simulator = factor(Simulator, levels = sim_order),
    Category = factor(
      Category,
      levels = c("A", "B", "C", "D", "E"),
      labels = c(
        "A  Marginal fidelity",
        "B  Dependence",
        "C  Network topology",
        "D  Stability",
        "E  DE recovery"
      )
    )
  ) %>%
  arrange(Simulator, Category, Dataset) %>%
  group_by(Simulator, Category) %>%
  mutate(segment = cumsum(is.na(Rank))) %>%
  ungroup()

p2 <- ggplot(rank_dat, aes(x = Dataset, y = Rank, color = Simulator)) +
  geom_line(
    aes(group = interaction(Simulator, segment)),
    linewidth = 0.9,
    alpha = 0.75,
    na.rm = TRUE
  ) +
  geom_point(size = 3.1, na.rm = TRUE) +
  facet_wrap(~Category, nrow = 1) +
  scale_y_reverse(breaks = 1:7, limits = c(7.2, 0.8)) +
  scale_color_manual(values = sim_cols, drop = FALSE) +
  labs(
    title = "Simulator rankings vary across tasks and reference datasets",
    subtitle = "Rank 1 indicates the lowest category score within each dataset",
    x = NULL,
    y = "Rank",
    color = NULL
  ) +
  theme_minimal(base_size = 11) +
  theme(
    plot.title = element_text(face = "bold", size = 14),
    plot.subtitle = element_text(size = 10, margin = margin(b = 8)),
    strip.text = element_text(face = "bold", size = 10),
    strip.background = element_rect(fill = "grey96", color = NA),
    axis.text.x = element_text(angle = 35, hjust = 1, color = "black"),
    axis.text.y = element_text(color = "black"),
    panel.grid.minor = element_blank(),
    panel.grid.major.x = element_blank(),
    legend.position = "bottom"
  )

save_figure(p2, "Figure2_category_rank_lineplots_FINAL", width = 14, height = 4.8)

# =============================================================================
# Figure 3: task-specific performance bubble matrix
# =============================================================================
pooled <- read_required_csv("FINAL_composite_ranking_correctedCatD.csv") %>%
  select(Simulator, Cat_A, Cat_B, Cat_C, Cat_D, Cat_E) %>%
  pivot_longer(
    cols = starts_with("Cat_"),
    names_to = "Category",
    values_to = "Score"
  ) %>%
  mutate(
    Category = str_remove(Category, "^Cat_"),
    Category = factor(
      Category,
      levels = c("A", "B", "C", "D", "E"),
      labels = c(
        "A\nMarginal",
        "B\nDependence",
        "C\nNetwork",
        "D\nStability",
        "E\nDE recovery"
      )
    ),
    Simulator = factor(Simulator, levels = rev(sim_order)),
    Performance = 1 - Score
  )

p_bubble <- ggplot(pooled, aes(x = Category, y = Simulator)) +
  geom_point(
    aes(size = Performance, fill = Performance),
    shape = 21,
    color = "white",
    stroke = 0.7
  ) +
  geom_text(
    aes(label = sprintf("%.2f", Score)),
    size = 3.5,
    fontface = "bold",
    color = "black"
  ) +
  scale_size_continuous(
    limits = c(0, 1),
    range = c(5, 16),
    name = "Performance"
  ) +
  scale_fill_gradient2(
    low = "#D97706",
    mid = "#E8ECEF",
    high = "#007C91",
    midpoint = 0.5,
    limits = c(0, 1),
    name = "Performance"
  ) +
  labs(
    title = "Task-specific performance of bulk RNA-seq simulators",
    subtitle = paste0(
      "Bubble size and shading represent 1 - normalized score; ",
      "labels show category scores"
    ),
    x = NULL,
    y = NULL
  ) +
  paper_theme +
  theme(
    panel.grid.major = element_line(color = "grey92", linewidth = 0.45),
    legend.position = "right"
  )

save_figure(p_bubble, "Fig3_category_bubble", width = 9.5, height = 5.8)

# =============================================================================
# Figure 4: network usability by simulator and dataset
# =============================================================================
network_use <- tribble(
  ~Simulator,    ~BRCA,        ~LUAD,        ~NSCLC,       ~TEP,
  "seqgendiff",  "Usable",     "Usable",     "Usable",     "Usable",
  "SimSeq",      "Usable",     "Usable",     "Usable",     "Usable",
  "SPsimSeq",    "Usable",     "Usable",     "Usable",     "Usable",
  "SimBU",       "Usable",     "Usable",     "Usable",     "Usable",
  "Splatter",    "Degenerate", "Degenerate", "Usable",     "Degenerate",
  "compcodeR",   "Degenerate", "Degenerate", "Degenerate", "Degenerate",
  "powsimR",     "Degenerate", "Degenerate", "Degenerate", "Degenerate"
) %>%
  pivot_longer(BRCA:TEP, names_to = "Dataset", values_to = "Status") %>%
  mutate(
    Dataset = factor(Dataset, levels = c("BRCA", "LUAD", "NSCLC", "TEP")),
    Simulator = factor(Simulator, levels = rev(sim_order))
  )

p_network <- ggplot(
  network_use,
  aes(x = Dataset, y = Simulator, fill = Status)
) +
  geom_tile(
    color = "white",
    linewidth = 1.5,
    width = 0.96,
    height = 0.90
  ) +
  geom_text(
    aes(label = ifelse(Status == "Usable", "\u2713", "\u00D7")),
    size = 6,
    fontface = "bold"
  ) +
  scale_fill_manual(
    values = c("Usable" = "#65A89A", "Degenerate" = "#D98B6D")
  ) +
  labs(
    title = "Network usability separates the simulators",
    subtitle = paste0(
      "Four simulators produced usable co-expression networks across all ",
      "evaluable datasets"
    ),
    x = NULL,
    y = NULL,
    fill = NULL
  ) +
  paper_theme +
  theme(panel.grid = element_blank(), legend.position = "top")

save_figure(p_network, "Fig4_network_usability", width = 8, height = 5.2)

# =============================================================================
# Supplementary figure: functional coherence of co-expression networks
# =============================================================================
gba <- read_required_csv("gba_scores.csv")

gba_p1 <- gba %>%
  filter(valid == 1, Source != "Copula")

real_by_dataset <- gba_p1 %>%
  filter(Source == "Real") %>%
  select(Dataset, Real_AUROC = AUROC)

gba_summary <- gba_p1 %>%
  left_join(real_by_dataset, by = "Dataset") %>%
  group_by(Source) %>%
  summarise(
    Mean_AUROC = mean(AUROC, na.rm = TRUE),
    Mean_abs_gap = ifelse(
      first(Source) == "Real",
      0,
      mean(abs(AUROC - Real_AUROC), na.rm = TRUE)
    ),
    n_datasets = n_distinct(Dataset),
    .groups = "drop"
  )

plot_order <- c(
  "Real", "seqgendiff", "SimBU", "SimSeq", "compcodeR",
  "powsimR", "SPsimSeq", "Splatter"
)

gba_summary <- gba_summary %>%
  mutate(Source = factor(Source, levels = rev(plot_order)))

p_functional <- ggplot(gba_summary, aes(y = Source, x = Mean_AUROC)) +
  geom_segment(
    aes(x = 0.50, xend = Mean_AUROC, yend = Source),
    linewidth = 1.1,
    color = "grey60"
  ) +
  geom_point(size = 4) +
  geom_text(
    aes(label = sprintf("%.3f", Mean_AUROC)),
    nudge_x = 0.009,
    hjust = 0,
    size = 4
  ) +
  geom_vline(
    xintercept = 0.50,
    linetype = "dashed",
    linewidth = 0.7,
    color = "grey40"
  ) +
  scale_y_discrete(labels = function(x) ifelse(x == "Real", "Real networks", x)) +
  coord_cartesian(xlim = c(0.49, 0.72), clip = "off") +
  labs(
    title = "Functional coherence of simulated co-expression networks",
    subtitle = paste0(
      "Neighbour-voting AUROC using MSigDB Hallmark annotations; ",
      "dashed line indicates chance"
    ),
    x = "Functional-coherence AUROC",
    y = NULL
  ) +
  theme_minimal(base_size = 14) +
  theme(
    panel.grid.major.y = element_line(linewidth = 0.4),
    panel.grid.minor = element_blank(),
    plot.title = element_text(face = "bold"),
    axis.title.x = element_text(face = "bold"),
    plot.margin = margin(15, 45, 15, 15)
  )

save_figure(p_functional, "FigS_functional_coherence", width = 10, height = 6.2)

# =============================================================================
# Figure 6: category dissociability heatmap
# =============================================================================
# Final Kendall tau values used in the manuscript plotting workflow.
tau_pairs <- tribble(
  ~Cat1, ~Cat2, ~Tau,
  "A", "B", 0.585,
  "A", "C", 0.452,
  "A", "E", 0.483,
  "B", "C", 0.259,
  "B", "E", 0.386,
  "C", "E", 0.351
)

cats <- c("A", "B", "C", "E")

tau_full <- bind_rows(
  tau_pairs,
  tau_pairs %>% transmute(Cat1 = Cat2, Cat2 = Cat1, Tau = Tau),
  tibble(Cat1 = cats, Cat2 = cats, Tau = 1)
)

tau_mat <- expand_grid(Cat1 = cats, Cat2 = cats) %>%
  left_join(tau_full, by = c("Cat1", "Cat2")) %>%
  mutate(
    Cat1 = factor(Cat1, levels = cats),
    Cat2 = factor(Cat2, levels = rev(cats))
  )

p_tau <- ggplot(tau_mat, aes(x = Cat1, y = Cat2, fill = Tau)) +
  geom_tile(color = "white", linewidth = 1.5) +
  geom_text(aes(label = sprintf("%.3f", Tau)), size = 4, fontface = "bold") +
  scale_fill_gradient(low = "#F1E2D3", high = "#4C2A6A", limits = c(0, 1)) +
  scale_x_discrete(
    labels = c(A = "Marginal", B = "Dependence", C = "Network", E = "DE recovery")
  ) +
  scale_y_discrete(
    labels = c(E = "DE recovery", C = "Network", B = "Dependence", A = "Marginal")
  ) +
  coord_equal() +
  labs(
    title = "Evaluation categories rank simulators differently",
    subtitle = expression(
      "Kendall's " * tau * "; lower values indicate more distinct simulator rankings"
    ),
    x = NULL,
    y = NULL,
    fill = expression(tau)
  ) +
  paper_theme +
  theme(
    panel.grid = element_blank(),
    axis.text.x = element_text(angle = 30, hjust = 1),
    legend.position = "right"
  )

save_figure(p_tau, "Fig6_category_dissociability", width = 6.8, height = 5.7)

# =============================================================================
# Figure 7: overall pooled score and dataset-bootstrap rank uncertainty
# =============================================================================
overall <- read_required_csv("FINAL_composite_ranking_correctedCatD.csv") %>%
  select(Simulator, Overall = Combined)

pd_old <- read_required_csv("FINAL_category_scores_per_dataset_Cpenalised.csv")
Dnew <- read_required_csv("FINAL_CatD_per_dataset_corrected.csv") %>%
  transmute(Dataset, Simulator, Cat_D = NormD)

pd <- pd_old %>%
  select(-Cat_D) %>%
  left_join(Dnew, by = c("Dataset", "Simulator"))

set.seed(20260921)
B <- 2000

rank_mat <- matrix(
  NA_real_,
  nrow = B,
  ncol = length(sim_order),
  dimnames = list(NULL, sim_order)
)

for (b in seq_len(B)) {
  draw <- sample(dataset_order, size = length(dataset_order), replace = TRUE)

  boot_pd <- bind_rows(
    lapply(
      seq_along(draw),
      function(j) {
        pd %>%
          filter(Dataset == draw[j]) %>%
          mutate(BootDraw = j)
      }
    )
  )

  boot_pool <- boot_pd %>%
    group_by(Simulator) %>%
    summarise(
      Cat_A = median(Cat_A, na.rm = TRUE),
      Cat_B = median(Cat_B, na.rm = TRUE),
      Cat_C = median(Cat_C, na.rm = TRUE),
      # Final Category D pooling rule.
      Cat_D = mean(Cat_D, na.rm = TRUE),
      Cat_E = median(Cat_E, na.rm = TRUE),
      .groups = "drop"
    ) %>%
    mutate(
      Overall = rowMeans(
        across(c(Cat_A, Cat_B, Cat_C, Cat_D, Cat_E)),
        na.rm = FALSE
      ),
      Rank = rank(
        Overall,
        ties.method = "average",
        na.last = "keep"
      )
    )

  rank_mat[
    b,
    match(boot_pool$Simulator, sim_order)
  ] <- boot_pool$Rank
}

boot_summary <- tibble(
  Simulator = sim_order,
  MedianRank = apply(rank_mat, 2, median, na.rm = TRUE),
  LowerRank = apply(rank_mat, 2, quantile, probs = 0.025, na.rm = TRUE),
  UpperRank = apply(rank_mat, 2, quantile, probs = 0.975, na.rm = TRUE)
) %>%
  left_join(overall, by = "Simulator") %>%
  arrange(Overall)

rank_order <- boot_summary %>%
  arrange(Overall) %>%
  pull(Simulator)

boot_plot <- boot_summary %>%
  mutate(Simulator = factor(Simulator, levels = rev(rank_order)))

p_score <- ggplot(
  boot_plot,
  aes(y = Simulator, x = Overall, color = Simulator)
) +
  geom_segment(
    aes(x = 0, xend = Overall, yend = Simulator),
    color = "grey82",
    linewidth = 1
  ) +
  geom_point(size = 4.5) +
  geom_text(
    aes(label = sprintf("%.3f", Overall)),
    nudge_x = 0.025,
    hjust = 0,
    color = "black",
    size = 3.3
  ) +
  scale_color_manual(values = sim_cols) +
  scale_x_continuous(limits = c(0, 0.82), breaks = seq(0, 0.8, 0.2)) +
  labs(
    title = "A  Overall pooled score",
    x = "Overall score (lower is stronger)",
    y = NULL
  ) +
  paper_theme +
  theme(legend.position = "none")

p_rank_ci <- ggplot(boot_plot, aes(y = Simulator)) +
  geom_segment(
    aes(
      x = LowerRank,
      xend = UpperRank,
      yend = Simulator,
      color = Simulator
    ),
    linewidth = 3,
    lineend = "round"
  ) +
  geom_point(aes(x = MedianRank, color = Simulator), size = 5) +
  scale_color_manual(values = sim_cols) +
  scale_x_continuous(breaks = 1:7, limits = c(0.7, 7.3)) +
  labs(
    title = "B  Dataset-bootstrap rank uncertainty",
    x = "Rank",
    y = NULL
  ) +
  paper_theme +
  theme(
    legend.position = "none",
    axis.text.y = element_blank(),
    axis.ticks.y = element_blank()
  )

p_overall <- p_score + p_rank_ci +
  plot_layout(widths = c(1.25, 1)) +
  plot_annotation(
    title = "Overall ranking and uncertainty",
    subtitle = paste0(
      "Bootstrap rank intervals summarize sensitivity to reference-dataset ",
      "composition"
    )
  )

save_figure(
  p_overall,
  "Fig7_overall_rank_uncertainty_FINAL",
  width = 10,
  height = 5.2
)

# =============================================================================
# Figure 9: metric-level simulator performance across reference datasets
# =============================================================================
# Primary input is the final replicate-level metric summary. The older filename
# is retained as an alternative for compatibility with the original workflow.
raw_rep <- read_required_csv(
  "FINAL_raw_metrics_mean_sd.csv",
  alternatives = "raw_metrics_mean_sd.csv"
) %>%
  select(Category, Dataset, Simulator, Metric, Mean, SD, n_rep) %>%
  mutate(Source = "replicate mean")

bench <- read_required_csv("bench_median_existing.csv")

if (
  all(c("Category", "Dataset", "Simulator", "Metric", "Value") %in% names(bench))
) {
  bench_std <- bench %>%
    transmute(
      Category,
      Dataset,
      Simulator,
      Metric,
      Mean = as.numeric(Value),
      SD = NA_real_,
      n_rep = 1,
      Source = "fallback"
    )
} else if (
  all(c("Category", "Dataset", "Simulator", "Metric", "Mean") %in% names(bench))
) {
  bench_std <- bench %>%
    transmute(
      Category,
      Dataset,
      Simulator,
      Metric,
      Mean = as.numeric(Mean),
      SD = NA_real_,
      n_rep = 1,
      Source = "fallback"
    )
} else {
  stop(
    "bench_median_existing.csv does not have the expected structure. ",
    "Expected Category, Dataset, Simulator, Metric, and Value or Mean."
  )
}

all_metrics <- bind_rows(raw_rep, bench_std) %>%
  arrange(
    Category,
    Dataset,
    Simulator,
    Metric,
    factor(Source, levels = c("replicate mean", "fallback"))
  ) %>%
  group_by(Category, Dataset, Simulator, Metric) %>%
  slice(1) %>%
  ungroup()

metric_dat <- all_metrics %>%
  filter(Category %in% c("A", "B", "C", "E")) %>%
  # Category C includes only relative-error metrics used in its score.
  filter(
    Category != "C" |
      str_detect(Metric, regex("RelErr", ignore_case = TRUE))
  ) %>%
  # Final benchmark availability rules.
  mutate(
    Mean = if_else(
      Simulator == "powsimR" &
        Dataset == "LUAD" &
        Category %in% c("A", "B", "C", "E"),
      NA_real_,
      Mean
    ),
    Mean = if_else(
      Simulator == "SimSeq" &
        Category == "E" &
        Dataset != "NSCLC",
      NA_real_,
      Mean
    )
  )

metric_templates <- metric_dat %>%
  distinct(Category, Metric)

metric_dat <- expand_grid(
  Dataset = dataset_order,
  Simulator = sim_order
) %>%
  crossing(metric_templates) %>%
  left_join(
    metric_dat,
    by = c("Dataset", "Simulator", "Category", "Metric")
  ) %>%
  mutate(
    NetworkUsable = case_when(
      Category != "C" ~ TRUE,
      Category == "C" & Dataset == "AD" ~ FALSE,
      Category == "C" &
        Simulator %in% c("seqgendiff", "SimSeq", "SPsimSeq", "SimBU") &
        Dataset %in% c("BRCA", "LUAD", "NSCLC", "TEP") ~ TRUE,
      Category == "C" & Simulator == "Splatter" & Dataset == "NSCLC" ~ TRUE,
      Category == "C" ~ FALSE,
      TRUE ~ TRUE
    ),
    Mean = if_else(Category == "C" & !NetworkUsable, NA_real_, Mean)
  ) %>%
  mutate(
    HigherBetter = case_when(
      Category == "A" ~ FALSE,
      Category == "B" &
        str_detect(
          Metric,
          regex("RV coefficient|PVE correlation", ignore_case = TRUE)
        ) ~ TRUE,
      Category == "B" ~ FALSE,
      Category == "C" ~ FALSE,
      Category == "E" &
        str_detect(Metric, regex("Type.?I", ignore_case = TRUE)) ~ FALSE,
      Category == "E" ~ TRUE,
      TRUE ~ FALSE
    )
  )

metric_rank <- metric_dat %>%
  group_by(Dataset, Category, Metric) %>%
  mutate(
    N_valid = sum(!is.na(Mean)),
    Rank = case_when(
      is.na(Mean) ~ NA_real_,
      HigherBetter ~ as.numeric(min_rank(desc(Mean))),
      TRUE ~ as.numeric(min_rank(Mean))
    ),
    # 0 = strongest and 1 = weakest among valid outputs.
    RankNorm = case_when(
      is.na(Rank) ~ NA_real_,
      N_valid <= 1 ~ 0,
      TRUE ~ (Rank - 1) / (N_valid - 1)
    )
  ) %>%
  ungroup() %>%
  mutate(
    MetricLabel = Metric %>%
      str_remove("^[A-E][0-9]+:\\s*") %>%
      str_remove(regex("^RelErr\\s*", ignore_case = TRUE)) %>%
      str_squish()
  )

metric_order <- metric_rank %>%
  distinct(Category, Metric, MetricLabel) %>%
  mutate(
    MetricNumber = as.numeric(str_extract(Metric, "(?<=^[A-E])\\d+"))
  ) %>%
  arrange(Category, MetricNumber, Metric)

metric_A <- metric_order %>% filter(Category == "A") %>% pull(MetricLabel) %>% unique()
metric_B <- metric_order %>% filter(Category == "B") %>% pull(MetricLabel) %>% unique()
metric_C <- metric_order %>% filter(Category == "C") %>% pull(MetricLabel) %>% unique()
metric_E <- metric_order %>% filter(Category == "E") %>% pull(MetricLabel) %>% unique()

metric_rank <- metric_rank %>%
  mutate(
    Dataset = factor(Dataset, levels = dataset_order),
    Simulator = factor(Simulator, levels = rev(sim_order))
  )

atlas_theme <- theme_minimal(base_size = 9) +
  theme(
    panel.grid = element_blank(),
    strip.background = element_rect(fill = "#F2F2F2", color = NA),
    strip.text = element_text(face = "bold", size = 9),
    axis.title = element_blank(),
    axis.text.y = element_text(color = "black", size = 7.5),
    axis.text.x = element_text(
      color = "black",
      size = 6.4,
      angle = 55,
      hjust = 1,
      vjust = 1
    ),
    panel.spacing.x = unit(0.55, "lines"),
    legend.title = element_text(face = "bold"),
    legend.text = element_text(size = 8)
  )

make_atlas_panel <- function(category_code, metric_levels, title_text) {
  dat <- metric_rank %>%
    filter(Category == category_code) %>%
    mutate(MetricLabel = factor(MetricLabel, levels = metric_levels))

  ggplot(dat, aes(x = MetricLabel, y = Simulator, fill = RankNorm)) +
    geom_tile(color = "white", linewidth = 0.45) +
    geom_text(
      aes(label = if_else(is.na(Rank), "\u00D7", as.character(Rank))),
      color = "black",
      fontface = "bold",
      size = 2.4
    ) +
    facet_wrap(~Dataset, nrow = 1, scales = "free_x") +
    scale_fill_gradient2(
      low = "#168594",
      mid = "#F3F3F3",
      high = "#DF8A58",
      midpoint = 0.5,
      limits = c(0, 1),
      breaks = c(0, 0.5, 1),
      labels = c("Best", "Middle", "Weakest"),
      na.value = "#D0D0D0",
      name = "Relative rank"
    ) +
    labs(title = title_text) +
    atlas_theme +
    theme(plot.title = element_text(face = "bold", size = 11, hjust = 0))
}

pA <- make_atlas_panel("A", metric_A, "a   Marginal distribution fidelity")
pB <- make_atlas_panel("B", metric_B, "b   Dependence and multivariate structure")
pC <- make_atlas_panel("C", metric_C, "c   Co-expression network topology")
pE <- make_atlas_panel("E", metric_E, "d   Differential-expression recovery")

Fig9_FINAL <- (pA / pB / pC / pE) +
  plot_layout(
    guides = "collect",
    heights = c(1.05, 1.00, 0.90, 1.08)
  ) +
  plot_annotation(
    title = "Metric-level simulator performance across reference datasets",
    subtitle = paste0(
      "Cells show simulator ranks among valid outputs for each dataset and metric. ",
      "Rank 1 indicates strongest performance; \u00D7 denotes an unavailable, ",
      "undefined, or unusable result."
    ),
    caption = paste0(
      "Category C includes only topology relative-error metrics. AD is excluded ",
      "from network-topology evaluation because its reference network was not ",
      "evaluable under the benchmark rule."
    ),
    theme = theme(
      plot.title = element_text(face = "bold", size = 15),
      plot.subtitle = element_text(size = 10),
      plot.caption = element_text(size = 8, color = "grey35", hjust = 0)
    )
  ) &
  theme(legend.position = "right")

save_figure(
  Fig9_FINAL,
  "Fig9_metric_level_atlas_FINAL",
  width = 17,
  height = 12
)

# Category-specific panels used as supplementary metric figures.
save_figure(pA, "SuppFig_Category_A_metrics", width = 15, height = 3.2)
save_figure(pB, "SuppFig_Category_B_metrics", width = 15, height = 3.2)
save_figure(pC, "SuppFig_Category_C_metrics", width = 15, height = 3.2)
save_figure(pE, "SuppFig_Category_E_metrics", width = 15, height = 3.2)

# Validation summaries retained from the final Figure 9 workflow.
message("\nFigure 9 validation checks:")
message("powsimR AD rows: ", nrow(filter(metric_rank, Simulator == "powsimR", Dataset == "AD")))
message("powsimR LUAD rows: ", nrow(filter(metric_rank, Simulator == "powsimR", Dataset == "LUAD")))
message("SimSeq Category E rows: ", nrow(filter(metric_rank, Simulator == "SimSeq", Category == "E")))
message("Category C / AD rows: ", nrow(filter(metric_rank, Category == "C", Dataset == "AD")))

# =============================================================================
# Figure 10: replicate-to-replicate stability by simulator and category
# =============================================================================
stab <- read_required_csv("D_stability_cv_values.csv") %>%
  mutate(
    Category_clean = case_when(
      str_detect(CategoryLab, "^A") ~ "A: Marginals",
      str_detect(CategoryLab, "^B") ~ "B: Dependence",
      str_detect(CategoryLab, "^C") ~ "C: Network topology",
      str_detect(CategoryLab, "^E") ~ "E: DE recovery",
      TRUE ~ NA_character_
    )
  )

unmapped_stability <- stab %>%
  filter(is.na(Category_clean)) %>%
  distinct(CategoryLab)

if (nrow(unmapped_stability) > 0) {
  stop(
    "Unmapped CategoryLab value(s) in D_stability_cv_values.csv: ",
    paste(unmapped_stability$CategoryLab, collapse = ", ")
  )
}

stab <- stab %>%
  mutate(
    Simulator = factor(Simulator, levels = sim_order),
    Category_clean = factor(
      Category_clean,
      levels = c(
        "A: Marginals",
        "B: Dependence",
        "C: Network topology",
        "E: DE recovery"
      )
    )
  )

p_stability <- ggplot(
  stab,
  aes(x = Simulator, y = cv, fill = Simulator)
) +
  geom_boxplot(
    width = 0.70,
    linewidth = 0.45,
    outlier.alpha = 0.55,
    outlier.size = 1.5
  ) +
  facet_wrap(~Category_clean, nrow = 1, scales = "free_y") +
  scale_fill_manual(values = sim_cols, drop = FALSE) +
  labs(
    title = paste0(
      "Replicate-to-replicate stability varies by simulator and evaluation category"
    ),
    subtitle = paste0(
      "Lower coefficients of variation indicate more stable simulation across ",
      "repeated runs"
    ),
    x = NULL,
    y = "Coefficient of variation"
  ) +
  theme_minimal(base_size = 11) +
  theme(
    plot.title = element_text(face = "bold", size = 14),
    plot.subtitle = element_text(size = 10, margin = margin(b = 8)),
    strip.text = element_text(face = "bold", size = 10.5),
    strip.background = element_rect(fill = "grey96", color = NA),
    axis.text.x = element_text(
      angle = 45,
      hjust = 1,
      color = "black",
      size = 8
    ),
    axis.text.y = element_text(color = "black"),
    panel.grid.minor = element_blank(),
    legend.position = "none",
    panel.spacing = unit(0.8, "lines")
  )

save_figure(
  p_stability,
  "Fig10_stability_boxplots_corrected",
  width = 13,
  height = 4.8
)

# =============================================================================
# Figure 11: sample-size effects on differential-expression detection power
# =============================================================================
power <- read_required_csv("power_existing_scored_summary.csv")

p_power <- ggplot(
  power,
  aes(
    x = n_per_group,
    y = power_mean,
    color = Simulator,
    group = Simulator
  )
) +
  geom_hline(
    yintercept = 0.80,
    linetype = "dashed",
    color = "grey45",
    linewidth = 0.6
  ) +
  geom_ribbon(
    aes(
      ymin = pmax(0, power_mean - power_sd),
      ymax = pmin(1, power_mean + power_sd),
      fill = Simulator
    ),
    alpha = 0.12,
    color = NA
  ) +
  geom_line(linewidth = 1.1) +
  geom_point(size = 2.6) +
  facet_grid(DE_method ~ Dataset) +
  scale_color_manual(values = sim_cols) +
  scale_fill_manual(values = sim_cols) +
  scale_y_continuous(limits = c(0, 1), breaks = seq(0, 1, 0.2)) +
  scale_x_continuous(breaks = sort(unique(power$n_per_group))) +
  labs(
    title = "Detection power increases with sample size but differs by simulator",
    subtitle = "Dashed line indicates 80% power; shaded regions show mean \u00B1 SD",
    x = "Samples per group",
    y = "Detection power",
    color = NULL,
    fill = NULL
  ) +
  theme_minimal(base_size = 11) +
  theme(
    plot.title = element_text(face = "bold", size = 14),
    strip.text = element_text(face = "bold"),
    legend.position = "bottom",
    panel.grid.minor = element_blank()
  )

save_figure(
  p_power,
  "Fig11_sample_size_power",
  width = 10,
  height = 8
)

# =============================================================================
# Completion summary
# =============================================================================
message("\n============================================================")
message("PAPER I FIGURE GENERATION COMPLETE")
message("============================================================")
message("Repository root: ", repo_root)
message("Figures written to: ", figures_dir)
message("No benchmark simulations were rerun by this script.")
