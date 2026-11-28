# =============================================================================
# 06_ranking.R  — Paper 1, stage 3
# Composite scores and ranking summaries for the seven benchmarked simulators.
#   view1  : per dataset, simulators ranked within each category
#   view2a : composite per category across datasets
#   view2b : composite per dataset across categories
#   view3  : per category, simulator x dataset rank grid
#
# SCORING RULE: undefined categories are SKIPPED, not penalised. A simulator
# that cannot produce a metric (e.g. an independent-gene simulator that forms
# no co-expression network, Category C) is simply not scored on that category;
# the limitation is described case-by-case in the manuscript discussion rather
# than forced into the composite as a worst-rank penalty. This is the single
# scoring rule used everywhere (main ranking and stage-12 bootstrap), so the
# composite ranking and the bootstrap CIs are consistent by construction.
# =============================================================================
source("code/01_core.R")

combined <- readRDS("intermediate/bench_existing_all.rds")

scores <- compute_scores(combined)          # skip undefined categories (default)
saveRDS(scores, "scores_existing.rds")

ranking <- scores$final
ranking$Rank <- seq_len(nrow(ranking))
ranking <- ranking[, c("Rank","Simulator","Cat_A","Cat_B","Cat_C","Cat_D","Cat_E","Combined")]
nc <- c("Cat_A","Cat_B","Cat_C","Cat_D","Cat_E","Combined")
ranking[, nc] <- round(ranking[, nc], 3)
write.csv(ranking, "existing_composite_final.csv", row.names = FALSE)
cat("\n===== EXISTING — COMPOSITE RANKING (skip undefined; lower = better) =====\n")
print(ranking)

# Coverage note: how many metrics actually defined each Category per simulator,
# so the discussion can report WHERE each simulator is unscored (e.g. Splatter
# Category C). This replaces the penalise-vs-skip comparison.
cov <- aggregate(!is.na(Value) ~ Simulator + Category, data = combined,
                 FUN = function(x) sum(x))
colnames(cov)[3] <- "n_metrics_defined"
write.csv(cov, "existing_category_coverage.csv", row.names = FALSE)
cat("\n===== Category coverage (metrics defined per simulator) =====\n")
print(reshape(cov, idvar = "Simulator", timevar = "Category", direction = "wide"),
      row.names = FALSE)

build_rankings(scores, prefix = "existing")
cat("\n[done] existing_* ranking CSVs written (skip-NA scoring)\n")
