# =============================================================================
# 25_powsimR_stability.R
#
# PURPOSE
#   Re-run ONLY powsimR for Category D stability with genuinely varying seeds.
#
#   - Attempts all five Paper I datasets.
#   - 10 independent replicates per dataset.
#   - setup_seed changes with replicate.
#   - Uses the current sim_powsimR(), evaluate_rep(), and
#     stability_by_category() definitions from 01_core.R.
#   - Does NOT overwrite the frozen bench_reps_all.rds.
#   - Saves every simulated count matrix immediately.
#   - Keeps a dataset only if all 10 replicates complete successfully.
#
# OUTPUT
#   results/powsimR_stability_fix/
#
# FIXES APPLIED (vs original draft)
#   1. `rrr` -> `rr` when appending the metric-row data frame to
#      dataset_rows. `rrr` was never defined, so the script crashed with
#      "object 'rrr' not found" on the very first successful replicate.
#   2. `dataset_order <- DATASETS` -> `dataset_order <- DATASET_NAMES`.
#      DATASETS is the dataset registry (a named list of loader configs),
#      not a plain character vector of dataset names, so match() against
#      it produced NA ordering keys. DATASET_NAMES is the actual ordered
#      vector of dataset names used throughout this script.
# =============================================================================


# -----------------------------------------------------------------------------
# 0. SETUP
# -----------------------------------------------------------------------------


source("code/01_core.R")

suppressPackageStartupMessages({
  library(dplyr)
  library(readr)
  library(powsimR)
})

`%||%` <- function(a, b) if (is.null(a)) b else a


# -----------------------------------------------------------------------------
# 1. CHECK REQUIRED FUNCTIONS
# -----------------------------------------------------------------------------

required_functions <- c(
  "load_dataset",
  "get_de_genes",
  "sim_powsimR",
  "evaluate_rep",
  "stability_by_category"
)

missing_functions <- required_functions[
  !vapply(
    required_functions,
    exists,
    logical(1),
    mode = "function"
  )
]

if (length(missing_functions) > 0) {
  stop(
    "Missing required functions after sourcing 01_core.R: ",
    paste(missing_functions, collapse = ", ")
  )
}

cat("Required functions found.\n")


# -----------------------------------------------------------------------------
# 2. OUTPUT DIRECTORIES
# -----------------------------------------------------------------------------

OUT <- "results/powsimR_stability_fix"

REP_OUT <- file.path(
  OUT,
  "replicate_counts"
)

dir.create(
  OUT,
  recursive = TRUE,
  showWarnings = FALSE
)

dir.create(
  REP_OUT,
  recursive = TRUE,
  showWarnings = FALSE
)


# -----------------------------------------------------------------------------
# 3. RUN SETTINGS
# -----------------------------------------------------------------------------

DATASET_NAMES <- c(
  "TEP",
  "NSCLC",
  "BRCA",
  "AD",
  "LUAD"
)

NREP <- 10L

# Confirm that 01_core.R supplied the actual dataset registry
stopifnot(
  is.list(DATASETS),
  all(DATASET_NAMES %in% names(DATASETS))
)

cat(
  "Dataset registry found:",
  paste(names(DATASETS), collapse = ", "),
  "\n"
)

# Exact intended rule:
# each replicate gets a different powsimR Setup seed.
seed_for_rep <- function(r) {
  5000L + r
}


# -----------------------------------------------------------------------------
# 4. CONTAINERS
# -----------------------------------------------------------------------------

all_rep_rows <- list()

run_log <- list()

success_counts <- setNames(
  integer(length(DATASET_NAMES)),
  DATASET_NAMES
)
# -----------------------------------------------------------------------------
# 5. RUN POWSIMR REPLICATES
# -----------------------------------------------------------------------------

for (ds in DATASET_NAMES) {

  cat(
    "\n============================================================\n",
    "DATASET: ", ds, "\n",
    "============================================================\n",
    sep = ""
  )

  # ---------------------------------------------------------------------------
  # Load reference dataset
  # ---------------------------------------------------------------------------

  D <- tryCatch(
    load_dataset(ds),
    error = function(e) {
      cat("load_dataset FAILED: ", conditionMessage(e), "\n", sep = "")
      NULL
    }
  )

  if (is.null(D)) {

    run_log[[length(run_log) + 1L]] <- data.frame(
      Dataset = ds,
      Rep = NA_integer_,
      Seed = NA_integer_,
      Status = "dataset_load_failed",
      Message = "load_dataset failed",
      stringsAsFactors = FALSE
    )

    next
  }


  # ---------------------------------------------------------------------------
  # Reference DE genes for evaluate_rep()
  # ---------------------------------------------------------------------------

  de <- tryCatch(
    get_de_genes(
      D$ref,
      D$cov,
      D$de
    ),
    error = function(e) {
      cat(
        "get_de_genes warning: ",
        conditionMessage(e),
        "\n",
        sep = ""
      )
      NULL
    }
  )

  if (is.null(de)) {
    cat(
      "WARNING: get_de_genes returned NULL for ", ds,
      ". Skipping dataset because evaluate_rep() needs valid DE genes.\n",
      sep = ""
    )

    run_log[[length(run_log) + 1L]] <- data.frame(
      Dataset = ds,
      Rep = NA_integer_,
      Seed = NA_integer_,
      Status = "de_genes_failed",
      Message = "get_de_genes returned NULL",
      stringsAsFactors = FALSE
    )

    rm(D)
    gc()
    next
  }


  # ---------------------------------------------------------------------------
  # Ten independent powsimR simulations
  # ---------------------------------------------------------------------------

  dataset_rows <- list()

  dataset_ok <- TRUE

  for (r in seq_len(NREP)) {

    setup_seed <- seed_for_rep(r)

    # Also set global R seed in case any upstream operation uses R RNG
    set.seed(setup_seed)

    cat(
      sprintf(
        "\n%s replicate %02d/%02d, setup_seed=%d\n",
        ds,
        r,
        NREP,
        setup_seed
      )
    )


    # -------------------------------------------------------------------------
    # Simulate
    # -------------------------------------------------------------------------

    sim <- tryCatch(
      sim_powsimR(
        ref = D$ref,
        cov = D$cov,
        setup_seed = setup_seed
      ),
      error = function(e) {
        cat(
          "SIMULATION ERROR: ",
          conditionMessage(e),
          "\n",
          sep = ""
        )
        NULL
      }
    )


    if (
      is.null(sim) ||
      !is.matrix(sim) ||
      nrow(sim) == 0L ||
      ncol(sim) == 0L
    ) {

      cat("FAILED: no valid simulated matrix.\n")

      dataset_ok <- FALSE

      run_log[[length(run_log) + 1L]] <- data.frame(
        Dataset = ds,
        Rep = r,
        Seed = setup_seed,
        Status = "simulation_failed",
        Message = "sim_powsimR returned NULL/invalid matrix",
        stringsAsFactors = FALSE
      )

      next
    }


    storage.mode(sim) <- "integer"


    # -------------------------------------------------------------------------
    # Basic sanity checks
    # -------------------------------------------------------------------------

    if (any(!is.finite(sim))) {

      cat("FAILED: non-finite counts detected.\n")

      dataset_ok <- FALSE

      run_log[[length(run_log) + 1L]] <- data.frame(
        Dataset = ds,
        Rep = r,
        Seed = setup_seed,
        Status = "invalid_counts",
        Message = "non-finite counts",
        stringsAsFactors = FALSE
      )

      next
    }


    # -------------------------------------------------------------------------
    # Save count matrix immediately
    # -------------------------------------------------------------------------

    rep_file <- file.path(
      REP_OUT,
      sprintf(
        "sim_%s_powsimR_rep%02d_seed%d.rds",
        ds,
        r,
        setup_seed
      )
    )

    saveRDS(
      sim,
      rep_file
    )


    # -------------------------------------------------------------------------
    # Evaluate A, B, C, E using exactly the benchmark helper
    # -------------------------------------------------------------------------

    rr <- tryCatch(
      evaluate_rep(
        D$ref,
        sim,
        de,
        D$cov,
        ds,
        "powsimR"
      ),
      error = function(e) {
        cat(
          "EVALUATION ERROR: ",
          conditionMessage(e),
          "\n",
          sep = ""
        )
        NULL
      }
    )


    if (
      is.null(rr) ||
      !is.data.frame(rr) ||
      nrow(rr) == 0L
    ) {

      cat("FAILED: evaluate_rep returned no metric rows.\n")

      dataset_ok <- FALSE

      run_log[[length(run_log) + 1L]] <- data.frame(
        Dataset = ds,
        Rep = r,
        Seed = setup_seed,
        Status = "evaluation_failed",
        Message = "evaluate_rep returned no rows",
        stringsAsFactors = FALSE
      )

      next
    }


    rr$Rep <- r
    rr$Seed <- setup_seed


    # FIX: was `rrr` (undefined variable) — now correctly uses `rr`
    dataset_rows[[length(dataset_rows) + 1L]] <- rr


    success_counts[ds] <- success_counts[ds] + 1L


    run_log[[length(run_log) + 1L]] <- data.frame(
      Dataset = ds,
      Rep = r,
      Seed = setup_seed,
      Status = "success",
      Message = "",
      stringsAsFactors = FALSE
    )


    cat(
      sprintf(
        "SUCCESS: %d metric rows saved.\n",
        nrow(rr)
      )
    )


    rm(sim, rr)

    gc()
  }


  # ---------------------------------------------------------------------------
  # Only retain dataset in FINAL corrected object if 10/10 reps succeeded
  # ---------------------------------------------------------------------------

  if (
    success_counts[ds] == NREP &&
    length(dataset_rows) == NREP
  ) {

    cat(
      sprintf(
        "\n[DONE] %s completed %d/%d valid replicates.\n",
        ds,
        success_counts[ds],
        NREP
      )
    )

    all_rep_rows <- c(
      all_rep_rows,
      dataset_rows
    )

  } else {

    cat(
      sprintf(
        "\n[INCOMPLETE] %s completed only %d/%d replicates.\n",
        ds,
        success_counts[ds],
        NREP
      )
    )

    cat(
      "This dataset will NOT be inserted into the corrected powsimR object.\n"
    )
  }


  rm(D, de, dataset_rows)

  gc()
}


# -----------------------------------------------------------------------------
# 6. SAVE RUN LOG
# -----------------------------------------------------------------------------

run_log_df <- if (length(run_log)) {
  bind_rows(run_log)
} else {
  data.frame()
}

write_csv(
  run_log_df,
  file.path(
    OUT,
    "powsimR_rerun_log.csv"
  )
)

cat("\n============================================================\n")
cat("REPLICATE SUCCESS COUNTS\n")
cat("============================================================\n")

print(success_counts)


# -----------------------------------------------------------------------------
# 7. BUILD FINAL CORRECTED POWSIMR REPLICATE OBJECT
# -----------------------------------------------------------------------------

if (!length(all_rep_rows)) {
  stop(
    "No dataset completed all 10 powsimR replicates."
  )
}

pw_all <- bind_rows(
  all_rep_rows
)


# Standard ordering
# FIX: was `DATASETS` (the named registry list, not a name vector) —
# now correctly uses `DATASET_NAMES`, the ordered character vector.
dataset_order <- DATASET_NAMES

pw_all$.dataset_order_tmp <- match(
  pw_all$Dataset,
  dataset_order
)

pw_all <- pw_all[
  order(
    pw_all$.dataset_order_tmp,
    pw_all$Rep,
    pw_all$Category,
    pw_all$Metric
  ),
  ,
  drop = FALSE
]

pw_all$.dataset_order_tmp <- NULL


saveRDS(
  pw_all,
  file.path(
    OUT,
    "powsimR_reps_corrected.rds"
  )
)

write_csv(
  pw_all,
  file.path(
    OUT,
    "powsimR_reps_corrected.csv"
  )
)


# -----------------------------------------------------------------------------
# 8. VERIFY REPLICATE COUNTS
# -----------------------------------------------------------------------------

cat(
  "\n============================================================\n",
  "FINAL CORRECTED POWSIMR REPLICATE COUNTS\n",
  "============================================================\n",
  sep = ""
)

print(
  with(
    pw_all,
    table(
      Dataset,
      Rep
    )
  )
)


# -----------------------------------------------------------------------------
# 9. COMPUTE RAW PER-CATEGORY STABILITY
# -----------------------------------------------------------------------------

pw_stab <- stability_by_category(
  pw_all,
  min_defined = 3
)


cat(
  "\n============================================================\n",
  "CORRECTED POWSIMR PER-CATEGORY STABILITY\n",
  "============================================================\n",
  sep = ""
)

print(
  pw_stab,
  row.names = FALSE
)


saveRDS(
  pw_stab,
  file.path(
    OUT,
    "powsimR_stability_by_category_corrected.rds"
  )
)

write_csv(
  pw_stab,
  file.path(
    OUT,
    "powsimR_stability_by_category_corrected.csv"
  )
)


# -----------------------------------------------------------------------------
# 10. COMPUTE D1 DESCRIPTIVE REPRODUCIBILITY CV
# -----------------------------------------------------------------------------

stab_cols <- c(
  "stab_A",
  "stab_B",
  "stab_C",
  "stab_E"
)

pw_stab <- pw_stab %>%
  mutate(
    D1_reproducibility_CV =
      rowMeans(
        across(
          all_of(stab_cols)
        ),
        na.rm = TRUE
      )
  )


cat(
  "\n============================================================\n",
  "CORRECTED POWSIMR D1 REPRODUCIBILITY\n",
  "============================================================\n",
  sep = ""
)

options(na.print = "NA")

print(
  as.data.frame(
    pw_stab %>%
      select(
        Dataset,
        Simulator,
        all_of(stab_cols),
        D1_reproducibility_CV,
        n_rep
      )
  ),
  row.names = FALSE
)


write_csv(
  pw_stab,
  file.path(
    OUT,
    "powsimR_D1_corrected.csv"
  )
)


# -----------------------------------------------------------------------------
# 11. CHECK WHETHER OUTPUT IS STILL DETERMINISTIC
# -----------------------------------------------------------------------------

all_stab <- unlist(
  pw_stab[
    ,
    stab_cols,
    drop = FALSE
  ],
  use.names = FALSE
)

all_stab <- all_stab[
  is.finite(all_stab)
]

cat(
  "\n============================================================\n",
  "DETERMINISM CHECK\n",
  "============================================================\n",
  sep = ""
)

if (
  length(all_stab) > 0 &&
  all(all_stab == 0)
) {

  warning(
    paste0(
      "All corrected powsimR stability values are still zero. ",
      "The varying setup_seed is not changing the simulated output."
    )
  )

} else {

  cat(
    "PASS: corrected powsimR shows non-zero run-to-run variation.\n"
  )

  cat(
    "Range of finite per-category CV values: ",
    paste(
      signif(
        range(all_stab),
        5
      ),
      collapse = " to "
    ),
    "\n",
    sep = ""
  )
}


# -----------------------------------------------------------------------------
# 12. MERGE WITH FROZEN EXISTING REPLICATES
#
# IMPORTANT:
# Original bench_reps_all.rds is READ ONLY.
# New object gets a NEW filename.
# -----------------------------------------------------------------------------

OLD_REPS <- "intermediate/bench_reps_all.rds"

if (!file.exists(OLD_REPS)) {

  # Try alternate location
  alt <- "intermediate/bench_reps_all.rds"

  if (file.exists(alt)) {
    OLD_REPS <- alt
  } else {
    stop(
      "Could not locate original bench_reps_all.rds."
    )
  }
}


base_reps <- readRDS(
  OLD_REPS
)


if (
  is.null(base_reps) ||
  !is.data.frame(base_reps) ||
  nrow(base_reps) == 0L
) {
  stop(
    "Original bench_reps_all.rds is empty or invalid."
  )
}


# Remove ONLY old powsimR rows
base_without_pw <- base_reps[
  base_reps$Simulator != "powsimR",
  ,
  drop = FALSE
]


# Keep only common columns
common_cols <- intersect(
  names(base_without_pw),
  names(pw_all)
)

if (!length(common_cols)) {
  stop(
    "No common columns between original benchmark and corrected powsimR rows."
  )
}


merged_reps <- bind_rows(
  base_without_pw[
    ,
    common_cols,
    drop = FALSE
  ],
  pw_all[
    ,
    common_cols,
    drop = FALSE
  ]
)


NEW_REPS_FILE <- file.path(
  OUT,
  "bench_reps_all_powsimR_fixed.rds"
)


saveRDS(
  merged_reps,
  NEW_REPS_FILE
)


cat(
  "\nNew merged replicate object saved to:\n",
  NEW_REPS_FILE,
  "\n",
  sep = ""
)


# -----------------------------------------------------------------------------
# 13. RECOMPUTE STABILITY FOR ALL METHODS USING CORRECTED OBJECT
# -----------------------------------------------------------------------------

stab_all_corrected <- stability_by_category(
  merged_reps,
  min_defined = 3
)


saveRDS(
  stab_all_corrected,
  file.path(
    OUT,
    "all_methods_stability_after_powsimR_fix.rds"
  )
)

write_csv(
  stab_all_corrected,
  file.path(
    OUT,
    "all_methods_stability_after_powsimR_fix.csv"
  )
)


cat(
  "\n============================================================\n",
  "POWSIMR AFTER FINAL MERGE\n",
  "============================================================\n",
  sep = ""
)

print(
  stab_all_corrected[
    stab_all_corrected$Simulator == "powsimR",
    ,
    drop = FALSE
  ],
  row.names = FALSE
)

options(na.print = "NA")
# -----------------------------------------------------------------------------
# 14. SAVE SESSION INFORMATION
# -----------------------------------------------------------------------------

capture.output(
  sessionInfo(),
  file = file.path(
    OUT,
    "powsimR_stability_fix_sessionInfo.txt"
  )
)


cat(
  "\n============================================================\n",
  "POWSIMR STABILITY RERUN FINISHED\n",
  "============================================================\n",
  sep = ""
)

cat(
  "Original bench_reps_all.rds was NOT overwritten.\n"
)

cat(
  "Inspect powsimR_stability_by_category_corrected.csv before ",
  "updating Category D scores.\n",
  sep = ""
)
