# =============================================================================
# run_all.R
# Validation-only entry point for Paper I reproducibility package
#
# This script DOES NOT rerun simulators or overwrite benchmark results.
# It verifies:
#   1. required directory structure
#   2. R-script syntax
#   3. absence of machine-specific / Paper II paths
#   4. loading of all five reference datasets
#   5. presence of key frozen intermediate objects
#   6. final category/composite numerical anchors
#   7. final bootstrap rank intervals
# =============================================================================

options(stringsAsFactors = FALSE)

# -----------------------------------------------------------------------------
# 1. Confirm working directory
# -----------------------------------------------------------------------------

if (!file.exists("code/01_core.R")) {
  stop("Run this script from the Paper1_benchmark directory.")
}

cat("\n============================================================\n")
cat("Paper I reproducibility-package validation\n")
cat("============================================================\n")

# -----------------------------------------------------------------------------
# 2. Required directories
# -----------------------------------------------------------------------------

required_dirs <- c("code", "data", "intermediate", "results", "results/FINAL")
missing_dirs <- required_dirs[!dir.exists(required_dirs)]

if (length(missing_dirs)) {
  stop("Missing required directories: ", paste(missing_dirs, collapse = ", "))
}

cat("PASS: required directory structure present.\n")

# -----------------------------------------------------------------------------
# 3. Syntax and cleanliness of submitted R scripts
# -----------------------------------------------------------------------------

rfiles <- list.files("code", pattern = "\\.R$", full.names = TRUE)

syntax_errors <- character()
for (f in rfiles) {
  ok <- tryCatch({
    parse(f)
    TRUE
  }, error = function(e) {
    syntax_errors <<- c(syntax_errors, paste(basename(f), conditionMessage(e)))
    FALSE
  })
}

if (length(syntax_errors)) {
  stop("R syntax validation failed:\n", paste(syntax_errors, collapse = "\n"))
}

cat("PASS: all ", length(rfiles), " submitted R scripts parse successfully.\n", sep = "")

banned_pattern <- paste(
  c("CopulaRNAsim", "Results_Paper2", "Figures_Paper2",
    "/mmfs1/", "files-2"),
  collapse = "|"
)

bad_refs <- character()
for (f in rfiles) {
  x <- readLines(f, warn = FALSE)
  z <- grep(banned_pattern, x, value = TRUE, ignore.case = TRUE)
  if (length(z)) {
    bad_refs <- c(bad_refs, paste0(basename(f), ": ", z))
  }
}

if (length(bad_refs)) {
  stop("Non-portable or Paper II references found:\n",
       paste(bad_refs, collapse = "\n"))
}

cat("PASS: no machine-specific or Paper II dependencies found.\n")

# -----------------------------------------------------------------------------
# 4. Load core functions and reference datasets
# -----------------------------------------------------------------------------

source("code/01_core.R")

expected_dims <- list(
  TEP   = c(3000L, 100L),
  NSCLC = c(3000L,  25L),
  BRCA  = c(3000L, 200L),
  AD    = c(3000L, 150L),
  LUAD  = c(3000L, 100L)
)

for (ds in names(expected_dims)) {
  D <- load_dataset(ds)
  observed <- c(nrow(D$ref), ncol(D$ref))
  expected <- expected_dims[[ds]]

  if (!identical(as.integer(observed), as.integer(expected))) {
    stop(ds, ": expected ", paste(expected, collapse = " x "),
         ", found ", paste(observed, collapse = " x "))
  }

  if (nrow(D$cov) != ncol(D$ref)) {
    stop(ds, ": sample metadata does not match reference matrix.")
  }

  if (!all(is.finite(D$ref))) {
    stop(ds, ": non-finite values found in reference matrix.")
  }
}

cat("PASS: all five reference datasets load with expected dimensions.\n")

# -----------------------------------------------------------------------------
# 5. Frozen intermediate objects
# -----------------------------------------------------------------------------

required_intermediate <- c(
  "intermediate/bench_existing_all.rds",
  "intermediate/bench_reps_all.rds",
  "intermediate/bench_reps_all_powsimR_fixed.rds"
)

missing_intermediate <- required_intermediate[!file.exists(required_intermediate)]

if (length(missing_intermediate)) {
  stop("Missing frozen intermediate objects: ",
       paste(missing_intermediate, collapse = ", "))
}

cat("PASS: key frozen intermediate benchmark objects are present.\n")

# -----------------------------------------------------------------------------
# 6. Final composite/category results
# -----------------------------------------------------------------------------

comp_file <- "results/FINAL/FINAL_composite_ranking_correctedCatD.csv"
if (!file.exists(comp_file)) stop("Missing: ", comp_file)

comp <- read.csv(comp_file, check.names = FALSE)

expected_comp <- data.frame(
  Simulator = c("seqgendiff","SimSeq","SPsimSeq","compcodeR",
                "powsimR","Splatter","SimBU"),
  Cat_A = c(0.0400000,0.2000000,0.5666667,0.7200000,
            0.5666667,0.6000000,0.8666667),
  Cat_B = c(0.2916667,0.4166667,0.5500000,0.5000000,
            0.4583333,0.4500000,0.8500000),
  Cat_C = c(0.4583333,0.2972222,0.5944444,1.0000000,
            1.0000000,1.0000000,0.6833333),
  Cat_E = c(0.1666667,0.1666667,0.2500000,0.4583333,
            0.6000000,0.9000000,0.9000000),
  Cat_D = c(0.8000000,0.7000000,0.6000000,0.1333333,
            0.5333333,0.3666667,0.3666667),
  Combined = c(0.3513333,0.3561111,0.5122222,0.5623333,
               0.6316667,0.6633333,0.7333333)
)

comp <- comp[match(expected_comp$Simulator, comp$Simulator), ]

if (any(is.na(comp$Simulator))) {
  stop("One or more expected simulators are absent from the final composite table.")
}

num_cols <- c("Cat_A","Cat_B","Cat_C","Cat_D","Cat_E","Combined")

for (nm in num_cols) {
  if (!isTRUE(all.equal(
    as.numeric(comp[[nm]]),
    as.numeric(expected_comp[[nm]]),
    tolerance = 1e-5
  ))) {
    stop("Final composite validation failed for column: ", nm)
  }
}

cat("PASS: final category and composite scores match manuscript anchors.\n")

# -----------------------------------------------------------------------------
# 7. Final bootstrap rank intervals
# -----------------------------------------------------------------------------

boot_file <- "results/FINAL_bootstrap_rank_CIs_RECOMPUTED.csv"
if (!file.exists(boot_file)) stop("Missing: ", boot_file)

boot <- read.csv(boot_file, check.names = FALSE)

expected_boot <- data.frame(
  Simulator = c("seqgendiff","SimSeq","SPsimSeq","compcodeR",
                "powsimR","Splatter","SimBU"),
  OverallScore = c(0.3513333,0.3561111,0.5122222,0.5623333,
                   0.6316667,0.6633333,0.7333333),
  MedianRank = c(1,2,3,4,5,5,7),
  LowerRank  = c(1,1,2,2,3,3,5),
  UpperRank  = c(2,2,4,7,7,7,7),
  NValidBoot = c(2000,1358,2000,2000,1976,2000,2000)
)

boot <- boot[match(expected_boot$Simulator, boot$Simulator), ]

if (any(is.na(boot$Simulator))) {
  stop("One or more expected simulators are absent from the bootstrap table.")
}

boot_cols <- c("OverallScore","MedianRank","LowerRank","UpperRank","NValidBoot")

for (nm in boot_cols) {
  tol <- if (nm == "OverallScore") 1e-5 else 0
  if (!isTRUE(all.equal(
    as.numeric(boot[[nm]]),
    as.numeric(expected_boot[[nm]]),
    tolerance = tol
  ))) {
    stop("Bootstrap validation failed for column: ", nm)
  }
}

cat("PASS: final 2000-bootstrap rank results match manuscript anchors.\n")

# -----------------------------------------------------------------------------
# 8. Finish
# -----------------------------------------------------------------------------

cat("\n============================================================\n")
cat("VALIDATION COMPLETE: Paper I submission package is internally consistent.\n")
cat("No simulations or analysis results were regenerated or overwritten.\n")
cat("============================================================\n")
