###############################################################################
# FIVE-DATASET RNA-SEQ DOWNLOAD / LOADING AND PREPROCESSING PIPELINE
#
# Datasets
#   1. NSCLC : GSE239514, CRT- versus CRT+
#   2. TEP   : GSE68086, healthy control versus cancer
#   3. BRCA  : TCGA-BRCA through recount3, normal versus tumor
#   4. LUAD  : TCGA-LUAD through recount3, normal versus tumor
#   5. AD    : local processed files, with recount3 SRP181886 fallback
#
# Design principle
#   - Preserve each dataset's original source-specific cleaning/filtering.
#   - Preserve the original dataset-specific sample-selection strategy.
#   - Standardize only the final gene-selection step:
#       TMM-normalized logCPM -> row-wise variance -> top 3000 genes.
#
# Primary outputs for every dataset
#   <DATASET>_counts_top3000.rds
#   <DATASET>_metadata_top3000.rds
#   <DATASET>_selected_genes_top3000.csv
#   <DATASET>_preprocessing_summary.csv
#
# Compatibility aliases are also saved:
#   ref_<DATASET>.rds
#   cov_<DATASET>.rds
###############################################################################

options(stringsAsFactors = FALSE)

# =============================================================================
# 0. USER SETTINGS
# =============================================================================

SEED <- 42L
TOP_N_GENES <- 3000L

# Put locally available files here. GEO supplementary files downloaded by this
# script will also be placed below this directory.
DATA_DIR <- getwd()
OUTPUT_DIR <- file.path(DATA_DIR, "preprocessed_top3000")

# Set TRUE to let GEOquery download supplementary files when the expected GEO
# count file is not already present under DATA_DIR.
DOWNLOAD_GEO_SUPPLEMENTARY <- TRUE

# Saving the full TCGA RangedSummarizedExperiment can require substantial disk
# space and memory. The processed matrices are saved regardless of this option.
SAVE_FULL_TCGA_RSE <- FALSE

# The preferred AD inputs are the two processed files used in the original AD
# analysis. If they are absent and this option is TRUE, the script attempts to
# retrieve SRP181886 through recount3 and infer AD/control labels from metadata.
AD_USE_RECOUNT3_IF_LOCAL_MISSING <- TRUE
AD_RECOUNT3_PROJECT <- "SRP181886"

# Expected local filenames. Files can be anywhere below DATA_DIR.
NSCLC_COUNTS_FILE <- "GSE239514_raw_counts_GRCh38.p13_NCBI.tsv"
NSCLC_METADATA_FILE <- "sample_annotation.csv"
TEP_COUNTS_FILE <- "GSE68086_TEP_data_matrix.csv"
AD_COUNTS_FILE <- "AD_ctrl_counts_with_gene_ids.csv"
AD_METADATA_FILE <- "sample_metadata.csv"

dir.create(OUTPUT_DIR, recursive = TRUE, showWarnings = FALSE)
set.seed(SEED)

# =============================================================================
# 1. PACKAGE CHECK
# =============================================================================

required_packages <- c(
  "edgeR", "matrixStats", "AnnotationDbi", "org.Hs.eg.db",
  "GEOquery", "Biobase", "recount3", "SummarizedExperiment"
)

missing_packages <- required_packages[
  !vapply(required_packages, requireNamespace, quietly = TRUE, FUN.VALUE = logical(1))
]

if (length(missing_packages) > 0L) {
  stop(
    "Missing required packages: ", paste(missing_packages, collapse = ", "),
    "\nInstall Bioconductor packages with BiocManager::install()."
  )
}

# =============================================================================
# 2. GENERAL HELPERS
# =============================================================================

log_message <- function(...) {
  cat(sprintf(...), "\n")
}

find_file_recursive <- function(filename, root = DATA_DIR, required = TRUE) {
  candidates <- unique(c(filename, paste0(filename, ".gz")))

  direct <- file.path(root, candidates)
  direct <- direct[file.exists(direct)]
  if (length(direct) > 0L) {
    return(normalizePath(direct[[1L]], mustWork = TRUE))
  }

  all_files <- list.files(
    root,
    recursive = TRUE,
    full.names = TRUE,
    include.dirs = FALSE
  )

  hit <- all_files[basename(all_files) %in% candidates]
  if (length(hit) > 0L) {
    return(normalizePath(hit[[1L]], mustWork = TRUE))
  }

  if (required) {
    stop("Could not find file below DATA_DIR: ", filename)
  }
  NULL
}

download_geo_supplementary <- function(gse_accession) {
  target <- file.path(DATA_DIR, gse_accession)
  dir.create(target, recursive = TRUE, showWarnings = FALSE)

  log_message("Downloading supplementary files for %s ...", gse_accession)
  GEOquery::getGEOSuppFiles(
    GEO = gse_accession,
    makeDirectory = FALSE,
    baseDir = target,
    fetch_files = TRUE
  )

  invisible(target)
}

resolve_geo_file <- function(filename, gse_accession) {
  path <- find_file_recursive(filename, required = FALSE)

  if (is.null(path) && isTRUE(DOWNLOAD_GEO_SUPPLEMENTARY)) {
    download_geo_supplementary(gse_accession)
    path <- find_file_recursive(filename, required = FALSE)
  }

  if (is.null(path)) {
    stop(
      "Could not locate ", filename, ". Download it from ", gse_accession,
      " or place it anywhere below DATA_DIR."
    )
  }

  path
}

as_valid_count_matrix <- function(x, dataset_name, round_counts = TRUE) {
  x <- as.matrix(x)
  suppressWarnings(storage.mode(x) <- "numeric")

  if (anyNA(x)) {
    stop(dataset_name, ": count matrix contains missing or nonnumeric values.")
  }
  if (any(!is.finite(x))) {
    stop(dataset_name, ": count matrix contains nonfinite values.")
  }
  if (any(x < 0)) {
    stop(dataset_name, ": count matrix contains negative values.")
  }

  if (round_counts) {
    x <- round(x)
  }

  storage.mode(x) <- "integer"
  x
}

collapse_rows_by_id <- function(counts, ids) {
  ids <- as.character(ids)
  missing <- is.na(ids) | trimws(ids) == ""
  ids[missing] <- paste0("UNMAPPED_", which(missing))

  out <- rowsum(counts, group = ids, reorder = FALSE)
  storage.mode(out) <- "integer"
  out
}

map_gene_ids_to_symbols <- function(counts, supplied_symbols = NULL, dataset_name = "dataset") {
  original_ids <- rownames(counts)
  if (is.null(original_ids)) {
    stop(dataset_name, ": gene identifiers are missing.")
  }

  if (!is.null(supplied_symbols)) {
    symbols <- as.character(supplied_symbols)
    if (length(symbols) != nrow(counts)) {
      stop(dataset_name, ": supplied gene-symbol vector has the wrong length.")
    }
    missing <- is.na(symbols) | trimws(symbols) == ""
    symbols[missing] <- original_ids[missing]
    return(collapse_rows_by_id(counts, symbols))
  }

  probe_ids <- head(original_ids, min(100L, length(original_ids)))

  if (mean(grepl("^[0-9]+$", probe_ids)) >= 0.8) {
    log_message("%s: detected ENTREZ IDs; mapping to symbols.", dataset_name)
    symbols <- AnnotationDbi::mapIds(
      org.Hs.eg.db::org.Hs.eg.db,
      keys = original_ids,
      column = "SYMBOL",
      keytype = "ENTREZID",
      multiVals = "first"
    )
  } else if (mean(grepl("^ENSG", probe_ids)) >= 0.8) {
    log_message("%s: detected Ensembl IDs; mapping to symbols.", dataset_name)
    clean_ids <- sub("\\..*$", "", original_ids)
    symbols <- AnnotationDbi::mapIds(
      org.Hs.eg.db::org.Hs.eg.db,
      keys = clean_ids,
      column = "SYMBOL",
      keytype = "ENSEMBL",
      multiVals = "first"
    )
    original_ids <- clean_ids
  } else {
    log_message("%s: gene IDs appear to be symbols; no ID conversion applied.", dataset_name)
    return(collapse_rows_by_id(counts, original_ids))
  }

  symbols <- as.character(symbols)
  missing <- is.na(symbols) | trimws(symbols) == ""
  symbols[missing] <- original_ids[missing]

  collapse_rows_by_id(counts, symbols)
}

remove_small_rna_genes <- function(counts) {
  pattern <- paste0(
    "^(SNORA|SNORD|RNU|SCARNA|RNY|RNA5|RN7SL|",
    "5S_rRNA|7SK|Metazoa_SRP|Y_RNA)"
  )
  counts[!grepl(pattern, rownames(counts)), , drop = FALSE]
}

align_counts_and_metadata <- function(counts, metadata, sample_column = NULL,
                                      dataset_name = "dataset") {
  if (!is.null(sample_column)) {
    if (!sample_column %in% colnames(metadata)) {
      stop(dataset_name, ": metadata lacks sample column ", sample_column)
    }
    rownames(metadata) <- make.unique(as.character(metadata[[sample_column]]))
  }

  common <- intersect(colnames(counts), rownames(metadata))
  if (length(common) == 0L) {
    stop(dataset_name, ": no matching sample IDs between counts and metadata.")
  }

  dropped_counts <- setdiff(colnames(counts), common)
  if (length(dropped_counts) > 0L) {
    warning(
      dataset_name, ": dropping ", length(dropped_counts),
      " count columns without matching metadata."
    )
  }

  counts <- counts[, common, drop = FALSE]
  metadata <- metadata[common, , drop = FALSE]

  stopifnot(identical(colnames(counts), rownames(metadata)))
  list(counts = counts, metadata = metadata)
}

best_metadata_id <- function(metadata, sample_names, candidate_columns,
                             dataset_name = "dataset") {
  candidate_columns <- candidate_columns[candidate_columns %in% colnames(metadata)]

  candidate_values <- list(.rownames = rownames(metadata))
  for (nm in candidate_columns) {
    candidate_values[[nm]] <- as.character(metadata[[nm]])
  }

  overlaps <- vapply(
    candidate_values,
    function(x) sum(sample_names %in% x),
    FUN.VALUE = numeric(1)
  )

  best <- names(which.max(overlaps))
  if (length(best) == 0L || overlaps[[best]] == 0L) {
    stop(dataset_name, ": could not identify the metadata sample-ID field.")
  }

  ids <- candidate_values[[best]]
  if (anyDuplicated(ids)) {
    stop(dataset_name, ": selected metadata ID field contains duplicates: ", best)
  }

  rownames(metadata) <- ids
  metadata
}

select_samples_by_group <- function(counts, metadata, group_col, group_levels,
                                    n_per_group = NULL,
                                    selection = c("all", "first", "random"),
                                    seed = SEED,
                                    dataset_name = "dataset") {
  selection <- match.arg(selection)

  valid <- !is.na(metadata[[group_col]]) &
    as.character(metadata[[group_col]]) %in% group_levels

  counts <- counts[, valid, drop = FALSE]
  metadata <- metadata[valid, , drop = FALSE]

  metadata[[group_col]] <- factor(
    as.character(metadata[[group_col]]),
    levels = group_levels
  )

  group_table <- table(metadata[[group_col]])
  if (any(group_table == 0L)) {
    stop(dataset_name, ": one of the required groups has no samples.")
  }

  if (selection == "all" || is.null(n_per_group)) {
    selected <- seq_len(nrow(metadata))
  } else {
    available <- vapply(
      group_levels,
      function(g) sum(metadata[[group_col]] == g),
      FUN.VALUE = integer(1)
    )
    target <- min(as.integer(n_per_group), available)

    if (target < 2L) {
      stop(dataset_name, ": too few samples for balanced selection.")
    }

    selected <- integer(0)
    set.seed(seed)
    for (g in group_levels) {
      idx <- which(metadata[[group_col]] == g)
      chosen <- if (selection == "first") {
        idx[seq_len(target)]
      } else {
        sample(idx, target, replace = FALSE)
      }
      selected <- c(selected, chosen)
    }
  }

  counts <- counts[, selected, drop = FALSE]
  metadata <- metadata[selected, , drop = FALSE]
  stopifnot(identical(colnames(counts), rownames(metadata)))

  list(counts = counts, metadata = metadata)
}

standardized_top_variable_genes <- function(counts, metadata, dataset_name,
                                            initial_samples_after_source_filter,
                                            genes_before_final_selection,
                                            top_n = TOP_N_GENES) {
  counts <- as_valid_count_matrix(counts, dataset_name)

  if (!"condition" %in% colnames(metadata)) {
    stop(dataset_name, ": metadata must contain a condition column.")
  }
  if (!"batch" %in% colnames(metadata)) {
    metadata$batch <- "batch1"
  }

  metadata$condition <- droplevels(factor(metadata$condition))
  metadata$batch <- factor(metadata$batch)

  if (nlevels(metadata$condition) != 2L) {
    stop(dataset_name, ": exactly two condition groups are required.")
  }
  if (!identical(colnames(counts), rownames(metadata))) {
    stop(dataset_name, ": count and metadata sample orders are not identical.")
  }
  if (anyDuplicated(colnames(counts))) {
    stop(dataset_name, ": duplicated sample IDs remain.")
  }
  if (anyDuplicated(rownames(counts))) {
    stop(dataset_name, ": duplicated gene IDs remain.")
  }

  counts <- counts[rowSums(counts) > 0L, , drop = FALSE]

  if (nrow(counts) < top_n) {
    stop(
      dataset_name, ": only ", nrow(counts),
      " genes remain before the final selection; at least ", top_n,
      " are required."
    )
  }

  # This is the single standardized final gene-selection rule used everywhere.
  dge <- edgeR::DGEList(counts = counts)
  dge <- edgeR::calcNormFactors(dge, method = "TMM")
  log_cpm <- edgeR::cpm(dge, log = TRUE, prior.count = 1)

  gene_variance <- matrixStats::rowVars(log_cpm, na.rm = TRUE)
  names(gene_variance) <- rownames(log_cpm)

  finite <- is.finite(gene_variance)
  gene_variance <- gene_variance[finite]

  # Gene name is used as a deterministic tie-breaker.
  ranked_order <- order(-gene_variance, names(gene_variance))
  ranked_genes <- names(gene_variance)[ranked_order]

  if (length(ranked_genes) < top_n) {
    stop(dataset_name, ": fewer than ", top_n, " genes have finite variance.")
  }

  selected_genes <- ranked_genes[seq_len(top_n)]
  selected_variance <- gene_variance[selected_genes]
  selected_counts <- counts[selected_genes, , drop = FALSE]
  storage.mode(selected_counts) <- "integer"

  selected_metadata <- metadata[colnames(selected_counts), , drop = FALSE]

  selected_gene_table <- data.frame(
    rank = seq_len(top_n),
    gene = selected_genes,
    logCPM_variance = unname(selected_variance),
    stringsAsFactors = FALSE
  )

  group_table <- table(selected_metadata$condition)
  batch_n <- length(unique(as.character(selected_metadata$batch)))

  summary_table <- data.frame(
    Dataset = dataset_name,
    Initial_samples_after_source_filter = initial_samples_after_source_filter,
    Final_samples = ncol(selected_counts),
    Group_balance = paste(
      names(group_table), as.integer(group_table), sep = "=", collapse = "; "
    ),
    Genes_before_final_selection = genes_before_final_selection,
    Genes_after_final_selection = nrow(selected_counts),
    Median_library_size = median(colSums(selected_counts)),
    Mean_library_size = mean(colSums(selected_counts)),
    Zero_fraction = mean(selected_counts == 0L),
    Minimum_selected_logCPM_variance = min(selected_variance),
    Median_selected_logCPM_variance = median(selected_variance),
    Selected_genes_variance_below_0_5 = sum(selected_variance < 0.5),
    Number_of_batches = batch_n,
    stringsAsFactors = FALSE
  )

  prefix <- file.path(OUTPUT_DIR, dataset_name)

  saveRDS(selected_counts, paste0(prefix, "_counts_top3000.rds"))
  saveRDS(selected_metadata, paste0(prefix, "_metadata_top3000.rds"))
  utils::write.csv(
    selected_gene_table,
    paste0(prefix, "_selected_genes_top3000.csv"),
    row.names = FALSE
  )
  utils::write.csv(
    summary_table,
    paste0(prefix, "_preprocessing_summary.csv"),
    row.names = FALSE
  )

  # Compatibility with the simulator scripts already used in the project.
  saveRDS(selected_counts, file.path(OUTPUT_DIR, paste0("ref_", dataset_name, ".rds")))
  saveRDS(selected_metadata, file.path(OUTPUT_DIR, paste0("cov_", dataset_name, ".rds")))

  log_message("\n%s complete: %d genes x %d samples", dataset_name,
              nrow(selected_counts), ncol(selected_counts))
  print(table(selected_metadata$condition))
  log_message("Selected-gene variance below 0.5: %d",
              sum(selected_variance < 0.5))
  log_message("Median selected-gene variance: %.4f",
              median(selected_variance))

  list(
    counts = selected_counts,
    metadata = selected_metadata,
    selected_genes = selected_gene_table,
    summary = summary_table,
    logCPM = log_cpm[selected_genes, , drop = FALSE]
  )
}

# =============================================================================
# 3. NSCLC: GSE239514
# =============================================================================

preprocess_NSCLC <- function() {
  dataset_name <- "NSCLC"
  log_message("\n==================== %s ====================", dataset_name)

  count_path <- resolve_geo_file(NSCLC_COUNTS_FILE, "GSE239514")
  metadata_path <- find_file_recursive(NSCLC_METADATA_FILE, required = FALSE)

  if (is.null(metadata_path)) {
    stop(
      "NSCLC requires sample_annotation.csv containing Sample_ID and Group ",
      "(CRT- or CRT+). Place it anywhere below DATA_DIR."
    )
  }

  raw <- utils::read.delim(
    count_path,
    header = TRUE,
    check.names = FALSE,
    stringsAsFactors = FALSE
  )
  if (ncol(raw) < 2L) stop("NSCLC: count file has fewer than two columns.")

  gene_ids <- as.character(raw[[1L]])
  annot <- utils::read.csv(metadata_path, stringsAsFactors = FALSE,
                           check.names = FALSE)

  required_cols <- c("Sample_ID", "Group")
  if (!all(required_cols %in% colnames(annot))) {
    stop("NSCLC metadata must contain Sample_ID and Group columns.")
  }

  annot <- annot[!is.na(annot$Sample_ID) & !duplicated(annot$Sample_ID), , drop = FALSE]
  rownames(annot) <- annot$Sample_ID

  sample_columns <- intersect(colnames(raw), rownames(annot))
  if (length(sample_columns) == 0L) {
    stop("NSCLC: no count columns match Sample_ID values in sample_annotation.csv.")
  }

  counts <- as_valid_count_matrix(raw[, sample_columns, drop = FALSE], dataset_name)
  rownames(counts) <- gene_ids
  counts <- collapse_rows_by_id(counts, rownames(counts))

  aligned <- align_counts_and_metadata(counts, annot, dataset_name = dataset_name)
  counts <- aligned$counts
  annot <- aligned$metadata

  annot$condition <- ifelse(
    as.character(annot$Group) == "CRT+", "case",
    ifelse(as.character(annot$Group) == "CRT-", "control", NA_character_)
  )

  valid_group <- !is.na(annot$condition)
  counts <- counts[, valid_group, drop = FALSE]
  annot <- annot[valid_group, , drop = FALSE]
  initial_n <- ncol(counts)

  log_message("NSCLC group distribution before gene selection:")
  print(table(annot$condition))

  # Original NSCLC source-specific filtering.
  counts <- counts[rowSums(counts >= 10L) >= 3L, , drop = FALSE]
  counts <- counts[rowSums(counts) > 0L, , drop = FALSE]
  counts[counts > 1e7] <- 1e7
  storage.mode(counts) <- "integer"

  counts <- map_gene_ids_to_symbols(counts, dataset_name = dataset_name)
  counts <- remove_small_rna_genes(counts)

  # Original additional simulator reference filter.
  keep <- rowSums(counts) > 20L & rowMeans(counts) > 1
  counts <- counts[keep, , drop = FALSE]
  genes_before <- nrow(counts)

  # NSCLC is intentionally kept at its full available sample size.
  metadata <- data.frame(
    sample = colnames(counts),
    condition = factor(annot[colnames(counts), "condition"],
                       levels = c("control", "case")),
    batch = factor("batch1"),
    stringsAsFactors = FALSE,
    row.names = colnames(counts)
  )

  standardized_top_variable_genes(
    counts = counts,
    metadata = metadata,
    dataset_name = dataset_name,
    initial_samples_after_source_filter = initial_n,
    genes_before_final_selection = genes_before
  )
}

# =============================================================================
# 4. TEP: GSE68086
# =============================================================================

preprocess_TEP <- function() {
  dataset_name <- "TEP"
  log_message("\n==================== %s ====================", dataset_name)

  count_path <- resolve_geo_file(TEP_COUNTS_FILE, "GSE68086")

  raw <- utils::read.csv(
    count_path,
    header = TRUE,
    check.names = FALSE,
    stringsAsFactors = FALSE
  )
  if (ncol(raw) < 2L) stop("TEP: count file has fewer than two columns.")

  gene_ids <- as.character(raw[[1L]])
  counts <- as_valid_count_matrix(raw[, -1L, drop = FALSE], dataset_name)
  rownames(counts) <- gene_ids
  counts <- collapse_rows_by_id(counts, rownames(counts))

  # Original TEP source-specific QC.
  counts <- counts[rowSums(counts) > 0L, , drop = FALSE]
  counts[counts > 1e7] <- 1e7
  counts <- counts[rowSums(counts > 0L) >= 3L, , drop = FALSE]
  storage.mode(counts) <- "integer"

  gse <- GEOquery::getGEO(GEO = "GSE68086", GSEMatrix = TRUE)
  geo_meta <- Biobase::pData(Biobase::phenoData(gse[[1L]]))

  geo_meta <- best_metadata_id(
    geo_meta,
    sample_names = colnames(counts),
    candidate_columns = c("source_name_ch1", "title", "geo_accession"),
    dataset_name = dataset_name
  )

  cancer_col <- "cancer type:ch1"
  if (!cancer_col %in% colnames(geo_meta)) {
    stop("TEP GEO metadata lacks the expected 'cancer type:ch1' field.")
  }

  aligned <- align_counts_and_metadata(counts, geo_meta, dataset_name = dataset_name)
  counts <- aligned$counts
  geo_meta <- aligned$metadata

  cancer_type <- trimws(as.character(geo_meta[[cancer_col]]))
  condition <- ifelse(
    cancer_type == "HC", "control",
    ifelse(is.na(cancer_type) | cancer_type == "", NA_character_, "cancer")
  )

  valid_group <- !is.na(condition)
  counts <- counts[, valid_group, drop = FALSE]
  geo_meta <- geo_meta[valid_group, , drop = FALSE]
  geo_meta$condition <- condition[valid_group]
  initial_n <- ncol(counts)

  counts <- map_gene_ids_to_symbols(counts, dataset_name = dataset_name)
  counts <- remove_small_rna_genes(counts)

  temp_meta <- data.frame(
    condition = factor(geo_meta$condition, levels = c("control", "cancer")),
    row.names = rownames(geo_meta)
  )

  # Preserve the original TEP selection: first available 50 per group.
  selected <- select_samples_by_group(
    counts,
    temp_meta,
    group_col = "condition",
    group_levels = c("control", "cancer"),
    n_per_group = 50L,
    selection = "first",
    dataset_name = dataset_name
  )
  counts <- selected$counts
  temp_meta <- selected$metadata

  # Original TEP simulator reference filter.
  keep <- rowSums(counts) > 20L & rowMeans(counts) > 1
  counts <- counts[keep, , drop = FALSE]
  genes_before <- nrow(counts)

  metadata <- data.frame(
    sample = colnames(counts),
    condition = factor(temp_meta[colnames(counts), "condition"],
                       levels = c("control", "cancer")),
    batch = factor("batch1"),
    stringsAsFactors = FALSE,
    row.names = colnames(counts)
  )

  standardized_top_variable_genes(
    counts = counts,
    metadata = metadata,
    dataset_name = dataset_name,
    initial_samples_after_source_filter = initial_n,
    genes_before_final_selection = genes_before
  )
}

# =============================================================================
# 5. TCGA DATA HELPER
# =============================================================================

load_tcga_recount3 <- function(project) {
  projects <- recount3::available_projects(organism = "human")
  # Filter explicitly to avoid data-mask ambiguity around the project name.
  info <- projects[
    projects$project == project & projects$file_source == "tcga",
    , drop = FALSE
  ]

  if (nrow(info) == 0L) {
    stop("TCGA-", project, " was not found by recount3::available_projects().")
  }

  rse <- recount3::create_rse(info[1L, ])

  # recount3 raw_counts are coverage-derived values. compute_read_counts()
  # converts them to estimated integer read counts without target-size scaling.
  counts <- recount3::compute_read_counts(rse, round = TRUE)
  counts <- as_valid_count_matrix(counts, paste0("TCGA-", project))
  metadata <- as.data.frame(SummarizedExperiment::colData(rse))

  if (!identical(colnames(counts), rownames(metadata))) {
    metadata <- metadata[colnames(counts), , drop = FALSE]
  }

  list(counts = counts, metadata = metadata, rse = rse)
}

# =============================================================================
# 6. BRCA: TCGA-BRCA
# =============================================================================

preprocess_BRCA <- function() {
  dataset_name <- "BRCA"
  log_message("\n==================== %s ====================", dataset_name)

  obj <- load_tcga_recount3("BRCA")
  counts <- obj$counts
  meta <- obj$metadata

  sample_type_col <- "tcga.cgc_sample_sample_type"
  batch_col <- "tcga.cgc_case_batch_number"

  if (!sample_type_col %in% colnames(meta)) {
    stop("BRCA: recount3 metadata lacks sample type information.")
  }

  keep <- !is.na(meta[[sample_type_col]]) &
    meta[[sample_type_col]] %in% c("Primary Tumor", "Solid Tissue Normal")

  counts <- counts[, keep, drop = FALSE]
  meta <- meta[keep, , drop = FALSE]
  initial_n <- ncol(counts)

  meta$condition <- ifelse(
    meta[[sample_type_col]] == "Primary Tumor", "tumor", "normal"
  )
  meta$batch_value <- if (batch_col %in% colnames(meta)) {
    as.character(meta[[batch_col]])
  } else {
    "batch1"
  }
  meta$batch_value[is.na(meta$batch_value) | meta$batch_value == ""] <- "unknown"

  log_message("BRCA condition counts after sample-type filtering:")
  print(table(meta$condition))

  # Original BRCA source-specific filters.
  counts <- counts[rowSums(counts) > 0L, , drop = FALSE]
  counts <- counts[rowSums(counts >= 10L) >= 3L, , drop = FALSE]
  counts[counts > 1e7] <- 1e7
  storage.mode(counts) <- "integer"

  counts <- map_gene_ids_to_symbols(counts, dataset_name = dataset_name)
  counts <- remove_small_rna_genes(counts)

  temp_meta <- data.frame(
    condition = factor(meta$condition, levels = c("normal", "tumor")),
    batch = meta$batch_value,
    row.names = rownames(meta),
    stringsAsFactors = FALSE
  )

  # Preserve the original BRCA design: random 100 normal and 100 tumor samples.
  selected <- select_samples_by_group(
    counts,
    temp_meta,
    group_col = "condition",
    group_levels = c("normal", "tumor"),
    n_per_group = 100L,
    selection = "random",
    seed = SEED,
    dataset_name = dataset_name
  )
  counts <- selected$counts
  temp_meta <- selected$metadata

  # Original BRCA simulator reference filter.
  keep_gene <- rowSums(counts) > 20L & rowMeans(counts) > 1
  counts <- counts[keep_gene, , drop = FALSE]
  genes_before <- nrow(counts)

  metadata <- data.frame(
    sample = colnames(counts),
    condition = factor(temp_meta[colnames(counts), "condition"],
                       levels = c("normal", "tumor")),
    batch = factor(temp_meta[colnames(counts), "batch"]),
    stringsAsFactors = FALSE,
    row.names = colnames(counts)
  )

  if (isTRUE(SAVE_FULL_TCGA_RSE)) {
    saveRDS(obj$rse, file.path(OUTPUT_DIR, "BRCA_recount3_full_rse.rds"))
  }
  rm(obj)
  invisible(gc())

  standardized_top_variable_genes(
    counts = counts,
    metadata = metadata,
    dataset_name = dataset_name,
    initial_samples_after_source_filter = initial_n,
    genes_before_final_selection = genes_before
  )
}

# =============================================================================
# 7. LUAD: TCGA-LUAD
# =============================================================================

preprocess_LUAD <- function() {
  dataset_name <- "LUAD"
  log_message("\n==================== %s ====================", dataset_name)

  obj <- load_tcga_recount3("LUAD")
  counts <- obj$counts
  meta <- obj$metadata

  sample_type_col <- "tcga.cgc_sample_sample_type"
  batch_col <- "tcga.cgc_case_batch_number"

  if (!sample_type_col %in% colnames(meta)) {
    stop("LUAD: recount3 metadata lacks sample type information.")
  }

  keep <- !is.na(meta[[sample_type_col]]) &
    meta[[sample_type_col]] %in% c("Primary Tumor", "Solid Tissue Normal")

  counts <- counts[, keep, drop = FALSE]
  meta <- meta[keep, , drop = FALSE]
  initial_n <- ncol(counts)

  meta$condition <- ifelse(
    meta[[sample_type_col]] == "Primary Tumor", "tumor", "normal"
  )
  meta$batch_value <- if (batch_col %in% colnames(meta)) {
    as.character(meta[[batch_col]])
  } else {
    "batch1"
  }
  meta$batch_value[is.na(meta$batch_value) | meta$batch_value == ""] <- "unknown"

  log_message("LUAD condition counts after sample-type filtering:")
  print(table(meta$condition))

  # Original LUAD symbol mapping and expression filter. The recount3 count
  # conversion above replaces the earlier ad hoc division by a target library
  # size, while the expression filter itself is unchanged.
  counts <- map_gene_ids_to_symbols(counts, dataset_name = dataset_name)
  keep_gene <- rowSums(counts) > 20L & rowMeans(counts) > 1
  counts <- counts[keep_gene, , drop = FALSE]

  temp_meta <- data.frame(
    condition = factor(meta$condition, levels = c("normal", "tumor")),
    batch = meta$batch_value,
    row.names = rownames(meta),
    stringsAsFactors = FALSE
  )

  # Preserve the original LUAD design: random 50 normal and 50 tumor samples.
  selected <- select_samples_by_group(
    counts,
    temp_meta,
    group_col = "condition",
    group_levels = c("normal", "tumor"),
    n_per_group = 50L,
    selection = "random",
    seed = SEED,
    dataset_name = dataset_name
  )
  counts <- selected$counts
  temp_meta <- selected$metadata
  genes_before <- nrow(counts)

  metadata <- data.frame(
    sample = colnames(counts),
    condition = factor(temp_meta[colnames(counts), "condition"],
                       levels = c("normal", "tumor")),
    batch = factor(temp_meta[colnames(counts), "batch"]),
    stringsAsFactors = FALSE,
    row.names = colnames(counts)
  )

  if (isTRUE(SAVE_FULL_TCGA_RSE)) {
    saveRDS(obj$rse, file.path(OUTPUT_DIR, "LUAD_recount3_full_rse.rds"))
  }
  rm(obj)
  invisible(gc())

  standardized_top_variable_genes(
    counts = counts,
    metadata = metadata,
    dataset_name = dataset_name,
    initial_samples_after_source_filter = initial_n,
    genes_before_final_selection = genes_before
  )
}

# =============================================================================
# 8. AD: LOCAL PROCESSED FILES OR RECOUNT3 FALLBACK
# =============================================================================

infer_ad_condition_from_metadata <- function(metadata) {
  character_cols <- vapply(metadata, function(x) is.character(x) || is.factor(x),
                           FUN.VALUE = logical(1))
  if (!any(character_cols)) {
    return(rep(NA_character_, nrow(metadata)))
  }

  text <- apply(
    metadata[, character_cols, drop = FALSE],
    1L,
    function(x) paste(tolower(as.character(x)), collapse = " | ")
  )

  is_ad <- grepl("alzheimer", text)
  is_control <- grepl("control|healthy|non[ -]?dement", text)

  ifelse(is_ad & !is_control, "AD",
         ifelse(is_control & !is_ad, "Ctrl", NA_character_))
}

load_AD_local <- function(count_path, metadata_path) {
  raw <- utils::read.csv(
    count_path,
    row.names = 1,
    check.names = FALSE,
    stringsAsFactors = FALSE
  )

  if (!"gene_name" %in% colnames(raw)) {
    stop("AD local count file must contain a gene_name column.")
  }

  symbols <- as.character(raw$gene_name)
  names(symbols) <- rownames(raw)

  counts <- raw[, colnames(raw) != "gene_name", drop = FALSE]
  counts <- as_valid_count_matrix(counts, "AD")

  metadata <- utils::read.csv(
    metadata_path,
    row.names = 1,
    check.names = FALSE,
    stringsAsFactors = FALSE
  )

  if (!"class" %in% colnames(metadata)) {
    stop("AD local metadata must contain a class column.")
  }

  aligned <- align_counts_and_metadata(counts, metadata, dataset_name = "AD")
  counts <- aligned$counts
  metadata <- aligned$metadata

  condition <- ifelse(
    as.character(metadata$class) == "Alzheimers disease", "AD",
    ifelse(as.character(metadata$class) == "control", "Ctrl", NA_character_)
  )

  list(
    counts = counts,
    metadata = metadata,
    condition = condition,
    supplied_symbols = symbols[rownames(counts)],
    source = "local"
  )
}

load_AD_recount3 <- function() {
  projects <- recount3::available_projects(organism = "human")
  info <- projects[
    projects$project == AD_RECOUNT3_PROJECT & projects$file_source == "sra",
    , drop = FALSE
  ]

  if (nrow(info) == 0L) {
    stop("AD fallback project ", AD_RECOUNT3_PROJECT,
         " was not found in recount3.")
  }

  rse <- recount3::create_rse(info[1L, ])
  counts <- recount3::compute_read_counts(rse, round = TRUE)
  counts <- as_valid_count_matrix(counts, "AD")
  metadata <- as.data.frame(SummarizedExperiment::colData(rse))
  metadata <- metadata[colnames(counts), , drop = FALSE]

  condition <- infer_ad_condition_from_metadata(metadata)
  if (sum(condition == "AD", na.rm = TRUE) < 2L ||
      sum(condition == "Ctrl", na.rm = TRUE) < 2L) {
    utils::write.csv(
      metadata,
      file.path(OUTPUT_DIR, "AD_recount3_metadata_needing_manual_labels.csv"),
      row.names = TRUE
    )
    stop(
      "AD/control labels could not be inferred reliably from recount3 metadata. ",
      "The metadata has been saved for manual review."
    )
  }

  list(
    counts = counts,
    metadata = metadata,
    condition = condition,
    supplied_symbols = NULL,
    source = "recount3"
  )
}

preprocess_AD <- function() {
  dataset_name <- "AD"
  log_message("\n==================== %s ====================", dataset_name)

  count_path <- find_file_recursive(AD_COUNTS_FILE, required = FALSE)
  metadata_path <- find_file_recursive(AD_METADATA_FILE, required = FALSE)

  if (!is.null(count_path) && !is.null(metadata_path)) {
    obj <- load_AD_local(count_path, metadata_path)
  } else if (isTRUE(AD_USE_RECOUNT3_IF_LOCAL_MISSING)) {
    warning("AD local files were not found; attempting recount3 fallback.")
    obj <- load_AD_recount3()
  } else {
    stop("AD local count and metadata files were not found below DATA_DIR.")
  }

  counts <- obj$counts
  metadata_raw <- obj$metadata
  condition <- obj$condition

  valid_group <- !is.na(condition) & condition %in% c("Ctrl", "AD")
  counts <- counts[, valid_group, drop = FALSE]
  metadata_raw <- metadata_raw[valid_group, , drop = FALSE]
  condition <- condition[valid_group]
  initial_n <- ncol(counts)

  # Original AD source-specific expression filter.
  counts <- counts[rowSums(counts >= 10L) >= 10L, , drop = FALSE]

  supplied_symbols <- obj$supplied_symbols
  if (!is.null(supplied_symbols)) {
    supplied_symbols <- supplied_symbols[rownames(counts)]
  }
  counts <- map_gene_ids_to_symbols(
    counts,
    supplied_symbols = supplied_symbols,
    dataset_name = dataset_name
  )
  counts <- remove_small_rna_genes(counts)

  metadata_temp <- data.frame(
    condition = factor(condition, levels = c("Ctrl", "AD")),
    row.names = rownames(metadata_raw),
    stringsAsFactors = FALSE
  )

  # The original local AD matrix is already the intended reference cohort and
  # is therefore retained in full. The recount3 fallback is balanced to at
  # most 50 samples per group so it reproduces the intended 100-sample design.
  if (identical(obj$source, "recount3")) {
    selected <- select_samples_by_group(
      counts,
      metadata_temp,
      group_col = "condition",
      group_levels = c("Ctrl", "AD"),
      n_per_group = 50L,
      selection = "random",
      seed = SEED,
      dataset_name = dataset_name
    )
    counts <- selected$counts
    metadata_temp <- selected$metadata
  }

  genes_before <- nrow(counts)

  # Do not invent random AD batches. Use a real batch column when available;
  # otherwise mark the dataset as a single batch.
  batch_candidates <- grep("batch", colnames(metadata_raw), ignore.case = TRUE,
                           value = TRUE)
  if (length(batch_candidates) > 0L) {
    batch_values <- as.character(
      metadata_raw[colnames(counts), batch_candidates[[1L]]]
    )
    batch_values[is.na(batch_values) | batch_values == ""] <- "unknown"
  } else {
    batch_values <- rep("batch1", ncol(counts))
  }

  metadata <- data.frame(
    sample = colnames(counts),
    condition = factor(metadata_temp[colnames(counts), "condition"],
                       levels = c("Ctrl", "AD")),
    batch = factor(batch_values),
    stringsAsFactors = FALSE,
    row.names = colnames(counts)
  )

  standardized_top_variable_genes(
    counts = counts,
    metadata = metadata,
    dataset_name = dataset_name,
    initial_samples_after_source_filter = initial_n,
    genes_before_final_selection = genes_before
  )
}

# =============================================================================
# 9. RUN ALL FIVE DATASETS
# =============================================================================

run_one_safely <- function(name, fun) {
  tryCatch(
    fun(),
    error = function(e) {
      message("\nFAILED: ", name, "\n", conditionMessage(e), "\n")
      structure(list(error = conditionMessage(e)), class = "dataset_failure")
    }
  )
}

results <- list(
  NSCLC = run_one_safely("NSCLC", preprocess_NSCLC),
  TEP   = run_one_safely("TEP", preprocess_TEP),
  BRCA  = run_one_safely("BRCA", preprocess_BRCA),
  LUAD  = run_one_safely("LUAD", preprocess_LUAD),
  AD    = run_one_safely("AD", preprocess_AD)
)

successful <- !vapply(results, inherits, FUN.VALUE = logical(1), what = "dataset_failure")

if (any(successful)) {
  combined_summary <- do.call(
    rbind,
    lapply(results[successful], function(x) x$summary)
  )
  rownames(combined_summary) <- NULL

  utils::write.csv(
    combined_summary,
    file.path(OUTPUT_DIR, "all_datasets_preprocessing_summary.csv"),
    row.names = FALSE
  )

  saveRDS(
    results[successful],
    file.path(OUTPUT_DIR, "all_preprocessed_datasets_top3000.rds")
  )

  cat("\n================ COMBINED SUMMARY ================\n")
  print(combined_summary)
}

if (!all(successful)) {
  failures <- names(results)[!successful]
  cat(
    "\nThe following datasets did not finish:",
    paste(failures, collapse = ", "), "\n"
  )
  cat("Completed datasets were still saved in:", OUTPUT_DIR, "\n")
} else {
  cat("\nAll five datasets completed successfully.\n")
  cat("Outputs saved in:", OUTPUT_DIR, "\n")
}

###############################################################################
# METHODS SENTENCE
#
# After dataset-specific filtering and sample selection, a common final gene-
# selection rule was applied to all datasets. Genes were ranked within each
# dataset by row-wise variance of TMM-normalized logCPM expression values, and
# the top 3000 most-variable genes were retained for simulator calibration and
# evaluation.
###############################################################################
