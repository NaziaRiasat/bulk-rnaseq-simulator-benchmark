# Generate three supporting tables for Paper 1 writing:
#  S1_dataset_summary.csv     : per-dataset descriptors (3.1)
#  S2_clustering_ARI.csv      : downstream clustering ARI per simulator x dataset
#  S3_DE_recovery_summary.csv : Category E key values per simulator x dataset
source("code/01_core.R")
OUT <- "results"; dir.create(OUT, showWarnings=FALSE, recursive=TRUE)

# ---- S1: dataset summary ----
rows <- list()
for (ds in names(DATASETS)) {
  D <- load_dataset(ds); ref <- D$ref
  cvec <- D$cov$condition
  if (is.null(cvec)) cvec <- D$cov[[1]]   # fallback to first column
  cond <- table(cvec)
  gb   <- if (length(cond)) paste(names(cond), as.integer(cond), sep="=", collapse=", ") else NA_character_
  libs <- colSums(ref)
  rows[[ds]] <- data.frame(
    Dataset       = ds,
    Source        = { s <- DATASETS[[ds]]$ref_rds; if (is.null(s)||length(s)==0) NA_character_ else s },
    Genes_used    = nrow(ref),
    Samples       = ncol(ref),
    Group_balance = gb,
    Median_libsize= round(median(libs)),
    Zero_fraction = round(mean(ref == 0), 3)
  )
  rm(D); gc()
}
s1 <- do.call(rbind, rows)
write.csv(s1, file.path(OUT,"S1_dataset_summary.csv"), row.names=FALSE)
cat("=== S1 dataset summary ===\n"); print(s1, row.names=FALSE)

# ---- S2: clustering ARI (simulated vs real condition) + real ARI + DE count ----
ari_one <- function(counts, cond) {
  lc <- edgeR::cpm(edgeR::calcNormFactors(edgeR::DGEList(counts)), log=TRUE, prior.count=1)
  k  <- length(unique(cond))
  pc <- prcomp(t(lc), scale.=TRUE)
  np <- min(10, ncol(pc$x))
  km <- tryCatch(kmeans(pc$x[,seq_len(np),drop=FALSE], centers=k, nstart=10), error=function(e) NULL)
  if (is.null(km)) return(NA_real_)
  .adj_rand(km$cluster, as.integer(factor(cond)))
}
de_count <- function(counts, cond) {
  cond <- factor(cond)[seq_len(ncol(counts))]
  lc <- edgeR::cpm(edgeR::calcNormFactors(edgeR::DGEList(counts)), log=TRUE, prior.count=1)
  p <- apply(lc, 1, function(g) tryCatch(t.test(g~cond)$p.value, error=function(e) NA))
  sum(p < 0.05, na.rm=TRUE)
}
sims <- c("compcodeR","powsimR","SimSeq","seqgendiff","SPsimSeq","Splatter","SimBU")
rows <- list()
for (ds in names(DATASETS)) {
  D <- load_dataset(ds); cond <- D$cov$condition
  real_ari <- ari_one(D$ref, cond); real_de <- de_count(D$ref, cond)
  for (s in sims) {
    f <- file.path("intermediate", sprintf("sim_%s_%s.rds", ds, s)); if (!file.exists(f)) next
    sm <- tryCatch(readRDS(f), error=function(e) NULL); if (is.null(sm)||!is.matrix(sm)) next
    cc <- cond[seq_len(min(length(cond), ncol(sm)))]
    rows[[paste0(ds,s)]] <- data.frame(
      Dataset=ds, Simulator=s,
      ARI=round(ari_one(sm, cc),3), real_ARI=round(real_ari,3),
      DE_gene_count=de_count(sm, cc), real_DE_count=real_de)
  }
  rm(D); gc()
}
s2 <- do.call(rbind, rows)
write.csv(s2, file.path(OUT,"S2_clustering_ARI.csv"), row.names=FALSE)
cat("\n=== S2 clustering ARI (head) ===\n"); print(head(s2,12), row.names=FALSE)

# ---- S3: DE recovery summary (from corrected bench data) ----
b <- readRDS("intermediate/bench_existing_all.rds")
e <- b[b$Category=="E" & b$Metric %in% c("E1 Recall","E2 Jaccard","E1: ROC AUC","E1: F1"),
       c("Dataset","Simulator","Metric","Value")]
s3 <- reshape(e, idvar=c("Dataset","Simulator"), timevar="Metric", direction="wide")
colnames(s3) <- sub("Value\\.","",colnames(s3))
write.csv(s3, file.path(OUT,"S3_DE_recovery_summary.csv"), row.names=FALSE)
cat("\n=== S3 DE recovery summary (head) ===\n"); print(head(s3,12), row.names=FALSE)
cat("\n[done] S1, S2, S3 written to", OUT, "\n")
