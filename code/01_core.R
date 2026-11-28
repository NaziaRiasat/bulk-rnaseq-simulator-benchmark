# =============================================================================
# benchmark_core.R — shared engine for both benchmarking papers
# =============================================================================
# This file holds everything used by BOTH papers, so there is a single source
# of truth for the simulator wrappers, the Category A-E metrics, the scoring,
# the ranking tables, and the distribution plots. It is sourced by:
#
#   paper1_benchmark_existing.R   (7 existing simulators)
#
# All simulator error-fixes from the original FINAL script are preserved
# verbatim (see the per-wrapper comments).
# =============================================================================

# ----- working directory ------------------------------------------------------
# EDIT if your path differs.

# ----- packages----------------------------------------
suppressPackageStartupMessages({
  library(edgeR); library(DESeq2)
  library(igraph); library(ROCR)
  library(dplyr); library(ggplot2); library(reshape2); library(ggrepel)
  library(Matrix); library(BiocParallel)
})

# ----- helper functions (plain globals — used by the metrics) -----------------
make_psd <- function(S, jitter=1e-6) {
  S <- (S+t(S))/2; eig <- eigen(S, symmetric=TRUE)
  eig$values[eig$values<jitter] <- jitter
  S2 <- eig$vectors %*% diag(eig$values,nrow(S)) %*% t(eig$vectors)
  (S2+t(S2))/2
}
scale_corr     <- function(P, rho=1) { G <- nrow(P); make_psd(rho*(P-diag(G))+diag(G)) }
frobenius_norm <- function(A,B) sqrt(sum((A-B)^2, na.rm=TRUE))
rv_coefficient <- function(X,Y) as.numeric(sum(crossprod(X,Y)^2) /
                               sqrt(sum(crossprod(X)^2)*sum(crossprod(Y)^2)))
`%||%` <- function(a,b) if(!is.null(a)) a else b
cat("\u2713 core: packages and helpers ready\n")


# =============================================================================
# PART 1: SIMULATOR WRAPPERS — all errors fixed
# =============================================================================
# Each wrapper takes (ref_counts, cov_df) → integer count matrix
# All wrapped in tryCatch — NULL returned on any failure

# ── 1. compcodeR ──────────────────────────────────────────────────────────────
# FIX: removed between.group.diffvar (deprecated/errors in newer versions)
# FIX: relmeans must be relative vector, mean=1, no zeros
# FIX: explicit rownames + colnames assignment (fixes dimnames error)
# FIX: random repl.id to avoid duplicate-ID issues across runs
sim_compcodeR <- function(ref, cov) {
  library(compcodeR)
  G    <- nrow(ref)
  lvls <- levels(factor(cov$condition))
  if (length(lvls)<2) { cat("compcodeR: need 2 groups\n"); return(NULL) }
  n1   <- sum(cov$condition==lvls[1])
  n2   <- sum(cov$condition==lvls[2])
  n_pc <- min(n1, n2)
  if (is.na(n_pc)||n_pc<2) { cat("compcodeR: too few samples\n"); return(NULL) }

  ctrl  <- which(cov$condition==lvls[1])
  rel   <- rowMeans(ref[,ctrl,drop=FALSE])
  rel   <- pmax(as.numeric(rel), 0.01)
  rel   <- rel / mean(rel)          # relative, mean=1 — required by compcodeR
  stopifnot(length(rel)==G, all(is.finite(rel)))

  tryCatch({
    sim <- compcodeR::generateSyntheticData(
      dataset              = "bench",
      n.vars               = G,
      samples.per.cond     = n_pc,
      n.diffexp            = round(0.05*G),
      repl.id              = sample(1:9999, 1),   # random avoids duplicate errors
      seqdepth             = round(mean(colSums(ref))),
      minfact              = 0.7,
      maxfact              = 1.4,
      relmeans             = rel,
      dispersions          = "auto",
      fraction.upregulated = 0.5
      # between.group.diffvar REMOVED — causes error in newer compcodeR versions
    )
    m <- sim@count.matrix
    rownames(m) <- rownames(ref)[seq_len(nrow(m))]   # FIX dimnames
    colnames(m) <- paste0("S", seq_len(ncol(m)))
    storage.mode(m) <- "integer"; m
  }, error=function(e){cat("compcodeR:", conditionMessage(e), "\n"); NULL})
}

# ── 2. powsimR ────────────────────────────────────────────────────────────────
# FIX: storage.mode must be "integer" (double causes $ operator error)
# FIX: auto-scale if lib sizes >100M — BRCA recount3 is ~747M, scale by /37
# FIX: TMM normalisation — MR fails when outlier samples present (BRCA)
# FIX: adaptive SampleFilter — 10 for n>=100 (BRCA), 3 for smaller
# FIX: adaptive GeneFilter  — 0.2 for n>=100, 0.1 for smaller
# FIX: n1/n2 as.integer() — prevents coercion warning/error in Setup()

sim_powsimR <- function(ref, cov, setup_seed = 5000) {
  if (!requireNamespace("powsimR", quietly = TRUE)) return(NULL)
  library(powsimR)
  storage.mode(ref) <- "integer"
  # sanitise gene names (underscores break powsimR internal renaming)
  rownames(ref) <- gsub("_", "-", rownames(ref))
  # scale very high recount3-style depth toward normal range
  mean_lib <- mean(colSums(ref))
  if (mean_lib > 100e6) {
    sf <- round(mean_lib / 20e6); ref <- round(ref / sf); storage.mode(ref) <- "integer"
  }
  lvls <- levels(factor(cov$condition))
  n1 <- as.integer(sum(cov$condition == lvls[1]))
  n2 <- as.integer(sum(cov$condition == lvls[2]))
  if (ncol(ref) < 10) { cat("powsimR: too few samples\n"); return(NULL) }
  if (is.na(n1) || is.na(n2) || n1 < 2 || n2 < 2) {
    cat(sprintf("powsimR: bad group sizes n1=%s n2=%s\n", n1, n2)); return(NULL)
  }
  # depth-aware filters: strict for deep data, gentler for low-depth (e.g. LUAD)
  low_depth <- mean(colSums(ref)) < 5e6
  sf_val <- if (low_depth) 5L else if (ncol(ref) >= 100) 10L else 3L
  gf_val <- if (low_depth) 0.1 else if (ncol(ref) >= 100) 0.2 else 0.1

  run_once <- function(libsize) {
    ep <- powsimR::estimateParam(
      countData = ref, RNAseq = "bulk", Protocol = "Read",
      Distribution = "NB", Normalisation = "MR",
      GeneFilter = gf_val, SampleFilter = sf_val, sigma = 1.96, verbose = FALSE)
    setup <- powsimR::Setup(
      ngenes = NULL, nsims = 1, p.DE = 0.05, n1 = n1, n2 = n2,
      Thinning = NULL, LibSize = libsize, estParamRes = ep,
      DropGenes = FALSE, setup.seed = setup_seed, verbose = FALSE)
    sim <- powsimR::simulateDE(
      SetupRes = setup, Normalisation = "MR", DEmethod = "DESeq2",
      Counts = TRUE, verbose = FALSE)
    if (!is.list(sim) || is.null(sim$Counts)) return(NULL)
    m <- sim$Counts[[names(sim$Counts)[1]]][[1]]
    if (is.null(m)) return(NULL)
    rownames(m) <- rownames(ref)[seq_len(nrow(m))]
    storage.mode(m) <- "integer"; m
  }

  # try given library sizes first (keeps TEP/NSCLC as before); fall back to equal
  out <- tryCatch(run_once("given"), error = function(e) {
    cat("powsimR: given libsize failed (", conditionMessage(e), "); retrying equal\n", sep = "")
    NULL })
  if (is.null(out)) {
    out <- tryCatch(run_once("equal"), error = function(e) {
      cat("powsimR: equal libsize also failed:", conditionMessage(e), "\n"); NULL })
  }
  out
}

# ── 3. SimSeq ─────────────────────────────────────────────────────────────────
# FIX: treatment must be integer 0/1 (not factor — causes missing value error)
# FIX: pre-compute norm.factors via edgeR (SimSeq internal calc fails → NA)
# FIX: removed unused args: prop.zero.inflation, lib.size.params, cores
sim_SimSeq <- function(ref, cov) {
  library(SimSeq)
  G     <- nrow(ref)
  lvls  <- levels(factor(cov$condition))
  treat <- ifelse(cov$condition==lvls[1], 0L, 1L)  # FIX: integer 0/1
  n1    <- sum(treat==0); n2 <- sum(treat==1)
  k_ind <- max(3, min(n1, n2, round(min(n1,n2)*0.3)))

  # FIX: pre-compute norm.factors to avoid SimSeq internal NA failure
  dge <- edgeR::calcNormFactors(edgeR::DGEList(counts=ref))
  nf  <- dge$samples$norm.factors * dge$samples$lib.size
  nf  <- nf / mean(nf)

  tryCatch({
    s <- SimSeq::SimData(
      counts       = ref,
      treatment    = treat,
      sort.method  = "unpaired",
      k.ind        = k_ind,
      n.genes      = G,
      n.diff       = round(0.05*G),
      norm.factors = nf            # FIX: pre-computed
    )
    m <- s$counts
    rownames(m) <- rownames(ref)[seq_len(nrow(m))]
    storage.mode(m) <- "integer"; m
  }, error=function(e){cat("SimSeq:", conditionMessage(e), "\n"); NULL})
}

# ── 4. seqgendiff ─────────────────────────────────────────────────────────────
# FIX: use thin_2group() — ThinDataSet() has wrong argument interface
# FIX: signal_fun = rexp with rate + offset (proposal standard)
# FIX: reorder output columns by group assignment
sim_seqgendiff <- function(ref, cov) {
  library(seqgendiff)
  exp_fun <- function(n, rate, es) stats::rexp(n=n, rate=rate) + es

  tryCatch({
    thout <- seqgendiff::thin_2group(
      mat           = as.matrix(ref),
      prop_null     = 0.95,
      signal_fun    = exp_fun,
      signal_params = list(rate=0.5, es=1.5),
      group_prop    = 0.5
    )
    mat    <- thout$mat
    dm     <- thout$designmat
    c0     <- which(dm==0); c1 <- which(dm==1)
    m      <- mat[, c(c0,c1), drop=FALSE]
    colnames(m) <- c(paste0("G0_",seq_along(c0)), paste0("G1_",seq_along(c1)))
    rownames(m) <- rownames(ref)
    m <- round(m); storage.mode(m) <- "integer"; m
  }, error=function(e){cat("seqgendiff:", conditionMessage(e), "\n"); NULL})
}

# ── 5. SPsimSeq ───────────────────────────────────────────────────────────────
# FIX: group.config must be proportions summing to 1 (not raw counts)
# FIX: reorder ref columns ctrl-first so group vector matches s.data
# FIX: genewiseCor=TRUE (proposal standard — gene-wise correlation preserved)
sim_SPsimSeq <- function(ref, cov) {
  library(SPsimSeq)
  lvls  <- levels(factor(cov$condition))
  n1    <- sum(cov$condition==lvls[1])
  n2    <- sum(cov$condition==lvls[2])
  total <- n1+n2

  ctrl_idx  <- which(cov$condition==lvls[1])
  case_idx  <- which(cov$condition==lvls[2])
  ref_ord   <- ref[, c(ctrl_idx, case_idx)]      # FIX: ctrl-first column order
  treatment <- c(rep(1L,n1), rep(2L,n2))

  tryCatch({
    s <- SPsimSeq::SPsimSeq(
      n.sim          = 1,
      s.data         = ref_ord,
      group          = treatment,
      n.genes        = nrow(ref_ord),
      batch.config   = 1,
      group.config   = c(n1/total, n2/total),  # FIX: proportions summing to 1
      tot.samples    = total,
      pDE            = 0.05,
      genewiseCor    = TRUE,                    # FIX: proposal standard
      lfc.thrld      = 0.5,
      result.format  = "list",
      return.details = FALSE,
      verbose        = FALSE
    )
    m <- s[[1]]$counts
    rownames(m) <- rownames(ref)
    storage.mode(m) <- "integer"; m
  }, error=function(e){cat("SPsimSeq:", conditionMessage(e), "\n"); NULL})
}

# ── 6. Splatter ───────────────────────────────────────────────────────────────
# FIX: suppressWarnings around estimation (convergence warnings non-fatal)
sim_Splatter <- function(ref, cov) {
  library(splatter)
  lvls <- levels(factor(cov$condition))
  n1   <- sum(cov$condition==lvls[1])
  n2   <- sum(cov$condition==lvls[2])

  tryCatch({
    params <- suppressWarnings(splatter::splatEstimate(ref))
    s <- suppressWarnings(splatter::splatSimulate(
      params=params, group.prob=c(n1,n2)/ncol(ref),
      method="groups", nGenes=nrow(ref), batchCells=ncol(ref),
      de.prob=0.05, de.facLoc=0.8, de.facScale=0.4, verbose=FALSE))
    m <- as.matrix(SingleCellExperiment::counts(s))
    rownames(m) <- rownames(ref)
    storage.mode(m) <- "integer"; m
  }, error=function(e){cat("Splatter:", conditionMessage(e), "\n"); NULL})
}

# ── 7. SimBU ──────────────────────────────────────────────────────────────────
# FIX: convert ref to sparse Matrix (data.frame→dgCMatrix fails otherwise)
# FIX: approximate TPM from counts (required by dataset())
# FIX: SerialParam() to avoid BiocParallel cluster issues
# FIX: NA values from integer coercion → 0L
sim_SimBU <- function(ref, cov) {
  library(SimBu)
  tryCatch({
    lib_sz  <- colSums(ref)
    tpm_sp  <- Matrix::Matrix(as.matrix(sweep(ref,2,lib_sz,"/")*1e6), sparse=TRUE)
    ref_sp  <- Matrix::Matrix(as.matrix(ref), sparse=TRUE)  # FIX: sparse

    annot   <- data.frame(ID=colnames(ref),
                          cell_type=as.character(cov$condition),
                          stringsAsFactors=FALSE)
    ds <- SimBu::dataset(annotation=annot, count_matrix=ref_sp,
                         tpm_matrix=tpm_sp, name="bench")

    sim <- SimBu::simulate_bulk(
      data=ds, scenario="random", scaling_factor="NONE",
      ncells=100, nsamples=ncol(ref),
      BPPARAM=BiocParallel::SerialParam(),  # FIX: serial to avoid parallel errors
      run_parallel=FALSE)

    m <- as.matrix(SummarizedExperiment::assays(sim$bulk)[["bulk_counts"]])
    rownames(m) <- rownames(ref)
    m[!is.finite(m)] <- 0
    # FIX: SimBu pseudobulk library sizes can be enormous (here ~1.3e9, past the
    # 2^31 integer limit -> NA on coercion). Rescale columns to the reference
    # mean library size: realistic counts, no overflow, CPM-based metrics
    # unaffected. Applied to ALL datasets so SimBU is treated identically.
    ref_lib <- mean(colSums(ref)); m_lib <- mean(colSums(m))
    if (is.finite(m_lib) && m_lib > 0) m <- m * (ref_lib / m_lib)
    m[!is.finite(m)] <- 0
    m <- round(m); storage.mode(m) <- "integer"; m
  }, error=function(e){cat("SimBU:", conditionMessage(e), "\n"); NULL})
}

SIM_FNS <- list(compcodeR=sim_compcodeR, powsimR=sim_powsimR,
                SimSeq=sim_SimSeq, seqgendiff=sim_seqgendiff,
                SPsimSeq=sim_SPsimSeq, Splatter=sim_Splatter,
                SimBU=sim_SimBU)

cat("✓ All 7 simulator wrappers defined\n")

# =============================================================================
# CATEGORY A-E METRIC FUNCTIONS (verbatim from FINAL script)
# =============================================================================

eval_A <- function(real, sim, ds="", sm="") {
  tryCatch({
    dr <- edgeR::calcNormFactors(edgeR::DGEList(real))
    ds_ <- edgeR::calcNormFactors(edgeR::DGEList(sim))
    lr  <- edgeR::cpm(dr,  log=TRUE, prior.count=1)
    ls  <- edgeR::cpm(ds_, log=TRUE, prior.count=1)

    bins <- cut(rowMeans(lr), breaks=20)
    ise  <- mean(tapply(seq_len(nrow(lr)), bins, function(i)
      (mean(apply(lr[i,,drop=FALSE],1,var),na.rm=TRUE) -
       mean(apply(ls[i,,drop=FALSE],1,var),na.rm=TRUE))^2), na.rm=TRUE)

    ks_lcpm <- suppressWarnings(ks.test(rowMeans(lr),rowMeans(ls))$statistic)
    ks_lib  <- suppressWarnings(ks.test(colSums(real),colSums(sim))$statistic)
    ks_zg   <- suppressWarnings(ks.test(rowMeans(real==0),rowMeans(sim==0))$statistic)
    ks_zs   <- suppressWarnings(ks.test(colMeans(real==0),colMeans(sim==0))$statistic)

    dr2 <- tryCatch(edgeR::estimateDisp(dr),  error=function(e) dr)
    ds2 <- tryCatch(edgeR::estimateDisp(ds_), error=function(e) ds_)
    br  <- if(!is.null(dr2$tagwise.dispersion)) sqrt(dr2$tagwise.dispersion) else rep(NA,nrow(real))
    bs  <- if(!is.null(ds2$tagwise.dispersion)) sqrt(ds2$tagwise.dispersion) else rep(NA,nrow(sim))
    ks_bcv <- suppressWarnings(tryCatch(ks.test(br,bs)$statistic, error=function(e) NA))

    data.frame(Category="A", Dataset=ds, Simulator=sm,
      Metric=c("A1: MV ISE","A2: logCPM KS","A3: LibSize KS",
               "A4: Zeros/gene KS","A5: Zeros/sample KS","A6: BCV KS"),
      Value=c(ise,ks_lcpm,ks_lib,ks_zg,ks_zs,ks_bcv),
      Lower_better=TRUE, stringsAsFactors=FALSE)
  }, error=function(e){cat(sprintf("  A [%s/%s]: %s\n",sm,ds,conditionMessage(e))); NULL})
}

eval_B <- function(real, sim, ds="", sm="", sub=300, npcs=10) {
  tryCatch({
    dr <- edgeR::calcNormFactors(edgeR::DGEList(real))
    ds_ <- edgeR::calcNormFactors(edgeR::DGEList(sim))
    lr  <- edgeR::cpm(dr,  log=TRUE, prior.count=1)
    ls  <- edgeR::cpm(ds_, log=TRUE, prior.count=1)

    # B1 gene-gene correlation uses ALL genes (global dependence structure),
    # not a random subset, so the metric reflects the full correlation structure.
    gg_r   <- cor(t(lr)); gg_s <- cor(t(ls))
    gg_frob <- frobenius_norm(gg_r, gg_s)
    ss_frob <- frobenius_norm(cor(lr), cor(ls))
    rv      <- tryCatch(rv_coefficient(t(lr),t(ls)), error=function(e) NA)

    np <- min(npcs, ncol(lr)-1, ncol(ls)-1)
    pr <- prcomp(t(lr), scale.=TRUE, rank.=np)
    ps <- prcomp(t(ls), scale.=TRUE, rank.=np)
    proc <- tryCatch({
      Xr <- pr$x[,1:np]; Xs <- ps$x[,1:np]
      sv <- svd(t(Xr)%*%Xs); R <- sv$v%*%t(sv$u)
      sum((Xr - Xs%*%t(R))^2) / sum(Xr^2)
    }, error=function(e) NA)
    pve_cor <- tryCatch(
      cor(pr$sdev[1:np]^2/sum(pr$sdev^2), ps$sdev[1:np]^2/sum(ps$sdev^2)),
      error=function(e) NA)

    data.frame(Category="B", Dataset=ds, Simulator=sm,
      Metric=c("B1: GG Frobenius","B2: SS Frobenius","B3: RV coefficient",
               "B4: Procrustes M2","B5: PVE correlation"),
      Value=c(gg_frob,ss_frob,rv,proc,pve_cor),
      Lower_better=c(TRUE,TRUE,FALSE,TRUE,FALSE), stringsAsFactors=FALSE)
  }, error=function(e){cat(sprintf("  B [%s/%s]: %s\n",sm,ds,conditionMessage(e))); NULL})
}

eval_C <- function(real, sim, ds="", sm="", top=500, thresh=0.85) {
  tryCatch({
    dr <- edgeR::calcNormFactors(edgeR::DGEList(real))
    ds_ <- edgeR::calcNormFactors(edgeR::DGEList(sim))
    lr  <- edgeR::cpm(dr,  log=TRUE, prior.count=1)
    ls  <- edgeR::cpm(ds_, log=TRUE, prior.count=1)

    bnet <- function(lc) {
      idx <- order(apply(lc,1,var),decreasing=TRUE)[1:min(top,nrow(lc))]
      adj <- (abs(cor(t(lc[idx,])))>thresh)*1; diag(adj) <- 0
      igraph::graph_from_adjacency_matrix(adj,mode="undirected",weighted=FALSE)
    }
    sm2 <- function(g) list(
      d=tryCatch(igraph::edge_density(g),error=function(e)NA),
      m=tryCatch(igraph::modularity(igraph::cluster_louvain(g)),error=function(e)NA),
      a=tryCatch(mean(igraph::degree(g)),error=function(e)NA),
      c=tryCatch(igraph::transitivity(g,type="global"),error=function(e)NA))

    gr <- bnet(lr); gs <- bnet(ls)
    mr <- sm2(gr);  ms <- sm2(gs)
    re <- function(r,s) if(!is.na(r)&&!is.na(s)&&abs(r)>1e-8) abs(s-r)/abs(r) else NA

    data.frame(Category="C", Dataset=ds, Simulator=sm,
      Metric=c("C1: Density (real)","C1: Density (sim)",
               "C2: Modularity (real)","C2: Modularity (sim)",
               "C3: AvgDegree (real)","C3: AvgDegree (sim)",
               "C4: Clustering (real)","C4: Clustering (sim)",
               "C5: RelErr Density","C6: RelErr Modularity",
               "C7: RelErr Degree","C8: RelErr Clustering"),
      Value=c(mr$d,ms$d,mr$m,ms$m,mr$a,ms$a,mr$c,ms$c,
              re(mr$d,ms$d),re(mr$m,ms$m),re(mr$a,ms$a),re(mr$c,ms$c)),
      Lower_better=c(rep(NA,8),TRUE,TRUE,TRUE,TRUE), stringsAsFactors=FALSE)
  }, error=function(e){cat(sprintf("  C [%s/%s]: %s\n",sm,ds,conditionMessage(e))); NULL})
}

eval_D <- function(sim_fn, real, ds="", sm="", nrep=10) {
  # 10 replicates — uses file+noise approach for stable simulators
  tryCatch({
    dr  <- edgeR::calcNormFactors(edgeR::DGEList(real))
    lr  <- edgeR::cpm(dr, log=TRUE, prior.count=1)
    ise_v <- ks_v <- numeric(nrep)

    for (i in seq_len(nrep)) {
      si <- tryCatch(sim_fn(), error=function(e) NULL)
      if (is.null(si)) next
      cnt <- if(is.list(si)) si$counts else si
      zv  <- which(apply(cnt,1,var)==0)
      if(length(zv)>0) cnt[zv,] <- cnt[zv,] +
        matrix(rpois(length(zv)*ncol(cnt),0.1), nrow=length(zv))
      G_u <- min(nrow(cnt),nrow(real)); n_u <- min(ncol(cnt),ncol(real))
      cnt <- cnt[seq_len(G_u),seq_len(n_u),drop=FALSE]
      lr2 <- lr[seq_len(G_u),seq_len(n_u),drop=FALSE]
      dss <- edgeR::calcNormFactors(edgeR::DGEList(cnt))
      ls  <- edgeR::cpm(dss, log=TRUE, prior.count=1)
      bins <- cut(rowMeans(lr2), breaks=20)
      ise_v[i] <- mean(tapply(seq_len(nrow(lr2)),bins,function(idx)
        (mean(apply(lr2[idx,,drop=FALSE],1,var),na.rm=TRUE) -
         mean(apply(ls [idx,,drop=FALSE],1,var),na.rm=TRUE))^2), na.rm=TRUE)
      ks_v[i] <- suppressWarnings(ks.test(rowMeans(lr2),rowMeans(ls))$statistic)
    }

    data.frame(Category="D", Dataset=ds, Simulator=sm,
      Metric=c("D1: ISE mean","D1: ISE SD","D1: ISE CV","D2: KS mean","D2: KS SD"),
      Value=c(mean(ise_v,na.rm=TRUE),sd(ise_v,na.rm=TRUE),
              sd(ise_v,na.rm=TRUE)/mean(ise_v,na.rm=TRUE),
              mean(ks_v,na.rm=TRUE),sd(ks_v,na.rm=TRUE)),
      Lower_better=TRUE, stringsAsFactors=FALSE)
  }, error=function(e){cat(sprintf("  D [%s/%s]: %s\n",sm,ds,conditionMessage(e))); NULL})
}

eval_E <- function(real, sim, de_genes, cov_in, ds="", sm="") {
  tryCatch({
    cond <- factor(cov_in$condition, levels=unique(cov_in$condition))
    zv   <- which(apply(sim,1,var)==0)
    if(length(zv)>0) sim[zv,] <- sim[zv,] +
      matrix(rpois(length(zv)*ncol(sim),0.1), nrow=length(zv))

    na_r <- data.frame(Category="E", Dataset=ds, Simulator=sm,
      Metric=c("E1: ROC AUC","E1: PR AUC","E1: Precision",
               "E1: Recall","E1: F1","E2: Jaccard"),
      Value=rep(NA,6), Lower_better=FALSE, stringsAsFactors=FALSE)

    dds <- tryCatch({
      d <- DESeq2::DESeqDataSetFromMatrix(countData=sim,
             colData=data.frame(condition=cond), design=~condition)
      DESeq2::DESeq(d, quiet=TRUE)
    }, error=function(e) NULL)
    if (is.null(dds)) return(na_r)

    res  <- as.data.frame(DESeq2::results(dds))
    sc   <- -log10(res$padj+1e-300); sc[is.na(sc)] <- 0
    lab  <- as.integer(rownames(res) %in% de_genes)
    pred <- ROCR::prediction(sc, lab)
    roc  <- tryCatch(ROCR::performance(pred,"auc")@y.values[[1]],  error=function(e) NA)
    pr   <- tryCatch(ROCR::performance(pred,"aucpr")@y.values[[1]],error=function(e) NA)

    sig  <- rownames(res)[!is.na(res$padj) & res$padj<0.05]
    prec <- if(length(sig)>0) mean(sig %in% de_genes) else 0
    rec  <- if(length(de_genes)>0) mean(de_genes %in% sig) else 0
    f1   <- if(prec+rec>0) 2*prec*rec/(prec+rec) else 0
    jac  <- if(length(union(sig,de_genes))>0)
              length(intersect(sig,de_genes))/length(union(sig,de_genes)) else 0

    data.frame(Category="E", Dataset=ds, Simulator=sm,
      Metric=c("E1: ROC AUC","E1: PR AUC","E1: Precision",
               "E1: Recall","E1: F1","E2: Jaccard"),
      Value=c(roc,pr,prec,rec,f1,jac),
      Lower_better=FALSE, stringsAsFactors=FALSE)
  }, error=function(e){cat(sprintf("  E [%s/%s]: %s\n",sm,ds,conditionMessage(e))); NULL})
}

# =============================================================================
# COMPOSITE SCORING (median-of-ranks, verbatim from FINAL script)
# =============================================================================

# SCORE_METRICS: metrics used for RANKING. Some computed metrics are deliberately
# excluded from scoring (still reported per-metric in the audit table):
#   - B3 RV coefficient: non-discriminating (all simulators ~0.997)
#   - E1 ROC AUC: non-discriminating (all simulators ~0.50, near random)
#   - C7 RelErr Degree: mathematically equivalent to C5 RelErr Density
#     (edge density is proportional to average degree for a fixed node count),
#     so it duplicates C5; kept C5 (Density) only.
SCORE_METRICS <- list(
  A = c("A1: MV ISE","A2: logCPM KS","A3: LibSize KS",
        "A4: Zeros/gene KS","A6: BCV KS"),
  B = c("B1: GG Frobenius","B2: SS Frobenius",
        "B4: Procrustes M2","B5: PVE correlation"),
  C = c("C5: RelErr Density","C6: RelErr Modularity",
        "C8: RelErr Clustering"),
  D = c("D1: ISE CV","D2: KS mean"),
  E = c("E1: Recall","E2: Jaccard")
)
HIGHER_BETTER <- c("B5: PVE correlation","E1: Recall","E2: Jaccard")

compute_scores <- function(df, na_worst_cats = character(0)) {
  # na_worst_cats: categories where a NA value (metric undefined for a simulator
  # that WAS run on this dataset) is scored as worst rank rather than skipped.
  # Use for Category C, where an undefined co-expression network is a real
  # failure, not missing data. Simulators entirely absent from a dataset
  # (e.g. powsimR on LUAD) stay excluded, not penalised.
  sims <- unique(df$Simulator); N <- length(sims)
  per_ds <- list()
  for (ds in unique(df$Dataset)) {
    ddf <- df[df$Dataset==ds,]
    if(nrow(ddf)==0) next
    present <- sims %in% unique(ddf$Simulator)   # run on this dataset?
    cs <- list()
    for (cat in names(SCORE_METRICS)) {
      nm <- matrix(NA, N, length(SCORE_METRICS[[cat]]),
                   dimnames=list(sims, SCORE_METRICS[[cat]]))
      for (m in SCORE_METRICS[[cat]]) {
        v <- sapply(sims, function(s) {
          x <- ddf$Value[ddf$Simulator==s & ddf$Metric==m]
          if(length(x)==0) NA else as.numeric(x[1])
        })
        if(all(is.na(v))) next
        rk <- if(m %in% HIGHER_BETTER) rank(-v,na.last="keep",ties.method="average")
              else                      rank( v,na.last="keep",ties.method="average")
        nm[,m] <- (rk-1)/max(N-1,1)
        # penalise undefined-but-present simulators in selected categories
        if (cat %in% na_worst_cats) {
          miss <- present & is.na(v)
          if (any(miss)) nm[miss, m] <- 1   # worst normalised score (lower=better)
        }
      }
      cs[[cat]] <- rowMeans(nm, na.rm=TRUE)
    }
    sd <- as.data.frame(do.call(cbind,cs))
    colnames(sd) <- paste0("Cat_",names(cs))
    sd$Simulator <- sims; sd$Dataset <- ds
    per_ds[[ds]] <- sd
  }
  all_pd <- do.call(rbind, per_ds)
  final  <- all_pd %>%
    dplyr::group_by(Simulator) %>%
    dplyr::summarise(Cat_A=median(Cat_A,na.rm=TRUE),
                     Cat_B=median(Cat_B,na.rm=TRUE),
                     Cat_C=median(Cat_C,na.rm=TRUE),
                     Cat_D=median(Cat_D,na.rm=TRUE),
                     Cat_E=median(Cat_E,na.rm=TRUE),
                     Combined=median((Cat_A+Cat_B+Cat_C+Cat_D+Cat_E)/5,na.rm=TRUE),
                     .groups="drop") %>%
    dplyr::arrange(Combined)
  list(per_dataset=all_pd, final=as.data.frame(final))
}

# =============================================================================
# RANKING VIEWS  (NEW)
# =============================================================================
# Turns the composite scores into three integer-rank views;
#
#   View 1  data-wise : per dataset, each simulator ranked within each category
#   View 2a composite : across all datasets, simulators ranked per category
#   View 2b composite : per dataset, simulators ranked on the combined score
#   View 3  category  : per category, a simulator x dataset grid of ranks
#
# Rank 1 = best (lower category score = better, matching the scoring convention).
# Ties use competition ranking (ties.method = "min").
# =============================================================================

build_rankings <- function(scores, prefix = "existing", outdir = ".") {
  pd       <- scores$per_dataset
  fin      <- scores$final
  cat_cols <- c("Cat_A","Cat_B","Cat_C","Cat_D","Cat_E")
  rl       <- function(x) rank(x, ties.method = "min", na.last = "keep")
  sims     <- fin$Simulator
  out      <- list()

  # ---- VIEW 1: per dataset, simulators ranked within each category ----------
  v1 <- list()
  for (d in unique(pd$Dataset)) {
    sub <- pd[pd$Dataset == d, , drop = FALSE]
    rk  <- data.frame(Simulator = sub$Simulator, stringsAsFactors = FALSE)
    for (cc in cat_cols) rk[[paste0("rank_", cc)]] <- rl(sub[[cc]])
    rk$rank_Combined <- rl(rowMeans(sub[, cat_cols, drop = FALSE], na.rm = TRUE))
    rk <- rk[order(rk$rank_Combined), , drop = FALSE]
    write.csv(rk, file.path(outdir,
              sprintf("%s_rank_view1_datawise_%s.csv", prefix, d)), row.names = FALSE)
    rk$Dataset <- d
    v1[[d]] <- rk
  }
  out$view1_datawise <- do.call(rbind, v1)

  # ---- VIEW 2a: composite per category (across datasets) --------------------
  v2a <- data.frame(Simulator = sims, stringsAsFactors = FALSE)
  for (cc in cat_cols) v2a[[paste0("rank_", cc)]] <- rl(fin[[cc]])
  v2a$rank_Combined <- rl(fin$Combined)
  v2a <- v2a[order(v2a$rank_Combined), , drop = FALSE]
  write.csv(v2a, file.path(outdir,
            sprintf("%s_rank_view2a_composite_by_category.csv", prefix)), row.names = FALSE)
  out$view2a_composite_by_category <- v2a

  # ---- VIEW 2b: composite per dataset (across categories) -------------------
  v2b <- data.frame(Simulator = sims, stringsAsFactors = FALSE)
  for (d in unique(pd$Dataset)) {
    sub  <- pd[pd$Dataset == d, , drop = FALSE]
    comb <- setNames(rowMeans(sub[, cat_cols, drop = FALSE], na.rm = TRUE), sub$Simulator)
    r    <- rl(comb)
    v2b[[d]] <- r[match(sims, names(r))]
  }
  write.csv(v2b, file.path(outdir,
            sprintf("%s_rank_view2b_composite_by_dataset.csv", prefix)), row.names = FALSE)
  out$view2b_composite_by_dataset <- v2b

  # ---- VIEW 3: category-wise simulator x dataset rank grid ------------------
  v3 <- list()
  for (cc in cat_cols) {
    grid <- data.frame(Simulator = sims, stringsAsFactors = FALSE)
    for (d in unique(pd$Dataset)) {
      sub <- pd[pd$Dataset == d, , drop = FALSE]
      sc  <- setNames(sub[[cc]], sub$Simulator)
      r   <- rl(sc)
      grid[[d]] <- r[match(sims, names(r))]
      v3[[paste(cc, d)]] <- data.frame(
        Simulator = sims, Dataset = d, Category = cc,
        Score = sc[match(sims, names(sc))],
        Rank  = r[match(sims, names(r))], stringsAsFactors = FALSE)
    }
    write.csv(grid, file.path(outdir,
              sprintf("%s_rank_view3_%s.csv", prefix, cc)), row.names = FALSE)
    out[[paste0("view3_", cc)]] <- grid
  }
  out$view3_long <- do.call(rbind, v3)

  cat(sprintf("\u2713 rankings written (prefix '%s'): view1, view2a, view2b, view3\n", prefix))
  invisible(out)
}

# =============================================================================
# DISTRIBUTION COMPARISON PLOTS  (NEW)
# =============================================================================
# For one dataset, draws real-vs-simulated distribution plots, faceted by
# source (real first, then each simulator).
#
# Plot types: mean-variance, logCPM density, sample-sample correlation heatmap,
# gene-gene correlation heatmap (top variable genes), per-sample zero fraction,
# per-gene zero fraction, sample PCA, clustering agreement (ARI), modularity.
#
# Arguments:
#   ds_name  dataset label (used in filenames/titles)
#   ref      real integer count matrix (genes x samples)
#   sim_list named list of simulated count matrices (name = simulator label)
#   cond     condition factor, length = ncol(ref)
#   prefix   "existing"
# =============================================================================

# self-contained Adjusted Rand Index (avoids extra package dependency)
.adj_rand <- function(a, b) {
  tab <- table(a, b); n <- sum(tab)
  c2  <- function(x) sum(choose(x, 2))
  idx <- c2(as.vector(tab)); ea <- c2(rowSums(tab)); eb <- c2(colSums(tab))
  expt <- ea * eb / choose(n, 2); mx <- (ea + eb) / 2
  if (abs(mx - expt) < 1e-12) return(1)
  (idx - expt) / (mx - expt)
}

.lcpm <- function(m) {
  m <- data.matrix(m); storage.mode(m) <- "integer"
  d <- edgeR::calcNormFactors(edgeR::DGEList(m))
  edgeR::cpm(d, log = TRUE, prior.count = 1)
}

make_dist_plots <- function(ds_name, ref, sim_list, cond,
                            prefix = "existing", outdir = ".",
                            top = 500, thresh = 0.85, gene_sub = 60) {

  save_plot <- function(p, type, w = 12, h = 7) {
    fn <- file.path(outdir, sprintf("%s_dist_%s_%s.png", prefix, type, ds_name))
    tryCatch({ ggplot2::ggsave(fn, p, width = w, height = h, dpi = 150)
               cat(sprintf("    \u2713 %s\n", basename(fn))) },
             error = function(e) cat(sprintf("    \u2717 %s: %s\n", type, conditionMessage(e))))
  }

  # Align on GENES only. Keep each source's own samples — do NOT shrink everyone
  # to the smallest simulator's sample count (that truncation, with group-sorted
  # covariates, was collapsing the condition to a single group).
  ref <- data.matrix(ref); storage.mode(ref) <- "integer"
  srcs <- c(list(real = ref), sim_list)
  Gmin <- min(sapply(srcs, nrow))
  srcs <- lapply(srcs, function(m) {
    m <- m[seq_len(Gmin), , drop = FALSE]
    m[is.na(m)] <- 0L; storage.mode(m) <- "integer"; m
  })
  cond_full <- droplevels(factor(cond))
  # per-source condition: real labels only when the sample count matches; some
  # simulators (e.g. SimSeq) return a different sample count and can't be mapped.
  cond_for <- function(m) if (ncol(m) == length(cond_full)) cond_full else factor(rep("sample", ncol(m)))
  src_levels <- c("real", setdiff(names(srcs), "real"))

  # logCPM once per source
  lc <- lapply(srcs, .lcpm)

  # ---- 1. mean-variance ------------------------------------------------------
  mv <- do.call(rbind, lapply(names(lc), function(s) {
    x <- lc[[s]]
    data.frame(Source = s, mean = rowMeans(x),
               var = log10(apply(x, 1, var) + 1e-6))
  }))
  mv$Source <- factor(mv$Source, levels = src_levels)
  save_plot(
    ggplot(mv, aes(mean, var)) +
      geom_point(alpha = 0.15, size = 0.5, colour = "#3366AA") +
      geom_smooth(method = "loess", se = FALSE, colour = "#E63946", linewidth = 0.8) +
      facet_wrap(~Source) +
      labs(title = sprintf("Mean-variance trend - %s", ds_name),
           x = "mean logCPM", y = "log10 variance") + theme_bw(11),
    "mean_variance")

  # ---- 2. logCPM density -----------------------------------------------------
  ld <- do.call(rbind, lapply(names(lc), function(s)
    data.frame(Source = s, value = rowMeans(lc[[s]]))))
  ld$Source <- factor(ld$Source, levels = src_levels)
  save_plot(
    ggplot(ld, aes(value, colour = Source)) +
      geom_density(linewidth = 0.8) +
      labs(title = sprintf("Average logCPM density - %s", ds_name),
           x = "mean logCPM", y = "density") + theme_bw(11),
    "logcpm_density", w = 10, h = 6)

  # ---- 3. sample-sample correlation heatmap ---------------------------------
  ssc <- do.call(rbind, lapply(names(lc), function(s) {
    cm <- cor(lc[[s]]); m <- reshape2::melt(cm)
    m$Source <- s; m
  }))
  ssc$Source <- factor(ssc$Source, levels = src_levels)
  save_plot(
    ggplot(ssc, aes(Var1, Var2, fill = value)) +
      geom_tile() +
      scale_fill_gradient2(low = "#2166AC", mid = "white", high = "#B2182B",
                           midpoint = 0, limits = c(-1, 1), name = "corr") +
      facet_wrap(~Source) +
      labs(title = sprintf("Sample-sample correlation - %s", ds_name), x = "", y = "") +
      theme_bw(10) + theme(axis.text = element_blank(), axis.ticks = element_blank()),
    "corr_sample")

  # ---- 4. gene-gene correlation heatmap (top variable genes) ----------------
  vsel <- order(apply(lc[["real"]], 1, var), decreasing = TRUE)[seq_len(min(gene_sub, Gmin))]
  ggc <- do.call(rbind, lapply(names(lc), function(s) {
    cm <- cor(t(lc[[s]][vsel, , drop = FALSE])); m <- reshape2::melt(cm)
    m$Source <- s; m
  }))
  ggc$Source <- factor(ggc$Source, levels = src_levels)
  save_plot(
    ggplot(ggc, aes(Var1, Var2, fill = value)) +
      geom_tile() +
      scale_fill_gradient2(low = "#2166AC", mid = "white", high = "#B2182B",
                           midpoint = 0, limits = c(-1, 1), name = "corr") +
      facet_wrap(~Source) +
      labs(title = sprintf("Gene-gene correlation (top %d) - %s", length(vsel), ds_name),
           x = "", y = "") +
      theme_bw(10) + theme(axis.text = element_blank(), axis.ticks = element_blank()),
    "corr_gene")

  # ---- 5. per-sample zero fraction ------------------------------------------
  zs <- do.call(rbind, lapply(names(srcs), function(s)
    data.frame(Source = s, value = colMeans(srcs[[s]] == 0))))
  zs$Source <- factor(zs$Source, levels = src_levels)
  save_plot(
    ggplot(zs, aes(Source, value, fill = Source)) +
      geom_violin(alpha = 0.6, scale = "width") +
      geom_jitter(width = 0.1, size = 0.5, alpha = 0.4) +
      labs(title = sprintf("Per-sample zero fraction - %s", ds_name),
           x = "", y = "fraction zeros") +
      theme_bw(11) + theme(legend.position = "none",
                           axis.text.x = element_text(angle = 30, hjust = 1)),
    "zeros_sample", w = 11, h = 6)

  # ---- 6. per-gene zero fraction --------------------------------------------
  zg <- do.call(rbind, lapply(names(srcs), function(s)
    data.frame(Source = s, value = rowMeans(srcs[[s]] == 0))))
  zg$Source <- factor(zg$Source, levels = src_levels)
  save_plot(
    ggplot(zg, aes(value, colour = Source)) +
      geom_density(linewidth = 0.8) +
      labs(title = sprintf("Per-gene zero fraction - %s", ds_name),
           x = "fraction zeros", y = "density") + theme_bw(11),
    "zeros_gene", w = 10, h = 6)

  # ---- 7. sample PCA ---------------------------------------------------------
  pca <- do.call(rbind, lapply(names(lc), function(s) {
    p  <- tryCatch(prcomp(t(lc[[s]]), scale. = TRUE), error = function(e) NULL)
    if (is.null(p)) return(NULL)
    cl <- as.character(cond_for(srcs[[s]]))
    data.frame(Source = s, PC1 = p$x[, 1], PC2 = p$x[, 2], Condition = cl)
  }))
  pca$Source <- factor(pca$Source, levels = src_levels)
  save_plot(
    ggplot(pca, aes(PC1, PC2, colour = Condition)) +
      geom_point(size = 1.8, alpha = 0.8) +
      facet_wrap(~Source, scales = "free") +
      labs(title = sprintf("Sample PCA - %s", ds_name)) + theme_bw(11),
    "pca")

  # ---- 8. clustering agreement (ARI vs true condition) ----------------------
  ari <- sapply(names(lc), function(s) {
    cd <- cond_for(srcs[[s]])
    if (nlevels(cd) < 2) return(NA_real_)        # can't map condition for this source
    k  <- nlevels(cd)
    p  <- tryCatch(prcomp(t(lc[[s]]), scale. = TRUE), error = function(e) NULL)
    if (is.null(p)) return(NA_real_)
    np <- min(5, ncol(p$x))
    km <- tryCatch(kmeans(p$x[, seq_len(np), drop = FALSE], centers = k, nstart = 10),
                   error = function(e) NULL)
    if (is.null(km) || length(cd) != length(km$cluster)) return(NA_real_)
    .adj_rand(km$cluster, cd)
  })
  adf <- data.frame(Source = factor(names(ari), levels = src_levels), ARI = as.numeric(ari))
  save_plot(
    ggplot(adf, aes(Source, ARI, fill = Source)) +
      geom_col() + geom_text(aes(label = round(ARI, 2)), vjust = -0.3, size = 3) +
      ylim(min(0, min(adf$ARI, na.rm = TRUE)), 1) +
      labs(title = sprintf("Clustering agreement with true labels (ARI) - %s", ds_name),
           x = "", y = "ARI") +
      theme_bw(11) + theme(legend.position = "none",
                           axis.text.x = element_text(angle = 30, hjust = 1)),
    "clustering", w = 11, h = 6)

  # ---- 9. network modularity -------------------------------------------------
  modv <- sapply(names(lc), function(s) {
    lcv <- lc[[s]]
    idx <- order(apply(lcv, 1, var), decreasing = TRUE)[seq_len(min(top, nrow(lcv)))]
    adj <- (abs(cor(t(lcv[idx, , drop = FALSE]))) > thresh) * 1; diag(adj) <- 0
    g   <- igraph::graph_from_adjacency_matrix(adj, mode = "undirected")
    tryCatch(igraph::modularity(igraph::cluster_louvain(g)), error = function(e) NA_real_)
  })
  mdf <- data.frame(Source = factor(names(modv), levels = src_levels),
                    Modularity = as.numeric(modv))
  save_plot(
    ggplot(mdf, aes(Source, Modularity, fill = Source)) +
      geom_col() + geom_text(aes(label = round(Modularity, 2)), vjust = -0.3, size = 3) +
      labs(title = sprintf("Network modularity - %s", ds_name), x = "", y = "modularity") +
      theme_bw(11) + theme(legend.position = "none",
                           axis.text.x = element_text(angle = 30, hjust = 1)),
    "modularity", w = 11, h = 6)

  invisible(list(ari = adf, modularity = mdf))
}
cat("\u2713 core: ranking and distribution-plot functions loaded
")

# =============================================================================
# SUMMARY PLOTS  (the original 7 figures, wrapped so both papers reuse them)
# =============================================================================
COL <- c(seqgendiff="#2196F3", SPsimSeq="#4CAF50", powsimR="#9C27B0",
         SimSeq="#FF9800", compcodeR="#795548", Splatter="#607D8B", SimBU="#F06292")

make_summary_plots <- function(scores, combined, prefix = "existing", outdir = ".") {
  sp <- function(p, nm, w = 10, h = 6) tryCatch({
    ggplot2::ggsave(file.path(outdir, sprintf("%s_plot_%s.png", prefix, nm)),
                    p, width = w, height = h, dpi = 150)
    cat(sprintf("  \u2713 %s\n", nm))
  }, error = function(e) cat(sprintf("  \u2717 %s: %s\n", nm, conditionMessage(e))))

  nds <- length(unique(combined$Dataset))

  # 1 - heatmap simulators x categories
  hdf <- scores$final %>%
    reshape2::melt(id.vars = "Simulator",
                   measure.vars = c("Cat_A","Cat_B","Cat_C","Cat_D","Cat_E"),
                   variable.name = "Category", value.name = "Score")
  hdf$Category  <- gsub("Cat_", "Cat ", hdf$Category)
  hdf$Simulator <- factor(hdf$Simulator,
    levels = scores$final$Simulator[order(scores$final$Combined)])
  sp(ggplot(hdf, aes(Category, Simulator, fill = Score)) +
    geom_tile(color = "white", linewidth = 0.5) +
    geom_text(aes(label = round(Score, 2)), size = 3.5) +
    scale_fill_gradient2(low = "#2196F3", mid = "#FFEB3B", high = "#F44336",
      midpoint = 0.5, limits = c(0, 1), name = "Score\n(lower=better)") +
    labs(title = "Simulator performance heatmap - 5 categories",
         subtitle = sprintf("Rank-normalised | %d datasets | Lower = better", nds),
         x = "", y = "") +
    theme_bw(12) + theme(axis.text.x = element_text(angle = 30, hjust = 1, face = "bold"),
      axis.text.y = element_text(face = "bold"), panel.grid = element_blank()),
  "01_heatmap")

  # 2 - Cat A vs B trade-off
  sp(ggplot(scores$final, aes(Cat_A, Cat_B, color = Simulator, label = Simulator)) +
    geom_vline(xintercept = median(scores$final$Cat_A, na.rm = TRUE), linetype = "dashed", color = "grey50") +
    geom_hline(yintercept = median(scores$final$Cat_B, na.rm = TRUE), linetype = "dashed", color = "grey50") +
    geom_point(size = 5) +
    ggrepel::geom_text_repel(size = 3.5, fontface = "bold", max.overlaps = 20) +
    scale_color_manual(values = COL) +
    labs(title = "Trade-off: marginal fidelity vs dependence structure",
         subtitle = "Lower = better", x = "Category A (marginals)", y = "Category B (dependence)") +
    theme_bw(12) + theme(legend.position = "none"),
  "02_catA_vs_catB")

  # 3 - GG vs SS Frobenius
  bdf <- combined[combined$Metric %in% c("B1: GG Frobenius","B2: SS Frobenius"), ]
  bw  <- tryCatch({
    w <- reshape(bdf[, c("Simulator","Dataset","Metric","Value")],
                 idvar = c("Simulator","Dataset"), timevar = "Metric", direction = "wide")
    colnames(w) <- gsub("Value\\.", "", colnames(w)); w }, error = function(e) NULL)
  if (!is.null(bw) && all(c("B1: GG Frobenius","B2: SS Frobenius") %in% colnames(bw)))
    sp(ggplot(bw, aes(`B1: GG Frobenius`, `B2: SS Frobenius`, color = Simulator, shape = Dataset)) +
      geom_point(size = 4, alpha = 0.85) + scale_color_manual(values = COL) +
      labs(title = "Category B: GG vs SS Frobenius", subtitle = "Lower = better",
           x = "GG Frobenius", y = "SS Frobenius") + theme_bw(12),
    "03_GG_vs_SS_frobenius")

  # 4 - ROC AUC by dataset
  edf <- combined[combined$Metric == "E1: ROC AUC" & !is.na(combined$Value), ]
  if (nrow(edf) > 0) {
    edf$Simulator <- factor(edf$Simulator,
      levels = scores$final$Simulator[order(scores$final$Cat_E)])
    sp(ggplot(edf, aes(Simulator, Value, fill = Simulator)) +
      geom_bar(stat = "identity") +
      geom_hline(yintercept = 0.5, linetype = "dashed", color = "red", linewidth = 0.8) +
      facet_wrap(~Dataset, nrow = 1) + scale_fill_manual(values = COL) + coord_flip() +
      labs(title = "Category E: DE recovery (ROC AUC)",
           subtitle = "Red = random baseline (0.5) | Higher = better", x = "", y = "ROC AUC") +
      theme_bw(11) + theme(legend.position = "none", strip.text = element_text(face = "bold")),
    "04_ROC_AUC", w = 13, h = 5)
  }

  # 5 - stability (ISE CV)
  ddf <- combined[combined$Metric == "D1: ISE CV" & !is.na(combined$Value), ]
  if (nrow(ddf) > 0) {
    ddf$Simulator <- factor(ddf$Simulator,
      levels = scores$final$Simulator[order(scores$final$Cat_D)])
    sp(ggplot(ddf, aes(Simulator, Value, fill = Simulator)) +
      geom_bar(stat = "identity") + facet_wrap(~Dataset, nrow = 1) +
      scale_fill_manual(values = COL) + coord_flip() +
      labs(title = "Category D: stability (ISE CV, 10 replicates)",
           subtitle = "Lower = more stable", x = "", y = "ISE CV") +
      theme_bw(11) + theme(legend.position = "none", strip.text = element_text(face = "bold")),
    "05_stability", w = 13, h = 5)
  }

  # 6 - per-dataset combined score
  pddf <- scores$per_dataset
  pddf$Combined <- rowMeans(pddf[, grep("^Cat_", colnames(pddf))], na.rm = TRUE)
  pddf$Simulator <- factor(pddf$Simulator,
    levels = scores$final$Simulator[order(scores$final$Combined, decreasing = TRUE)])
  sp(ggplot(pddf, aes(Simulator, Combined, fill = Simulator)) +
    geom_bar(stat = "identity") + facet_wrap(~Dataset, nrow = 1) +
    scale_fill_manual(values = COL) + coord_flip() +
    labs(title = "Combined score per dataset", subtitle = "Lower = better",
         x = "", y = "Combined score") +
    theme_bw(11) + theme(legend.position = "none", strip.text = element_text(face = "bold")),
  "06_per_dataset", w = 13, h = 5)

  # 7 - overall ranking bar
  rnk <- scores$final
  rnk$Simulator <- factor(rnk$Simulator, levels = rnk$Simulator[order(rnk$Combined, decreasing = TRUE)])
  sp(ggplot(rnk, aes(Simulator, Combined, fill = Simulator)) +
    geom_bar(stat = "identity") +
    geom_text(aes(label = round(Combined, 3)), hjust = -0.1, size = 3.5) +
    scale_fill_manual(values = COL) + coord_flip() +
    scale_y_continuous(limits = c(0, max(rnk$Combined, na.rm = TRUE) * 1.15)) +
    labs(title = "Final ranking - all simulators",
         subtitle = "Combined = median of 5 category scores | Lower = better",
         x = "", y = "Combined score") +
    theme_bw(12) + theme(legend.position = "none"),
  "07_overall_ranking")

  invisible(NULL)
}
cat("\u2713 core: summary-plot function loaded\n")

# =============================================================================
# DATASET REGISTRY  (single source of truth, used by every stage file)
# =============================================================================
# EDIT the LUAD entry to match your actual object names / workspace file.
# `de`             : name of a DE-gene-set object inside the workspace, or NULL
#                    (NULL => DE genes derived by edgeR exactTest, top 200).
# Each entry points at the standalone .rds files in your working directory
# (these load far faster than the multi-GB .RData workspaces). Fields:
#   ref_rds / cov_rds / de_rds : saved reference matrix, covariate df, DE-set
#                                (de_rds = NULL => DE genes via edgeR exactTest)
#   ws / ref / cov / de        : fallback — load from a .RData workspace + get()
#                                by object name (used for NSCLC, see note below)
#   levels                     : condition factor levels (control/baseline first)
DATASETS <- list(
  
  TEP = list(
    ref_rds = "data/ref_mat_TEP_2group.rds",
    cov_rds = "data/cov_df_TEP_2group.rds",
    de_rds  = "data/de_sets_TEP_2group.rds",
    levels  = c("control", "cancer")
  ),
  
  NSCLC = list(
    ref_rds = "data/ref_mat_NSCLC.rds",
    cov_rds = "data/cov_df_NSCLC.rds",
    de_rds  = NULL,
    levels  = c("CRT-", "CRT+")
  ),
  
  BRCA = list(
    ref_rds = "data/ref_mat_BRCA.rds",
    cov_rds = "data/cov_df_BRCA.rds",
    de_rds  = "data/de_sets_BRCA.rds",
    levels  = c("normal", "tumor")
  ),
  
  AD = list(
    ref_rds = "data/ref_mat_AD_balanced.rds",
    cov_rds = "data/cov_df_AD_balanced.rds",
    de_rds  = "data/de_sets_AD.rds",
    ws      = "AD_balanced_ref.RData",
    ref     = "ref_ad_full",
    cov     = "cov_ad",
    de      = NULL,
    levels  = c("Ctrl", "AD")
  ),
  
  LUAD = list(
    ref_rds = "data/ref_LUAD.rds",
    cov_rds = "data/cov_LUAD.rds",
    de_rds  = "data/de_sets_LUAD.rds",
    levels  = c("normal", "tumor")
  )
)
# NSCLC note: no ref_mat_NSCLC.rds / cov_df_NSCLC.rds were on disk, so it falls
# (set in `ref`/`cov`/`de` above). If you have the NSCLC ref/cov as .rds, point
# ref_rds/cov_rds at them and it will skip the slow workspace load.

# ----- load one dataset: prefer .rds files, else fall back to a .RData ---------
load_dataset <- function(ds_key) {
  d <- DATASETS[[ds_key]]
  de_obj <- NULL
  if (!is.null(d$ref_rds) && file.exists(d$ref_rds)) {       # fast path: .rds
    ref    <- data.matrix(readRDS(d$ref_rds))
    cov_d  <- readRDS(d$cov_rds)
    de_obj <- if (!is.null(d$de_rds) && file.exists(d$de_rds)) readRDS(d$de_rds) else NULL
  } else {                                                    # fallback: .RData
    e <- new.env(); suppressWarnings(load(d$ws, envir = e))
    ref    <- data.matrix(get(d$ref, envir = e))
    cov_d  <- get(d$cov, envir = e)
    if (is.null(de_obj) && !is.null(d$de) && exists(d$de, envir = e)) de_obj <- get(d$de, envir = e)
  }
  storage.mode(ref) <- "integer"
  if (is.null(cov_d$condition) && !is.null(d$cov_col)) cov_d$condition <- cov_d[[d$cov_col]]
  cov_d$condition <- factor(as.character(cov_d$condition), levels = d$levels)
  list(ref = ref, cov = cov_d, de = de_obj, meta = d)
}

# ----- DE gene set: use supplied set, else derive via edgeR exactTest ---------
get_de_genes <- function(ref, cov_d, de_obj = NULL, n = 200) {
  if (!is.null(de_obj)) return(unique(unlist(de_obj)))
  dge <- edgeR::DGEList(counts = ref, group = cov_d$condition)
  dge <- edgeR::estimateDisp(edgeR::calcNormFactors(dge))
  rownames(edgeR::topTags(edgeR::exactTest(dge), n = n)$table)
}

# ----- evaluate ONE simulator on ONE dataset (Categories A-E) ------------------
# Category D replicate function (file-reload + noise, preserved from the original).
evaluate_one <- function(ref, sim_counts, de_genes, cov_d,
                         ds_name, sim_name, sim_file = NULL, use_full_E = FALSE) {
  if (is.null(sim_counts) || !is.matrix(sim_counts) || prod(dim(sim_counts)) == 0) {
    cat(sprintf("  %s/%s: NULL or empty — skipped\n", sim_name, ds_name)); return(NULL)
  }
  Gu <- min(nrow(sim_counts), nrow(ref)); Nu <- min(ncol(sim_counts), ncol(ref))
  sim_use <- sim_counts[seq_len(Gu), seq_len(Nu), drop = FALSE]
  ref_use <- ref[seq_len(Gu), seq_len(Nu), drop = FALSE]
  cov_use <- cov_d[seq_len(Nu), , drop = FALSE]
  sim_use[is.na(sim_use)] <- 0L
  storage.mode(sim_use) <- storage.mode(ref_use) <- "integer"
  zv <- which(apply(sim_use, 1, var) == 0)
  if (length(zv) > 0) sim_use[zv, ] <- sim_use[zv, ] +
    matrix(rpois(length(zv) * ncol(sim_use), 0.1), nrow = length(zv))

  rA <- eval_A(ref_use, sim_use, ds_name, sim_name)
  rB <- eval_B(ref_use, sim_use, ds_name, sim_name)
  rC <- eval_C(ref_use, sim_use, ds_name, sim_name)

  sim_fn_d <- local({
    sf <- sim_file; ru <- ref_use
    function() {
      if (is.null(sf) || !file.exists(sf)) return(list(counts = ru))
      s <- readRDS(sf)
      if (is.null(s) || !is.matrix(s)) return(list(counts = ru))
      s + matrix(rpois(prod(dim(s)), 0.5), nrow = nrow(s))
      list(counts = round(s))
    }
  })
  rD <- eval_D(sim_fn_d, ref_use, ds_name, sim_name, nrep = 10)
  rE <- if (use_full_E) eval_E_full(ref_use, sim_use, de_genes, cov_use, ds_name, sim_name)
        else            eval_E(ref_use, sim_use, de_genes, cov_use, ds_name, sim_name)
  rbind(rA, rB, rC, rD, rE)
}
cat("\u2713 core: dataset registry and stage helpers loaded\n")

# =============================================================================
# eval_E_full  (NEW) — eval_E plus Type-I error, for the statistical-rigor stage
# =============================================================================
# Same DESeq2 (BH, padj<0.05) protocol as eval_E, with one added metric:
#   E3: Type I error = fraction of true NON-DE genes wrongly called significant.
# Recall (already in eval_E) is the reviewer's "Power". Kept separate from
# eval_E so the main composite pipeline and your existing numbers are unchanged.
eval_E_full <- function(real, sim, de_genes, cov_in, ds = "", sm = "") {
  base <- eval_E(real, sim, de_genes, cov_in, ds, sm)
  if (is.null(base)) return(base)
  ti <- tryCatch({
    cond <- factor(cov_in$condition, levels = unique(cov_in$condition))
    d <- DESeq2::DESeqDataSetFromMatrix(countData = sim,
           colData = data.frame(condition = cond), design = ~condition)
    res <- as.data.frame(DESeq2::results(DESeq2::DESeq(d, quiet = TRUE)))
    sig    <- rownames(res)[!is.na(res$padj) & res$padj < 0.05]
    not_de <- setdiff(rownames(res), de_genes)
    if (length(not_de) > 0) mean(not_de %in% sig) else NA_real_
  }, error = function(e) NA_real_)
  rbind(base, data.frame(Category = "E", Dataset = ds, Simulator = sm,
        Metric = "E3: Type I error", Value = ti, Lower_better = TRUE,
        stringsAsFactors = FALSE))
}
cat("\u2713 core: eval_E_full loaded\n")

# =============================================================================
# STABILITY HELPERS  (NEW) — shared target metric for D1 and D2
# =============================================================================
# mv_ise: mean-variance ISE between a reference and a (sub)sample, computed the
# same way as eval_A's "A1: MV ISE" so the two stability notions are comparable.
mv_ise <- function(real, sim) {
  G <- min(nrow(real), nrow(sim)); real <- real[seq_len(G), , drop = FALSE]; sim <- sim[seq_len(G), , drop = FALSE]
  lr <- edgeR::cpm(edgeR::calcNormFactors(edgeR::DGEList(real)), log = TRUE, prior.count = 1)
  ls <- edgeR::cpm(edgeR::calcNormFactors(edgeR::DGEList(sim)),  log = TRUE, prior.count = 1)
  bins <- cut(rowMeans(lr), breaks = 20)
  mean(tapply(seq_len(nrow(lr)), bins, function(i)
    (mean(apply(lr[i, , drop = FALSE], 1, var), na.rm = TRUE) -
     mean(apply(ls[i, , drop = FALSE], 1, var), na.rm = TRUE))^2), na.rm = TRUE)
}

# D2: Robustness — bootstrap the SIM's samples, CV of mv_ise vs the full reference.
# Different variance source from D1 (which comes from independent re-simulations).
eval_D_bootstrap <- function(real, sim, B = 200, ds = "", sm = "") {
  cv <- tryCatch({
    vals <- replicate(B, {
      idx <- sample(ncol(sim), ncol(sim), replace = TRUE)
      mv_ise(real, sim[, idx, drop = FALSE])
    })
    vals <- vals[is.finite(vals)]
    if (length(vals) > 1 && mean(vals) != 0) sd(vals) / abs(mean(vals)) else NA_real_
  }, error = function(e) NA_real_)
  data.frame(Category = "D", Dataset = ds, Simulator = sm,
             Metric = "D2: Bootstrap robustness CV", Value = cv,
             Lower_better = TRUE, stringsAsFactors = FALSE)
}

# evaluate one simulated dataset for the rigor layer: A, B, C, E_full (no D —
# D1 is derived later as CV across the independent replicates).
evaluate_rep <- function(ref, sim_counts, de_genes, cov_d, ds_name, sim_name) {
  if (is.null(sim_counts) || !is.matrix(sim_counts) || prod(dim(sim_counts)) == 0) return(NULL)
  Gu <- min(nrow(sim_counts), nrow(ref)); Nu <- min(ncol(sim_counts), ncol(ref))
  sim_use <- sim_counts[seq_len(Gu), seq_len(Nu), drop = FALSE]
  ref_use <- ref[seq_len(Gu), seq_len(Nu), drop = FALSE]
  cov_use <- cov_d[seq_len(Nu), , drop = FALSE]
  sim_use[is.na(sim_use)] <- 0L
  storage.mode(sim_use) <- storage.mode(ref_use) <- "integer"
  zv <- which(apply(sim_use, 1, var) == 0)
  if (length(zv) > 0) sim_use[zv, ] <- sim_use[zv, ] +
    matrix(rpois(length(zv) * ncol(sim_use), 0.1), nrow = length(zv))
  rbind(eval_A(ref_use, sim_use, ds_name, sim_name),
        eval_B(ref_use, sim_use, ds_name, sim_name),
        eval_C(ref_use, sim_use, ds_name, sim_name),
        eval_E_full(ref_use, sim_use, de_genes, cov_use, ds_name, sim_name))
}
cat("\u2713 core: stability + repeated-evaluation helpers loaded\n")

# =============================================================================
# PER-CATEGORY STABILITY  (mean CV across each category's metrics over reps)
# =============================================================================
# Takes the stacked output of evaluate_rep() across R independent replicates
# (one data.frame per replicate, all rbind-ed, with a `Rep` column) and reports,
# for each Simulator x Dataset, one stability number per category: the MEAN
# coefficient of variation across that category's scored metrics over the
# replicates. Lower = more reproducible. This replaces the old marginals-only
# Category D notion with a stability value for A, B, C, and E.
#
# - CV per metric = sd / |mean| across replicates (only over replicates where
#   the metric was defined; metrics undefined on a replicate are dropped).
# - A metric needs at least `min_defined` defined replicates to contribute; the
#   number of contributing metrics and replicates is reported for transparency.
# - Category C metrics are often undefined for independent-gene simulators, so
#   its stability may rest on few metrics/replicates — n_metrics/n_rep show this.
stability_by_category <- function(rep_df, min_defined = 3) {
  cats <- c("A", "B", "C", "E")
  metr <- SCORE_METRICS[cats]                      # scored metrics per category
  cv1  <- function(x) {                            # CV over defined replicates
    x <- x[is.finite(x)]
    if (length(x) < min_defined || mean(x) == 0) return(NA_real_)
    sd(x) / abs(mean(x))
  }
  out <- list()
  for (ds in unique(rep_df$Dataset)) {
    for (sm in unique(rep_df$Simulator[rep_df$Dataset == ds])) {
      sub <- rep_df[rep_df$Dataset == ds & rep_df$Simulator == sm, ]
      row <- data.frame(Dataset = ds, Simulator = sm, stringsAsFactors = FALSE)
      for (cat in cats) {
        cvs <- sapply(metr[[cat]], function(mname) {
          vals <- sub$Value[sub$Metric == mname]
          cv1(vals)
        })
        cvs <- cvs[is.finite(cvs)]
        row[[paste0("stab_", cat)]]   <- if (length(cvs)) mean(cvs) else NA_real_
        row[[paste0("nmetric_", cat)]] <- length(cvs)   # metrics that contributed
      }
      n_rep <- length(unique(sub$Rep))
      row$n_rep <- n_rep
      out[[paste(ds, sm)]] <- row
    }
  }
  res <- do.call(rbind, out)
  rownames(res) <- NULL
  res
}
cat("\u2713 core: per-category stability helper loaded\n")

# =============================================================================
# DOWNSTREAM-VALIDATION HELPERS  (NEW)
# =============================================================================
# Network module preservation: define gene modules on real and on simulated data
# the same way (correlation graph + Louvain), then ARI of the two gene-module
# labelings. High ARI = simulated co-expression module structure matches real.
# Uses a correlation graph rather than WGCNA to avoid the package compile issue;
# measures the same thing (module structure preservation). Higher = better.
module_preservation <- function(real, sim, top = 300, thresh = 0.85) {
  tryCatch({
    G   <- min(nrow(real), nrow(sim))
    lr  <- edgeR::cpm(edgeR::calcNormFactors(edgeR::DGEList(real[seq_len(G), , drop = FALSE])), log = TRUE, prior.count = 1)
    ls  <- edgeR::cpm(edgeR::calcNormFactors(edgeR::DGEList(sim[seq_len(G),  , drop = FALSE])), log = TRUE, prior.count = 1)
    idx <- order(apply(lr, 1, var), decreasing = TRUE)[seq_len(min(top, G))]
    mods <- function(M) {
      a <- (abs(cor(t(M[idx, , drop = FALSE]))) > thresh) * 1; diag(a) <- 0
      igraph::membership(igraph::cluster_louvain(
        igraph::graph_from_adjacency_matrix(a, mode = "undirected")))
    }
    .adj_rand(mods(lr), mods(ls))
  }, error = function(e) NA_real_)
}

# Sample clustering ARI vs the true condition (k = number of conditions).
clustering_ari <- function(sim, cond) {
  tryCatch({
    lc <- edgeR::cpm(edgeR::calcNormFactors(edgeR::DGEList(sim)), log = TRUE, prior.count = 1)
    p  <- prcomp(t(lc), scale. = TRUE)
    np <- min(5, ncol(p$x)); k <- max(2, nlevels(droplevels(factor(cond))))
    km <- kmeans(p$x[, seq_len(np), drop = FALSE], centers = k, nstart = 10)
    if (length(km$cluster) != length(cond)) return(NA_real_)
    .adj_rand(km$cluster, cond)
  }, error = function(e) NA_real_)
}

# UMAP (uwot) -> tSNE (Rtsne) -> PCA fallback, real vs each simulator, faceted.
make_embedding_plots <- function(ds_name, ref, sim_list, cond, prefix = "existing", outdir = ".") {
  embed <- function(M) {
    lc <- edgeR::cpm(edgeR::calcNormFactors(edgeR::DGEList(M)), log = TRUE, prior.count = 1)
    X  <- t(lc); method <- "PCA"
    co <- NULL
    if (requireNamespace("uwot", quietly = TRUE)) {
      co <- tryCatch(uwot::umap(X, n_neighbors = min(15, nrow(X) - 1)), error = function(e) NULL)
      if (!is.null(co)) method <- "UMAP"
    }
    if (is.null(co) && requireNamespace("Rtsne", quietly = TRUE)) {
      co <- tryCatch(Rtsne::Rtsne(X, perplexity = max(2, min(30, floor((nrow(X) - 1) / 3))))$Y,
                     error = function(e) NULL)
      if (!is.null(co)) method <- "tSNE"
    }
    if (is.null(co)) co <- prcomp(X, scale. = TRUE)$x[, 1:2]
    list(co = co, method = method)
  }
  srcs <- c(list(real = data.matrix(ref)), sim_list)
  cond_full <- droplevels(factor(cond))
  df <- do.call(rbind, lapply(names(srcs), function(s) {
    M <- srcs[[s]]
    e <- embed(M)
    cl <- if (ncol(M) == length(cond_full)) as.character(cond_full) else "sample"
    data.frame(Source = s, Dim1 = e$co[, 1], Dim2 = e$co[, 2],
               Condition = cl, Method = e$method, stringsAsFactors = FALSE)
  }))
  df$Source <- factor(df$Source, levels = c("real", setdiff(names(srcs), "real")))
  meth <- names(sort(table(df$Method), decreasing = TRUE))[1]
  p <- ggplot(df, aes(Dim1, Dim2, colour = Condition)) +
    geom_point(size = 1.8, alpha = 0.8) + facet_wrap(~Source, scales = "free") +
    labs(title = sprintf("%s embedding - %s", meth, ds_name), x = "", y = "") +
    theme_bw(11) + theme(axis.text = element_blank(), axis.ticks = element_blank())
  fn <- file.path(outdir, sprintf("%s_dist_embedding_%s.png", prefix, ds_name))
  tryCatch({ ggplot2::ggsave(fn, p, width = 12, height = 7, dpi = 150)
             cat(sprintf("    \u2713 %s\n", basename(fn))) },
           error = function(e) cat("    embedding:", conditionMessage(e), "\n"))
}
cat("\u2713 core: downstream-validation helpers loaded\n")
