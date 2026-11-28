# =============================================================================
# 19_category_agreement.R — Kendall tau between category rankings, from FINALISED
# penalised per-dataset scores (consistent with the two-group Category C result).
# Fixed: guard against NA tau / degenerate rankings in the permutation test.
# =============================================================================
set.seed(1)
FIN <- "results/FINAL"
t3 <- read.csv(file.path(FIN,"FINAL_category_scores_per_dataset_Cpenalised.csv"))
cats <- c("A","B","C","E")          # D is stability, excluded
pairs <- combn(cats, 2, simplify=FALSE)
datasets <- unique(t3$Dataset)

perm_p <- function(r1, r2, tau_obs, nperm=2000){
  ok <- is.finite(r1) & is.finite(r2)
  r1 <- r1[ok]; r2 <- r2[ok]
  if(length(r1) < 3 || !is.finite(tau_obs)) return(NA_real_)
  cnt <- 0
  for(i in 1:nperm){
    tp <- suppressWarnings(cor(r1, sample(r2), method="kendall"))
    if(is.finite(tp) && abs(tp) >= abs(tau_obs)) cnt <- cnt+1
  }
  cnt/nperm
}

rows <- list()
for(d in datasets){
  sub <- t3[t3$Dataset==d,]
  rk <- sapply(cats, function(c){
    v <- sub[[paste0("Cat_",c)]]
    r <- rep(NA_real_, length(v)); ok <- is.finite(v)
    r[ok] <- rank(v[ok], ties.method="average"); r
  })
  rownames(rk) <- sub$Simulator
  for(p in pairs){
    r1 <- rk[,p[1]]; r2 <- rk[,p[2]]
    ok <- is.finite(r1) & is.finite(r2)
    if(sum(ok) < 3) next
    tau <- suppressWarnings(cor(r1[ok], r2[ok], method="kendall"))
    if(!is.finite(tau)) next
    pp  <- perm_p(r1, r2, tau)
    rows[[length(rows)+1]] <- data.frame(Dataset=d, Pair=paste(p,collapse="-"),
                                         n=sum(ok), tau=round(tau,3), perm_p=round(pp,3))
  }
}
allpairs <- do.call(rbind, rows)
write.csv(allpairs, file.path(FIN,"FINAL_dissociability_allpairs.csv"), row.names=FALSE)

summ <- aggregate(tau ~ Pair, allpairs, function(v) round(c(mean=mean(v), median=median(v), n=length(v)),3))
summ <- do.call(data.frame, summ); names(summ) <- c("Pair","mean_tau","median_tau","n_datasets")
summ <- summ[order(summ$median_tau),]
write.csv(summ, file.path(FIN,"FINAL_dissociability_summary.csv"), row.names=FALSE)

cat("=== per-dataset tau ===\n"); print(allpairs, row.names=FALSE)
cat("\n=== summary across datasets (low median tau = more distinct categories) ===\n")
print(summ, row.names=FALSE)
cat("\n[done] written to FINAL/\n")
