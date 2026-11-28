# =============================================================================
# 15_export_raw_metrics.R — corrected raw-metrics export that is
# CONSISTENT with the category scores (T3/T5). The original 27 read only
# bench_reps_all.rds (replicate data), which lacks powsimR AD/BRCA, so those
# cells were missing while T3/T5 (from the full benchmark) had them.
# This version: replicate mean+SD where replicates exist, else the single-run
# value from the full benchmark (SD=NA, n_rep=1). Every genuinely-run cell is
# present, matching the coverage documented in the results notes.
# =============================================================================
setwd_ok <- TRUE

reps <- readRDS("intermediate/bench_reps_all.rds")                 # replicate-level (may be partial)
full <- readRDS("intermediate/bench_existing_all.rds")             # full single-run benchmark

# replicate mean + SD where available
rep_ms <- aggregate(Value ~ Simulator + Dataset + Metric + Category, data=reps,
                    FUN=function(v) c(m=mean(v,na.rm=TRUE), s=sd(v,na.rm=TRUE), n=sum(is.finite(v))))
rep_ms <- do.call(data.frame, rep_ms)
names(rep_ms)[grep("\\.m$",names(rep_ms))] <- "Mean"
names(rep_ms)[grep("\\.s$",names(rep_ms))] <- "SD"
names(rep_ms)[grep("\\.n$",names(rep_ms))] <- "n_rep"

# full benchmark single values (one row per cell)
full_v <- full[, c("Category","Dataset","Simulator","Metric","Value")]
names(full_v)[names(full_v)=="Value"] <- "Mean_full"

# merge: keep replicate stats where present, else fall back to full single value
key <- c("Category","Dataset","Simulator","Metric")
m <- merge(full_v, rep_ms[,c(key,"Mean","SD","n_rep")], by=key, all.x=TRUE)
m$source <- ifelse(is.finite(m$Mean), "replicate", "single_run")
m$Mean   <- ifelse(is.finite(m$Mean), m$Mean, m$Mean_full)   # fallback to single run
m$SD     <- ifelse(m$source=="replicate", m$SD, NA)
m$n_rep  <- ifelse(m$source=="replicate", m$n_rep, 1L)
raw <- m[, c("Category","Dataset","Simulator","Metric","Mean","SD","n_rep","source")]
raw <- raw[order(raw$Dataset, raw$Category, raw$Metric, raw$Simulator), ]

OUT <- "results"
write.csv(raw, file.path(OUT,"raw_metrics_mean_sd_complete.csv"), row.names=FALSE)

# coverage check
cat("=== coverage: datasets per simulator (Category A) ===\n")
a <- raw[raw$Category=="A",]
print(tapply(a$Dataset, a$Simulator, function(x) paste(sort(unique(x)),collapse=",")))
cat("\npowsimR AD rows now:", nrow(raw[raw$Simulator=="powsimR" & raw$Dataset=="AD",]), "\n")
cat("powsimR BRCA rows now:", nrow(raw[raw$Simulator=="powsimR" & raw$Dataset=="BRCA",]), "\n")
cat("powsimR LUAD rows (should be 0, documented failure):",
    nrow(raw[raw$Simulator=="powsimR" & raw$Dataset=="LUAD",]), "\n")
cat("\nsource breakdown:\n"); print(table(raw$source))
cat("\n[done] raw_metrics_mean_sd_complete.csv written\n")
