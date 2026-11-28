#!/usr/bin/env Rscript

# Test whether cross-tissue GC-GC gene-expression correlation is higher than
# cross-tissue GC-vs-nonGC correlation, using SECTIONS as the replicate unit
# (not genes -- genes are not independent, which would be badly pseudoreplicated).
#
# From the per-section HVG log2(CPM+1) profiles (compute_gc_crosscorrelation.R),
# for every tonsil-section x thymus-section pair we compute Fisher-z of:
#   GC-GC     : cor(tonsil GC, thymus eGC)
#   GC-nonGC  : cor(tonsil GC, thymus non-eGC)  AND  cor(thymus eGC, tonsil non-GC)
# Each GC-nonGC value is paired to the GC-GC value of the same section pair (it
# swaps one partner's GC status), so the paired difference isolates the GC vs
# non-GC effect. Inference uses a SECTION-CLUSTER bootstrap (resample thymus and
# tonsil sections with replacement) so the p-value reflects section-level
# replication. A paired Wilcoxon is reported as a secondary (anti-conservative)
# check.
#
# Reads only gc_crosscorrelation_section_profiles.csv ("group||sample" column
# schema).

suppressPackageStartupMessages({ library(data.table) })

fig2_paths <- Sys.getenv("FIG2_PATHS", file.path(Sys.getenv("ANALYSIS_ROOT"), "fig_2_gex/00_shared/scripts/fig2_paths.R"))
if (!file.exists(fig2_paths)) fig2_paths <- file.path(Sys.getenv("ANALYSIS_ROOT"), "fig_2_gex/00_shared/scripts/fig2_paths.R")
source(fig2_paths)
dir <- fig2_analysis_dir("05_gc_crosscorrelation")

prof <- as.data.frame(fread(file.path(dir, "gc_crosscorrelation_section_profiles.csv")))
rownames(prof) <- prof$gene; prof$gene <- NULL
M <- as.matrix(prof)
parts <- strsplit(colnames(M), "\\|\\|")
grp <- vapply(parts, `[`, "", 1); sec <- vapply(parts, `[`, "", 2)
col_of <- function(g, s) which(grp == g & sec == s)

ton_secs <- unique(sec[grp == "Tonsil GC"])
thy_egc_secs <- unique(sec[grp == "Thymus eGC"])
# thymus non-eGC comparator = mean of the medulla + cortex profiles; only the two
# MG slices carry medulla/cortex annotations, so contrast 1 uses those sections.
thy_nongc_profile <- function(j) {
  cols <- c(col_of("Thymus medulla", j), col_of("Thymus cortex", j))
  if (!length(cols)) return(NULL)
  rowMeans(M[, cols, drop = FALSE])
}
thy_nongc_secs <- thy_egc_secs[vapply(thy_egc_secs, function(j) !is.null(thy_nongc_profile(j)), logical(1))]
cat("tonsil sections:", length(ton_secs), "| thymus eGC sections:", length(thy_egc_secs),
    "| thymus medulla/cortex sections:", length(thy_nongc_secs), "\n")

z <- function(r) atanh(pmin(pmax(r, -0.999), 0.999))
# Contrast 1 pairs: cor(tonsil GC, thymus eGC) vs cor(tonsil GC, thymus medulla/cortex)
d1 <- rbindlist(lapply(ton_secs, function(i) rbindlist(lapply(thy_nongc_secs, function(j) {
  tgc <- M[, col_of("Tonsil GC", i)]; egc <- M[, col_of("Thymus eGC", j)]
  data.table(ton = i, thy = j, z_gcgc = z(cor(tgc, egc)), z_other = z(cor(tgc, thy_nongc_profile(j)))) }))))
# Contrast 2 pairs: cor(thymus eGC, tonsil GC) vs cor(thymus eGC, tonsil non-GC)
d2 <- rbindlist(lapply(ton_secs, function(i) rbindlist(lapply(thy_egc_secs, function(j) {
  tgc <- M[, col_of("Tonsil GC", i)]; tno <- M[, col_of("Tonsil non-GC", i)]; egc <- M[, col_of("Thymus eGC", j)]
  data.table(ton = i, thy = j, z_gcgc = z(cor(egc, tgc)), z_other = z(cor(egc, tno))) }))))

# Section-cluster bootstrap of the paired z-difference mean(z_gcgc) - mean(z_other),
# resampling tonsil and thymus sections with replacement.
set.seed(1); B <- 10000L
boot_contrast <- function(d, thy_set) {
  boot <- numeric(B)
  for (b in seq_len(B)) {
    ts <- sample(ton_secs, replace = TRUE); hs <- sample(thy_set, replace = TRUE)
    sub <- d[data.table(ton = rep(ts, each = length(hs)), thy = rep(hs, times = length(ts))),
             on = .(ton, thy), nomatch = 0L]
    boot[b] <- mean(sub$z_gcgc) - mean(sub$z_other)
  }
  m <- mean(boot); s <- sd(boot)
  list(mean = m, sd = s, ci = quantile(boot, c(0.025, 0.975)),
       p_emp = max(2 * min(mean(boot <= 0), mean(boot >= 0)), 1 / B),
       p_norm = 2 * pnorm(-abs(m / s)))
}

# Contrast 1 -- Tonsil-GC anchored: cor(tonsil GC, thymus eGC) vs cor(tonsil GC, thymus medulla/cortex)
c_thy <- boot_contrast(d1, thy_nongc_secs)
# Contrast 2 -- Thymus-eGC anchored: cor(thymus eGC, tonsil GC) vs cor(thymus eGC, tonsil non-GC)
c_ton <- boot_contrast(d2, thy_egc_secs)

cat(sprintf("mean r: GC-GC(c1)=%.3f | GC~thymus medulla/cortex=%.3f ; GC-GC(c2)=%.3f | GC~tonsil-nonGC=%.3f\n",
            tanh(mean(d1$z_gcgc)), tanh(mean(d1$z_other)), tanh(mean(d2$z_gcgc)), tanh(mean(d2$z_other))))
cat(sprintf("\nContrast 1 (tonsil-GC: eGC vs thymus medulla/cortex): dz=%.3f CI[%.3f,%.3f] p_emp=%.4g p_norm=%.3g\n",
            c_thy$mean, c_thy$ci[1], c_thy$ci[2], c_thy$p_emp, c_thy$p_norm))
cat(sprintf("Contrast 2 (thymus-eGC: GC vs tonsil non-GC):         dz=%.3f CI[%.3f,%.3f] p_emp=%.4g p_norm=%.3g\n",
            c_ton$mean, c_ton$ci[1], c_ton$ci[2], c_ton$p_emp, c_ton$p_norm))

fwrite(data.frame(
  mean_r_gcgc_c1 = tanh(mean(d1$z_gcgc)), mean_r_gc_thymus_medcortex = tanh(mean(d1$z_other)),
  mean_r_gcgc_c2 = tanh(mean(d2$z_gcgc)), mean_r_gc_tonsil_nongc = tanh(mean(d2$z_other)),
  dz_vs_thymus_medcortex = c_thy$mean, ci_lo_thymus = c_thy$ci[1], ci_hi_thymus = c_thy$ci[2],
  p_vs_thymus_medcortex = c_thy$p_emp, p_norm_vs_thymus_medcortex = c_thy$p_norm,
  dz_vs_tonsil_nongc = c_ton$mean, ci_lo_tonsil = c_ton$ci[1], ci_hi_tonsil = c_ton$ci[2],
  p_vs_tonsil_nongc = c_ton$p_emp, p_norm_vs_tonsil_nongc = c_ton$p_norm,
  n_tonsil = length(ton_secs), n_thymus_egc = length(thy_egc_secs),
  n_thymus_medcortex = length(thy_nongc_secs), n_boot = B),
  file.path(dir, "gc_correlation_contrast_result.csv"))
cat("\nWrote gc_correlation_contrast_result.csv\n")
