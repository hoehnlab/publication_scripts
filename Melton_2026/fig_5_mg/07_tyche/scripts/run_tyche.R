# run_tyche.R
# 1. Labels the sequences and selects the clones.
#      bulk thymus = "?" (ambiguous, inferred by the model), blood = "other",
#      spatial keeps its own label ("GC" inside a polygon, "other" outside).
#      Sample time (days from thymectomy): month-12 blood = 365, all other samples = 0.
#      Clones are kept if they have at least 1 GC, at least 1 other, and at least 5 sequences.
# 2. Builds a TyCHE time tree for each clone with BEAST2 (dowser::getTimeTrees).
#      Each clone runs for 1e8 steps and is resumed for 1e8 more steps until all
#      parameters not in `ignore` have ESS >= 200, up to 20 runs in total.
#      The clones run in parallel, one core per clone.

library(dplyr)
library(dowser)

# Paths are relative to ANALYSIS_ROOT (config.sh). BEAST_BIN_DIR is the bin folder of BEAST 2.7.7.
base_dir   <- file.path(Sys.getenv("ANALYSIS_ROOT"), "fig_5_mg", "07_tyche")
out_dir    <- file.path(base_dir, "analysis")
beast_dir  <- file.path(out_dir, "beast_runs/")          # BEAST writes here
beast_path <- paste0(sub("/+$", "", Sys.getenv("BEAST_BIN_DIR")), "/")
template   <- file.path(base_dir, "scripts", "TypeLinkedExpectedOccupancy_FixedTraitClockRates_EmpFreq.xml")
run_id     <- "thymus_tyche_11_12_bulk_ambig_gc_fixed"

cat("dowser", as.character(packageVersion("dowser")),
    "commit", packageDescription("dowser")$RemoteSha, "\n")

# ---- 1. Clones ---------------------------------------------------------------
clones <- readRDS(file.path(out_dir, "tyche_f_clones_spatial_bulk_ds.rds"))

clones$data <- lapply(clones$data, function(cl) {
  d <- cl@data
  d$cell_type <- as.character(d$cell_type)
  d$cell_type[d$tissue == "bulk_thymus"] <- "?"
  d$cell_type[grepl("^blood", d$tissue)] <- "other"
  d$sample_time <- ifelse(d$tissue == "blood_month12", 365, 0)
  cl@data <- d
  cl
})

count_type <- function(cl, type) sum(cl@data$cell_type == type)
clones$number_gc      <- vapply(clones$data, count_type, numeric(1), type = "GC")
clones$number_other   <- vapply(clones$data, count_type, numeric(1), type = "other")
clones$number_unknown <- vapply(clones$data, count_type, numeric(1), type = "?")
clones$size           <- vapply(clones$data, function(cl) nrow(cl@data), numeric(1))
clones$seqs           <- clones$size

clones <- clones %>% filter(number_gc > 0, number_other > 0, seqs >= 5)
saveRDS(clones, file.path(out_dir, "clones_bulk_ambig.rds"))
cat("Clones:", nrow(clones), "\n")

# ---- 2. TyCHE trees ----------------------------------------------------------
gc_rate    <- 4.9e-3 / 7       # GC clock rate, mutations/site/day
iterations <- 20
ignore     <- c("freqParameter", "traitfrequencies", "rateIndicator", "rootType")

tree_args <- list(
  beast = beast_path, dir = beast_dir, id = run_id, template = template,
  trait = "cell_type", time = "sample_time", include_germline = TRUE,
  mcmc_length = 1e8, log_every = "auto", log_target = 2000, seed = 89243,
  nproc = 1, quiet = 0,
  TRAIT_RATE_MEAN_1       = gc_rate,
  TRAIT_RATE_MEAN_2       = "0.000001",
  RATE_INDICATORS         = "1 0",        # GC -> other only
  KAPPA_PRIOR_M           = "0.67",
  KAPPA_PRIOR_S           = "0.2",
  TYPE_SWITCH_INIT        = "0.002",
  TYPE_SWITCH_ALPHA       = 0.001,
  TYPE_SWITCH_BETA        = 5.0,
  TRANSITION_RATE_1_INIT  = "0.2",
  TRANSITION_RATE_2_INIT  = "0.0004",
  TRANSITION_RATE_ALPHA_1 = "0.1",
  TRANSITION_RATE_BETA_1  = "1.0",
  TRANSITION_RATE_ALPHA_2 = "0.1",
  TRANSITION_RATE_BETA_2  = "1.0")

# Number of parameters (not in `ignore`) with ESS below 200
below_ess <- function(params) {
  for (regex in ignore) params <- params[!grepl(regex, params$item), ]
  sum(params$ESS < 200, na.rm = TRUE)
}

# All runs of one clone: the first run, then resume until converged or `iterations` runs.
# A clone that fails is dropped with a warning.
run_clone <- function(i) {
  cs <- clones[i, ]
  tryCatch({
    for (round in 1:iterations) {
      resume <- if (round == 1) NULL else as.character(cs$clone_id)
      cs <- do.call(getTimeTrees, c(list(clones = cs, resume_clones = resume), tree_args))
      if (below_ess(cs$parameters[[1]]) == 0) break
    }
    cs
  }, error = function(e) {
    warning("Clone ", clones$clone_id[i], " failed: ", conditionMessage(e))
    NULL
  })
}

dir.create(beast_dir, showWarnings = FALSE, recursive = TRUE)
trees <- parallel::mclapply(seq_len(nrow(clones)), run_clone,
                            mc.cores = nrow(clones), mc.preschedule = FALSE)
trees <- bind_rows(trees)
trees$below_ESS <- sapply(trees$parameters, below_ess)
print(trees[, c("clone_id", "seqs", "below_ESS")])

dir.create(file.path(out_dir, "trees"), showWarnings = FALSE)
saveRDS(trees, file.path(out_dir, "trees", paste0(run_id, "_trees.rds")))
