# analyze_trees.R
# Reads the BEAST output of all clones (10% burn-in) and makes, in fig_5_mg/07_tyche/analysis/:
#   <run_id>_mcc_trees.rds        MCC trees and parameter summaries
#   <run_id>_diff_points.rds      differentiation time of each "other" tip over the full
#                                 posterior (getDiffPoints, expected-occupancy adjustment): mean, 95% HPD
#   <run_id>_trees.pdf            MCC tree of each clone, on a date axis
#   <run_id>_root_date.pdf        root date of each clone (mean and 95% HPD)
#   <run_id>_differentiation.pdf  differentiation date of each blood tip (mean and 95% HPD)
# Dates are days from thymectomy. BEAST heights count back from the newest tip, so
# date = (sample time of the newest tip of the clone) - height.

suppressPackageStartupMessages({
  library(dplyr)
  library(dowser)
  library(ggplot2)
  library(ggtree)
})
options(warn = 1)

base_dir   <- file.path(Sys.getenv("ANALYSIS_ROOT"), "fig_5_mg", "07_tyche")
beast_path <- paste0(sub("/+$", "", Sys.getenv("BEAST_BIN_DIR")), "/")
run_id     <- "thymus_tyche_11_12_bulk_ambig_gc_fixed"
out_dir    <- file.path(base_dir, "analysis")
run_dir    <- file.path(out_dir, "beast_runs")                  # BEAST output, written by run_tyche.R
nproc      <- 18
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

clones <- readRDS(file.path(out_dir, "clones_bulk_ambig.rds"))
clones$clone_id <- as.character(clones$clone_id)

# ---- 1. MCC trees and differentiation times ---------------------------------
# readBEAST runs treeannotator and loganalyser again (burn-in 10%) and writes
# their output (_tree_with_trait.tree, _log.tsv) next to the BEAST output.
read_all <- function(posterior) {
  readBEAST(clones, dir = run_dir, id = run_id, beast = beast_path, burnin = 10,
            trait = "cell_type", nproc = nproc, quiet = 1, posterior = posterior)
}

# 95% HPD: the shortest interval that contains 95% of the samples.
# Returns the same shape for every group.
hpd95 <- function(x, prob = 0.95) {
  x <- sort(x[!is.na(x)]); n <- length(x)
  out <- data.frame(diff_height_95HPDlo = NA_real_, diff_height_95HPDhi = NA_real_)
  if (n == 0) return(out)
  k <- floor(prob * n)
  if (k < 1) { out[1, ] <- range(x); return(out) }
  i <- which.min(x[(k + 1):n] - x[1:(n - k)])
  out[1, ] <- c(x[i], x[i + k])
  out
}

mcc <- read_all("none")
saveRDS(mcc, file.path(out_dir, paste0(run_id, "_mcc_trees.rds")))
rm(mcc)

full <- read_all("trees_with_traits")
dp <- getDiffPoints(full, trait = "cell_type", height = "height",
                    eo_adjust = TRUE, eo_type = "GC",
                    full_posterior = TRUE, summarize = FALSE, nproc = nproc)
rm(full)
dp_summary <- as.data.frame(dp) %>%
  filter(tip_type == "other") %>%
  group_by(clone_id, tip) %>%
  summarise(diff_height_mean = mean(parent_height),
            hpd95(parent_height),
            root_freq = mean(root == 1),
            .groups = "drop")
dp_summary$clone_id <- as.character(dp_summary$clone_id)
saveRDS(dp_summary, file.path(out_dir, paste0(run_id, "_diff_points.rds")))

# ---- 2. Plots ---------------------------------------------------------------
mcc    <- readRDS(file.path(out_dir, paste0(run_id, "_mcc_trees.rds")))
dp_all <- readRDS(file.path(out_dir, paste0(run_id, "_diff_points.rds")))
mcc$clone_id    <- as.character(mcc$clone_id)
dp_all$clone_id <- as.character(dp_all$clone_id)

clone_by_id <- setNames(mcc$data, mcc$clone_id)
newest <- vapply(clone_by_id, function(cl) max(as.numeric(cl@data$sample_time), na.rm = TRUE), numeric(1))
h2d <- function(height, clone_id) unname(newest[as.character(clone_id)]) - height

n_seqs       <- vapply(clone_by_id, function(cl) nrow(cl@data), numeric(1))
clone_order  <- names(sort(n_seqs, decreasing = TRUE))             # biggest clone first
clone_colors <- setNames(scales::hue_pal()(length(clone_order)), clone_order)

# One row for each tip: sample time, type and tissue
tips <- mcc %>%
  rowwise() %>%
  reframe(clone_id = as.character(clone_id),
          tip      = as.character(data@data$sequence_id),
          time     = as.numeric(data@data$sample_time),
          type     = as.character(data@data$cell_type),
          tissue   = as.character(data@data$tissue))

# Root date of each clone, from the TreeHeight parameter
get_param_value <- function(params, item_name, col) {
  as.numeric(params[[col]][params$item == item_name][1])
}
root_df <- mcc %>%
  rowwise() %>%
  mutate(root_date = h2d(get_param_value(parameters, "TreeHeight", "mean"),      clone_id),
         root_lo   = h2d(get_param_value(parameters, "TreeHeight", "X95.HPDup"), clone_id),
         root_hi   = h2d(get_param_value(parameters, "TreeHeight", "X95.HPDlo"), clone_id)) %>%
  select(clone_id, root_date, root_lo, root_hi)

# Differentiation date of each "other" tip
dd <- dp_all %>% inner_join(tips, by = c("clone_id", "tip"))
if (any(dd$tip_height[dd$time == newest[dd$clone_id]] > 1e-6, na.rm = TRUE)) {
  warning("The newest tips are not at height 0, so the dates may be wrong.")
}
dd <- dd %>%
  filter(type == "other") %>%
  mutate(date_mean = h2d(diff_height_mean, clone_id),
         date_lo   = h2d(diff_height_95HPDhi, clone_id),
         date_hi   = h2d(diff_height_95HPDlo, clone_id))

# Colors and shapes (all shapes have a fill)
set1 <- RColorBrewer::brewer.pal(3, "Set1")
type_colors <- c("GC" = set1[1], "other" = set1[2], "?" = set1[3])
eo_scale <- scale_color_gradient(low = type_colors[["other"]], high = type_colors[["GC"]],
                                 limits = c(0, 1), name = "Expected occupancy (GC)",
                                 na.value = "black")   # NA (germline branch) is black
tree_shapes   <- c("Thymus (spatial)" = 21, "Thymus (bulk)" = 22, "Blood" = 24, "Germline" = 23)
tissue_labels <- c("spatial_thymus" = "Thymus (spatial)", "bulk_thymus" = "Thymus (bulk)",
                   "blood_month0" = "Blood", "blood_month12" = "Blood")
diff_shapes   <- c("spatial_thymus" = 21, "blood_month0" = 24, "blood_month12" = 25)

# Trees. ggtree puts each node at its distance from the root. Every node is moved
# by the same amount, so that the newest tips are at the newest sample date.
plot_tree <- function(i) {
  tr  <- mcc$trees[[i]]
  cl  <- mcc$data[[i]]
  cid <- mcc$clone_id[i]

  p <- ggtree(tr, aes(color = as.numeric(expectedOccupancies)), linewidth = 0.6) + eo_scale
  p <- p %<+% transmute(cl@data, label = sequence_id,
                        tissue = unname(tissue_labels[as.character(tissue)]))
  # The germline is the only tip that is not in the clone data
  germline <- p$data$isTip & is.na(p$data$tissue)
  p$data$tissue[germline] <- "Germline"
  p$data$expectedOccupancies[germline] <- NA

  newest_tips <- cl@data$sequence_id[cl@data$sample_time == newest[cid]]
  h1 <- max(p$data$x[p$data$isTip & p$data$label %in% newest_tips])
  p$data$x <- p$data$x - h1 + newest[cid]

  p +
    geom_tippoint(aes(fill = cell_type, shape = tissue), size = 1.8, color = "black") +
    scale_shape_manual("Tissue", values = tree_shapes, breaks = names(tree_shapes)) +
    scale_fill_manual("Probability/\nExpected Occupancy in GC", values = type_colors, na.value = "grey70") +
    guides(shape = guide_legend(override.aes = list(fill = "grey85")),
           fill  = guide_legend(override.aes = list(shape = 21))) +
    coord_cartesian(clip = "off") + theme_tree2() +
    theme(legend.position = "right") +
    labs(x = "sample time (days)", title = paste0("Clone ", cid))
}

grDevices::pdf(file.path(out_dir, paste0(run_id, "_trees.pdf")), width = 11, height = 14)
for (i in match(clone_order, mcc$clone_id)) {
  tryCatch(print(plot_tree(i)),
           error = function(e) message("Tree page failed for clone ", mcc$clone_id[i], ": ", conditionMessage(e)))
}
invisible(grDevices::dev.off())

# Root dates
root_df$clone_id <- factor(root_df$clone_id, levels = clone_order)   # biggest clone on the left
dodge   <- position_dodge(width = 0.7, orientation = "y")
box_pos <- (length(clone_order) + 1) / 2

p_root <- ggplot(root_df, aes(y = clone_id, x = root_date)) +
  geom_boxplot(aes(y = clone_order[round(box_pos)], group = 1), width = length(clone_order),
               outlier.shape = NA, fill = "grey90", color = "grey40") +
  geom_linerange(aes(xmin = root_lo, xmax = root_hi, color = clone_id, group = clone_id),
                 position = dodge, linewidth = 0.9, alpha = 0.8) +
  geom_point(aes(color = clone_id, group = clone_id), alpha = 0.8, position = dodge, size = 3) +
  scale_color_manual(values = clone_colors, guide = "none") +
  scale_y_discrete(expand = expansion(add = 1)) +
  labs(y = "Clone", x = "Root date (days)", title = "Root date of each clone") +
  theme_bw()
ggsave(file.path(out_dir, paste0(run_id, "_root_date.pdf")), p_root, width = 14, height = 8.5)

# Differentiation dates of blood tips
dd <- dd %>% mutate(clone_id = factor(clone_id, levels = intersect(clone_order, clone_id)))
dd <- dd %>% filter(tissue %in% c("blood_month0", "blood_month12"))
jit <- position_jitter(height = 0.6, width = 0, seed = 1)   # same shift for lines and dots

p_diff <- ggplot(dd, aes(y = "all tips", x = date_mean, color = tissue, fill = tissue)) +
  geom_boxplot(color = "black", fill = "grey90", width = 0.8, outlier.shape = NA) +
  geom_linerange(aes(xmin = date_lo, xmax = date_hi), position = jit, linewidth = 0.5, alpha = 0.7) +
  geom_point(aes(shape = tissue), position = jit, alpha = 0.8, size = 2.2, stroke = 0.8) +
  scale_shape_manual(values = diff_shapes, na.value = 23) +
  labs(y = "", x = "Differentiation time (days)", shape = "Sample Time",
       title = "Differentiation time of non-GC tips") +
  theme_bw() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1), panel.grid.major.x = element_blank()) +
  scale_y_discrete(expand = expansion(add = 1)) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "grey40")
ggsave(file.path(out_dir, paste0(run_id, "_differentiation.pdf")), p_diff, width = 16, height = 8.5)
