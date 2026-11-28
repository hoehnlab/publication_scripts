#!/usr/bin/env Rscript

# Supplementary Figure 5: the six largest blood-exported eGC clones as a
# clone x compartment pie-bubble grid. Each bubble is one clone in one
# compartment; bubble area scales with the number of sequences and the pie shows
# the isotype mix (sub-isotype in the spatial data, C-family in bulk/blood).
# Reads the count table written by supp_05_exported_clone_bubble; this script
# only draws the figure.

suppressPackageStartupMessages({
  library(dplyr); library(tidyr); library(ggplot2); library(scatterpie); library(scales)
})
ms <- file.path(Sys.getenv("ANALYSIS_ROOT"), "fig_5_mg/00_shared/scripts")
source(file.path(ms, "paths_ms.R"))
in_dir  <- fig5ms_analysis_dir("supp_05_exported_clone_bubble")
out_dir <- file.path(fig5ms_dir, "subfigures", "supp", "supp_5_exported_clone_bubble", "analysis")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

counts <- read.csv(file.path(in_dir, "exported_clone_isotype_counts.csv"), check.names = FALSE)
order_tbl <- read.csv(file.path(in_dir, "exported_clone_order.csv"), check.names = FALSE)
# Drop the 6th clone but keep the 6-row figure height, spreading the remaining
# bubbles over the same vertical extent.
counts    <- counts %>% filter(rank <= 5)
order_tbl <- order_tbl %>% filter(rank <= 5)
n_clone   <- nrow(order_tbl)
Y_SPAN    <- 6L                                   # keep the 6-row vertical extent
row_y     <- setNames(seq(Y_SPAN, 1, length.out = n_clone), as.character(sort(unique(order_tbl$rank))))

comp_lv   <- c("Spatial", "Bulk thymus", "Blood 0", "Blood 12")
comp_disp <- c("Spatial thymus", "Bulk thymus", "Blood 0", "Blood 12")
iso_lv  <- c("IgM","IgD","IgG","IgG1","IgG2","IgG3","IgG4","IgA","IgA1","IgA2","IgE")
iso_pal <- c(IgM="#4C72B0", IgD="#A6CEE3", IgG="#1B7837", IgG1="#00441B", IgG2="#1B7837", IgG3="#5AAE61",
             IgG4="#A6DBA0", IgA="#E08214", IgA1="#E08214", IgA2="#FDB863", IgE="#C44E52")

# wide: one row per clone x compartment, one column per isotype.
wide <- counts %>%
  mutate(iso = factor(iso, levels = iso_lv)) %>%
  select(clone_id, rank, display_label, compartment, iso, n, compartment_total) %>%
  pivot_wider(names_from = iso, values_from = n, values_fill = 0) %>% as.data.frame()
for (col in iso_lv) if (!col %in% names(wide)) wide[[col]] <- 0
present_iso <- iso_lv[vapply(iso_lv, function(c) sum(wide[[c]]) > 0, logical(1))]

wide <- wide %>% mutate(
  x  = as.integer(factor(compartment, levels = comp_lv)),
  yy = unname(row_y[as.character(rank)]),                 # rank 1 (largest) at top, spread over Y_SPAN
  r  = scales::rescale(log10(compartment_total), to = c(0.18, 0.46),
                       from = range(log10(counts$compartment_total))))
ylab_map <- order_tbl %>% transmute(yy = unname(row_y[as.character(rank)]), lab = display_label) %>% arrange(desc(yy))

H_XLIM <- c(0.5, 4.5); H_YLIM <- c(0.45, Y_SPAN + 0.75)
p <- ggplot() +
  geom_scatterpie(data = wide, aes(x = x, y = yy, r = r), cols = present_iso,
                  colour = "grey25", linewidth = 0.15) +
  geom_text(data = wide, aes(x = x, y = yy + r + 0.13, label = compartment_total),
            size = 2.25, colour = "grey20") +
  scale_fill_manual(values = iso_pal[present_iso], name = "Isotype") +
  scale_x_continuous(breaks = 1:4, labels = comp_disp, limits = H_XLIM) +
  scale_y_continuous(breaks = ylab_map$yy, labels = ylab_map$lab, limits = H_YLIM) +
  coord_equal() +
  labs(x = NULL, y = NULL, title = "Largest exported eGC clones") +
  theme_bw(base_size = 8) +
  theme(text = element_text(colour = "black"),
        plot.title = element_text(size = 9, hjust = 0.5),
        axis.text.x = element_text(angle = 25, hjust = 1, size = 7, colour = "black"),
        axis.text.y = element_text(size = 7, colour = "black"),
        panel.grid.minor = element_blank(),
        legend.key.size = grid::unit(0.14, "in"), legend.text = element_text(size = 7),
        legend.title = element_text(size = 8))

ggsave(file.path(out_dir, "supp_5_exported_clone_bubble.pdf"), p, width = 5.0, height = 4.4)
ggsave(file.path(out_dir, "supp_5_exported_clone_bubble.png"), p, width = 5.0, height = 4.4, dpi = 300)
cat("Wrote supp fig 5 (", n_clone, "clones) to\n  ", out_dir, "\nDONE_SUPP5_PLOT\n")
