# Publication figure: pRESTO parameter selection, Visium only.
#
# Same two panels as the supplemental, restricted to standard Visium so there is
# no platform facet and no "Visium" strip title. Eight biological replicates:
# two thymus (Oxford Nanopore) and six tonsil tissue sections (PacBio). The
# legend names the sequencing modality, because the two tissues were run on
# different long-read platforms and that is a plausible driver of the difference
# in curve shape.
#
# Colours are the tissue purple/green used across the other figures in
# analysis/, checked in 11_validate_palette.R (normal dE 32.9, deuteranope 20.2,
# protanope 27.3, tritanope 20.3; floors 15 and 8).
#
# Text sizes follow the workspace figure conventions: theme_bw(base_size = 8),
# panel letters 9 pt bold, strip titles 8 pt, axis titles and ticks 7 pt,
# legend text 6 pt.

library(ggplot2)
library(dplyr)
library(patchwork)
library(ggh4x)

sweep_root <- file.path(Sys.getenv("ANALYSIS_ROOT"), "presto_param_sweep")
fig_dir <- file.path(sweep_root, "results_figure")

res <- read.csv(file.path(fig_dir, "sweep_figure_data.csv"), stringsAsFactors = FALSE) %>%
  filter(platform == "visium")

res$chain <- factor(res$chain, levels = c("BCR (IGH)", "TCR (TRB)"), labels = c("IGH", "TRB"))
# Label by tissue and sequencing modality: thymus is ONT, tonsil is PacBio.
res$group <- factor(ifelse(res$tissue == "Tonsil", "Tonsil PB", "Thymus ONT"),
                    levels = c("Tonsil PB", "Thymus ONT"))

group_pal <- c("Tonsil PB" = "#008837", "Thymus ONT" = "#7B3294")

# Visium is pinned near identity 1.0: a 55 um spot holds many cells, so two reads
# differing by a base may be distinct clonally related sequences from different
# cells and must not be merged. BCR (IGH) uses full identity 1.0; TCR (TRB) is
# clustered at 0.99, which is how the TCRs are processed.
chosen_identity <- c(IGH = 1.0, TRB = 0.99)
recommended_freq <- 0.51

# Per-chain chosen identity as a data frame, for the panel-a dotted lines and the
# panel-b data slice. Chain levels must match res$chain.
chosen_df <- data.frame(
  chain = factor(names(chosen_identity), levels = levels(res$chain)),
  identity = as.numeric(chosen_identity)
)

base_theme <- theme_bw(base_size = 8) +
  theme(
    strip.text = element_text(size = 8),
    strip.background = element_blank(),
    axis.title = element_text(size = 7),
    axis.text = element_text(size = 7),
    legend.text = element_text(size = 6),
    legend.title = element_blank(),
    legend.key.size = unit(0.32, "cm"),
    panel.grid.minor = element_blank(),
    plot.title = element_text(size = 8, hjust = 0.5),
    plot.tag = element_text(size = 9, face = "bold")
  )

pa <- res %>% filter(frequency == recommended_freq) %>%
  ggplot(aes(identity, n_quality, colour = group, group = sample)) +
  geom_vline(data = chosen_df, aes(xintercept = identity),
             linetype = "22", linewidth = 0.3, colour = "grey45",
             inherit.aes = FALSE) +
  geom_line(linewidth = 0.4) +
  geom_point(size = 0.8) +
  facet_grid2(chain ~ ., scales = "free_y", independent = "y") +
  scale_colour_manual(values = group_pal) +
  scale_x_continuous(breaks = c(0.80, 0.85, 0.90, 0.95, 1.00)) +
  scale_y_continuous(labels = scales::comma) +
  labs(x = "Vsearch cluster identity", y = "Quality sequences",
       title = "Yield vs. clustering identity at recommended consensus frequency") +
  base_theme

pb <- res %>% semi_join(chosen_df, by = c("chain", "identity")) %>%
  ggplot(aes(frequency, n_quality, colour = group, group = sample)) +
  geom_vline(xintercept = recommended_freq,
             linetype = "22", linewidth = 0.3, colour = "grey45") +
  geom_line(linewidth = 0.4) +
  geom_point(size = 0.8) +
  facet_grid2(chain ~ ., scales = "free_y", independent = "y") +
  scale_colour_manual(values = group_pal) +
  scale_x_continuous(breaks = c(0.51, 0.6, 0.7, 0.8, 0.9)) +
  scale_y_continuous(labels = scales::comma, limits = c(0, NA)) +
  labs(x = "Consensus base frequency threshold for non-N", y = "Quality sequences",
       title = "Yield vs. consensus frequency at recommended clustering identity") +
  base_theme

fig <- (pa | pb) +
  plot_layout(guides = "collect") +
  plot_annotation(tag_levels = "a") &
  theme(legend.position = "bottom", plot.tag = element_text(size = 9, face = "bold"))

ggsave(file.path(fig_dir, "pub_fig_parameter_sweep_visium.pdf"), fig,
       width = 7.0, height = 4.2, units = "in", device = cairo_pdf)
ggsave(file.path(fig_dir, "pub_fig_parameter_sweep_visium.png"), fig,
       width = 7.0, height = 4.2, units = "in", dpi = 400)

message("wrote pub_fig_parameter_sweep_visium.{pdf,png}")
print(res %>% distinct(sample, group) %>% count(group, name = "replicates"))
