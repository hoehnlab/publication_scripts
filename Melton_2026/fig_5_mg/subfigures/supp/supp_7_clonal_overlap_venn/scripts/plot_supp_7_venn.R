#!/usr/bin/env Rscript

# Supp Venn: B cell clonal overlap among spatial thy2 BCRs, bulk thy2 BCRs, and
# bulk thy3 BCRs. Three grey circles on a dark background; each circle labelled
# with its name + number of expanded (>1 BCR) clones; overlap regions labelled
# with the exclusive overlap as a percentage of the smaller sample; diagonal
# "Same patient" / "Different patient" guides. Styled to match the reference
# figure exactly (hand-drawn circles for full control of the dark theme).

suppressPackageStartupMessages({library(ggplot2); library(dplyr)})
BASE <- file.path(Sys.getenv("ANALYSIS_ROOT"), "fig_5_mg")
an  <- file.path(BASE, "supp_07_clonal_overlap_venn", "analysis")
out <- file.path(BASE, "subfigures", "supp", "supp_7_clonal_overlap_venn")
dir.create(out, recursive = TRUE, showWarnings = FALSE)

sizes <- read.csv(file.path(an, "venn_set_sizes.csv"))
reg   <- read.csv(file.path(an, "venn_region_counts.csv"))
getN  <- function(set) sizes$expanded_clones[sizes$set == set]
getR  <- function(r) reg$n[reg$region == r]
S <- getN("Spatial"); B2 <- getN("Bulk_thy2"); B3 <- getN("Bulk_thy3")
ab <- getR("ab"); ac <- getR("ac"); bc <- getR("bc"); abc <- getR("abc")
fmt <- function(x) ifelse(x >= 10, sprintf("%.0f%%", x), sprintf("%.1f%%", x))
p_ab  <- fmt(100 * ab  / min(S, B2))
p_ac  <- fmt(100 * ac  / min(S, B3))
p_bc  <- fmt(100 * bc  / min(B2, B3))
p_abc <- fmt(100 * abc / min(S, B2, B3))

# ---- colours (white background, black text) ----
col_bg    <- "white"
col_ring  <- "black"     # circle outlines
col_text  <- "black"     # most labels
col_hi    <- "black"     # the prominent same-patient %
col_title <- "black"

# ---- three unit circles at 90/210/330 degrees (standard 3-Venn) ----
r <- 1
ctr <- data.frame(
  set = c("Spatial", "Bulk_thy2", "Bulk_thy3"),
  cx  = c(0,        -0.537,  0.537),
  cy  = c(0.62,     -0.31,  -0.31))
th <- seq(0, 2*pi, length.out = 200)
circles <- do.call(rbind, lapply(seq_len(nrow(ctr)), function(i)
  data.frame(set = ctr$set[i], x = ctr$cx[i] + r * cos(th), y = ctr$cy[i] + r * sin(th))))

lab <- function(x, y, text, size, colour = col_text, fontface = "plain", angle = 0, lineheight = 0.9)
  annotate("text", x = x, y = y, label = text, size = size, colour = colour,
           fontface = fontface, angle = angle, lineheight = lineheight)

g <- ggplot() +
  geom_path(data = circles, aes(x, y, group = set), colour = col_ring, linewidth = 0.5) +
  # circle name + count, each in its own exclusive outer region
  lab(0,     1.02, paste0("Spatial\n", format(S, big.mark = ",")), 3.7) +   # top (Spatial only)
  lab(-0.95, -0.50, paste0("Bulk\n",   format(B2, big.mark = ",")), 3.7) +  # lower-left (Bulk thy2 only)
  lab(0.95,  -0.50, paste0("Bulk\n",   format(B3, big.mark = ",")), 3.7) +  # lower-right (Bulk thy3 only)
  # overlap percentages, centred in each exclusive overlap region
  lab(-0.46, 0.22, p_ab,  4.2, colour = col_hi, fontface = "bold") +  # upper-left lens: Spatial ^ Bulk thy2 (same patient)
  lab(0.46,  0.22, p_ac,  3.5) +                                       # upper-right lens: Spatial ^ Bulk thy3
  lab(0,     0.00, p_abc, 3.5) +                                       # centre: all three
  lab(0,    -0.52, p_bc,  3.5) +                                       # bottom lens: Bulk thy2 ^ Bulk thy3
  # diagonal patient guides
  lab(-1.34, 0.64, "Same patient",      3.7, angle = 52) +
  lab(1.34,  0.64, "Different patient", 3.7, angle = -52) +
  lab(0,    -1.62, "Different patient", 3.7) +
  # title
  lab(0, 1.95, "B cell clonal overlap", 5.2, colour = col_title, fontface = "bold") +
  coord_fixed(xlim = c(-2.15, 2.15), ylim = c(-1.85, 2.1), expand = FALSE) +
  theme_void() +
  theme(plot.background  = element_rect(fill = col_bg, colour = NA),
        panel.background = element_rect(fill = col_bg, colour = NA),
        plot.margin = margin(4, 4, 4, 4))

ggsave(file.path(out, "supp_7_clonal_overlap_venn.png"), g, width = 4.2, height = 4.0, dpi = 400, bg = col_bg)
ggsave(file.path(out, "supp_7_clonal_overlap_venn.pdf"), g, width = 4.2, height = 4.0, bg = col_bg)
cat(sprintf("Spatial=%d Bulk_thy2=%d Bulk_thy3=%d | S^B2=%s S^B3=%s all3=%s B2^B3=%s\n",
            S, B2, B3, p_ab, p_ac, p_abc, p_bc))
cat("Wrote venn to ", out, "\nDONE_PLOT\n")
