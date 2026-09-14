library(dowser)
library(dplyr)
library(ggplot2)
library(treeio)
library(ape)
library(ggpubr)
library(cowplot)

font_size <- theme(axis.text = element_text(size=7),
                   axis.title = element_text(size=9),
                   plot.title = element_text(size=9),
                   strip.text = element_text(size=8),
                   legend.text = element_text(size=7),
                   legend.title = element_text(size=8))

angle_x_text <- theme(axis.text.x = element_text(angle = 45, hjust=1, color="black"))

args <- commandArgs(trailingOnly = TRUE)
if (length(args) == 0) {
  stop("No simulation argument provided.")
}

simulation_id <- args[1]

if (simulation_id == "sel") {
  file_name <- file.path("fixed_topology/all_trees_stats.rds")
  ignore_ess <- c("freqParameter", "traitfrequencies", "typeLinkedRates", "rateIndicator", "rootType", "rateCategories")
} else if (simulation_id == "un") {
  file_name <- file.path("fixed_topology/un/all_trees_stats.rds")
  ignore_ess <- c("freqParameter", "traitfrequencies", "typeLinkedRates", "rateIndicator", "rootType", "rateCategories")
} else {
  stop("Invalid simulation argument provided. Use 'sel' or 'un'.")
}
if (!file.exists(file_name)) {
    system2("Rscript ~/publication_scripts/Fielding_2025/simulation/visualization/read_trees_from_beast_output.R", args=c(simulation_id))
}

all_trees <- readRDS(file_name)
all_trees <- all_trees %>% filter(model_display %in% c("TyCHE", "SC", "UCLD"))


ignore_ess <- c("freqParameter", "traitfrequencies", "typeLinkedRates", "rateIndicator", "rootType", "rateCategories")

get_lowest_ESS <- function(params, ignore) {
  for(regex in ignore){
    params <- dplyr::filter(params, !grepl(regex, !!rlang::sym("item")))
  }
  min_ESS <- min(params$ESS, na.rm=TRUE)
  return(min_ESS)
}

all_trees <- all_trees %>% rowwise() %>% mutate(lowest_ESS = get_lowest_ESS(parameters, ignore_ess)) 
exclude <- all_trees %>% filter(lowest_ESS < 100) %>% dplyr::select(clone_id, facet_label)
all_trees <- anti_join(all_trees, exclude, by = c("clone_id", "facet_label"))


standard_additions <- function() {
  my_comparisons <- list(c("TyCHE", "SC"), c("TyCHE", "UCLD"))
  
  list(
    scale_fill_manual(values=c("TyCHE_fixed_topology"="orange", "SC_fixed_topology"="darkgreen","TyCHE" = "darkorange", "SC"="green", "UCLD"="purple")),
    
    # scale_color_manual(values=c("Yes"="black", "100"="blue", "No"="red")),
    
    scale_shape_manual(values=c("Yes"=21, "100"=22, "No"=23)),
    facet_wrap(~facet_label, scales="free_y", labeller=as_labeller(c("primary" = "Primary GC", "recall"= "Recall GC"))),
    
    theme_bw(),
    
    theme(legend.position = "none"),
    
    stat_compare_means(
      label="p.signif", 
      comparisons = my_comparisons, 
      method = "wilcox.test", 
      symnum.args = list(cutpoints = c(0, 0.001, 0.01, 0.05, Inf), 
                         symbols = c("***", "**", "*", "ns")), 
      paired=TRUE, 
      size=8/.pt,
      vjust = 0.5),
    
    font_size
  )
}

height <- ggplot(all_trees, aes(x = model_display, y=tree_height_prop_error, fill = model_display)) + 
  geom_boxplot(position = position_dodge(width = 0.85), outlier.shape = NA) + 
  geom_jitter(aes(group = model_display),  # control dodge grouping
              size = 1,
              shape=21,
              position = position_jitterdodge(
                jitter.height = 0,
                jitter.width = 0.5,
                dodge.width = 0.85)) + 
  geom_hline(yintercept=0, linetype="dashed", color = "black") +
  standard_additions() +
  theme(axis.text.x = element_blank(), axis.ticks.x = element_blank(), axis.title.x = element_blank()) +
  labs(x="", y="Tree Height\nProportional Error") 

length <- ggplot(all_trees, aes(x = model_display, y=as.numeric(tree_length_prop_error), fill = model_display)) + 
  geom_boxplot(position = position_dodge(width = 0.85), outlier.shape = NA) + 
  geom_jitter(aes(group = model_display),
              size = 1,
              shape=21,
              position = position_jitterdodge(
                jitter.height = 0,
                jitter.width = 0.5,
                dodge.width = 0.85)) + 
  geom_hline(yintercept=0, linetype="dashed", color = "black") +
  facet_wrap(~facet_label, scales="free_y") +
  standard_additions() +
  labs(x="", y="Tree Length\nProportional Error") + 
  theme(axis.text.x = element_blank(), axis.ticks.x = element_blank()) +
  theme(
    axis.title.x = element_blank(),
    strip.background = element_blank(),
    strip.text.x = element_blank()
  )


per_rf <- ggplot(all_trees, aes(x = model_display, y=percent_rf_1, fill = model_display)) + 
  geom_boxplot(position = position_dodge(width = 0.85), outlier.shape = NA) + 
  geom_jitter(aes(group = model_display), 
              shape=21,
              size = 1, position = position_jitterdodge(
                jitter.height = 0,
                jitter.width = 0.5,
                dodge.width = 0.85)) + 
  geom_hline(yintercept=0, linetype="dashed", color = "black") +
  standard_additions() +
  labs(y="Percent RF (%)") + 
  angle_x_text + 
  theme(
    axis.title.x = element_blank(),
    strip.background = element_blank(),
    strip.text.x = element_blank()
  )

combined_plot <- plot_grid(height, length, per_rf, ncol=1, align="v", rel_heights=c(0.92, 0.87, 1))
combined_plot
if (simulation_id == "sel") {
  ggsave(combined_plot, width=2.8, height=4.8, filename="Figure_3C.pdf")
} else {
  ggsave(combined_plot, width=2.8, height=4.8, filename="Supplemental_Figure4.pdf")
}
