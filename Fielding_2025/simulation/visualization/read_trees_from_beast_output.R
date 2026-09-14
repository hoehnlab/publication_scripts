library(dowser)
library(dplyr)
library(ggplot2)
library(treeio)
library(airr)
library(ape)

beast_path = "~/beast/bin/"

#####################################################
# Load each model's trees and pull out stats        #
#####################################################

args <- commandArgs(trailingOnly = TRUE)
if (length(args) == 0) {
  stop("No simulation argument provided.")
}

simulation_id <- args[1]
folder_name <- "all_trees_8_10"

scratch_path <- "/scratch/fixed_topology_summary/"


get_trees <- function(clones, simulation_id, folder_name, scratch_path, beast_results_dir, beast_id) {
  working_dir <- paste0(scratch_path, "/", folder_name, "_", simulation_id, "/")
  if (!dir.exists(working_dir)) {
    dir.create(working_dir, recursive = TRUE)
  }

  print(paste0("Copying files from ", beast_results_dir, " to ", working_dir))
  
  file.copy(list.files(beast_results_dir, full.names = TRUE), working_dir, overwrite = TRUE)
  
  
  trees <- dowser::readBEAST(
      clones,
      beast = beast_path,
      id = beast_id,
      dir = paste0(working_dir, "/"),
      nproc = 20,
      trait = "location"
    )
  
  return(trees)
}

get_primary_path <- function(simulation_id, model_id) {
  base_path <- "TyCHE/tltt_12_19/results/main_analysis/irrev/"
  subfolders <- "beast_raw_output/config_ratio_1to1_"
  if (simulation_id == "sel") {
    subfolders <- paste0(subfolders, "sel/")
  } else if (simulation_id == "un") {
    subfolders <- paste0(subfolders, "neu/")
  } else {
    stop("Invalid simulation argument provided. Use 'sel' or 'un'.")
  }
  print(paste0("Primary path for simulation_id: ", simulation_id, " and model_id: ", model_id, " is: ", paste0(base_path, model_id, "/", subfolders)))
  return(paste0(base_path, model_id, "/", subfolders))
}

get_primary_clones <- function(simulation_id) {
  if (simulation_id == "sel") {
    file_path <- "TyCHE/tltt_12_19/data/raw/config_ratio_1to1_sel/all_samples_airr.tsv"
  } else if (simulation_id == "un") {
    file_path <- "TyCHE/tltt_12_19/data/raw/config_ratio_1to1_neu/all_samples_airr.tsv"
  } else {
    stop("Invalid simulation argument provided. Use 'sel' or 'un'.")
  }
  
  bcrs <- read_rearrangement(file_path)
  
  bcrs_heavy <- bcrs %>%
    filter(locus == "IGH") %>%
    mutate(sample_time = as.numeric(sample_time))
  
  if (simulation_id == "sel") {
    f_clones <- formatClones(bcrs_heavy, filterstop = TRUE, use_regions = TRUE,
                             traits = c("location", "sample_time"), germ = "germline_alignment",
                             chain = "H", v_call = "v_call", j_call = "j_call", junc_len = "junction_length",
                             collapse = TRUE, minseq = 3)
  } else {
    f_clones <- formatClones(bcrs_heavy, filterstop = FALSE, use_regions = FALSE,
                             traits = c("location", "sample_time"), germ = "germline_alignment",
                             chain = "H", v_call = "v_call", j_call = "j_call", junc_len = "junction_length",
                             collapse = TRUE, minseq = 3)
  }
  
  return(f_clones)

}

get_primary_true_trees <- function(simulation_id) {
  if (simulation_id == "sel") {
    primary_true_trees <- read.beast("TyCHE/tltt_12_19/data/raw/config_ratio_1to1_sel/all_simplified_time_trees.nex")
  } else if (simulation_id == "un") {
    primary_true_trees <- read.beast("TyCHE/tltt_12_19/data/raw/config_ratio_1to1_neu/all_simplified_time_trees.nex")
  } else {
    stop("Invalid simulation argument provided. Use 'sel' or 'un'.")
  }
  return(primary_true_trees)
}

get_recall_true_trees <- function(simulation_id) {
  if (simulation_id == "sel") {
    recall_true_trees <- read.beast("simble_sims_gc_reentry_12_18/all_simplified_time_trees.nex")
  } else if (simulation_id == "un") {
    recall_true_trees <- read.beast("simble_sims_gc_reentry_uniform_neutral_12_18/all_simplified_time_trees.nex")
  } else {
    stop("Invalid simulation argument provided. Use 'sel' or 'un'.")
  }
  return(recall_true_trees)
}

get_recall_clones <- function(simulation_id) {
  if (simulation_id == "sel") {
    file_path <- "simble_sims_gc_reentry_12_18/all_samples_airr.tsv"
  } else if (simulation_id == "un") {
    file_path <- "simble_sims_gc_reentry_uniform_neutral_12_18/all_samples_airr.tsv"
  } else {
    stop("Invalid simulation argument provided. Use 'sel' or 'un'.")
  }
  
  bcrs <- read_rearrangement(file_path)
  
  bcrs_heavy <- bcrs %>%
    filter(locus == "IGH") %>%
    mutate(sample_time = as.numeric(sample_time))
  
  if (simulation_id == "sel") {
    f_clones <- formatClones(bcrs_heavy, filterstop = TRUE, use_regions = TRUE,
                             traits = c("location", "sample_time"), germ = "germline_alignment",
                             chain = "H", v_call = "v_call", j_call = "j_call", junc_len = "junction_length",
                             collapse = TRUE, minseq = 3)
  } else {
    f_clones <- formatClones(bcrs_heavy, filterstop = FALSE, use_regions = FALSE,
                             traits = c("location", "sample_time"), germ = "germline_alignment",
                             chain = "H", v_call = "v_call", j_call = "j_call", junc_len = "junction_length",
                             collapse = TRUE, minseq = 3)
  }
  
  return(f_clones)

}

get_primary_trees <- function(simulation_id) {
  primary_clones <- get_primary_clones(simulation_id)
  model_names <- c(
    "TyCHE_fixed_topology"="ExpectedOccupancy_EstClockRates_FixedTopo",
    "SC_fixed_topology"="StrictClock_AncestralReconstruction_FixedTopo",
    "TyCHE"="ExpectedOccupancy_EstClockRates",
    "SC"="StrictClock_AncestralReconstruction",
    "UCLD"="UCRelaxedClock_AncestralReconstruction"
  )
  results_paths <- c(
    "TyCHE_fixed_topology"=get_primary_path(simulation_id, "fixed_topology_models_bifurcating"),
    "SC_fixed_topology"=get_primary_path(simulation_id, "fixed_topology_models_bifurcating"),
    "TyCHE"=get_primary_path(simulation_id, "tyche_models"),
    "SC"=get_primary_path(simulation_id, "competing_models"),
    "UCLD"=get_primary_path(simulation_id, "competing_models")
  )
  all_trees <- tibble()
  
  for (model_name in names(model_names)) {
    model <- model_names[model_name]
    beast_results_dir <- results_paths[model_name]
    print(paste0("Processing model: ", model_name, " from directory: ", beast_results_dir))
    trees <- get_trees(primary_clones, simulation_id, folder_name, scratch_path, beast_results_dir, model)
    trees$model <- model
    trees$model_display <- model_name
    all_trees <- bind_rows(all_trees, trees)
  }
  all_trees$facet_label <- "primary"
  all_trees$model_display <- factor(all_trees$model_display, levels=c("TyCHE_fixed_topology", "SC_fixed_topology", "TyCHE", "SC", "UCLD"))
  return(all_trees)
}

get_recall_trees <- function(simulation_id) {
  
  clones <- get_recall_clones(simulation_id)
  
  model_names <- c(
    "TyCHE_fixed_topology"="expectedOccupancy_EstTraitClockRates_EmpFreq",
    "SC_fixed_topology"="strictClock_AncestralReconstruction_EmpFreq",
    "TyCHE"="expectedOccupancy_EstTraitClockRates_EmpFreq",
    "SC"="strictClock_AncestralReconstruction_EmpFreq",
    "UCLD"="UCRelaxedClock_AncestralReconstruction_EstTraitClockRates_EmpFreq"
  )
  recall_standard_paths <- "gc_recall/"
  if (simulation_id == "sel") {
    recall_standard_paths <- paste0(recall_standard_paths, "selection")
  } else if (simulation_id == "un") {
    recall_standard_paths <- paste0(recall_standard_paths, "uniform_neutral")
  } else {
    stop("Invalid simulation argument provided. Use 'sel' or 'un'.")
  }
  recall_paths <- c(
    "TyCHE_fixed_topology"=paste0("output_7_23_dnapars/", simulation_id, "/"),
    "SC_fixed_topology"=paste0("output_7_23_dnapars/", simulation_id, "/"),
    "TyCHE"=recall_standard_paths,
    "SC"=recall_standard_paths,
    "UCLD"=recall_standard_paths
  )
  if (simulation_id == "un") {
    model_names <- c(
      "TyCHE"="expectedOccupancy_EstTraitClockRates_EmpFreq",
      "SC"="strictClock_AncestralReconstruction_EmpFreq",
      "UCLD"="UCRelaxedClock_AncestralReconstruction_EstTraitClockRates_EmpFreq"
    )
    recall_paths <- c(
      "TyCHE"=recall_standard_paths,
      "SC"=recall_standard_paths,
      "UCLD"=recall_standard_paths
    )
  }
  
  all_trees <- tibble()
  
  for (model_name in names(model_names)) {
    model <- model_names[model_name]
    beast_results_dir <- recall_paths[model_name]
    trees <- get_trees(clones, simulation_id, folder_name, scratch_path, beast_results_dir, model)
    trees$model <- model
    trees$model_display <- model_name
    all_trees <- bind_rows(all_trees, trees)
  }
  all_trees$facet_label <- "recall"
  all_trees$model_display <- factor(all_trees$model_display, levels=c("TyCHE_fixed_topology", "SC_fixed_topology", "TyCHE", "SC", "UCLD"))
  return(all_trees)
}


primary_true_trees <- get_primary_true_trees(simulation_id)
recall_true_trees <- get_recall_true_trees(simulation_id)

get_summary_stats <- function(clone_id, tree, facet_label, collapse) {
  if (facet_label == "primary") {
    true_tree <- primary_true_trees[[clone_id]]@phylo
  } else if (facet_label == "recall") {
    true_tree <- recall_true_trees[[clone_id]]@phylo
  } else {
    stop("Invalid facet_label. Use 'primary' or 'recall'.")
  }
  curr_tree <- tree
  beast_tips <- gsub("_heavy$", "", curr_tree@phylo$tip.label)
  curr_tree@phylo$tip.label <- beast_tips
  true_tips <- true_tree$tip.label
  common_tips <- intersect(beast_tips, true_tips)
  
  # Prune trees to common tips
  beast_keep <- curr_tree@phylo$tip.label[beast_tips %in% common_tips]
  true_keep <- true_tree$tip.label[true_tips %in% common_tips]
  
  curr_tree_phylo <- ape::keep.tip(curr_tree@phylo, beast_keep)
  true_pruned_phylo <- ape::keep.tip(true_tree, true_keep)
  if (collapse > -1) {
    if (collapse == 0) {
      tol <- NULL
    } else {
      tol = collapse
    }
    curr_tree_compare <- di2multi(curr_tree_phylo, tol = tol)
    true_tree_compare <- di2multi(true_pruned_phylo, tol = tol)
  } else {
    curr_tree_compare <- curr_tree_phylo
    true_tree_compare <- true_pruned_phylo
  }
  rf_dist <- tryCatch({
    dowser::calcRF(curr_tree_compare,
                   true_tree_compare)
  }, error = function(e) {
    cat("  Warning: RF calculation failed for clone", clone_id_input, "and model", model_input, ":", e$message, "\n")
    NA
  })
  percent_rf <- tryCatch({
    dowser::calcRF(curr_tree_compare,
                   true_tree_compare, normalize = TRUE)
  }, error = function(e) {
    cat("  Warning: RF calculation failed for clone", clone_id_input, "and model", model_input, ":", e$message, "\n")
    NA
  })
  curr_tree_length <- sum(curr_tree_phylo$edge.length)
  true_tree_length <- sum(true_pruned_phylo$edge.length)
  tree_length_prop_error <- abs(curr_tree_length - true_tree_length) / true_tree_length
  summary_row <- c(
    tree_length_prop_error = tree_length_prop_error,
    rf_distance = rf_dist,
    percent_rf = percent_rf
  )
  return(paste(summary_row, collapse="|"))
}


get_tree_height_prop_error <- function(parameters, facet_label) {
  tree_height <- filter(parameters, item == "TreeHeight")$mean[[1]]
  if (facet_label == "primary") {
    true_tree_height <- 200
  } else if (facet_label == "recall") {
    true_tree_height <- 1200
  } else {
    stop("Invalid facet_label. Use 'primary' or 'recall'.")
  }
  return(abs(tree_height - true_tree_height) / true_tree_height)
}

add_stats <- function(all_trees) {
  all_trees_stats <- all_trees %>% rowwise() %>% mutate(
    summary_none = list(get_summary_stats(clone_id, trees, facet_label, -1)),
    summary_3 = list(get_summary_stats(clone_id, trees, facet_label, 3)),
    summary_1 = list(get_summary_stats(clone_id, trees, facet_label, 1)),
    tree_length_prop_error = strsplit(summary_1, split="|", fixed=TRUE)[[1]][1],
    percent_rf_none = as.numeric(strsplit(summary_none, split="|", fixed=TRUE)[[1]][3]) * 100,
    percent_rf_1 = as.numeric(strsplit(summary_1, split="|", fixed=TRUE)[[1]][3]) * 100,
    percent_rf_3 = as.numeric(strsplit(summary_3, split="|", fixed=TRUE)[[1]][3]) * 100
  )
  
  all_trees_stats <- all_trees_stats %>% rowwise() %>% mutate(
    tree_height_prop_error = get_tree_height_prop_error(parameters, facet_label)
  )
  
  return(all_trees_stats)
}

if (simulation_id == "sel") {
  primary_trees <- get_primary_trees(simulation_id)
  saveRDS(primary_trees, "fixed_topology/primary_trees.rds")
  
  recall_trees <- get_recall_trees(simulation_id)
  saveRDS(recall_trees, "fixed_topology/recall_trees.rds")
  
  all_trees <- bind_rows(primary_trees, recall_trees)
  saveRDS(all_trees, "fixed_topology/all_trees.rds")

  all_trees_stats <- add_stats(all_trees)

  saveRDS(all_trees_stats, "fixed_topology/all_trees_stats.rds")

} else if (simulation_id == "un") {
  primary_trees <- get_primary_trees(simulation_id)
  saveRDS(primary_trees, "fixed_topology/un/primary_trees.rds")
  
  recall_trees <- get_recall_trees(simulation_id)
  saveRDS(recall_trees, "fixed_topology/un/recall_trees.rds")
  
  all_trees <- bind_rows(primary_trees, recall_trees)
  saveRDS(all_trees, "fixed_topology/un/all_trees.rds")

  all_trees_stats <- add_stats(all_trees)
  saveRDS(all_trees_stats, "fixed_topology/un/all_trees_stats.rds")
}

