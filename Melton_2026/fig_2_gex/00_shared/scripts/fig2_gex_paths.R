# Shared paths and sample manifest for the Figure 2 GEX analysis workflow.
#
# Scripts in this workflow source this file so all step outputs land in
# the numbered workflow directories, and so every step reads ONE sample
# manifest instead of re-declaring it. Large raw inputs (Seurat objects, GC
# polygon CSVs) stay in their original project locations.

repo_dir <- Sys.getenv("SPATIAL_BCR_TCR_REPO", Sys.getenv("ANALYSIS_ROOT"))
if (!dir.exists(repo_dir)) {
  repo_dir <- Sys.getenv("ANALYSIS_ROOT")
}

project_dir <- file.path(Sys.getenv("ANALYSIS_ROOT"), "raw_data")
if (!dir.exists(project_dir)) {
  project_dir <- file.path(Sys.getenv("ANALYSIS_ROOT"), "raw_data")
}

sirup_path <- Sys.getenv("SIRUP_PATH", file.path(repo_dir, "SIRUP"))
fig2_gex_dir <- file.path(repo_dir, "fig_2_gex")

# Return the analysis output directory for a numbered step (does not create it;
# analysis steps create their own output dir via fig2_analysis_dir()).
fig2_gex_analysis_dir <- function(step) {
  file.path(fig2_gex_dir, step, "analysis")
}

# Map a sample id to its figure label. Vectorised, so it works both in
# mutate() and on a single value.
gex_sample_label <- function(sample) {
  dplyr::case_when(
    sample == "thymus_slice1" ~ "Thymus 1",
    sample == "thymus_slice2" ~ "Thymus 2",
    sample == "yasumizu_hp_1_1" ~ "Yasumizu HP_1_1",
    sample == "yasumizu_hp_2_1" ~ "Yasumizu HP_2_1",
    sample == "badosa_bcll_2_t" ~ "Badosa BCLL-2-T",
    sample == "badosa_bcll_14_t" ~ "Badosa BCLL-14-T",
    grepl("^tonsil_", sample) ~ paste("Tonsil", sub("^tonsil_", "", sample)),
    TRUE ~ sample
  )
}

# ---------------------------------------------------------------------------
# Sample manifest: one row per Visium section used in Figure 2.
#
# Columns
#   sample       stable key used across all steps and output filenames
#   label        human-readable figure label (see gex_sample_label())
#   study        source study (This study / Engblom / Yasumizu / Badosa)
#   tissue       Thymus | Tonsil
#   condition    DEG grouping: ectopic_thymus | tonsil
#   source_type  thymus | tonsil (receptor-parsing branch, mirrors fig_3)
#   is_example   TRUE for the 3 sections drawn as example spatial panels
#   is_additional TRUE for the 4 extra Yasumizu/Badosa sections (step 01)
#   object_path  processed Seurat .rds -- fig2-owned, written by step 01 and read
#                by every later step (see processed_objects_dir below)
#   polygon_path hand-drawn GC polygon vertex CSV (already exists for all 12)
#   swap_coords  swap x/y when plotting. FALSE for all sections: step-01 rebuilds
#                every object with a standard Load10X_Spatial, so coordinates are
#                already in the image's native orientation.
#   assay/layer  assay + layer used for feature/expression display (ALRA-imputed)
#   image_scale  tissue image resolution for spatial plots. "hires" for all
#                sections: step-01 loads tissue_hires_image.png as the stored
#                image, so coords must scale by the hires scalefactor.
#
# ---------------------------------------------------------------------------
gex_sample_manifest <- tibble::tribble(
  ~sample,            ~study,      ~tissue,   ~condition,        ~source_type, ~is_example, ~is_additional, ~polygon_rel,                                                                                             ~swap_coords, ~assay, ~layer, ~image_scale,
  "thymus_slice1",    "This study",     "Thymus",  "ectopic_thymus",  "thymus", TRUE,         FALSE,          "plots/gc_clonal_dominance/mg_thymus_slice1/mg_thymus_slice1_gc_polygons_vertices.csv",                    FALSE,        "alra", "data", "hires",
  "thymus_slice2",    "This study",     "Thymus",  "ectopic_thymus",  "thymus",     FALSE,       FALSE,          "plots/gc_clonal_dominance/mg_thymus_slice2/mg_thymus_slice2_gc_polygons_vertices.csv",                    FALSE,        "alra", "data", "hires",
  "tonsil_12",        "Engblom",   "Tonsil",  "tonsil",          "tonsil",     TRUE,        FALSE,          "plots/gc_clonal_dominance/engblom_tonsil_section_12/engblom_tonsil_section_12_gc_polygons_vertices_native_imagecoords.csv", FALSE, "alra", "data", "hires",
  "tonsil_16",        "Engblom",   "Tonsil",  "tonsil",          "tonsil", FALSE,      FALSE,          "plots/gc_clonal_dominance/engblom_tonsil_section_16/engblom_tonsil_section_16_gc_polygons_vertices_native_imagecoords.csv", FALSE, "alra", "data", "hires",
  "tonsil_17",        "Engblom",   "Tonsil",  "tonsil",          "tonsil", FALSE,       FALSE,          "plots/gc_clonal_dominance/engblom_tonsil_section_17/engblom_tonsil_section_17_gc_polygons_vertices_native_imagecoords.csv", FALSE, "alra", "data", "hires",
  "tonsil_21",        "Engblom",   "Tonsil",  "tonsil",          "tonsil", FALSE,        FALSE,          "plots/gc_clonal_dominance/engblom_tonsil_section_21/engblom_tonsil_section_21_gc_polygons_vertices_native_imagecoords.csv", FALSE, "alra", "data", "hires",
  "tonsil_31",        "Engblom",   "Tonsil",  "tonsil",          "tonsil",     FALSE,       FALSE,          "plots/gc_clonal_dominance/engblom_tonsil_section_31/engblom_tonsil_section_31_gc_polygons_vertices_native_imagecoords.csv", FALSE, "alra", "data", "hires",
  "tonsil_32",        "Engblom",   "Tonsil",  "tonsil",          "tonsil",     FALSE,       FALSE,          "plots/gc_clonal_dominance/engblom_tonsil_section_32/engblom_tonsil_section_32_gc_polygons_vertices_native_imagecoords.csv", FALSE, "alra", "data", "hires",
  "yasumizu_hp_1_1",  "Yasumizu",  "Thymus",  "ectopic_thymus",  "thymus",     FALSE,       TRUE,           "plots/gc_clonal_dominance/yasumizu_hp_1_1/yasumizu_hp_1_1_gc_polygons_vertices.csv",                      FALSE,        "alra", "data", "hires",
  "yasumizu_hp_2_1",  "Yasumizu",  "Thymus",  "ectopic_thymus",  "thymus",     FALSE,       TRUE,           "plots/gc_clonal_dominance/yasumizu_hp_2_1/yasumizu_hp_2_1_gc_polygons_vertices.csv",                      FALSE,        "alra", "data", "hires",
  "badosa_bcll_2_t",  "Badosa",    "Tonsil",  "tonsil",          "tonsil",     FALSE,       TRUE,           "plots/gc_clonal_dominance/badosa_bcll_2_t/badosa_bcll_2_t_gc_polygons_vertices.csv",                  FALSE,        "alra", "data", "hires",
  "badosa_bcll_14_t", "Badosa",    "Tonsil",  "tonsil",          "tonsil",     FALSE,       TRUE,           "plots/gc_clonal_dominance/badosa_bcll_14_t/badosa_bcll_14_t_gc_polygons_vertices.csv",                FALSE,        "alra", "data", "hires"
)

# fig2-owned home for ALL processed Seurat objects and GC polygon CSVs that the
# object-build step (01_build_objects) consumes, so the figure owns its processed
# data. Run step 01 to populate this before running later steps.
processed_objects_dir <- file.path(fig2_gex_dir, "00_processing", "objects")
gc_polygon_dir <- file.path(fig2_gex_dir, "01_build_objects", "inputs", "gc_polygons")
cell2location_dir <- file.path(fig2_gex_dir, "02_deconvolution", "analysis", "cell2location_analysis")

# object_path is fig2-owned (one .rds per sample). polygon_rel is resolved under the fig2
# GC-polygon dir, stripping its "plots/gc_clonal_dominance/" prefix.
gex_sample_manifest$object_path <- file.path(
  processed_objects_dir, paste0(gex_sample_manifest$sample, "_processed_seurat.rds")
)
gex_sample_manifest$polygon_path <- file.path(
  gc_polygon_dir, sub("^plots/gc_clonal_dominance/", "", gex_sample_manifest$polygon_rel)
)
gex_sample_manifest$label <- gex_sample_label(gex_sample_manifest$sample)

# Per-step output directories.
processing_dir <- fig2_gex_analysis_dir("01_processing")
polygon_dir <- fig2_gex_analysis_dir("02_polygons")
deconvolution_dir <- fig2_gex_analysis_dir("02_deconvolution")
pseudobulk_dir <- fig2_gex_analysis_dir("03_pseudobulk_deg_gsea")
spatial_autocorrelation_dir <- fig2_gex_analysis_dir("supp_04_spatial_autocorrelation")
polygon_summaries_dir <- fig2_gex_analysis_dir("04_polygon_summaries")
subfigure_dir <- file.path(fig2_gex_dir, "subfigures")
dir.create(subfigure_dir, recursive = TRUE, showWarnings = FALSE)

# ---------------------------------------------------------------------------
# Figure 2 shared constants: key marker genes + cell-type palette.
# ---------------------------------------------------------------------------

# Marker genes used by the GEX maps (panel a), in-polygon GEX bars (panel f),
# and per-polygon Moran's I (panel g): B, GC/SHM, T, T-helper, Tfh.
key_marker_genes <- c("MS4A1", "AICDA", "CD3E", "CD4", "PDCD1")

# The type-I interferon signature is the full MSigDB hallmark IFN-alpha set,
# defined as hallmark_ifna below.

# Full MSigDB HALLMARK_INTERFERON_ALPHA_RESPONSE set (Liberzon et al., Cell Syst.
# 2015; 97 genes). The citable type-I IFN gene set: panel-f highlight and the
# supplementary Hallmark IFN score.
hallmark_ifna <- c(
  "ADAR","B2M","BATF2","BST2","C1S","CASP1","CASP8","CCRL2","CD47","CD74","CMPK2","CNP","CSF1",
  "CXCL10","CXCL11","DDX60","DHX58","EIF2AK2","ELF1","EPSTI1","FAM125A","FAM46A","FTSJD2","GBP2","GBP4","GMPR",
  "HERC6","HLA-C","IFI27","IFI30","IFI35","IFI44","IFI44L","IFIH1","IFIT2","IFIT3","IFITM1","IFITM2","IFITM3",
  "IL15","IL4R","IL7","IRF1","IRF2","IRF7","IRF9","ISG15","ISG20","LAMP3","LAP3","LGALS3BP","LPAR6","LY6E","MOV10",
  "MX1","NCOA7","NMI","NUB1","OAS1","OASL","OGFR","PARP12","PARP14","PARP9","PLSCR1","PNPT1","PRIC285","PROCR",
  "PSMA3","PSMB8","PSMB9","PSME1","PSME2","RIPK2","RNF31","RSAD2","RTP4","SAMD9","SAMD9L","SELL","SLC25A28",
  "SP110","STAT2","TAP1","TDRD7","TMEM140","TRAFD1","TRIM14","TRIM21","TRIM25","TRIM26","TRIM5","TXNIP","UBA7",
  "UBE2L6","USP18","WARS")

# CD74 and CD1C (panel j) -- two individual genes, deliberately NOT labelled as
# an "antigen-presentation module" (it is only two genes). Both are reduced in
# ectopic thymic GCs vs tonsil, consistent with the reduced B-cell antigen
# presentation that Yan et al. (Sci Adv 2026, aec3842) reported in MG-thymus
# class-switched B cells: CD74 (invariant chain; our strongest hit, padj
# 1.6e-29) and CD1C (lipid-antigen presentation). We avoid a broad MHC-II module
# because at the bulk-per-GC level the HLA class-II genes are dominated by the
# thymic medullary niche (mTECs/DCs) and run the opposite way. Per-gene, like k.
cd74_cd1c_genes <- c("CD74", "CD1C")

# ADAM28-ITGA4 tissue-remodeling / adhesion axis (panel k). Yan et al. found
# ADAM28 overproduced by Switch B cells (ADAM28-ITGA4 interaction) in MG thymus;
# both genes are among our strongest hits toward the ectopic thymic GC
# (ITGA4 padj 4.4e-27, ADAM28 padj 2e-15). Per-polygon mean expression, tonsil
# vs thymus, like panel f.
adam28_itga4_genes <- c("ADAM28", "ITGA4")

# The 15 cell2location cell types, in a fixed lineage order (B -> T -> innate
# -> stromal -> other). Used for stable ordering of pies and stacked bars.
celltype_order <- c(
  "GC B", "Naive/activated B", "Memory B", "Plasma/ASC",
  "Conventional CD4", "Tfh", "Treg/Tfr", "CD8/cytotoxic T", "Developing T",
  "NK/ILC", "Myeloid/APC",
  "FDC", "cTEC", "mTEC", "Other stromal/vascular"
)

# Lineage-grouped palette: B lineage = blues, T lineage = greens, innate =
# purple/brown, FDC = magenta, TEC = oranges, other = grey. Grouped by hue so
# the composition is "followable" by lineage; the three story-critical types
# (GC B, Tfh, FDC) are made maximally cross-distinct. NOTE: 15 categories cannot
# all be CVD-distinct (validated) -- readability relies on the legend + the
# fixed lineage ordering (secondary encoding), so keep both wherever this is used.
celltype_palette <- c(
  "GC B"                   = "#08519C",
  "Naive/activated B"      = "#4292C6",
  "Memory B"               = "#9ECAE1",
  "Plasma/ASC"             = "#6BAED6",
  "Conventional CD4"       = "#238B45",
  "Tfh"                    = "#41AB5D",
  "Treg/Tfr"               = "#A1D99B",
  "CD8/cytotoxic T"        = "#005A32",
  "Developing T"           = "#C7E9C0",
  "NK/ILC"                 = "#6A3D9A",
  "Myeloid/APC"            = "#B15928",
  "FDC"                    = "#E7298A",
  "cTEC"                   = "#FDBF6F",
  "mTEC"                   = "#EC7014",
  "Other stromal/vascular" = "#737373"
)

# Fold cTEC + mTEC + Myeloid/APC into the existing "Other stromal/vascular",
# relabeled "Other" (panel c only). Returns a character vector of relabeled
# cell types, given a vector of original labels.
collapse_other <- function(celltype) {
  ifelse(
    celltype %in% c("cTEC", "mTEC", "Myeloid/APC", "Other stromal/vascular"),
    "Other",
    celltype
  )
}

# Palette + fixed order for the collapsed (panel c) view.
celltype_order_collapsed <- c(setdiff(celltype_order, c("cTEC", "mTEC", "Myeloid/APC", "Other stromal/vascular")), "Other")
celltype_palette_collapsed <- c(celltype_palette[celltype_order_collapsed[celltype_order_collapsed != "Other"]], Other = "#737373")
