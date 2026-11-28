# Software versions

Versions of all software used for the analysis in this directory.

## Package
| Software | Version |
|---|---|
| R | 4.5.3 |
| SIRUP | 0.0.0.9001 (equivalent to SIRUP v1.0.0) |

## Spatial / single-cell (R)
| Package | Version | Role |
|---|---|---|
| Seurat | 5.5.1 | spatial object handling, normalization, clustering |
| SeuratObject | 5.4.0 | |
| SeuratWrappers | 0.4.0 | `RunALRA` — ALRA imputation (display only) |

## Differential expression & gene-set enrichment (R)
| Package | Version | Role |
|---|---|---|
| edgeR | 4.8.2 | TMM normalization |
| limma | 3.66.0 | limma-voom + duplicateCorrelation DEG |
| statmod | 1.5.2 | |
| fgsea | 1.36.2 | Reactome GSEA |
| reactome.db | 1.95.0 | Reactome pathways |
| AnnotationDbi | 1.72.0 | gene-ID mapping |
| org.Hs.eg.db | 3.22.0 | human gene annotation |

## Spatial statistics & composition (R)
| Package | Version | Role |
|---|---|---|
| spdep | 1.4.2 | Moran's I, Lee's L |
| vegan | 2.7.5 | PERMANOVA (adonis2) |
| UCell | 2.14.0 | gene-set (type-I IFN) scoring |

## AIRR / BCR clones — Immcantation (R)
| Package | Version |
|---|---|
| scoper | 1.5.0 |
| shazam | 1.4.0 |
| dowser | 2.5.2 |
| alakazam | 1.5.0 |
| airr | 2.0.0 |

## Data handling & plotting (R)
| Package | Version |
|---|---|
| data.table | 1.18.4 |
| dplyr | 1.2.1 |
| ggplot2 | 4.0.3 |
| cowplot | 1.2.0 |
| patchwork | 1.3.2 |
| ggpubr | 1.0.0 |
| scatterpie | 0.2.6 |
| ggh4x | 0.3.1 |
| ggrepel | 0.9.8 |
| scales | 1.4.0 |
| Matrix | 1.7-4 |

## Cell-type deconvolution — cell2location environment (Python)
| Package | Version |
|---|---|
| cell2location | 0.1.5 |
| scvi-tools | 1.3.3 |
| torch | 2.13.0 |
| anndata | 0.11.4 |
| scanpy | 1.11.5 |
| numpy | 2.2.6 |
| scipy | 1.15.3 |
| pandas | 2.3.3 |
| jax | 0.6.2 |
| numpyro | 0.19.0 |
