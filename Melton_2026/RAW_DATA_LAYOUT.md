# Dataset layout

Datasets are **not** stored in this repository. Download them from the sources below, and put
them in one folder with the sub-folder names in this file.

| Source | Where to get it | Status |
|---|---|---|
| This study: MG thymus Visium, Nanopore reads, processed tables | GEO (accession added at publication) | Released when the paper is published |
| This study: bulk BCR tables `*_formatted_airr.tsv` | Zenodo (DOI added at publication) | Released when the paper is published |
| Engblom et al., Science 2023: tonsil Spatial VDJ | Zenodo, DOI [10.5281/zenodo.7961605](https://doi.org/10.5281/zenodo.7961605) (archive `SpatialVDJ_forZenodo_resubmission.zip`) | Public |
| Massoni-Badosa et al., Immunity 2024: tonsil atlas (scRNA-seq, Visium) | Zenodo, DOI [10.5281/zenodo.11355186](https://doi.org/10.5281/zenodo.11355186) (`scRNA-seq.zip`, `spatial_transcriptomics.zip`). The Seurat objects are in the Zenodo record that the page links as `records/8373756`. | Public |
| Yasumizu et al., Cell Reports 2024 (DOI [10.1016/j.celrep.2024.114677](https://doi.org/10.1016/j.celrep.2024.114677)): thymus Visium and scRNA-seq | Figshare, DOI [10.6084/m9.figshare.25052546](https://doi.org/10.6084/m9.figshare.25052546) | Public |
| IMGT germline sequences | [IMGT/GENE-DB](https://www.imgt.org/genedb/) | Public |

**How to point the scripts at the datasets:** set `RAW_DATA_DIR` in `config.sh` to that folder:

```bash
export RAW_DATA_DIR=/path/to/my/datasets
```

Each `run.sh` links `raw_data/` to this folder and checks that the files it needs are
there. It prints every missing path before it submits a job. The paths below are
relative to `RAW_DATA_DIR`.

## Germline references (IMGT)

| Path | Content |
|---|---|
| `imgt_germlines/human/vdj/imgt_human_<segment>.fasta` | Human germline V, D and J sequences from IMGT/GENE-DB, in the IgBLAST format. 17 files: IGHV, IGHD, IGHJ, IGKV, IGKJ, IGLV, IGLJ, TRAV, TRAJ, TRBV, TRBD, TRBJ, TRDV, TRDD, TRDJ, TRGV, TRGJ. |

## This study (GEO)

| Path | Content |
|---|---|
| `ont_visium_fastq/.../KH_Rage-Pool1_<110ng\|54ng\|62ng_withLIB>/<run folder>/fastq_pass/barcodeNN/*.fastq.gz` | Basecalled ONT reads of the three RAGE-seq pools (1,247 pass files). barcode12 is KH01. barcode14 is KH02. Only needed for the raw-read stage (`preprocessing_rad`). |
| `mg_thymus_visium/slice1/outs/`, `mg_thymus_visium/slice2/outs/` | MG thymus slices 1 and 2: Space Ranger `outs/` folders (count matrix and `spatial/`). |

## This study (Zenodo)

| Path | Content |
|---|---|
| `bulk_bcr/{17,45,21,25,23,33}_formatted_airr.tsv` | Bulk thymus and blood BCR AIRR tables (MG donor). |
| `bulk_bcr/41_formatted_airr.tsv` | Bulk thymus BCR AIRR table from a second donor (thy3); only for Supp 7. |

## Engblom et al. (Zenodo 10.5281/zenodo.7961605)

Take these from the `data/` folder of `SpatialVDJ_forZenodo_resubmission.zip`.

| Path | Content |
|---|---|
| `engblom_tonsil/spatial_gex/<section>/outs/` | Space Ranger output of the six tonsil sections V10T03-276_C1, 276_D1, 277_A1, 277_B1, 277_C1, 277_D1. In the archive this is `data/tonsil/5_spatial_GEX/spaceranger_output/<section>/outs/`. |
| `engblom_tonsil/vdj/Tonsil_all_alignment_customized_hit_des.tsv.gz`, `engblom_tonsil/vdj/Tonsil-descrsR1-ST-Barcode.tsv.gz` | The authors' MiXCR alignment export and barcode/UMI table. |
| `engblom_igblast_reference/` | Pre-built IgBLAST reference for the Engblom step (`bin/igblastn`, germline databases, `manifest.json`; the script checks its SHA-256). |

## Massoni-Badosa et al. (Zenodo 10.5281/zenodo.11355186)

| Path | Content |
|---|---|
| `badosa_tonsil/spatial_transcriptomics/BCLL-2-T/`, `badosa_tonsil/spatial_transcriptomics/BCLL-14-T/` | Space Ranger output of the two tonsil Visium sections. In `spatial_transcriptomics.zip`, `BCLL-2-T` is the folder `BCLLATLAS_32/tarwe1_xott6q` and `BCLL-14-T` is the folder `BCLLATLAS_51/zrt7gl_lhyyar`. Copy or link each one to the new name. |
| `badosa_tonsil/scRNA-seq/20230911_tonsil_atlas_rna_seurat_obj.rds` | Tonsil atlas scRNA-seq Seurat object. |

## Yasumizu et al. (Figshare 10.6084/m9.figshare.25052546)

| Path | Content |
|---|---|
| `yasumizu_thymus/processed/HP_1_1`, `yasumizu_thymus/processed/HP_2_1` | Thymic hyperplasia Visium sections (Space Ranger output). |
| `yasumizu_thymus/processed_scRNAseq_all_rmdoublet.h5ad` | Thymus scRNA-seq (doublets removed). |

The first-pass IgBLAST tables (`kh01/bcr.tsv.gz` etc. and the Engblom `bcr_tcr.tsv.gz`) are **made** by the
`preprocessing_rad/run.sh`. If you do not have the raw reads, skip that stage
(`SKIP_PREPROCESS=1`) and put the tables at
`preprocessing_rad/igblast_unified/{kh01,kh02}/{bcr,tcr}.tsv.gz` and
`preprocessing_rad/engblom_public/unified/bcr_tcr.tsv.gz`.
