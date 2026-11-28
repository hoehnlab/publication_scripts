import os
from pathlib import Path

import anndata as ad
import h5py
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import rich.pretty
import scanpy as sc
import scipy.sparse as sp
import torch

from cell2location.models import RegressionModel
from cell2location.utils.filtering import filter_genes


BASE = Path(os.environ["ANALYSIS_ROOT"], "raw_data")
YASUMIZU = BASE / "yasumizu_thymus/processed_scRNAseq_all_rmdoublet.h5ad"
INPUTS = Path(os.environ["ANALYSIS_ROOT"]) / "fig_2_gex/02_deconvolution/analysis/cell2location_analysis/inputs"
BADOSA = INPUTS / "badosa_tonsil_reference"
OUT = Path(os.environ["ANALYSIS_ROOT"]) / "fig_2_gex/02_deconvolution/analysis/cell2location_analysis/reference_signatures"
OUT.mkdir(parents=True, exist_ok=True)

np.random.seed(20260718)
torch.manual_seed(20260718)


def looks_like_counts(x):
    values = x.data if sp.issparse(x) else np.asarray(x).ravel()
    if values.size == 0:
        return True
    values = values[: min(values.size, 1_000_000)]
    return bool(np.isfinite(values).all() and (values >= 0).all()
                and np.allclose(values, np.rint(values), atol=1e-6))


def use_raw_counts(adata, name):
    if "counts" in adata.layers and looks_like_counts(adata.layers["counts"]):
        adata.X = adata.layers["counts"]
        print(f"{name}: using layers['counts']")
    elif looks_like_counts(adata.X):
        print(f"{name}: using X")
    elif adata.raw is not None and looks_like_counts(adata.raw.X):
        adata = adata.raw.to_adata()
        print(f"{name}: using raw.X")
    else:
        raise ValueError(f"Could not identify integer raw counts for {name}")
    return adata


def use_gene_symbols(adata, name):
    if np.mean(pd.Index(adata.var_names).str.startswith("ENSG")) < 0.5:
        return adata
    for column in ("gene_symbol", "gene_symbols", "symbol", "feature_name"):
        if column in adata.var and adata.var[column].notna().mean() > 0.9:
            adata.var_names = adata.var[column].astype(str)
            print(f"{name}: using {column} as gene names")
            return adata
    raise ValueError(f"{name} uses Ensembl IDs and has no usable gene-symbol column")


def map_yasumizu_label(label):
    label = str(label)
    if label == "B_GC":
        return "GC B"
    if label == "B_Naive":
        return "Naive/activated B"
    if label in {"B_USM", "B_SM"}:
        return "Memory B"
    if label == "ASC":
        return "Plasma/ASC"
    if label.startswith("CD4_Tfh"):
        return "Tfh"
    if label.startswith("Treg") or label.startswith("Tfr"):
        return "Treg/Tfr"
    if label.startswith("CD4_"):
        return "Conventional CD4"
    if label.startswith("CD8_"):
        return "CD8/cytotoxic T"
    if label.startswith("NK") or label.startswith("ILC"):
        return "NK/ILC"
    if label in {"DN", "DP", "CyclingDNDP"}:
        return "Developing T"
    if (label.startswith(("Macrophage", "Monocyte", "cDC", "pDC", "migDC"))
            or label in {"DC", "Dendritic"}):
        return "Myeloid/APC"
    if label.startswith("cTEC"):
        return "cTEC"
    if label.startswith("mTEC") or label.startswith("nmTEC"):
        return "mTEC"
    if label.startswith(("Fibroblast", "Endothelial", "VSMC", "Mesothelial")):
        return "Other stromal/vascular"
    return None


def compact_adata(adata, obs_columns, prefix):
    keep = ~adata.var_names.duplicated()
    obs = adata.obs.loc[:, obs_columns].copy()
    obs.index = prefix + obs.index.astype(str)
    if keep.all():
        matrix = adata.X
        genes = adata.var_names
    else:
        matrix = adata[:, keep].X.copy()
        genes = adata.var_names[keep]
    var = pd.DataFrame(index=genes.astype(str))
    return ad.AnnData(X=matrix, obs=obs, var=var)


def read_sparse_bundle(prefix):
    genes = Path(f"{prefix}_genes.txt").read_text().splitlines()
    barcodes = Path(f"{prefix}_barcodes.txt").read_text().splitlines()
    obs = pd.read_csv(f"{prefix}_metadata.tsv", sep="\t", dtype=str)
    if obs["cell"].tolist() != barcodes:
        raise ValueError("Badosa metadata rows and count-matrix barcodes do not match")
    obs.index = pd.Index(barcodes)
    var = pd.DataFrame(index=pd.Index(genes))
    with h5py.File(f"{prefix}_counts.h5", "r") as handle:
        matrix = sp.csc_matrix(
            (handle["x"][:], handle["i"][:], handle["p"][:]),
            shape=tuple(handle["dim"][:]),
        ).T.tocsr()
    return ad.AnnData(X=matrix, obs=obs, var=var)


print("Loading Yasumizu/Xin thymus atlas")
yas = sc.read_h5ad(YASUMIZU)
yas = use_raw_counts(yas, "Yasumizu")
yas = use_gene_symbols(yas, "Yasumizu")
if "cluster_L2" not in yas.obs or "sample" not in yas.obs:
    raise KeyError("Yasumizu reference requires obs columns 'cluster_L2' and 'sample'")

yas.obs["celltype"] = yas.obs["cluster_L2"].map(map_yasumizu_label)
unmapped = sorted(yas.obs.loc[yas.obs["celltype"].isna(), "cluster_L2"].astype(str).unique())
if unmapped:
    raise ValueError("Unmapped Yasumizu cluster_L2 labels: " + ", ".join(unmapped))
yas.obs["reference_sample"] = "Yasumizu_" + yas.obs["sample"].astype(str)
yas.obs["reference_dataset"] = "Yasumizu_Xin_thymus"

yas = compact_adata(
    yas,
    ["reference_sample", "reference_dataset", "celltype", "sample", "cluster_L2"],
    "YAS_",
)

print("Loading converted Badosa tonsil atlas")
bad = read_sparse_bundle(BADOSA)
bad = use_raw_counts(bad, "Badosa")
bad = use_gene_symbols(bad, "Badosa")
badosa_h5ad = INPUTS / "badosa_tonsil_reference.h5ad"
if not badosa_h5ad.exists():
    bad.write_h5ad(badosa_h5ad, compression="gzip")
bad = compact_adata(
    bad,
    ["reference_sample", "reference_dataset", "celltype", "donor_id",
     "annotation_level_1", "annotation_20230508"],
    "BAD_",
)

adata = ad.concat(
    {"Yasumizu_Xin_thymus": yas, "Badosa_tonsil": bad},
    join="inner",
    merge="same",
    label="source",
    index_unique=None,
)
adata.obs["reference_sample"] = adata.obs["reference_sample"].astype(str).astype("category")
adata.obs["celltype"] = adata.obs["celltype"].astype(str).astype("category")
adata.obs["reference_dataset"] = adata.obs["reference_dataset"].astype(str).astype("category")
adata = adata[:, ~adata.var_names.str.upper().str.startswith("MT-")].copy()

counts = (adata.obs.groupby(["reference_dataset", "reference_sample", "celltype"],
                            observed=True).size().rename("n_cells").reset_index())
counts.to_csv(OUT / "combined_reference_cell_counts.csv", index=False)
pd.DataFrame({"celltype": adata.obs["celltype"].cat.categories}).to_csv(
    OUT / "celltype_labels.csv", index=False
)
print(adata)
print(counts.groupby(["reference_dataset", "celltype"], observed=True)["n_cells"].sum())

# Same permissive gene filtering used in the official Cell2location tutorial.
selected_genes = filter_genes(
    adata,
    cell_count_cutoff=5,
    cell_percentage_cutoff2=0.03,
    nonz_mean_cutoff=1.12,
)
adata = adata[:, selected_genes].copy()
print(f"Reference model: {adata.n_obs:,} cells and {adata.n_vars:,} genes")

RegressionModel.setup_anndata(
    adata=adata,
    batch_key="reference_sample",
    labels_key="celltype",
)
model = RegressionModel(adata)
model.view_anndata_setup()
model.train(
    max_epochs=250,
    accelerator="gpu",
    device=1,
    default_root_dir=str(OUT / "lightning"),
)

# Save the fitted model before posterior sampling so the two-hour fit is
# recoverable even if export encounters an environment-specific error.
model.save(OUT / "model", overwrite=True)

model.plot_history(20)
plt.savefig(OUT / "reference_training_history.pdf", bbox_inches="tight")
plt.close()

adata = model.export_posterior(
    adata,
    sample_kwargs={"num_samples": 1000, "batch_size": 2500,
                   "accelerator": "gpu", "device": 1},
)
adata.write_h5ad(OUT / "combined_reference_posterior.h5ad", compression="gzip")

factor_names = list(model.factor_names_)
if "means_per_cluster_mu_fg" in adata.varm:
    signature_values = np.asarray(adata.varm["means_per_cluster_mu_fg"])
    signatures = pd.DataFrame(
        signature_values,
        index=adata.var_names,
        columns=factor_names,
    )
else:
    signatures = adata.var[[f"means_per_cluster_mu_fg_{name}" for name in factor_names]].copy()
    signatures.columns = factor_names
signature_values = signatures.to_numpy()
if signature_values.shape != (adata.n_vars, len(factor_names)):
    raise ValueError(f"Unexpected signature matrix shape: {signature_values.shape}")
if not np.isfinite(signature_values).all():
    raise ValueError("Reference signatures contain non-finite values")
if (signature_values < 0).any():
    raise ValueError("Reference signatures contain negative values")
if (signature_values.sum(axis=0) <= 0).any():
    raise ValueError("One or more reference cell types have zero total expression")
signatures.index.name = "gene"
signatures.to_csv(OUT / "celltype_expression_signatures.csv")
print("Saved reference signatures to", OUT)
