import os
from pathlib import Path
import shutil

import anndata as ad
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import rich.pretty
import scanpy as sc
import scipy.sparse as sp
from scipy.io import mmread
import torch

from cell2location.models import Cell2location


C2L = Path(os.environ["ANALYSIS_ROOT"], "fig_2_gex/02_deconvolution/analysis/cell2location_analysis")
INPUTS = C2L / "inputs"
REFERENCE = C2L / "reference_signatures/celltype_expression_signatures.csv"
RESULTS = C2L / "results"
RESULTS.mkdir(parents=True, exist_ok=True)
RESULTS_ARCHIVE = C2L / "archive/pre_tissue_coordinate_filter"

SAMPLES = {
    "yasumizu_hp_1_1": INPUTS / "yasumizu_hp_1_1",
    "yasumizu_hp_2_1": INPUTS / "yasumizu_hp_2_1",
    "badosa_bcll_2_t": INPUTS / "badosa_bcll_2_t",
    "badosa_bcll_14_t": INPUTS / "badosa_bcll_14_t",
    "thymus_slice1": INPUTS / "thymus_slice1",
    "thymus_slice2": INPUTS / "thymus_slice2",
    "tonsil_12": INPUTS / "tonsil_12",
    "tonsil_16": INPUTS / "tonsil_16",
    "tonsil_17": INPUTS / "tonsil_17",
    "tonsil_21": INPUTS / "tonsil_21",
    "tonsil_31": INPUTS / "tonsil_31",
    "tonsil_32": INPUTS / "tonsil_32",
}

np.random.seed(20260718)
torch.manual_seed(20260718)
if not torch.cuda.is_available():
    raise RuntimeError("This job requested a GPU, but PyTorch cannot see CUDA")


def looks_like_counts(x):
    values = x.data if sp.issparse(x) else np.asarray(x).ravel()
    if values.size == 0:
        return True
    values = values[: min(values.size, 1_000_000)]
    return bool(np.isfinite(values).all() and (values >= 0).all()
                and np.allclose(values, np.rint(values), atol=1e-6))


def save_matrix(frame, filename):
    frame = frame.copy()
    frame.index.name = "barcode"
    frame.to_csv(filename)


def abundance_frame(value, index, factor_names, name):
    values = np.asarray(value)
    expected_shape = (len(index), len(factor_names))
    if values.shape != expected_shape:
        raise ValueError(f"{name} has shape {values.shape}; expected {expected_shape}")
    if not np.isfinite(values).all():
        raise ValueError(f"{name} contains non-finite values")
    if (values < 0).any():
        raise ValueError(f"{name} contains negative values")
    return pd.DataFrame(values, index=index, columns=factor_names)


def read_sparse_bundle(prefix, sample_name):
    genes = Path(f"{prefix}_genes.txt").read_text().splitlines()
    barcodes = Path(f"{prefix}_barcodes.txt").read_text().splitlines()
    obs = pd.read_csv(f"{prefix}_metadata.tsv", sep="\t", dtype=str)
    if obs["barcode"].tolist() != barcodes:
        raise ValueError(f"{sample_name} metadata rows and count-matrix barcodes do not match")
    obs.index = pd.Index(barcodes)
    var = pd.DataFrame(index=pd.Index(genes))
    matrix = mmread(f"{prefix}_counts.mtx").T.tocsr()
    return ad.AnnData(X=matrix, obs=obs, var=var)


signatures = pd.read_csv(REFERENCE, index_col="gene")
signature_values = signatures.to_numpy()
if not np.issubdtype(signature_values.dtype, np.number):
    raise ValueError("Reference signatures are not numeric")
if not np.isfinite(signature_values).all():
    raise ValueError("Reference signatures contain non-finite values")
if (signature_values < 0).any():
    raise ValueError("Reference signatures contain negative values")
if (signature_values.sum(axis=0) <= 0).any():
    raise ValueError("One or more reference cell types have zero total expression")
print("Loaded signatures:", signatures.shape)

for sample_name, input_path in SAMPLES.items():
    out = RESULTS / sample_name
    out.mkdir(parents=True, exist_ok=True)
    # Resume: skip samples already fully mapped (proportions written). Lets a
    # rerun after a wall-time timeout finish only the remaining sections.
    if (out / "cell2location_proportions.csv").exists():
        print(f"\nSkipping {sample_name} (cell2location_proportions.csv exists)")
        continue
    print(f"\nFitting {sample_name}")
    posterior_path = out / "cell2location_posterior.h5ad"

    adata = read_sparse_bundle(input_path, sample_name)
    if not looks_like_counts(adata.X):
        raise ValueError(f"{sample_name} X is not integer raw counts")
    if adata.obs_names.duplicated().any():
        raise ValueError(f"{sample_name} has duplicated spot barcodes")
    adata.obs["sample"] = sample_name
    adata.obs["sample"] = adata.obs["sample"].astype("category")

    shared = signatures.index.intersection(adata.var_names, sort=False)
    if len(shared) < 3000:
        raise ValueError(f"Only {len(shared)} shared genes for {sample_name}")
    adata = adata[:, shared].copy()
    sample_signatures = signatures.loc[shared].copy()
    print(f"{adata.n_obs:,} spots, {adata.n_vars:,} shared genes")

    expected_barcodes = Path(f"{INPUTS / sample_name}_barcodes.txt").read_text().splitlines()
    reuse_posterior = False
    if posterior_path.exists():
        saved_adata = sc.read_h5ad(posterior_path)
        if saved_adata.obs_names.tolist() == expected_barcodes:
            print("Reusing saved posterior", posterior_path)
            adata = saved_adata
            reuse_posterior = True
        else:
            archive_out = RESULTS_ARCHIVE / sample_name
            if archive_out.exists():
                raise FileExistsError(
                    f"{sample_name}: barcode-mismatched result needs archiving, but {archive_out} exists"
                )
            RESULTS_ARCHIVE.mkdir(parents=True, exist_ok=True)
            print(
                f"Archiving {sample_name} result with {saved_adata.n_obs:,} locations; "
                f"the coordinate-filtered input has {len(expected_barcodes):,}"
            )
            del saved_adata
            shutil.move(str(out), str(archive_out))
            out.mkdir(parents=True, exist_ok=True)
            posterior_path = out / "cell2location_posterior.h5ad"

    if not reuse_posterior:
        Cell2location.setup_anndata(adata=adata, batch_key="sample")
        model = Cell2location(
            adata,
            cell_state_df=sample_signatures,
            N_cells_per_location=30,
            detection_alpha=20,
        )
        model.view_anndata_setup()
        model.train(
            max_epochs=30000,
            batch_size=None,
            train_size=1,
            accelerator="gpu",
            device=1,
            default_root_dir=str(out / "lightning"),
        )

        model.save(out / "model", overwrite=True)

        model.plot_history(1000)
        plt.savefig(out / "training_history.pdf", bbox_inches="tight")
        plt.close()

        adata = model.export_posterior(
            adata,
            sample_kwargs={"num_samples": 1000, "batch_size": adata.n_obs,
                           "accelerator": "gpu", "device": 1},
        )
        adata.write_h5ad(posterior_path, compression="gzip")

    factor_names = list(adata.uns["mod"]["factor_names"])
    if factor_names != signatures.columns.tolist():
        raise ValueError(f"{sample_name}: posterior factor names do not match the approved labels")
    means = abundance_frame(
        adata.obsm["means_cell_abundance_w_sf"],
        adata.obs_names,
        factor_names,
        f"{sample_name} posterior mean abundance",
    )
    q05 = abundance_frame(
        adata.obsm["q05_cell_abundance_w_sf"],
        adata.obs_names,
        factor_names,
        f"{sample_name} posterior q05 abundance",
    )

    total_abundance = means.sum(axis=1)
    if (total_abundance <= 0).any():
        raise ValueError(f"{sample_name}: one or more spots have zero total abundance")
    proportions = means.div(total_abundance, axis=0)
    save_matrix(means, out / "cell2location_abundance.csv")
    save_matrix(q05, out / "cell2location_abundance_q05.csv")
    save_matrix(proportions, out / "cell2location_proportions.csv")
    proportions.rename_axis("barcode").reset_index().melt(
        id_vars="barcode", var_name="celltype", value_name="proportion"
    ).to_csv(out / "cell2location_proportions_long.csv", index=False)

    expected = set(Path(f"{INPUTS / sample_name}_barcodes.txt").read_text().splitlines())
    observed = set(proportions.index)
    if expected != observed:
        raise ValueError(
            f"Barcode mismatch for {sample_name}: "
            f"{len(expected - observed)} missing and {len(observed - expected)} extra"
        )
    print("Saved results to", out)

print("Finished all spatial datasets")
