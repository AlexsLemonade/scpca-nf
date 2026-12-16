#!/usr/bin/env python3

# This script takes an AnnData object and a reference marker gene matrix
# where genes are rows and columns are cell types
# CellAssign is run and the predictions matrix is returned


import argparse
import gc
import json
import os
import re
import sys

import anndata as adata
import numpy as np
import pandas as pd
import scvi
import torch
from scvi.external import CellAssign


def get_theta(model: CellAssign) -> np.ndarray:
    """Get the cell type proportions (theta) from a CellAssign model."""
    theta_logit = model.module.theta_logit.detach().cpu()
    return torch.softmax(theta_logit, dim=-1).numpy()


def finite_or_none(values) -> list:
    """
    Convert numeric values to a list of floats for json output.

    Non-finite values are replaced with None, as NaN and Infinity are not valid json.
    """
    return [float(value) if np.isfinite(value) else None for value in values]


parser = argparse.ArgumentParser()
parser.add_argument(
    "-i",
    "--anndata_file",
    dest="anndata_file",
    required=True,
    help="Path to HDF5 file with processed AnnData object to annotate",
)
parser.add_argument(
    "-o",
    "--output_predictions",
    dest="output_predictions",
    required=True,
    help="Path to file to save the predictions, should end in tsv",
)
parser.add_argument(
    "--output_summary",
    dest="output_summary",
    default=None,
    help=(
        "Optional path to file to save a summary of model training as json, including the number of epochs used."
        " This file is only created if a CellAssign model is trained."
    ),
)
parser.add_argument(
    "--verbose_summary",
    dest="verbose_summary",
    action="store_true",
    help=(
        "Add the validation loss for each epoch and the cell type proportions before and after training"
        " to the summary file. This has no effect unless --output_summary is provided."
    ),
)
parser.add_argument(
    "-r",
    "--reference",
    dest="reference",
    required=True,
    help="Path to marker by cell type reference file, should end in tsv",
)
parser.add_argument(
    "-s",
    "--seed",
    dest="seed",
    type=int,
    default=None,
    help="Random seed to set for scvi.",
)
parser.add_argument(
    "-t",
    "--threads",
    dest="threads",
    default=1,
    type=int,
    help="Number of threads to use when training the CellAssign model",
)
parser.add_argument(
    "-b",
    "--batch_size",
    dest="batch_size",
    default=256,
    type=int,
    help="Batch size to use when training the CellAssign model",
)
parser.add_argument(
    "-m",
    "--min_markers",
    dest="min_markers",
    default=5,
    type=int,
    help=(
        "Minimum number of marker genes a cell type must have to be included in the model."
        " Only marker genes that are present in the AnnData object are counted."
        " The `other` cell type is always retained."
    ),
)
parser.add_argument(
    "-e",
    "--max_epochs",
    dest="max_epochs",
    default=400,
    type=int,
    help=(
        "Maximum number of epochs to use when training the CellAssign model."
        " Training stops earlier if the validation loss stops improving."
    ),
)

args = parser.parse_args()

# set seed
scvi.settings.seed = args.seed

# define the number of threads to use
scvi.settings.num_threads = args.threads

# compile extension regex
file_ext = re.compile(r"\.(hdf5|h5|h5ad)$", re.IGNORECASE)

# check that input file exists, if it does exist, make sure it's an h5 file
if not os.path.exists(args.anndata_file):
    raise FileExistsError("--anndata_file file not found.")
elif not file_ext.search(args.anndata_file):
    raise ValueError(
        "--anndata_file must end in .h5ad, .hdf5, or .h5 and contain a processed AnnData object."
    )

# check that marker file exists and make sure its a tsv
if not os.path.exists(args.reference):
    raise FileExistsError("--reference file not found.")

# make sure output file path is tsv file
if not args.output_predictions.casefold().endswith(".tsv"):
    raise ValueError("--output_predictions must provide a file path ending in tsv")

# make sure summary file path is json file, if provided
if args.output_summary and not args.output_summary.casefold().endswith(".json"):
    raise ValueError("--output_summary must provide a file path ending in json")

# read in references as marker gene tables
ref_matrix = pd.read_csv(args.reference, sep="\t", index_col="ensembl_id")

# file path to annotated sce
annotated_adata = adata.read_h5ad(args.anndata_file)

# subset anndata to contain only genes in the reference file
# note that the gene names must be the rownames of the reference matrix
# first get a list of shared genes
shared_genes = sorted(set(ref_matrix.index) & set(annotated_adata.var_names))

# check that shared_genes actually has some genes
if not shared_genes:
    raise ValueError(
        "--reference does not include any genes found in the provided --anndata_file."
    )

# only run CellAssign if enough cells
# this comes before filtering the reference, since no model is run and the marker gene minimum does not apply
if annotated_adata.n_obs < 30:
    # make a predictions file that just has the barcode column
    barcodes_column = annotated_adata.obs_names.to_list()
    predictions = pd.DataFrame(barcodes_column, columns=["barcode"])
    predictions.to_csv(args.output_predictions, sep="\t", index=False)
    sys.exit(0)

# subset the reference to shared genes, so marker counts reflect the genes used by the model
ref_matrix = ref_matrix.loc[shared_genes]

# remove cell types with too few marker genes, always keeping the `other` cell type
marker_counts = ref_matrix.sum(axis=0)
removed_celltypes = [
    celltype
    for celltype, n_markers in marker_counts.items()
    if n_markers < args.min_markers and celltype != "other"
]

if removed_celltypes:
    print(
        f"Removing {len(removed_celltypes)} cell type(s) with fewer than"
        f" {args.min_markers} marker genes: {', '.join(removed_celltypes)}"
    )
    ref_matrix = ref_matrix.drop(columns=removed_celltypes)
    # remove genes that are no longer markers for any of the remaining cell types
    ref_matrix = ref_matrix.loc[ref_matrix.sum(axis=1) > 0]
    shared_genes = sorted(set(ref_matrix.index))

# check that there are still cell types with marker genes
if not (ref_matrix.columns != "other").any():
    raise ValueError(
        f"--reference does not include any cell types with at least {args.min_markers} marker genes."
    )

# create a new anndata object with only shared genes and minimal info
subset_adata = adata.AnnData(
    X=annotated_adata[:, shared_genes].X.tocsr(),
    obs=pd.DataFrame(
        index=annotated_adata.obs_names.copy(),
    ),
    var=pd.DataFrame(index=pd.Index(shared_genes)),
)

# add size factor to subset adata (calculated from full data)
lib_size = annotated_adata.X.sum(1)
subset_adata.obs["size_factor"] = lib_size / np.mean(lib_size)

# remove original annotated adata to save memory
del annotated_adata
gc.collect()

# train and assign cell types
scvi.external.CellAssign.setup_anndata(subset_adata, size_factor_key="size_factor")
model = CellAssign(subset_adata, ref_matrix)
# save the cell type proportions before training, for the verbose training summary
if args.verbose_summary:
    initial_theta = get_theta(model)
# smaller than default batch to preserve memory
# early stopping is on by default, so max_epochs is only reached if the model has not converged
model.train(
    accelerator="auto",
    devices="auto",
    batch_size=args.batch_size,
    max_epochs=args.max_epochs,
)
predictions = model.predict()
predictions["barcode"] = subset_adata.obs_names

# write out a summary of model training as json
if args.output_summary:
    trainer = model.trainer
    # validation ELBO for each epoch; this is the metric monitored for early stopping
    elbo_validation = model.history["elbo_validation"]["elbo_validation"].astype(float)
    # the early stopping reason is only set if training stopped before reaching max_epochs
    early_stopping_reason = trainer.early_stopping_callback.early_stopping_reason
    training_summary = {
        # CellAssign is part of scvi-tools, so this is the version of CellAssign that was used
        "scvi_version": scvi.__version__,
        "accelerator": type(trainer.accelerator).__name__,
        "batch_size": args.batch_size,
        "n_cells": subset_adata.n_obs,
        "n_genes": subset_adata.n_vars,
        "n_train": len(model.train_indices),
        "n_validation": len(model.validation_indices),
        "removed_celltypes": removed_celltypes,
        "epochs": trainer.current_epoch,
        "max_epochs": args.max_epochs,
        "stopped_early": early_stopping_reason is not None,
        "elbo_validation_final": finite_or_none([elbo_validation.iloc[-1]])[0],
        "elbo_validation_best": finite_or_none([elbo_validation.min()])[0],
    }
    if args.verbose_summary:
        # validation ELBO for each epoch, in order
        training_summary["elbo_validation"] = finite_or_none(elbo_validation)
        # cell type proportions (theta) before and after training, in the order of `celltype`
        training_summary["theta"] = {
            "celltype": model.cell_type_markers.columns.to_list(),
            "initial": finite_or_none(initial_theta),
            "final": finite_or_none(get_theta(model)),
        }
    with open(args.output_summary, "w") as f:
        json.dump(training_summary, f, indent=2)
        f.write("\n")

# write out predictions as tsv
predictions.to_csv(args.output_predictions, sep="\t", index=False)
