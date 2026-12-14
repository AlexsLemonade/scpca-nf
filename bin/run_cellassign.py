#!/usr/bin/env python3

# This script takes an AnnData object and a reference marker gene matrix
# where genes are rows and columns are cell types
# CellAssign is run and the predictions matrix is returned


import argparse
import gc
import os
import re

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


def get_history_table(history: dict[str, pd.DataFrame]) -> pd.DataFrame:
    """
    Convert the training history of a model to a single long-format table.

    The history is a dictionary of data frames, one per metric,
    each indexed by either epoch or step.
    """
    columns = ["metric", "index_type", "index", "value"]
    metric_tables = [
        pd.DataFrame(
            {
                "metric": str(column),
                "index_type": metric_df.index.name or "step",
                "index": metric_df.index.to_numpy(),
                "value": metric_df[column].to_numpy(),
            }
        )
        for metric_df in history.values()
        for column in metric_df.columns
    ]
    if not metric_tables:
        return pd.DataFrame(columns=columns)
    return pd.concat(metric_tables, ignore_index=True)[columns]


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
    "-r",
    "--reference",
    dest="reference",
    required=True,
    help="Path to marker by cell type reference file, should end in tsv",
)
parser.add_argument(
    "--output_history",
    dest="output_history",
    default=None,
    help="Optional path to save the training history, should end in tsv."
    " No file is created if CellAssign is not run.",
)
parser.add_argument(
    "--output_parameters",
    dest="output_parameters",
    default=None,
    help="Optional path to save the initial and final cell type proportions, should end in tsv."
    " No file is created if CellAssign is not run.",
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

# make sure optional output file paths are tsv files
for arg_name in ["output_history", "output_parameters"]:
    arg_value = getattr(args, arg_name)
    if arg_value and not arg_value.casefold().endswith(".tsv"):
        raise ValueError(f"--{arg_name} must provide a file path ending in tsv")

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

# only run CellAssign if enough cells
if subset_adata.n_obs < 30:
    # make a predictions file that just has the barcode column
    barcodes_column = subset_adata.obs_names.to_list()
    predictions = pd.DataFrame(barcodes_column, columns=["barcode"])
else:
    # train and assign cell types
    scvi.external.CellAssign.setup_anndata(subset_adata, size_factor_key="size_factor")
    model = CellAssign(subset_adata, ref_matrix)
    # save the cell type proportions before training
    initial_theta = get_theta(model)
    # smaller than default batch to preserve memory
    model.train(accelerator="auto", devices="auto", batch_size=args.batch_size)
    predictions = model.predict()
    predictions["barcode"] = subset_adata.obs_names

    # write out the training history
    if args.output_history:
        get_history_table(model.history).to_csv(
            args.output_history, sep="\t", index=False
        )

    # write out the cell type proportions before and after training
    if args.output_parameters:
        pd.DataFrame(
            {
                "celltype": model.cell_type_markers.columns,
                "initial_theta": initial_theta,
                "final_theta": get_theta(model),
            }
        ).to_csv(args.output_parameters, sep="\t", index=False)


# write out predictions as tsv
predictions.to_csv(args.output_predictions, sep="\t", index=False)
