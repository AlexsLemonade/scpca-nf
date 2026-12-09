#!/usr/bin/env python3

# This script takes a processed AnnData file as exported by scpca-nf,
# with normalized counts in `X` and raw counts in `raw.X`,
# and creates a minimal AnnData file with the raw counts as `X`.
# The output is suitable for use as input to `run_cellassign.py`.

import argparse

import anndata
import pandas as pd

parser = argparse.ArgumentParser()
parser.add_argument(
    "-i",
    "--anndata_file",
    dest="anndata_file",
    required=True,
    help="Path to HDF5 file with a processed AnnData object, including raw counts",
)
parser.add_argument(
    "-o",
    "--output_file",
    dest="output_file",
    required=True,
    help="Path to the output HDF5 file with raw counts as the main matrix",
)
args = parser.parse_args()

adata = anndata.read_h5ad(args.anndata_file)

if adata.raw is None:
    raise ValueError("No raw counts were found in the --anndata_file object.")

# create a new object with only the raw counts and the cell and gene names
counts_adata = anndata.AnnData(
    X=adata.raw.X,
    obs=pd.DataFrame(index=adata.obs_names.copy()),
    var=pd.DataFrame(index=adata.raw.var_names.copy()),
)

counts_adata.write_h5ad(args.output_file)
