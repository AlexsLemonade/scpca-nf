# CellAssign version comparison

2026-12-17

This directory holds a workflow for comparing the cell types assigned by [`CellAssign`](https://docs.scvi-tools.org/en/stable/user_guide/models/cellassign.html) with different versions of the `scvi-tools` container image and different parameters.

## Purpose

Recent updates to `scpca-nf` changed how we run `CellAssign`, moving to using a container image with `scvi-tools` and more recent versions.
This allowed us to move from the old version in the `scpcatools-scvi` image, which only runs on a CPU, to an image built in this repository that can also use a GPU.
When we went to look at how this changed the results, we saw large variation from some of our previous assignments, so we wanted to understand how much of that variation was due to the change in the image and how much was due to other factors.
Ideally, we would like the cell type assignments to be relatively stable across versions and seeds.

The workflow is used to answer the following questions:

- Do different versions of the image give the same cell type assignments?
- Do runs on a CPU and on a GPU give the same cell type assignments?
- How much do the assignments change between replicate runs that differ only by the random seed?
- Does requiring a minimum number of marker genes for each cell type make the assignments more consistent?
- Does a higher limit on the number of training epochs make the assignments more consistent?

All runs are also compared to an existing set of `CellAssign` results, called the reference.
The reference is a single previous run from the main workflow, and one run of the random seed.
It is not a real source of truth, so agreement with the reference shows how much the assignments would change, not which assignments are better.

## Files

| File | Contents |
| --- | --- |
| `compare-cellassign.nf` | The workflow |
| `compare_cellassign.config` | Parameters for the workflow, including the versions and parameter values to compare |
| `cellassign-version-comparison.rmd` | The report template, which is rendered once for all runs |
| `bin` | A link to the main `bin` directory, so that its scripts are available to the workflow |
| `results/reports` | Rendered reports; other files in `results` are not tracked in git |

## Comparisons

`CellAssign` is run with `bin/run_cellassign.py` for each selected library, using the published `_processed_rna.h5ad` file as input and the same marker gene reference as the main workflow.

The versions are defined by `cellassign_versions` in `compare_cellassign.config`.
The `scvi-tools` versions in this table are the versions recorded by `scvi.__version__` in the `cellassign_training.json` files from runs of this workflow.

| Version label | Container image | `scvi-tools` version | CPU or GPU | Starting batch size | Maximum epochs |
| --- | --- | --- | --- | --- | --- |
| `scpcatools-scvi` | `ghcr.io/alexslemonade/scpcatools-scvi:v0.4.5` | 1.1.6.post2 | CPU | 256 | 400 |
| `scvi-1.1.6-cpu` | `ghcr.io/alexslemonade/scpca-nf/scvi:scvi-1.1.6-gpu` | 1.1.6.post2 | CPU | 256 | 400 |
| `scvi-1.1.6` | `ghcr.io/alexslemonade/scpca-nf/scvi:scvi-1.1.6-gpu` | 1.1.6.post2 | GPU | 128 | 400, 1000, 2000 |
| `v0.11.0-cpu` | `ghcr.io/alexslemonade/scpca-nf/scvi:v0.11.0-gpu` | 1.5.1 | CPU | 256 | 400 |
| `v0.11.0` | `ghcr.io/alexslemonade/scpca-nf/scvi:v0.11.0-gpu` | 1.5.1 | GPU | 128 | 400, 1000, 2000 |

Each row of the table is currently run with every combination of the following parameters:

| Parameter | Values | Setting in `compare_cellassign.config` |
| --- | --- | --- |
| Minimum number of marker genes for a cell type to be included in the model | 0, 5 | `cellassign_min_marker_thresholds` |
| Random seed | 2021, 2022, 2023 | `cellassign_seeds` |
| Maximum number of training epochs | 400 | `cellassign_max_epoch_limits` |
| Additional maximum numbers of training epochs for GPU runs | 1000, 2000 | `cellassign_gpu_max_epoch_limits` |


## Running the workflow

The workflow requires Nextflow and access to the Data Lab's AWS buckets, which hold the input files, the marker gene references, and the existing results used as the reference.

Run the workflow from the root of the repository, so that the main `nextflow.config` file is used, and provide `compare_cellassign.config` with `-c`:

```bash
NXF_VER=25.10.4 nextflow run evaluations/cellassign/compare-cellassign.nf \
  -c evaluations/cellassign/compare_cellassign.config \
  -profile batch,gpu \
  --project SCPCP000001
```

## Output

All output is in `cellassign_comparison_outdir`:

```text
<version label>/min-markers-<min markers>/max-epochs-<max epochs>/seed-<seed>/celltype/<library_id>/<unique_id>_cellassign/
reports/cellassign_versions_vs_<reference label>.html
```

## Conclusions

For the run completed on 2026-12-17, we reached the following conclusions:

- Sensitiveity to the random seed is the largest source of differences in cell type assignments, in concert with the minimum number of marker genes.
- With no minimum on the number of marker genes, some assignments are quite unstable, notably "Trophoblast stem cells" and "Glycinergic neurons", which have only 1 or 2 marker genes in the reference, respectively.
- Once we require at least 5 marker genes, the assignments are much more stable.
- The CPU-GPU variation does not seem to be the major source of differences in cell type assignments.
- Version number changes are not particularly large either, once we require at least 5 marker genes.
- The maximum number of training epochs does not seem to have a large effect on the assignments either. Increasing the max epochs to 1000 seems reasonable for a small increase in fit, but going further does not seem to affect assignments, even as the model fit continues to "optimize."
