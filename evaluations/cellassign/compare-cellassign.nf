#!/usr/bin/env nextflow
nextflow.enable.dsl=2

// Compare CellAssign results across versions of the scvi-tools Docker image
//
// For each selected library, the published `_processed_rna.h5ad` file is used as input.
// CellAssign is run with `bin/run_cellassign.py` once for each image in `params.cellassign_versions`,
// each random seed in `params.cellassign_seeds`, each minimum number of marker genes in `params.cellassign_min_marker_thresholds`,
// and each maximum number of training epochs in `params.cellassign_max_epoch_limits`.
// Versions that run on a GPU are also run with each of the limits in `params.cellassign_gpu_max_epoch_limits`.
// A single report comparing all versions to the reference is created with
// `cellassign-version-comparison.rmd`, which is in the same directory as this file.
// The reference is either the existing CellAssign results from a previous scpca-nf run
// (`params.cellassign_reference_checkpoints_dir`) or one of the versions that was run.
//
// Parameters specific to this workflow are defined in `compare_cellassign.config` in the same directory as this file,
// which must be provided with `-c`.
// Run the workflow from the root of the repository, so that the main `nextflow.config` file is also used.
// For example:
//
//   nextflow run evaluations/cellassign/compare-cellassign.nf \
//     -c evaluations/cellassign/compare_cellassign.config \
//     -profile batch,gpu \
//     --project SCPCP000001
//
// The `bin` directory next to this file is a link to the main `bin` directory of the repository,
// so that the scripts there are available to the processes in this workflow.
//
// Libraries are selected with `--project` or `--run_ids`, as in the main workflow.
// By default, input files and the reference CellAssign results are read from the production results bucket.
// No files are written to `params.outdir`; all output goes to `params.cellassign_comparison_outdir`:
//
//   <cellassign_comparison_outdir>/<version label>/min-markers-<min markers>/max-epochs-<max epochs>/seed-<seed>/celltype/<library_id>/<unique_id>_cellassign/
//   <cellassign_comparison_outdir>/reports/

include { getVersions; makeJson; parseNA; pullthroughContainer } from '../../lib/utils.nf'


def check_parameters() {
  def param_error = false
  ['run_metafile', 'sample_metafile', 'project_celltype_metafile'].each{ param_name ->
    if (!params[param_name] || !file(params[param_name]).exists()) {
      log.error("The '${param_name}' file '${params[param_name]}' can not be found.")
      param_error = true
    }
  }

  if (!params.containsKey('cellassign_versions')) {
    log.error("Workflow parameters are missing. Did you include `-c evaluations/cellassign/compare_cellassign.config`?")
    System.exit(1)
  }

  def versions = params.cellassign_versions
  // only one version needs to be run, as other seeds of the reference version are compared to the reference
  def use_existing_reference = params.cellassign_reference_checkpoints_dir as boolean
  def min_versions = 1
  def label_pattern = /^[A-Za-z0-9._-]+$/
  if (!(versions instanceof Map) || versions.size() < min_versions) {
    log.error("'cellassign_versions' must be a map of at least ${min_versions} version label(s) and container image(s).")
    param_error = true
  } else {
    // each version is either a container image or a map with an `image` and optional `gpu` setting
    def valid_version = { version -> version instanceof CharSequence || (version instanceof Map && version.image) }
    if (!versions.values().every{ it -> valid_version(it) }) {
      log.error("Each of the 'cellassign_versions' must be a container image or a map with an 'image' value.")
      param_error = true
    }
    if (!versions.keySet().every{ it -> it ==~ label_pattern }) {
      log.error("'cellassign_versions' labels can only contain letters, numbers, '.', '_', and '-'.")
      param_error = true
    }
    if (use_existing_reference && params.cellassign_reference_version in versions.keySet()) {
      log.error("'cellassign_reference_version' must not be one of the labels in 'cellassign_versions' when 'cellassign_reference_checkpoints_dir' is set.")
      param_error = true
    }
    if (!use_existing_reference && !(params.cellassign_reference_version in versions.keySet())) {
      log.error("'cellassign_reference_version' must be one of the labels in 'cellassign_versions' unless 'cellassign_reference_checkpoints_dir' is set.")
      param_error = true
    }
  }
  if (!(params.cellassign_reference_version ==~ label_pattern)) {
    log.error("'cellassign_reference_version' can only contain letters, numbers, '.', '_', and '-'.")
    param_error = true
  }
  if (use_existing_reference && !file(params.cellassign_reference_checkpoints_dir).exists()) {
    log.error("The 'cellassign_reference_checkpoints_dir' directory '${params.cellassign_reference_checkpoints_dir}' can not be found.")
    param_error = true
  }

  def seeds = params.cellassign_seeds
  if (!(seeds instanceof List) || seeds.isEmpty() || !seeds.every{ it -> it instanceof Integer } || seeds.unique(false).size() != seeds.size()) {
    log.error("'cellassign_seeds' must be a list of one or more unique integers.")
    param_error = true
  }
  def min_markers = params.cellassign_min_marker_thresholds
  if (!(min_markers instanceof List) || min_markers.isEmpty() || !min_markers.every{ it -> it instanceof Integer && it >= 0 } || min_markers.unique(false).size() != min_markers.size()) {
    log.error("'cellassign_min_marker_thresholds' must be a list of one or more unique non-negative integers.")
    param_error = true
  }
  def epoch_limits = params.cellassign_max_epoch_limits
  if (!(epoch_limits instanceof List) || epoch_limits.isEmpty() || !epoch_limits.every{ it -> it instanceof Integer && it > 0 } || epoch_limits.unique(false).size() != epoch_limits.size()) {
    log.error("'cellassign_max_epoch_limits' must be a list of one or more unique positive integers.")
    param_error = true
  }
  def gpu_epoch_limits = params.cellassign_gpu_max_epoch_limits
  if (!(gpu_epoch_limits instanceof List) || !gpu_epoch_limits.every{ it -> it instanceof Integer && it > 0 } || gpu_epoch_limits.unique(false).size() != gpu_epoch_limits.size()) {
    log.error("'cellassign_gpu_max_epoch_limits' must be a list of unique positive integers, which can be empty.")
    param_error = true
  }
  if (![params.cellassign_gpu_batch_size, params.cellassign_cpu_batch_size].every{ it -> it instanceof Integer && it > 0 }) {
    log.error("'cellassign_gpu_batch_size' and 'cellassign_cpu_batch_size' must be positive integers.")
    param_error = true
  }

  if (!file(params.cellassign_report_template).exists()) {
    log.error("The 'cellassign_report_template' file '${params.cellassign_report_template}' can not be found.")
    param_error = true
  }

  // make sure we are not writing into any of the standard workflow output locations
  def trimPath = { path -> path.toString().replaceAll('/+$', '') }
  if (!params.cellassign_comparison_outdir) {
    log.error("'cellassign_comparison_outdir' must be set.")
    param_error = true
  } else {
    def comparison_outdir = trimPath(params.cellassign_comparison_outdir)
    def overlaps_output = [params.outdir, params.results_dir, params.checkpoints_dir]
      .collect{ it -> trimPath(it) }
      .any{ it -> comparison_outdir == it || comparison_outdir.startsWith("${it}/") || it.startsWith("${comparison_outdir}/") }
    if (overlaps_output) {
      log.error("'cellassign_comparison_outdir' must be separate from the 'outdir', 'results_dir', and 'checkpoints_dir' directories.")
      param_error = true
    }
  }

  if (param_error) {
    System.exit(1)
  }
}


// Run CellAssign with a specific version of the scvi-tools image, random seed, minimum number of marker genes,
// and maximum number of training epochs
// This follows `classify_cellassign` in `modules/classify-celltypes.nf`,
// but the container, seed, minimum number of marker genes, maximum number of epochs, and output location depend on the version.
// A GPU is only requested when `use_gpu` is true and the `gpu` profile is used
// (see the `accelerator` setting in compare_cellassign.config).
// The published processed AnnData files have normalized counts in `X` and raw counts in `raw.X`,
// but `run_cellassign.py` expects raw counts in `X` (as created by the `convert_anndata` process),
// so a minimal AnnData file with the raw counts as `X` is created first.
process classify_cellassign_version {
  container { pullthroughContainer(version_container, params.pullthrough_registry) }
  publishDir (
    path: "${params.cellassign_comparison_outdir}/${version_label}/min-markers-${min_markers}/max-epochs-${max_epochs}/seed-${seed}/celltype/${meta.library_id}",
    mode: 'copy'
  )
  label 'long_running'
  label 'process_gpu'
  // accelerator, cpu, and memory requirements are set in compare_cellassign.config for this process
  tag "${meta.unique_id}-${version_label}-seed${seed}-min${min_markers}-epochs${max_epochs}"
  input:
    tuple val(meta), path(processed_h5ad), path(cellassign_reference_file), val(version_label), val(version_container), val(use_gpu), val(seed), val(min_markers), val(max_epochs)
  output:
    tuple val(version_label), val(seed), val(min_markers), val(max_epochs), path(cellassign_dir)
  script:
    cellassign_dir = "${meta.unique_id}_cellassign"
    // the starting batch size depends on whether a GPU is used, and is halved for each retry to avoid memory issues
    start_batch_size = task.accelerator ? params.cellassign_gpu_batch_size : params.cellassign_cpu_batch_size
    batch_size = Math.max(1, start_batch_size.intdiv(2 ** (task.attempt - 1)))
    meta_json = makeJson(
      meta + getVersions() + [
        cellassign_version_label: version_label,
        cellassign_seed: seed,
        cellassign_min_markers: min_markers,
        cellassign_max_epochs: max_epochs,
        cellassign_accelerator: task.accelerator ? 'gpu' : 'cpu',
        scvi_container: version_container,
        cellassign_batch_size: batch_size
      ]
    )
    """
    # create output directory
    mkdir "${cellassign_dir}"

    # extract raw counts for CellAssign input
    extract_raw_anndata.py \
      --anndata_file "${processed_h5ad}" \
      --output_file "processed_counts.h5ad"

    # Run CellAssign
    run_cellassign.py \
      --anndata_file "processed_counts.h5ad" \
      --output_predictions "${cellassign_dir}/cellassign_predictions.tsv" \
      --output_summary "${cellassign_dir}/cellassign_training.json" \
      --verbose_summary \
      --reference "${cellassign_reference_file}" \
      --min_markers ${min_markers} \
      --max_epochs ${max_epochs} \
      --seed ${seed} \
      --threads ${task.cpus} \
      --batch_size ${batch_size}

    # write out meta file
    echo '${meta_json}' > "${cellassign_dir}/scpca-meta.json"
    """
  stub:
    cellassign_dir = "${meta.unique_id}_cellassign"
    meta_json = makeJson(
      meta + getVersions() + [
        cellassign_version_label: version_label,
        cellassign_seed: seed,
        cellassign_min_markers: min_markers,
        cellassign_max_epochs: max_epochs,
        scvi_container: version_container
      ]
    )
    """
    mkdir "${cellassign_dir}"
    echo '${meta_json}' > "${cellassign_dir}/scpca-meta.json"
    touch "${cellassign_dir}/cellassign_predictions.tsv"
    """
}


// Create a single report comparing the CellAssign results from all versions to the reference
process cellassign_comparison_report {
  container "${pullthroughContainer(params.scpcatools_reports_container, params.pullthrough_registry)}"
  publishDir "${params.cellassign_comparison_outdir}/reports", mode: 'copy'
  label 'mem_16'
  tag "${ref_label}"
  input:
    val(ref_label)
    path(ref_dirs, stageAs: 'reference/*')
    // comparison directories from different versions have the same names, so each is staged in a numbered directory
    // versions are identified in the report by the contents of the `scpca-meta.json` files
    path(comp_dirs, stageAs: 'comparison_?????/*')
    path(report_template)
  output:
    path(report_html)
  script:
    report_html = "cellassign_versions_vs_${ref_label}.html"
    """
    # gather the comparison directories into a single directory
    mkdir comparison
    mv comparison_* comparison/

    # copy the template so that rendering happens in the working directory
    cp "${report_template}" cellassign_report.rmd

    Rscript -e '
      # the report requires mclust, which may not be present in the container
      if (!requireNamespace("mclust", quietly = TRUE)) {
        dir.create("r-lib")
        .libPaths(c("r-lib", .libPaths()))
        install.packages("mclust", lib = "r-lib", repos = "https://cloud.r-project.org")
      }
      rmarkdown::render(
        "cellassign_report.rmd",
        output_file = "${report_html}",
        output_dir = getwd(),
        params = list(
          reference_dir = file.path(getwd(), "reference"),
          comparison_dir = file.path(getwd(), "comparison"),
          reference_label = "${ref_label}"
        )
      )
    '
    """
  stub:
    report_html = "cellassign_versions_vs_${ref_label}.html"
    """
    touch "${report_html}"
    """
}


workflow {
  check_parameters()

  def input_results_dir = params.cellassign_input_results_dir ?: params.results_dir
  def reference_label = params.cellassign_reference_version

  // select runs to use
  def run_ids = []
  def project_ids = []
  if (params.project) {
    // projects will use all runs in the project & supersede run_ids
    project_ids = params.project?.tokenize(',') ?: []
  } else {
    run_ids = params.run_ids?.tokenize(',') ?: []
  }
  def run_all = run_ids[0] == "All"
  if (run_all) {
    log.warn("CellAssign will be run for all libraries with every version; is this correct?")
  }

  // samples that are not cell typed in the main workflow: cell lines and non-human samples
  def skip_samples = file(params.sample_metafile).splitCsv(header: true, sep: '\t')
    .findAll{ it -> it.is_cell_line.toBoolean() || it.organism != "Homo sapiens" }
    .collect{ it -> it.scpca_sample_id }

  // CellAssign reference files for each project: [project_id: reference file path]
  def cellassign_refs = file(params.project_celltype_metafile).splitCsv(header: true, sep: '\t')
    .findAll{ it -> parseNA(it.cellassign_ref_file) }
    .collectEntries{ it -> [it.scpca_project_id, "${params.cellassign_ref_dir}/${it.cellassign_ref_file}".toString()] }

  // technologies with multiple samples per library, which are split into one entry per library-sample combination
  def flex_technologies = ["10xflex_v1.1_multi"]

  // channel of [meta, processed_h5ad]
  libraries_ch = channel.fromPath(params.run_metafile)
    .splitCsv(header: true, sep: '\t')
    // split each row into one or more library-sample combinations depending on the technology
    .flatMap{ row ->
      def technology = row.technology.toLowerCase()
      def sample_ids = row.scpca_sample_id.split("[;,]").sort()
      def library_meta = [
        project_id: row.scpca_project_id,
        run_id: row.scpca_run_id,
        library_id: row.scpca_library_id,
        technology: technology
      ]

      if (technology in flex_technologies) {
        // flex: one row per library-sample pair
        return sample_ids.collect{ sample_id ->
          library_meta + [
            sample_id: sample_id,
            unique_id: "${row.scpca_library_id}-${sample_id}".toString()
          ]
        }
      } else {
        // everything else, including cellhash multiplexed libraries: one row per library
        return [
          library_meta + [
            sample_id: sample_ids.join(","),
            unique_id: row.scpca_library_id
          ]
        ]
      }
    }
    // filter after splitting flex libraries so individual sample ids can be matched
    .filter{ it ->
      run_all
      || (it.run_id in run_ids)
      || (it.library_id in run_ids)
      || it.sample_id.split(",").any{ sample_id -> sample_id in run_ids }
      || (it.project_id in project_ids)
    }
    .unique{ it -> it.unique_id }
    // remove samples that are not cell typed and projects with no CellAssign reference
    .filter{ it ->
      !it.sample_id.split(",").every{ sample_id -> sample_id in skip_samples }
      && cellassign_refs.containsKey(it.project_id)
    }
    .map{ meta_in ->
      def meta = meta_in.clone() // local copy for safe modification
      def h5ad_file = file("${input_results_dir}/${meta.project_id}/${meta.sample_id}/${meta.unique_id}_processed_rna.h5ad")
      meta.cellassign_reference_file = cellassign_refs[meta.project_id]
      meta.cellassign_input_file = h5ad_file.toUriString()
      [meta, h5ad_file]
    }
    // only include libraries where the h5ad file exists and is not empty
    .filter{ it -> it[1].exists() && it[1].size() > 0 }

  // channel of [version label, container image, use gpu]
  // versions are either a container image, or a map with an `image` and an optional `gpu` setting (default true)
  versions_ch = channel.fromList(
    params.cellassign_versions.collect{ label, version ->
      version instanceof Map
        ? [label.toString(), version.image.toString(), version.gpu == null ? true : version.gpu as boolean]
        : [label.toString(), version.toString(), true]
    }
  )

  // channel of random seeds
  seeds_ch = channel.fromList(params.cellassign_seeds)

  // channel of minimum numbers of marker genes
  min_markers_ch = channel.fromList(params.cellassign_min_marker_thresholds)

  // maximum numbers of training epochs
  // the additional limits are only used for versions that will run on a GPU, which requires the `gpu` profile
  // (see the `accelerator` setting in compare_cellassign.config)
  def epoch_limits = params.cellassign_max_epoch_limits
  def gpu_epoch_limits = (epoch_limits + params.cellassign_gpu_max_epoch_limits).unique()
  def gpu_profile = workflow.profile.contains('gpu')

  // [meta, processed h5ad, cellassign reference file, version label, container image, use gpu, seed, min markers, max epochs]
  cellassign_input_ch = libraries_ch
    .map{ meta, processed_h5ad ->
      [meta, processed_h5ad, file(meta.cellassign_reference_file, checkIfExists: true)]
    }
    .combine(versions_ch)
    .combine(seeds_ch)
    .combine(min_markers_ch)
    // add one entry for each maximum number of epochs
    .flatMap{ meta, processed_h5ad, reference_file, version_label, version_container, use_gpu, seed, min_markers ->
      def version_epoch_limits = use_gpu && gpu_profile ? gpu_epoch_limits : epoch_limits
      version_epoch_limits.collect{ max_epochs ->
        [meta, processed_h5ad, reference_file, version_label, version_container, use_gpu, seed, min_markers, max_epochs]
      }
    }

  // run CellAssign for every library with every version, seed, minimum number of marker genes, and maximum number of epochs
  classify_cellassign_version(cellassign_input_ch)

  if (params.cellassign_reference_checkpoints_dir) {
    // use existing results from a previous scpca-nf run as the reference
    reference_dirs_ch = libraries_ch
      .map{ meta, _processed_h5ad ->
        file("${params.cellassign_reference_checkpoints_dir}/celltype/${meta.library_id}/${meta.unique_id}_cellassign", type: 'dir')
      }
      // libraries with no existing results will be reported as only present in the comparison versions
      .filter{ it -> it.exists() }
      .collect()
    // all versions that were run are compared to the existing results
    comparison_dirs_ch = classify_cellassign_version.out
      .map{ _version_label, _seed, _min_markers, _max_epochs, cellassign_dir -> cellassign_dir }
      .collect()
  } else {
    // use one of the versions that was run as the reference, and compare all others to it
    // only the first seed, minimum number of marker genes, and maximum number of epochs are used for the reference,
    // so other runs of the reference version are also compared to it
    def reference_seed = params.cellassign_seeds[0]
    def reference_min_markers = params.cellassign_min_marker_thresholds[0]
    def reference_max_epochs = epoch_limits[0]
    version_results_ch = classify_cellassign_version.out
      .branch{ version_label, seed, min_markers, max_epochs, _cellassign_dir ->
        reference: version_label == reference_label && seed == reference_seed && min_markers == reference_min_markers && max_epochs == reference_max_epochs
        comparison: true
      }
    reference_dirs_ch = version_results_ch.reference
      .map{ _version_label, _seed, _min_markers, _max_epochs, cellassign_dir -> cellassign_dir }
      .collect()
    comparison_dirs_ch = version_results_ch.comparison
      .map{ _version_label, _seed, _min_markers, _max_epochs, cellassign_dir -> cellassign_dir }
      .collect()
  }

  // create a single report comparing all versions to the reference
  cellassign_comparison_report(
    reference_label,
    reference_dirs_ch,
    comparison_dirs_ch,
    file(params.cellassign_report_template, checkIfExists: true)
  )
}
