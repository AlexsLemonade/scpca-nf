#!/usr/bin/env nextflow
nextflow.enable.dsl=2

// Compare CellAssign results across versions of the scvi-tools Docker image
//
// For each selected library, the published `_processed_rna.h5ad` file is used as input.
// CellAssign is run with `bin/run_cellassign.py` once for each image in `params.cellassign_versions`,
// and a report comparing each version to the reference version is created with
// `scripts/compare-metrics/cellassign-evaluation.rmd`.
//
// Parameters specific to this workflow are defined in `config/compare_cellassign.config`,
// which must be provided with `-c`. For example:
//
//   nextflow run compare-cellassign.nf \
//     -c config/compare_cellassign.config \
//     -profile ccdl_prod,batch,gpu \
//     --project SCPCP000001
//
// Libraries are selected with `--project` or `--run_ids`, as in the main workflow.
// No files are written to `params.outdir`; all output goes to `params.cellassign_comparison_outdir`:
//
//   <cellassign_comparison_outdir>/<version label>/celltype/<library_id>/<unique_id>_cellassign/
//   <cellassign_comparison_outdir>/reports/

include { getVersions; makeJson; parseNA; pullthroughContainer } from './lib/utils.nf'


// Read a TSV file with a header row as a list of maps
def readTsv(tsv_file) {
  def lines = file(tsv_file).readLines().findAll{ it -> it.trim() }
  def header = lines[0].split('\t', -1).toList()
  return lines.drop(1).collect{ line ->
    def fields = line.split('\t', -1).toList()
    [header, fields].transpose().collectEntries{ key, value -> [key, value] }
  }
}

def check_parameters() {
  def param_error = false
  ['run_metafile', 'sample_metafile', 'project_celltype_metafile'].each{ param_name ->
    if (!params[param_name] || !file(params[param_name]).exists()) {
      log.error("The '${param_name}' file '${params[param_name]}' can not be found.")
      param_error = true
    }
  }

  if (!params.containsKey('cellassign_versions')) {
    log.error("Workflow parameters are missing. Did you include `-c config/compare_cellassign.config`?")
    System.exit(1)
  }

  def versions = params.cellassign_versions
  if (!(versions instanceof Map) || versions.size() < 2) {
    log.error("'cellassign_versions' must be a map of at least two version labels and container images.")
    param_error = true
  } else {
    if (!versions.keySet().every{ it -> it ==~ /^[A-Za-z0-9._-]+$/ }) {
      log.error("'cellassign_versions' labels can only contain letters, numbers, '.', '_', and '-'.")
      param_error = true
    }
    if (!(params.cellassign_reference_version in versions.keySet())) {
      log.error("'cellassign_reference_version' must be one of the labels in 'cellassign_versions'.")
      param_error = true
    }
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


// Run CellAssign with a specific version of the scvi-tools image
// This follows `classify_cellassign` in `modules/classify-celltypes.nf`,
// but the container and output location depend on the version.
// The published processed AnnData files have normalized counts in `X` and raw counts in `raw.X`,
// but `run_cellassign.py` expects raw counts in `X` (as created by the `convert_anndata` process),
// so a minimal AnnData file with the raw counts as `X` is created first.
process classify_cellassign_version {
  container { pullthroughContainer(version_container, params.pullthrough_registry) }
  publishDir (
    path: "${params.cellassign_comparison_outdir}/${version_label}/celltype/${meta.library_id}",
    mode: 'copy'
  )
  label 'long_running'
  label 'process_gpu'
  // cpu and memory requirements are set in compare_cellassign.config for this process
  tag "${meta.unique_id}-${version_label}"
  input:
    tuple val(meta), path(processed_h5ad), path(cellassign_reference_file), val(version_label), val(version_container)
  output:
    tuple val(version_label), path(cellassign_dir)
  script:
    cellassign_dir = "${meta.unique_id}_cellassign"
    meta_json = makeJson(
      meta + getVersions() + [
        cellassign_version_label: version_label,
        scvi_container: version_container,
        cellassign_batch_size: 256 / 2 ** (task.attempt - 1)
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
      --reference "${cellassign_reference_file}" \
      --seed ${params.seed} \
      --threads ${task.cpus} \
      --batch_size ${256 / 2 ** (task.attempt - 1)} # reduce batch size for each retry to avoid memory issues

    # write out meta file
    echo '${meta_json}' > "${cellassign_dir}/scpca-meta.json"
    """
  stub:
    cellassign_dir = "${meta.unique_id}_cellassign"
    meta_json = makeJson(
      meta + getVersions() + [
        cellassign_version_label: version_label,
        scvi_container: version_container
      ]
    )
    """
    mkdir "${cellassign_dir}"
    echo '${meta_json}' > "${cellassign_dir}/scpca-meta.json"
    touch "${cellassign_dir}/cellassign_predictions.tsv"
    """
}


// Create a report comparing the CellAssign results from two versions
process cellassign_comparison_report {
  container "${pullthroughContainer(params.scpcatools_reports_container, params.pullthrough_registry)}"
  publishDir "${params.cellassign_comparison_outdir}/reports", mode: 'copy'
  label 'mem_8'
  tag "${ref_label}-vs-${comp_label}"
  input:
    tuple val(ref_label), path(ref_dirs, stageAs: 'reference/*'), val(comp_label), path(comp_dirs, stageAs: 'comparison/*')
    path(report_template)
  output:
    path(report_html)
  script:
    report_html = "cellassign_${ref_label}_vs_${comp_label}.html"
    """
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
          reference_label = "${ref_label}",
          comparison_label = "${comp_label}"
        )
      )
    '
    """
  stub:
    report_html = "cellassign_${ref_label}_vs_${comp_label}.html"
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
  def skip_samples = readTsv(params.sample_metafile)
    .findAll{ it -> it.is_cell_line.toBoolean() || it.organism != "Homo sapiens" }
    .collect{ it -> it.scpca_sample_id }

  // CellAssign reference files for each project: [project_id: reference file path]
  def cellassign_refs = readTsv(params.project_celltype_metafile)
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

  // channel of [version label, container image]
  versions_ch = channel.fromList(
    params.cellassign_versions.collect{ label, container_image -> [label.toString(), container_image.toString()] }
  )

  // [meta, processed h5ad, cellassign reference file, version label, container image]
  cellassign_input_ch = libraries_ch
    .map{ meta, processed_h5ad ->
      [meta, processed_h5ad, file(meta.cellassign_reference_file, checkIfExists: true)]
    }
    .combine(versions_ch)

  // run CellAssign for every library with every version
  classify_cellassign_version(cellassign_input_ch)

  // group results by version: [version label, [cellassign dirs]]
  version_results_ch = classify_cellassign_version.out
    .groupTuple()
    .branch{ version_label, _cellassign_dirs ->
      reference: version_label == reference_label
      comparison: true
    }

  // compare each version to the reference version
  // [reference label, [reference dirs], comparison label, [comparison dirs]]
  report_input_ch = version_results_ch.reference
    .combine(version_results_ch.comparison)

  cellassign_comparison_report(
    report_input_ch,
    file(params.cellassign_report_template, checkIfExists: true)
  )
}
