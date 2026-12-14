// The status record of the run: every step's status row, one state per study, and the failures grouped by cause.

process STATUS_RECORD {
    tag 'status record'
    label 'dgva'
    label 'short_time'
    label 'small_mem'
    publishDir "${params.output_dir}", mode: 'copy'

    input:
    path plan_dir, stageAs: 'plan'
    path status_files, stageAs: 'status_?/status.tsv'
    val trace_file

    output:
    path 'status'

    script:
    // The trace lists the tasks killed on their last try, which wrote no status row. A task ending while this one
    // runs may be missing: dgva-extraction run writes the record again once Nextflow has exited.
    """
    trace=()
    [ -n "${trace_file}" ] && [ -s "${trace_file}" ] && trace=(--trace "${trace_file}")
    ${params.dgva_extraction_command} status-record --plan-dir plan --output-dir status "\${trace[@]}" \
        plan/status.tsv \$(ls status_*/status.tsv 2>/dev/null)
    """
}
