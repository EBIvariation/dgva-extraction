// The study list and the plan of the run: what to download, extract and remap, and what cannot run.

process LIST_STUDIES {
    tag 'study list'
    label 'dgva'
    label 'database'
    label 'default_time'
    label 'default_mem'
    publishDir "${params.output_dir}/plan", mode: 'copy'

    output:
    path 'study_list.tsv'

    script:
    """
    ${params.dgva_extraction_command} list-studies --study ALL --output study_list.tsv
    """
}

process PLAN_RUN {
    tag "plan: ${params.species_group}"
    label 'dgva'
    label 'short_time'
    label 'small_mem'
    publishDir "${params.output_dir}/plan", mode: 'copy'

    input:
    path study_list
    path studies

    output:
    path 'plan/submitted.tsv', emit: submitted
    path 'plan/remapped.tsv', emit: remapped
    path 'plan/genomes.tsv', emit: genomes
    path 'plan/status.tsv', emit: status
    path 'plan', emit: plan_dir

    script:
    def selected = studies.name == 'NO_STUDIES' ? '' : "--studies ${studies}"
    """
    ${params.dgva_extraction_command} plan-run --study-list ${study_list} --species-group ${params.species_group} \\
        ${selected} --output-dir plan
    """
}
