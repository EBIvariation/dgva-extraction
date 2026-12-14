#!/usr/bin/env nextflow
// DGVa to EVA (ticket 23): from the study list to validated eva-sub-cli submission directories, with the remappings
// files and the DGVa JSON of each study, and a status record of the run. Design: docs/pipeline.md.
nextflow.enable.dsl = 2

// Values derived from the parameters, used by the modules.
params.dgva_extraction_command = params.dgva_config ?
    "${params.dgva_extraction} --config ${params.dgva_config}" : params.dgva_extraction

include { LIST_STUDIES; PLAN_RUN } from './modules/plan.nf'
include { DOWNLOAD_GENOME; RENAME_CONTIGS } from './modules/genomes.nf'
include { EXTRACT; EXTRACT_LARGE; REMAPPINGS; DGVA_JSON } from './modules/extraction.nf'
include { METADATA; VALIDATE } from './modules/submission.nf'
include { STATUS_RECORD } from './modules/status.nf'

def tsvRows(channel) {
    channel.flatMap { file -> file.splitCsv(sep: '\t', header: true) }
}

workflow {
    log.info """
        DGVa extraction pipeline
        study list    : ${params.study_list ?: 'list-studies (whole database)'}
        studies       : ${params.studies ?: 'all'} (${params.species_group})
        output        : ${params.output_dir}
        genomes       : ${params.genomes_dir}
        validate      : ${params.validate}
        """.stripIndent()

    def missing = ['genomes_dir', 'eva_submission_venv'] + (params.validate ? ['eva_sub_cli_venv'] : [])
    missing = missing.findAll { name -> !params[name] }
    if (missing) {
        error "Missing parameter(s) ${missing.join(', ')}: start the pipeline with `dgva-extraction run`, which takes " +
            "them from the configuration's pipeline section (docs/pipeline.md)"
    }

    // 1. The study list and the plan.
    study_list = params.study_list ? channel.value(file(params.study_list, checkIfExists: true)) : LIST_STUDIES()
    studies = channel.value(params.studies ? file(params.studies, checkIfExists: true) : file('NO_STUDIES'))
    PLAN_RUN(study_list, studies)

    // 2. One download per assembly, submitted or remapped.
    DOWNLOAD_GENOME(tsvRows(PLAN_RUN.out.genomes).map { row -> tuple(row.assembly, row.species) })
    genomes = DOWNLOAD_GENOME.out.genome
        .filter { _assembly, _fasta, _report, state -> state == 'ok' }
        .map { assembly, fasta, report, _state -> tuple(assembly, fasta, report) }

    // 3. Extraction per study-assembly, against the downloaded genome. The number of study-assemblies of each study
    // lets the per-study steps start as soon as that study's are done.
    submitted = tsvRows(PLAN_RUN.out.submitted)
    assemblies_per_study = submitted.map { row -> tuple(row.study, 1) }.groupTuple().map { study, ones -> tuple(study, ones.size()) }
    to_extract = submitted.map { row -> tuple(row.assembly, row.study, row.size) }
        .combine(genomes, by: 0)
        .branch { _assembly, _study, size, _fasta, _report ->
            large: size == 'large'
            small: true
        }
    EXTRACT(to_extract.small.map { assembly, study, _size, fasta, report -> tuple(study, assembly, fasta, report) })
    EXTRACT_LARGE(to_extract.large.map { assembly, study, _size, fasta, report -> tuple(study, assembly, fasta, report) })
    extracted = EXTRACT.out.extraction.mix(EXTRACT_LARGE.out.extraction).filter { _study, _assembly, _directory, state -> state == 'ok' }

    // 4. Remappings per study, with the genomes of its remapped assemblies. Never submitted.
    remapped = tsvRows(PLAN_RUN.out.remapped).map { row -> tuple(row.assembly, row.study) }
        .combine(genomes, by: 0)
        .map { assembly, study, fasta, report -> tuple(study, assembly, fasta, report) }
        .groupTuple()
    REMAPPINGS(remapped)

    // 5. Contig names: the downloaded FASTA renamed to each study-assembly's VCF names.
    to_rename = extracted.map { study, assembly, directory, _state -> tuple(assembly, study, directory) }
        .combine(genomes, by: 0)
        .map { assembly, study, directory, fasta, report -> tuple(study, assembly, directory, fasta, report) }
    RENAME_CONTIGS(to_rename)

    // 6. Per study, once every study-assembly is extracted (and renamed): the DGVa JSON, the submission directory,
    // its validation. A study with a failed study-assembly goes no further (its status says why).
    extracted_per_study = extracted.map { study, _assembly, directory, _state -> tuple(study, directory) }
        .combine(assemblies_per_study, by: 0)
        .map { study, directory, count -> tuple(groupKey(study, count), directory) }
        .groupTuple(remainder: true)
        .filter { study, directories -> directories.size() == study.getGroupSize() }
        .map { study, directories -> tuple(study.toString(), directories) }
    DGVA_JSON(extracted_per_study)

    renamed_per_study = RENAME_CONTIGS.out.genome
        .filter { _study, _assembly, _fasta, _report, state -> state == 'ok' }
        .map { study, assembly, fasta, report, _state -> tuple(study, assembly, fasta, report) }
        .combine(assemblies_per_study, by: 0)
        .map { study, assembly, fasta, report, count -> tuple(groupKey(study, count), assembly, fasta, report) }
        .groupTuple(remainder: true)
        .filter { study, assemblies, _fastas, _reports -> assemblies.size() == study.getGroupSize() }
        .map { study, assemblies, fastas, reports -> tuple(study.toString(), assemblies, fastas, reports) }
    to_submit = extracted_per_study.join(renamed_per_study)
    METADATA(to_submit)

    if (params.validate) {
        VALIDATE(METADATA.out.submission
            .filter { _study, _submission, state -> state == 'ok' }
            .map { study, submission, _state -> tuple(study, submission) })
        validation_status = VALIDATE.out.status
    } else {
        validation_status = channel.empty()
    }

    // 7. The status record.
    statuses = DOWNLOAD_GENOME.out.status
        .mix(EXTRACT.out.status, EXTRACT_LARGE.out.status, REMAPPINGS.out.status, RENAME_CONTIGS.out.status, DGVA_JSON.out.status,
             METADATA.out.status, validation_status)
        .collect()
        .ifEmpty([])
    STATUS_RECORD(PLAN_RUN.out.plan_dir, statuses, params.trace_file ?: '')
}
