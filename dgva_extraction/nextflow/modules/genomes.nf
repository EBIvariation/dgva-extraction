// Genomes: downloaded with eva-submission's genome_downloader.py (GenBank first), then renamed per study-assembly to
// the VCFs' contig names with eva-submission's rename_contigs_from_insdc_in_assembly (as convertGVFtoVCF does).

process DOWNLOAD_GENOME {
    tag "${assembly}"
    label 'dgva'
    label 'network'
    label 'default_time'
    label 'default_mem'
    label 'datamover'

    input:
    tuple val(assembly), val(species)

    output:
    tuple val(assembly), env('FASTA'), env('REPORT'), env('STATE'), emit: genome
    path 'status.tsv', emit: status

    script:
    """
    cat > download.sh <<'SCRIPT'
    set -euo pipefail
    accession=\$(${params.dgva_extraction_command} download-accession --assembly "\$1" --species "\$2" \\
        --genomes-dir "\$3" | tail -1)
    echo "Downloading \$accession for \$1"
    "${params.eva_submission_venv}/bin/python" "${params.eva_submission_venv}/bin/genome_downloader.py" \\
        -a "\$accession" -s "\$2" -o "\$3" --allow_refseq \\
        > downloader.log 2>&1 || { cat downloader.log; exit 1; }
    fasta=\$(grep -o 'FASTA: .*' downloader.log | tail -1 | cut -d' ' -f2)
    report=\$(grep -o 'REPORT: .*' downloader.log | tail -1 | cut -d' ' -f2)
    test -s "\$fasta" && test -s "\$report" || { cat downloader.log; echo "FileNotFoundError: no FASTA or report for \$accession"; exit 1; }
    printf '%s\\t%s\\n' "\$fasta" "\$report" > genome.txt
    SCRIPT
    DGVA_EXTRACTION="${params.dgva_extraction}" TASK_MINUTES=${task.time ? task.time.toMinutes() : 0} \\
        run_step.sh download - "${assembly}" ${task.attempt} ${params.max_attempts} - \\
        bash download.sh "${assembly}" "${species}" "${params.genomes_dir}"
    STATE=\$(cat STATE)
    FASTA=\$(cut -f1 genome.txt 2>/dev/null || true)
    REPORT=\$(cut -f2 genome.txt 2>/dev/null || true)
    """
}

process RENAME_CONTIGS {
    tag "${study} ${assembly}"
    label 'dgva'
    label 'default_time'
    label 'default_mem'

    input:
    tuple val(study), val(assembly), path(extraction, stageAs: 'extraction'), val(fasta), val(report)

    output:
    tuple val(study), val(assembly), path("${study}_${assembly}.renamed.fa"), val(report), env('STATE'), emit: genome
    path 'status.tsv', emit: status

    script:
    """
    DGVA_EXTRACTION="${params.dgva_extraction}" TASK_MINUTES=${task.time ? task.time.toMinutes() : 0} \\
        run_step.sh rename_contigs "${study}" "${assembly}" ${task.attempt} ${params.max_attempts} - \\
        "${params.eva_submission_venv}/bin/python" \\
        -m eva_submission.steps.rename_contigs_from_insdc_in_assembly --get_contig_from_vcf data \\
        --assembly_accession "${assembly}" --assembly_fasta "${fasta}" --assembly_report "${report}" \\
        --custom_fasta "${study}_${assembly}.renamed.fa" --vcf_files extraction/${study}_${assembly}*.vcf
    touch "${study}_${assembly}.renamed.fa"
    STATE=\$(cat STATE)
    """
}
