process FASTQC {
    tag "$sample"
    label 'process_low'
    publishDir "${params.outdir}/fastqc/${sample}", mode: 'copy'

    container 'biocontainers/fastqc:v0.11.9_cv8'

    input:
    tuple val(sample), path(reads)

    output:
    tuple val(sample), path("*.html"), emit: html
    tuple val(sample), path("*.zip"),  emit: zip

    script:
    """
    fastqc \\
        --threads ${task.cpus} \\
        --outdir . \\
        ${reads}
    """
}
