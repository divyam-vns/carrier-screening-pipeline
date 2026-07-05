process SAMTOOLS_SORT {
    tag "$sample"
    label 'process_medium'
    publishDir "${params.outdir}/bam/${sample}", mode: 'copy'

    container 'biocontainers/samtools:1.18_cv1'

    input:
    tuple val(sample), path(bam)

    output:
    tuple val(sample), path("${sample}.sorted.bam"), emit: bam

    script:
    """
    samtools sort \\
        -@ ${task.cpus} \\
        -m 2G \\
        -o ${sample}.sorted.bam \\
        ${bam}
    """
}

process SAMTOOLS_INDEX {
    tag "$sample"
    label 'process_low'
    publishDir "${params.outdir}/bam/${sample}", mode: 'copy'

    container 'biocontainers/samtools:1.18_cv1'

    input:
    tuple val(sample), path(bam)

    output:
    tuple val(sample), path("${bam}.bai"), emit: bai

    script:
    """
    samtools index -@ ${task.cpus} ${bam}
    """
}

process SAMTOOLS_FLAGSTAT {
    tag "$sample"
    label 'process_low'
    publishDir "${params.outdir}/flagstat/${sample}", mode: 'copy'

    container 'biocontainers/samtools:1.18_cv1'

    input:
    tuple val(sample), path(bam)

    output:
    tuple val(sample), path("${sample}.flagstat.txt"), emit: flagstat

    script:
    """
    samtools flagstat -@ ${task.cpus} ${bam} > ${sample}.flagstat.txt
    """
}
