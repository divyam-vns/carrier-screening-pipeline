process FASTP {
    tag "$sample"
    label 'process_medium'
    publishDir "${params.outdir}/fastp/${sample}", mode: 'copy'

    container 'biocontainers/fastp:v0.23.4_cv1'

    input:
    tuple val(sample), path(reads)

    output:
    tuple val(sample), path("${sample}_R{1,2}_trimmed.fastq.gz"), emit: reads
    tuple val(sample), path("${sample}.fastp.json"),              emit: json
    tuple val(sample), path("${sample}.fastp.html"),              emit: html

    script:
    """
    fastp \\
        --in1 ${reads[0]} \\
        --in2 ${reads[1]} \\
        --out1 ${sample}_R1_trimmed.fastq.gz \\
        --out2 ${sample}_R2_trimmed.fastq.gz \\
        --json ${sample}.fastp.json \\
        --html ${sample}.fastp.html \\
        --thread ${task.cpus} \\
        --qualified_quality_phred 20 \\
        --unqualified_percent_limit 40 \\
        --length_required 50 \\
        --detect_adapter_for_pe \\
        --correction \\
        --overrepresentation_analysis
    """
}
