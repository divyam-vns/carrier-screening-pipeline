process BWA_MEM2 {
    tag "$sample"
    label 'process_high'

    container 'biocontainers/bwa-mem2:2.2.1_cv1'

    input:
    tuple val(sample), path(reads)
    path  fasta
    path  bwa_index

    output:
    tuple val(sample), path("${sample}.bam"), emit: bam

    script:
    def rg = "@RG\\tID:${sample}\\tSM:${sample}\\tPL:ILLUMINA\\tLB:lib1\\tPU:unit1"
    def idx = bwa_index.toString().replaceAll('/+$', '')  // strip any trailing slash
    """
    bwa-mem2 mem \\
        -t ${task.cpus} \\
        -R "${rg}" \\
        -M \\
        ${idx}/${fasta.baseName} \\
        ${reads[0]} \\
        ${reads[1]} \\
    | samtools view -bS -@ ${task.cpus} -o ${sample}.bam
    """
}
