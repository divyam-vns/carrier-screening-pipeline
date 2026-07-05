/*
========================================================================================
    GATK4 MODULES
    Modules: MarkDuplicates, BQSR, ApplyBQSR, HaplotypeCaller, GenotypeGVCFs,
             VariantFiltration
========================================================================================
*/

// ── MARK DUPLICATES ─────────────────────────────────────────────────────────────────
process GATK_MARKDUPLICATES {
    tag "$sample"
    label 'process_medium'
    publishDir "${params.outdir}/markduplicates/${sample}", mode: 'copy',
        saveAs: { filename -> filename.endsWith('.metrics') ? filename : null }

    container 'broadinstitute/gatk:4.4.0.0'

    input:
    tuple val(sample), path(bam), path(bai)

    output:
    tuple val(sample), path("${sample}.markdup.bam"),  emit: bam
    tuple val(sample), path("${sample}.markdup.bai"),  emit: bai
    tuple val(sample), path("${sample}.markdup.metrics"), emit: metrics

    script:
    def mem = task.memory ? "-Xmx${task.memory.toGiga()}g" : "-Xmx8g"
    """
    mkdir -p tmp

    gatk --java-options "${mem}" MarkDuplicates \\
        --INPUT ${bam} \\
        --OUTPUT ${sample}.markdup.bam \\
        --METRICS_FILE ${sample}.markdup.metrics \\
        --REMOVE_DUPLICATES false \\
        --OPTICAL_DUPLICATE_PIXEL_DISTANCE 2500 \\
        --CREATE_INDEX true \\
        --VALIDATION_STRINGENCY SILENT \\
        --TMP_DIR ./tmp

    # Rename .bam.bai to .bai so downstream processes find the index correctly
    mv ${sample}.markdup.bam.bai ${sample}.markdup.bai
    """
}

// ── BASE QUALITY SCORE RECALIBRATION (BQSR) TABLE ───────────────────────────────────
process GATK_BQSR {
    tag "$sample"
    label 'process_medium'

    container 'broadinstitute/gatk:4.4.0.0'

    input:
    tuple val(sample), path(bam), path(bai)
    path  fasta
    path  fai
    path  dict
    path  dbsnp
    path  dbsnp_tbi
    path  known_indels
    path  known_indels_tbi
    path  target_bed

    output:
    tuple val(sample), path("${sample}.recal.table"), emit: table

    script:
    def mem       = task.memory ? "-Xmx${task.memory.toGiga()}g" : "-Xmx8g"
    def intervals = target_bed ? "--intervals ${target_bed} --interval-padding 100" : ""
    """
    mkdir -p tmp

    gatk --java-options "${mem}" BaseRecalibrator \\
        --input ${bam} \\
        --reference ${fasta} \\
        --known-sites ${dbsnp} \\
        --known-sites ${known_indels} \\
        --output ${sample}.recal.table \\
        ${intervals} \\
        --tmp-dir ./tmp
    """
}

// ── APPLY BQSR ──────────────────────────────────────────────────────────────────────
process GATK_APPLYBQSR {
    tag "$sample"
    label 'process_medium'
    publishDir "${params.outdir}/recalibrated/${sample}", mode: 'copy'

    container 'broadinstitute/gatk:4.4.0.0'

    input:
    tuple val(sample), path(bam), path(bai), path(table)
    path  fasta
    path  fai
    path  dict

    output:
    tuple val(sample), path("${sample}.recal.bam"),  emit: bam
    tuple val(sample), path("${sample}.recal.bai"),  emit: bai

    script:
    def mem = task.memory ? "-Xmx${task.memory.toGiga()}g" : "-Xmx8g"
    """
    mkdir -p tmp

    gatk --java-options "${mem}" ApplyBQSR \\
        --input ${bam} \\
        --reference ${fasta} \\
        --bqsr-recal-file ${table} \\
        --output ${sample}.recal.bam \\
        --create-output-bam-index true \\
        --tmp-dir ./tmp
    """
}

// ── HAPLOTYPECALLER (GVCF MODE) ──────────────────────────────────────────────────────
process GATK_HAPLOTYPECALLER {
    tag "$sample"
    label 'process_high'
    publishDir "${params.outdir}/gvcfs/${sample}", mode: 'copy'

    container 'broadinstitute/gatk:4.4.0.0'

    input:
    tuple val(sample), path(bam), path(bai)
    path  fasta
    path  fai
    path  dict
    path  dbsnp
    path  dbsnp_tbi
    path  target_bed

    output:
    tuple val(sample), path("${sample}.g.vcf.gz"),     emit: gvcf
    tuple val(sample), path("${sample}.g.vcf.gz.tbi"), emit: tbi

    script:
    def mem       = task.memory ? "-Xmx${task.memory.toGiga()}g" : "-Xmx12g"
    def intervals = target_bed ? "--intervals ${target_bed} --interval-padding 100" : ""
    """
    mkdir -p tmp

    gatk --java-options "${mem}" HaplotypeCaller \\
        --input ${bam} \\
        --reference ${fasta} \\
        --dbsnp ${dbsnp} \\
        --output ${sample}.g.vcf.gz \\
        --emit-ref-confidence GVCF \\
        --min-base-quality-score ${params.min_base_qual} \\
        --minimum-mapping-quality ${params.min_map_qual} \\
        --sample-name ${sample} \\
        ${intervals} \\
        --tmp-dir ./tmp
    """
}

// ── JOINT GENOTYPING ─────────────────────────────────────────────────────────────────
process GATK_GENOTYPEGVCFS {
    tag "joint_genotyping"
    label 'process_high'
    publishDir "${params.outdir}/genotyped", mode: 'copy'

    container 'broadinstitute/gatk:4.4.0.0'

    input:
    path gvcfs_and_tbis   // collected list of [sample.g.vcf.gz, sample.g.vcf.gz.tbi]
    path fasta
    path fai
    path dict
    path dbsnp
    path dbsnp_tbi

    output:
    path "cohort.genotyped.vcf.gz",     emit: vcf
    path "cohort.genotyped.vcf.gz.tbi", emit: tbi

    script:
    def mem = task.memory ? "-Xmx${task.memory.toGiga()}g" : "-Xmx16g"
    def gvcf_args = gvcfs_and_tbis
        .findAll { it.name.endsWith('.g.vcf.gz') }
        .collect { "--variant ${it}" }
        .join(" \\\n        ")
    """
    mkdir -p tmp

    gatk --java-options "${mem}" CombineGVCFs \\
        --reference ${fasta} \\
        ${gvcf_args} \\
        --output cohort.combined.g.vcf.gz \\
        --tmp-dir ./tmp

    gatk --java-options "${mem}" GenotypeGVCFs \\
        --reference ${fasta} \\
        --variant cohort.combined.g.vcf.gz \\
        --dbsnp ${dbsnp} \\
        --output cohort.genotyped.vcf.gz \\
        --tmp-dir ./tmp
    """
}

// ── HARD VARIANT FILTRATION (SNPs + Indels) ──────────────────────────────────────────
process GATK_VARIANTFILTRATION {
    tag "variant_filtration"
    label 'process_medium'
    publishDir "${params.outdir}/filtered_vcf", mode: 'copy'

    container 'broadinstitute/gatk:4.4.0.0'

    input:
    path vcf
    path tbi
    path fasta
    path fai
    path dict

    output:
    path "cohort.filtered.snps.vcf.gz",     emit: snps_vcf
    path "cohort.filtered.indels.vcf.gz",   emit: indels_vcf
    path "cohort.filtered.snps.vcf.gz.tbi", emit: snps_tbi
    path "cohort.filtered.indels.vcf.gz.tbi", emit: indels_tbi

    script:
    def mem = task.memory ? "-Xmx${task.memory.toGiga()}g" : "-Xmx8g"
    """
    mkdir -p tmp

    # Extract SNPs
    gatk --java-options "${mem}" SelectVariants \\
        --reference ${fasta} \\
        --variant ${vcf} \\
        --select-type-to-include SNP \\
        --output cohort.raw.snps.vcf.gz

    # Hard filter SNPs (GATK best practices thresholds)
    gatk --java-options "${mem}" VariantFiltration \\
        --reference ${fasta} \\
        --variant cohort.raw.snps.vcf.gz \\
        --filter-expression "QD < 2.0"     --filter-name "QD2"  \\
        --filter-expression "FS > 60.0"    --filter-name "FS60" \\
        --filter-expression "MQ < 40.0"    --filter-name "MQ40" \\
        --filter-expression "MQRankSum < -12.5" --filter-name "MQRankSum-12.5" \\
        --filter-expression "ReadPosRankSum < -8.0" --filter-name "ReadPosRankSum-8" \\
        --output cohort.filtered.snps.vcf.gz

    # Extract Indels
    gatk --java-options "${mem}" SelectVariants \\
        --reference ${fasta} \\
        --variant ${vcf} \\
        --select-type-to-include INDEL \\
        --output cohort.raw.indels.vcf.gz

    # Hard filter Indels (GATK best practices thresholds)
    gatk --java-options "${mem}" VariantFiltration \\
        --reference ${fasta} \\
        --variant cohort.raw.indels.vcf.gz \\
        --filter-expression "QD < 2.0"     --filter-name "QD2"  \\
        --filter-expression "FS > 200.0"   --filter-name "FS200" \\
        --filter-expression "ReadPosRankSum < -20.0" --filter-name "ReadPosRankSum-20" \\
        --output cohort.filtered.indels.vcf.gz
    """
}
