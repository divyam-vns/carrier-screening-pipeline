#!/usr/bin/env nextflow

/*
========================================================================================
    CARRIER SCREENING VARIANT CALLING PIPELINE
========================================================================================
    A DSL2 Nextflow pipeline for clinical-grade germline variant calling
    supporting carrier screening applications (autosomal recessive disorders).

    Workflow:
        1. FastQC       — Raw read quality control
        2. fastp        — Adapter trimming & read filtering
        3. BWA-MEM2     — Reference genome alignment
        4. Samtools     — BAM sorting, indexing, flagstat
        5. GATK         — MarkDuplicates → BaseRecalibration → HaplotypeCaller (GVCF)
        6. GATK         — GenotypeGVCFs → joint genotyping
        7. GATK         — Hard Variant Filtration (SNPs + Indels separately)
        8. MultiQC      — Aggregate QC report

    Author: Divya Mishra, Ph.D.
    GitHub: github.com/divya-mishra
========================================================================================
*/

nextflow.enable.dsl = 2

// ── PARAMETER DEFAULTS ──────────────────────────────────────────────────────────────
params.input          = null              // Path to samplesheet CSV
params.outdir         = "./results"       // Output directory
params.genome         = "GRCh38"         // Reference genome build
params.fasta          = null             // Reference FASTA path
params.fasta_fai      = null             // Reference FASTA index
params.dict           = null             // Reference sequence dictionary
params.bwa_index      = null             // BWA-MEM2 index prefix
params.dbsnp          = null             // dbSNP VCF for BQSR
params.dbsnp_tbi      = null             // dbSNP VCF index
params.known_indels   = null             // Known indels VCF for BQSR
params.known_indels_tbi = null           // Known indels VCF index
params.target_bed     = null             // Capture BED (optional; WGS if null)
params.min_depth      = 20               // Minimum depth threshold for QC
params.min_base_qual  = 20              // Minimum base quality
params.min_map_qual   = 20              // Minimum mapping quality
params.help           = false

// ── HELP MESSAGE ────────────────────────────────────────────────────────────────────
if (params.help) {
    log.info """
    ============================================================
     CARRIER SCREENING VARIANT CALLING PIPELINE
    ============================================================
    Usage:
        nextflow run main.nf \\
            --input samplesheet.csv \\
            --fasta /path/to/GRCh38.fa \\
            --bwa_index /path/to/bwa_index/ \\
            --dbsnp /path/to/dbsnp.vcf.gz \\
            --known_indels /path/to/known_indels.vcf.gz \\
            --outdir ./results

    Required:
        --input         Path to samplesheet CSV (sample,fastq_1,fastq_2,sex)
        --fasta         Reference FASTA file
        --bwa_index     BWA-MEM2 index directory
        --dbsnp         dbSNP VCF for BQSR (must be bgzipped + indexed)
        --known_indels  Known indels VCF for BQSR

    Optional:
        --outdir        Output directory [default: ./results]
        --genome        Genome build label [default: GRCh38]
        --target_bed    Capture BED file for WES (omit for WGS)
        --min_depth     Minimum coverage depth threshold [default: 20]
        --help          Show this help message

    Profiles:
        -profile docker     Run with Docker containers
        -profile singularity Run with Singularity
        -profile test       Run with bundled test data
    """.stripIndent()
    exit 0
}

// ── INPUT VALIDATION ────────────────────────────────────────────────────────────────
if (!params.input) {
    error "ERROR: --input samplesheet not specified. Use --help for usage."
}
if (!params.fasta) {
    error "ERROR: --fasta reference genome not specified."
}
if (!params.dbsnp) {
    error "ERROR: --dbsnp VCF not specified. Required for BQSR."
}
if (!params.known_indels) {
    error "ERROR: --known_indels VCF not specified. Required for BQSR."
}
if (!params.bwa_index) {
    error "ERROR: --bwa_index directory not specified."
}

// ── PRINT PIPELINE HEADER ───────────────────────────────────────────────────────────
log.info """
============================================================
 CARRIER SCREENING VARIANT CALLING PIPELINE
============================================================
 Input samplesheet : ${params.input}
 Reference genome  : ${params.fasta}
 BWA index         : ${params.bwa_index}
 Target BED        : ${params.target_bed ?: 'WGS (no BED)'}
 Output directory  : ${params.outdir}
 Genome build      : ${params.genome}
 Min depth (QC)    : ${params.min_depth}x
============================================================
""".stripIndent()

// ── IMPORT MODULES ──────────────────────────────────────────────────────────────────
include { FASTQC                  } from './modules/fastqc/main'
include { FASTP                   } from './modules/fastp/main'
include { BWA_MEM2                } from './modules/bwa_mem/main'
include { SAMTOOLS_SORT           } from './modules/samtools/main'
include { SAMTOOLS_INDEX          } from './modules/samtools/main'
include { SAMTOOLS_FLAGSTAT       } from './modules/samtools/main'
include { GATK_MARKDUPLICATES     } from './modules/gatk/main'
include { GATK_BQSR               } from './modules/gatk/main'
include { GATK_APPLYBQSR          } from './modules/gatk/main'
include { GATK_HAPLOTYPECALLER    } from './modules/gatk/main'
include { GATK_GENOTYPEGVCFS      } from './modules/gatk/main'
include { GATK_VARIANTFILTRATION  } from './modules/gatk/main'
include { MULTIQC                 } from './modules/multiqc/main'

// ── HELPER: PARSE SAMPLESHEET ───────────────────────────────────────────────────────
def parse_samplesheet(csv_file) {
    Channel
        .fromPath(csv_file)
        .splitCsv(header: true, strip: true)
        .map { row ->
            def sample   = row.sample
            def fastq_1  = file(row.fastq_1, checkIfExists: true)
            def fastq_2  = file(row.fastq_2, checkIfExists: true)
            def sex      = row.sex ?: "unknown"
            return tuple(sample, fastq_1, fastq_2, sex)
        }
}

// ── MAIN WORKFLOW ───────────────────────────────────────────────────────────────────
workflow {

    // 1. Read samplesheet
    ch_reads = parse_samplesheet(params.input)

    // 2. Raw read QC
    FASTQC(ch_reads.map { sample, fq1, fq2, sex -> tuple(sample, [fq1, fq2]) })

    // 3. Adapter trimming & read filtering
    FASTP(ch_reads.map { sample, fq1, fq2, sex -> tuple(sample, [fq1, fq2]) })

    // 4. Alignment to reference genome (using trimmed reads from fastp)
    BWA_MEM2(
        FASTP.out.reads,
        params.fasta,
        params.bwa_index
    )

    // 5. Sort and index BAM
    SAMTOOLS_SORT(BWA_MEM2.out.bam)
    SAMTOOLS_INDEX(SAMTOOLS_SORT.out.bam)
    SAMTOOLS_FLAGSTAT(SAMTOOLS_SORT.out.bam)

    // 6. Mark PCR duplicates
    ch_sorted_bam = SAMTOOLS_SORT.out.bam
        .join(SAMTOOLS_INDEX.out.bai)
    GATK_MARKDUPLICATES(ch_sorted_bam)

    // 7. Base Quality Score Recalibration (BQSR)
    ch_markdup_bam = GATK_MARKDUPLICATES.out.bam
        .join(GATK_MARKDUPLICATES.out.bai)
    GATK_BQSR(
        ch_markdup_bam,
        params.fasta,
        params.fasta_fai,
        params.dict,
        params.dbsnp,
        params.dbsnp_tbi,
        params.known_indels,
        params.known_indels_tbi,
        params.target_bed
    )
    GATK_APPLYBQSR(
        ch_markdup_bam.join(GATK_BQSR.out.table),
        params.fasta,
        params.fasta_fai,
        params.dict
    )

    // 8. Variant calling per sample (GVCF mode)
    ch_recal_bam = GATK_APPLYBQSR.out.bam
        .join(GATK_APPLYBQSR.out.bai)
    GATK_HAPLOTYPECALLER(
        ch_recal_bam,
        params.fasta,
        params.fasta_fai,
        params.dict,
        params.dbsnp,
        params.dbsnp_tbi,
        params.target_bed
    )

    // 9. Joint genotyping across all samples
    // Collect GVCF and TBI paths only (drop sample name) to avoid string/path mixing
    ch_gvcfs = GATK_HAPLOTYPECALLER.out.gvcf
        .map { sample, gvcf -> gvcf }
        .collect()
    ch_tbis = GATK_HAPLOTYPECALLER.out.tbi
        .map { sample, tbi -> tbi }
        .collect()
    ch_gvcfs_and_tbis = ch_gvcfs.combine(ch_tbis)
    GATK_GENOTYPEGVCFS(
        ch_gvcfs_and_tbis,
        params.fasta,
        params.fasta_fai,
        params.dict,
        params.dbsnp,
        params.dbsnp_tbi
    )

    // 10. Hard filter variants (SNPs + Indels separately)
    GATK_VARIANTFILTRATION(
        GATK_GENOTYPEGVCFS.out.vcf,
        GATK_GENOTYPEGVCFS.out.tbi,
        params.fasta,
        params.fasta_fai,
        params.dict
    )

    // 11. Aggregate QC report
    ch_multiqc_files = Channel.empty()
        .mix(FASTQC.out.zip)
        .mix(FASTP.out.json)
        .mix(SAMTOOLS_FLAGSTAT.out.flagstat)
        .mix(GATK_MARKDUPLICATES.out.metrics)
        .mix(GATK_BQSR.out.table)
        .collect()
    MULTIQC(ch_multiqc_files)
}

// ── ON COMPLETE ─────────────────────────────────────────────────────────────────────
workflow.onComplete {
    log.info """
    ============================================================
     Pipeline completed: ${workflow.success ? 'SUCCESS' : 'FAILED'}
    ============================================================
     Duration    : ${workflow.duration}
     Output dir  : ${params.outdir}
     Work dir    : ${workflow.workDir}
    ============================================================
    """.stripIndent()
}
