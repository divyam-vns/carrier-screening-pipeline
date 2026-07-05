# 🧬 Carrier Screening Variant Calling Pipeline

[![Nextflow](https://img.shields.io/badge/nextflow%20DSL2-%E2%89%A523.04.0-23aa62.svg)](https://www.nextflow.io/)
[![run with docker](https://img.shields.io/badge/run%20with-docker-0db7ed?logo=docker)](https://www.docker.com/)
[![run with singularity](https://img.shields.io/badge/run%20with-singularity-1d355c.svg)](https://sylabs.io/docs/)
[![GATK](https://img.shields.io/badge/GATK-4.4.0-blue)](https://gatk.broadinstitute.org/)

A **production-grade Nextflow DSL2 pipeline** for clinical germline variant calling supporting carrier screening applications (autosomal recessive disorders). Built following GATK Best Practices and nf-core design conventions.

---

## 🗺️ Pipeline Overview

```
Raw FASTQ
    │
    ├── FastQC          → Raw read quality control
    ├── fastp           → Adapter trimming & read filtering
    │
    └── BWA-MEM2        → Alignment to GRCh38
            │
            ├── Samtools sort/index/flagstat
            │
            └── GATK MarkDuplicates
                    │
                    └── GATK BQSR (BaseRecalibrator → ApplyBQSR)
                            │
                            └── GATK HaplotypeCaller (GVCF mode, per sample)
                                    │
                                    └── GATK GenotypeGVCFs (joint genotyping)
                                            │
                                            └── GATK VariantFiltration
                                                (Hard filter SNPs + Indels)
                                                    │
                                                    └── MultiQC report
```

---

## ✅ Features

- **DSL2 modular architecture** — each tool is an independent, reusable module
- **GATK4 Best Practices** — MarkDuplicates → BQSR → HaplotypeCaller (GVCF) → Joint Genotyping
- **Hard variant filtration** — GATK-recommended thresholds for SNPs and Indels separately
- **Multi-profile support** — Docker, Singularity, SLURM HPC, AWS Batch
- **Automatic QC reporting** — MultiQC aggregates FastQC, fastp, flagstat, and MarkDuplicates metrics
- **Execution reports** — Nextflow HTML report, timeline, trace, and DAG
- **WES & WGS support** — optional `--target_bed` for capture-based sequencing
- **Retry logic** — automatic memory/CPU retry on resource failures
- **PHI-ready** — output structure supports audit trails for clinical environments

---

## 📋 Requirements

| Tool | Version | Purpose |
|---|---|---|
| Nextflow | ≥ 23.04.0 | Workflow orchestration |
| Java | ≥ 11 | Nextflow runtime |
| Docker or Singularity | Any | Container execution |

---

## 🚀 Quick Start

### 1. Install Nextflow
```bash
curl -s https://get.nextflow.io | bash
sudo mv nextflow /usr/local/bin/
nextflow -version
```

### 2. Clone this repository
```bash
git clone https://github.com/divyam-vns/carrier-screening-pipeline.git
cd carrier-screening-pipeline
```

### 3. Prepare your samplesheet

Create a CSV file (`samplesheet.csv`) with the following columns:

```csv
sample,fastq_1,fastq_2,sex
SAMPLE001,/data/SAMPLE001_R1.fastq.gz,/data/SAMPLE001_R2.fastq.gz,F
SAMPLE002,/data/SAMPLE002_R1.fastq.gz,/data/SAMPLE002_R2.fastq.gz,M
```

### 4. Run the pipeline

**With Docker:**
```bash
nextflow run main.nf \
    -profile docker \
    --input samplesheet.csv \
    --fasta /ref/GRCh38.fa \
    --bwa_index /ref/bwa_index/ \
    --dbsnp /ref/dbsnp_146.hg38.vcf.gz \
    --known_indels /ref/Mills_and_1000G_gold_standard.indels.hg38.vcf.gz \
    --outdir ./results
```

**On SLURM HPC:**
```bash
nextflow run main.nf \
    -profile slurm,singularity \
    --input samplesheet.csv \
    --fasta /ref/GRCh38.fa \
    --bwa_index /ref/bwa_index/ \
    --dbsnp /ref/dbsnp_146.hg38.vcf.gz \
    --known_indels /ref/Mills_and_1000G_gold_standard.indels.hg38.vcf.gz \
    --outdir ./results
```

**With WES (capture BED):**
```bash
nextflow run main.nf \
    -profile docker \
    --input samplesheet.csv \
    --fasta /ref/GRCh38.fa \
    --bwa_index /ref/bwa_index/ \
    --dbsnp /ref/dbsnp_146.hg38.vcf.gz \
    --known_indels /ref/Mills_and_1000G_gold_standard.indels.hg38.vcf.gz \
    --target_bed /ref/exome_capture.bed \
    --outdir ./results
```

---

## ⚙️ Parameters

| Parameter | Description | Default |
|---|---|---|
| `--input` | Path to samplesheet CSV | Required |
| `--fasta` | Reference genome FASTA | Required |
| `--bwa_index` | BWA-MEM2 index directory | Required |
| `--dbsnp` | dbSNP VCF (bgzipped + indexed) | Required |
| `--known_indels` | Known indels VCF for BQSR | Required |
| `--outdir` | Output directory | `./results` |
| `--genome` | Genome build label | `GRCh38` |
| `--target_bed` | Capture BED for WES (omit for WGS) | `null` |
| `--min_depth` | Minimum depth threshold | `20` |
| `--min_base_qual` | Minimum base quality score | `20` |
| `--min_map_qual` | Minimum mapping quality | `20` |

---

## 📂 Output Structure

```
results/
├── fastqc/
│   └── {sample}/           # Raw read QC (HTML + ZIP)
├── fastp/
│   └── {sample}/           # Trimming report (JSON + HTML)
├── bam/
│   └── {sample}/           # Sorted BAM files
├── flagstat/
│   └── {sample}/           # Samtools flagstat summary
├── markduplicates/
│   └── {sample}/           # Duplicate metrics
├── recalibrated/
│   └── {sample}/           # BQSR-corrected BAM
├── gvcfs/
│   └── {sample}/           # Per-sample GVCF files
├── genotyped/
│   └── cohort.genotyped.vcf.gz   # Joint-called VCF
├── filtered_vcf/
│   ├── cohort.filtered.snps.vcf.gz    # Filtered SNPs
│   └── cohort.filtered.indels.vcf.gz  # Filtered Indels
├── multiqc/
│   └── multiqc_report.html  # Aggregate QC report
└── pipeline_info/
    ├── execution_report.html
    ├── execution_timeline.html
    ├── execution_trace.txt
    └── pipeline_dag.svg
```

---

## 🔬 Clinical Application

This pipeline supports germline variant detection for carrier screening of autosomal recessive disorders, including:

- **Cystic Fibrosis** (CFTR)
- **Spinal Muscular Atrophy** (SMN1)
- **Fragile X Syndrome** (FMR1)
- **Sickle Cell Disease / Hemoglobinopathies** (HBB)
- **Hereditary Hearing Loss** (GJB2, GJB6)
- Extended expanded carrier screening panels (ECS)

Variant output (VCF) is compatible with downstream annotation tools (ANNOVAR, VEP, SnpEff) and clinical variant interpretation platforms.

---

## 🔧 Variant Filtration Thresholds

### SNP Hard Filters (GATK Best Practices)
| Filter | Threshold | Reason |
|---|---|---|
| QD < 2.0 | Quality by Depth | Low-quality sites |
| FS > 60.0 | Fisher Strand | Strand bias |
| MQ < 40.0 | Mapping Quality | Poor alignment |
| MQRankSum < -12.5 | MQ Rank Sum | Ref vs Alt mapping quality |
| ReadPosRankSum < -8.0 | Read Position | End-of-read artifacts |

### Indel Hard Filters
| Filter | Threshold |
|---|---|
| QD < 2.0 | Quality by Depth |
| FS > 200.0 | Fisher Strand |
| ReadPosRankSum < -20.0 | Read Position |

---

## 📦 Reference Data

Download GATK bundle resources from:
- **Reference genome (GRCh38):** [Broad Institute GATK Bundle](https://console.cloud.google.com/storage/browser/genomics-public-data/resources/broad/hg38)
- **dbSNP:** `dbsnp_146.hg38.vcf.gz`
- **Known indels:** `Mills_and_1000G_gold_standard.indels.hg38.vcf.gz`
- **BWA index:** Pre-built or build with `bwa-mem2 index GRCh38.fa`

---

## 🏗️ Architecture Notes

- Built with **Nextflow DSL2** — fully modular, each process in its own module file
- Follows **nf-core** conventions for module structure and config profiles
- **Docker containers** sourced from BioContainers and Broad Institute
- Compatible with **local**, **SLURM HPC**, and **AWS Batch** execution
- Designed for **reproducibility** — all containers are version-pinned

---

## 👤 Author

**Divya Mishra, Ph.D.**
Molecular Geneticist | Bioinformatics Scientist | Clinical Genomics

- PhD, Molecular Genetics — Fujita Health University, Japan
- Former: Senior Bioinformatics Specialist, Quest Diagnostics – Blueprint Genetics (CAP/CLIA)
- Skills: Python, R, Nextflow, GATK, NGS pipelines, WES/WGS, RNA-seq, clinical genomics

---

## 📄 License

MIT License — see [LICENSE](LICENSE) for details.

---

## 📚 References

1. Van der Auwera GA & O'Connor BD. (2020). *Genomics in the Cloud*. O'Reilly Media.
2. GATK Best Practices: https://gatk.broadinstitute.org/hc/en-us/articles/360035535932
3. nf-core pipeline standards: https://nf-co.re/docs/guidelines
4. Di Tommaso P, et al. (2017). Nextflow enables reproducible computational workflows. *Nature Biotechnology*.
