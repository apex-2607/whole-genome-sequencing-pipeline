#!/bin/bash
# ============================================================
# WHOLE GENOME SEQUENCING (WGS) PIPELINE
# STEP 1: QC → ALIGNMENT → BQSR (Base Quality Score Recalibration)
# Tools: FastQC, Trimmomatic, BWA-MEM2, Samtools, Picard, GATK4
# ============================================================
# PURPOSE:
#   WGS aims to identify genetic variants (SNPs, Indels, SVs)
#   across the entire genome. Accurate variant calling demands:
#     1. High-quality, adapter-free reads (FastQC + Trimmomatic)
#     2. Accurate alignment to reference (BWA-MEM2)
#     3. Duplicate marking (Picard MarkDuplicates)
#     4. Base quality recalibration (GATK BQSR)
#   These steps define the GATK Best Practices preprocessing workflow.
# ============================================================

set -euo pipefail

# ---------- USER CONFIG ----------
RAW_DIR="data/raw"
PROC_DIR="data/processed"
REF="genome/reference.fa"            # Reference FASTA (must be indexed)
KNOWN_SITES="resources/dbsnp.vcf.gz" # Known variant sites for BQSR
THREADS=16
JAVA_OPTS="-Xmx16g"

mkdir -p "$PROC_DIR" results/aligned results/qc logs

echo "=============================================="
echo " WGS Pipeline: QC → Alignment → BQSR"
echo "=============================================="
echo "Start: $(date)"

# ---------- STEP 1: Reference indexing (run once) ----------
echo "[PRE] Indexing reference genome (if needed)..."
if [ ! -f "${REF}.bwt.2bit.64" ]; then
    bwa-mem2 index "$REF" 2> logs/bwa_index.log
    samtools faidx "$REF"
    gatk CreateSequenceDictionary -R "$REF" 2> logs/dict.log
    echo "  -> Reference indexed."
fi

# ---------- STEP 2: FastQC + Trimming ----------
echo "[1/5] Quality control and trimming..."

fastqc --threads "$THREADS" --outdir results/qc "$RAW_DIR"/*.fastq.gz \
    2> logs/fastqc.log

for R1 in "$RAW_DIR"/*_R1.fastq.gz; do
    SAMPLE=$(basename "$R1" _R1.fastq.gz)
    R2="$RAW_DIR/${SAMPLE}_R2.fastq.gz"

    trimmomatic PE -threads "$THREADS" -phred33 \
        "$R1" "$R2" \
        "$PROC_DIR/${SAMPLE}_R1_paired.fastq.gz"   \
        "$PROC_DIR/${SAMPLE}_R1_unpaired.fastq.gz" \
        "$PROC_DIR/${SAMPLE}_R2_paired.fastq.gz"   \
        "$PROC_DIR/${SAMPLE}_R2_unpaired.fastq.gz" \
        ILLUMINACLIP:adapters/TruSeq3-PE.fa:2:30:10:2:keepBothReads \
        LEADING:3 TRAILING:3 SLIDINGWINDOW:4:20 MINLEN:50 \
        2> logs/trim_"$SAMPLE".log
    echo "  Trimmed: $SAMPLE"
done

# ---------- STEP 3: BWA-MEM2 Alignment ----------
# Read Group (@RG) tags are CRITICAL for GATK — they encode:
#   ID: unique identifier; SM: sample name; LB: library;
#   PL: platform; PU: platform unit (for BQSR)

echo "[2/5] Aligning with BWA-MEM2..."

for R1 in "$PROC_DIR"/*_R1_paired.fastq.gz; do
    SAMPLE=$(basename "$R1" _R1_paired.fastq.gz)
    R2="$PROC_DIR/${SAMPLE}_R2_paired.fastq.gz"
    OUT_BAM="results/aligned/${SAMPLE}.sorted.bam"

    RG="@RG\tID:${SAMPLE}\tSM:${SAMPLE}\tLB:lib1\tPL:ILLUMINA\tPU:unit1"

    echo "  Aligning: $SAMPLE"

    bwa-mem2 mem \
        -t "$THREADS" \
        -R "$RG" \
        "$REF" "$R1" "$R2" \
        2> logs/bwa_"$SAMPLE".log \
    | samtools sort \
        -@ "$THREADS" \
        -o "$OUT_BAM" \
        -T "/tmp/${SAMPLE}_sort" \
        2>> logs/bwa_"$SAMPLE".log

    samtools index "$OUT_BAM"
    echo "    -> Aligned: $OUT_BAM"
done

# ---------- STEP 4: Mark PCR Duplicates (Picard) ----------
# PCR duplicates are artefacts that inflate variant allele frequencies.
# MarkDuplicates flags them so GATK can ignore them during variant calling.

echo "[3/5] Marking PCR duplicates (Picard)..."

for BAM in results/aligned/*.sorted.bam; do
    SAMPLE=$(basename "$BAM" .sorted.bam)

    gatk MarkDuplicates \
        $JAVA_OPTS \
        -I "$BAM" \
        -O "results/aligned/${SAMPLE}.markdup.bam" \
        -M "results/aligned/${SAMPLE}.dup_metrics.txt" \
        --REMOVE_DUPLICATES false \
        --OPTICAL_DUPLICATE_PIXEL_DISTANCE 2500 \
        2> logs/markdup_"$SAMPLE".log

    samtools index "results/aligned/${SAMPLE}.markdup.bam"
    echo "  Duplicates marked: $SAMPLE"
done

# ---------- STEP 5: Base Quality Score Recalibration (BQSR) ----------
# GATK BQSR corrects systematic errors in the base quality scores
# assigned by the sequencing platform, improving variant call accuracy.
# Requires a set of known variant sites (e.g., dbSNP) to distinguish
# true SNPs from sequencing errors during modeling.

echo "[4/5] Running BQSR..."

for BAM in results/aligned/*.markdup.bam; do
    SAMPLE=$(basename "$BAM" .markdup.bam)

    # Step 4a: Build recalibration model
    gatk BaseRecalibrator \
        $JAVA_OPTS \
        -I "$BAM" \
        -R "$REF" \
        --known-sites "$KNOWN_SITES" \
        -O "results/aligned/${SAMPLE}.recal.table" \
        2> logs/bqsr_"$SAMPLE".log

    # Step 4b: Apply recalibration
    gatk ApplyBQSR \
        $JAVA_OPTS \
        -I "$BAM" \
        -R "$REF" \
        --bqsr-recal-file "results/aligned/${SAMPLE}.recal.table" \
        -O "results/aligned/${SAMPLE}.bqsr.bam" \
        2>> logs/bqsr_"$SAMPLE".log

    samtools index "results/aligned/${SAMPLE}.bqsr.bam"
    echo "  BQSR complete: $SAMPLE"
done

# ---------- STEP 6: Alignment QC ----------
echo "[5/5] Computing alignment statistics..."

for BAM in results/aligned/*.bqsr.bam; do
    SAMPLE=$(basename "$BAM" .bqsr.bam)
    samtools flagstat "$BAM" > "results/qc/${SAMPLE}_flagstat.txt"
    samtools coverage "$BAM" > "results/qc/${SAMPLE}_coverage.txt"
done

multiqc results/qc logs/ --outdir results/qc/multiqc 2>/dev/null

echo ""
echo "=============================================="
echo " PREPROCESSING COMPLETE"
echo " Ready for variant calling: results/aligned/*.bqsr.bam"
echo "=============================================="
echo "End: $(date)"
