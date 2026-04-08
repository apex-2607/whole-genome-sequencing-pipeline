#!/bin/bash
# ============================================================
# WGS STEP 2: VARIANT CALLING — GATK4 HaplotypeCaller
# Tools: GATK4 HaplotypeCaller, GenomicsDBImport, GenotypeGVCFs
# ============================================================
# PURPOSE:
#   GATK4 GVCF workflow for joint genotyping:
#     1. HaplotypeCaller per sample → GVCF (genomic VCF)
#     2. GenomicsDBImport → consolidate all sample GVCFs
#     3. GenotypeGVCFs → joint genotyping
#   Joint genotyping improves sensitivity at low allele frequencies
#   by leveraging information across all samples simultaneously.
# ============================================================

set -euo pipefail

REF="genome/reference.fa"
ALIGNED_DIR="results/aligned"
GVCF_DIR="results/gvcf"
VCF_DIR="results/vcf"
JAVA_OPTS="-Xmx16g"
THREADS=8

mkdir -p "$GVCF_DIR" "$VCF_DIR" logs/gatk

echo "=============================================="
echo " WGS: GATK4 Variant Calling"
echo "=============================================="
echo "Start: $(date)"

# ---------- STEP 1: HaplotypeCaller per sample → GVCF ----------
# -ERC GVCF mode: emits all positions (called + uncalled) with
# confidence scores. This is needed for joint genotyping later.

echo "[1/3] HaplotypeCaller (GVCF mode) per sample..."

for BAM in "$ALIGNED_DIR"/*.bqsr.bam; do
    SAMPLE=$(basename "$BAM" .bqsr.bam)
    OUT_GVCF="$GVCF_DIR/${SAMPLE}.g.vcf.gz"

    if [ -f "$OUT_GVCF" ]; then
        echo "  Skipping $SAMPLE (GVCF already exists)"
        continue
    fi

    echo "  Calling variants: $SAMPLE"

    gatk HaplotypeCaller \
        $JAVA_OPTS \
        -R "$REF" \
        -I "$BAM" \
        -O "$OUT_GVCF" \
        -ERC GVCF \
        --pcr-indel-model CONSERVATIVE \
        --native-pair-hmm-threads "$THREADS" \
        2> logs/gatk/haplocaller_"$SAMPLE".log

    echo "    -> GVCF created: $OUT_GVCF"
done

# ---------- STEP 2: Consolidate GVCFs with GenomicsDBImport ----------
# Creates a GenomicsDB data store for efficient joint genotyping.
# --intervals: specify which chromosomes/regions to process
# --batch-size: number of samples to process in parallel batches

echo "[2/3] Consolidating GVCFs with GenomicsDBImport..."

GVCF_LIST=""
for GVCF in "$GVCF_DIR"/*.g.vcf.gz; do
    GVCF_LIST="$GVCF_LIST -V $GVCF"
done

# Get chromosome names from reference dictionary
INTERVALS=$(grep "^@SQ" genome/reference.dict | \
            awk '{print $2}' | sed 's/SN://' | \
            tr '\n' ',' | sed 's/,$//')

rm -rf "$VCF_DIR/genomicsdb"   # Remove if re-running

gatk GenomicsDBImport \
    $JAVA_OPTS \
    $GVCF_LIST \
    --genomicsdb-workspace-path "$VCF_DIR/genomicsdb" \
    --intervals "$INTERVALS" \
    --reader-threads 4 \
    --batch-size 50 \
    2> logs/gatk/genomicsdb.log

echo "  -> GenomicsDB created."

# ---------- STEP 3: Joint Genotyping ----------
echo "[3/4] Joint genotyping with GenotypeGVCFs..."

gatk GenotypeGVCFs \
    $JAVA_OPTS \
    -R "$REF" \
    -V gendb://"$VCF_DIR/genomicsdb" \
    -O "$VCF_DIR/raw_variants.vcf.gz" \
    --dbsnp resources/dbsnp.vcf.gz \
    2> logs/gatk/genotypegvcfs.log

echo "  -> Raw variants: $VCF_DIR/raw_variants.vcf.gz"

# ---------- STEP 4: Variant Filtration ----------
# VQSR (Variant Quality Score Recalibration) is preferred for large
# cohorts (>30 samples). For smaller datasets, use hard filters.

echo "[4/4] Applying hard filters (SNPs and Indels separately)..."

# SNP extraction and filtering
gatk SelectVariants -R "$REF" \
    -V "$VCF_DIR/raw_variants.vcf.gz" \
    --select-type-to-include SNP \
    -O "$VCF_DIR/raw_snps.vcf.gz" \
    2> logs/gatk/select_snps.log

gatk VariantFiltration -R "$REF" \
    -V "$VCF_DIR/raw_snps.vcf.gz" \
    --filter-expression "QD < 2.0"     --filter-name "QD2"      \
    --filter-expression "FS > 60.0"    --filter-name "FS60"     \
    --filter-expression "MQ < 40.0"    --filter-name "MQ40"     \
    --filter-expression "MQRankSum < -12.5" --filter-name "MQRankSum-12.5" \
    --filter-expression "ReadPosRankSum < -8.0" --filter-name "ReadPosRankSum-8" \
    -O "$VCF_DIR/filtered_snps.vcf.gz" \
    2> logs/gatk/filter_snps.log

# Indel extraction and filtering
gatk SelectVariants -R "$REF" \
    -V "$VCF_DIR/raw_variants.vcf.gz" \
    --select-type-to-include INDEL \
    -O "$VCF_DIR/raw_indels.vcf.gz" \
    2> logs/gatk/select_indels.log

gatk VariantFiltration -R "$REF" \
    -V "$VCF_DIR/raw_indels.vcf.gz" \
    --filter-expression "QD < 2.0"   --filter-name "QD2"     \
    --filter-expression "FS > 200.0" --filter-name "FS200"   \
    --filter-expression "ReadPosRankSum < -20.0" --filter-name "ReadPosRankSum-20" \
    -O "$VCF_DIR/filtered_indels.vcf.gz" \
    2> logs/gatk/filter_indels.log

# Merge filtered SNPs and Indels
gatk MergeVcfs \
    -I "$VCF_DIR/filtered_snps.vcf.gz" \
    -I "$VCF_DIR/filtered_indels.vcf.gz" \
    -O "$VCF_DIR/final_variants.vcf.gz" \
    2> logs/gatk/merge.log

# Summary statistics
echo ""
echo "=== Variant Summary ==="
echo "Raw variants:"
bcftools stats "$VCF_DIR/raw_variants.vcf.gz" | grep "^SN"
echo "Filtered variants (PASS only):"
bcftools view -f PASS "$VCF_DIR/final_variants.vcf.gz" | bcftools stats | grep "^SN"

echo ""
echo "=============================================="
echo " VARIANT CALLING COMPLETE"
echo " Final VCF: $VCF_DIR/final_variants.vcf.gz"
echo "=============================================="
echo "End: $(date)"
