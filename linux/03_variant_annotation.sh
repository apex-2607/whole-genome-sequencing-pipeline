#!/bin/bash
# ============================================================
# WGS STEP 3: VARIANT ANNOTATION
# Tools: SnpEff (functional effect), bcftools (filtering),
#        SnpSift (filter annotated VCF)
# ============================================================
# PURPOSE:
#   Raw variants are genomic coordinates — we need to know:
#     - Does this SNP fall in an exon, intron, UTR, or promoter?
#     - Is it synonymous or non-synonymous?
#     - Does it cause a stop codon, frameshift, or splice disruption?
#     - What is its population frequency (gnomAD, dbSNP)?
#     - Is it predicted deleterious (SIFT, PolyPhen)?
#   SnpEff annotates functional effects; SnpSift filters by them.
# ============================================================

set -euo pipefail

VCF_DIR="results/vcf"
ANNOT_DIR="results/annotation"
SNPEFF_DB="GRCh38.99"   # Change to your genome: e.g., GRCm38.99, Fusarium_solani
THREADS=8

mkdir -p "$ANNOT_DIR" logs

echo "=============================================="
echo " WGS: Variant Annotation with SnpEff"
echo "=============================================="

# ---------- STEP 1: Download SnpEff database (once) ----------
echo "[PRE] Downloading SnpEff database: $SNPEFF_DB..."
if [ ! -d "snpeff_data/$SNPEFF_DB" ]; then
    snpEff download "$SNPEFF_DB" -dataDir snpeff_data -v 2> logs/snpeff_download.log
fi

# ---------- STEP 2: Run SnpEff annotation ----------
# Annotates each variant with predicted functional effects:
#   - Variant type: SNV, MNV, insertion, deletion
#   - Effect: missense, nonsense, synonymous, splice site, etc.
#   - Impact: HIGH, MODERATE, LOW, MODIFIER
#   - Affected gene, transcript, exon, codon change

echo "[1/4] Annotating variants with SnpEff..."

snpEff ann \
    -v \
    -dataDir snpeff_data \
    -stats "$ANNOT_DIR/snpeff_summary.html" \
    -csvStats "$ANNOT_DIR/snpeff_summary.csv" \
    "$SNPEFF_DB" \
    "$VCF_DIR/final_variants.vcf.gz" \
    > "$ANNOT_DIR/annotated.vcf" \
    2> logs/snpeff.log

bgzip -f "$ANNOT_DIR/annotated.vcf"
tabix -p vcf "$ANNOT_DIR/annotated.vcf.gz"

echo "  -> Annotated VCF: $ANNOT_DIR/annotated.vcf.gz"

# ---------- STEP 3: Filter by impact/effect with SnpSift ----------
echo "[2/4] Filtering HIGH and MODERATE impact variants..."

# HIGH impact: stop gained, frameshift, splice acceptor/donor
SnpSift filter \
    "(ANN[*].IMPACT = 'HIGH') | (ANN[*].IMPACT = 'MODERATE')" \
    "$ANNOT_DIR/annotated.vcf.gz" \
    > "$ANNOT_DIR/high_moderate_impact.vcf" \
    2> logs/snpsift_filter.log

echo "  -> High/Moderate impact VCF: $ANNOT_DIR/high_moderate_impact.vcf"

# HIGH impact only
SnpSift filter \
    "ANN[*].IMPACT = 'HIGH'" \
    "$ANNOT_DIR/annotated.vcf.gz" \
    > "$ANNOT_DIR/high_impact_only.vcf"

# ---------- STEP 4: Extract tabular annotation ----------
# Convert VCF annotations to TSV for R/Python analysis

echo "[3/4] Extracting annotations to TSV..."

SnpSift extractFields -s "," -e "." \
    "$ANNOT_DIR/annotated.vcf.gz" \
    CHROM POS REF ALT FILTER \
    "ANN[0].GENE" "ANN[0].EFFECT" "ANN[0].IMPACT" \
    "ANN[0].HGVS_P" "ANN[0].HGVS_C" \
    "ANN[0].RANK" "ANN[0].BIOTYPE" \
    "GEN[*].GT" "GEN[*].DP" \
    > "$ANNOT_DIR/annotation_table.tsv" \
    2> logs/snpsift_extract.log

echo "  -> Annotation table: $ANNOT_DIR/annotation_table.tsv"

# ---------- STEP 5: Summary statistics ----------
echo "[4/4] Summary of annotated variants..."

echo "=== Impact distribution ==="
SnpSift filter "ANN[*].IMPACT = 'HIGH'" "$ANNOT_DIR/annotated.vcf.gz" | \
    grep -v "^#" | wc -l | awk '{print "HIGH: "$1}'

SnpSift filter "ANN[*].IMPACT = 'MODERATE'" "$ANNOT_DIR/annotated.vcf.gz" | \
    grep -v "^#" | wc -l | awk '{print "MODERATE: "$1}'

SnpSift filter "ANN[*].IMPACT = 'LOW'" "$ANNOT_DIR/annotated.vcf.gz" | \
    grep -v "^#" | wc -l | awk '{print "LOW: "$1}'

echo ""
echo "=============================================="
echo " ANNOTATION COMPLETE"
echo " Annotated VCF:      $ANNOT_DIR/annotated.vcf.gz"
echo " Annotation table:   $ANNOT_DIR/annotation_table.tsv"
echo " SnpEff summary:     $ANNOT_DIR/snpeff_summary.html"
echo "=============================================="
