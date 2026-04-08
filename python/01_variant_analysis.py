#!/usr/bin/env python3
"""
============================================================
WGS — Python Variant Analysis
Tools: cyvcf2, pysam, pandas, matplotlib, seaborn
============================================================
PURPOSE:
    Python-based VCF parsing and analysis:
      1. Parse annotated VCF with cyvcf2
      2. Compute per-sample genotype statistics
      3. Build variant matrix for population analysis
      4. Ti/Tv ratio and substitution spectrum
      5. Coverage uniformity analysis with pysam
      6. Export variant tables for downstream use
============================================================
"""

import os
import sys
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
import seaborn as sns
from collections import defaultdict
from itertools import product

try:
    from cyvcf2 import VCF
    CYVCF2_AVAILABLE = True
except ImportError:
    print("Install cyvcf2: conda install -c bioconda cyvcf2")
    CYVCF2_AVAILABLE = False

try:
    import pysam
    PYSAM_AVAILABLE = True
except ImportError:
    print("Install pysam: conda install -c bioconda pysam")
    PYSAM_AVAILABLE = False

OUTPUT_DIR = "results/python_variant_analysis"
os.makedirs(OUTPUT_DIR, exist_ok=True)

# ============================================================
# SECTION 1: Parse annotated VCF
# ============================================================

VCF_PATH = "results/annotation/annotated.vcf.gz"

def parse_vcf(vcf_path: str) -> pd.DataFrame:
    """Parse a VCF file into a pandas DataFrame."""
    if not CYVCF2_AVAILABLE:
        print("cyvcf2 not available, loading from TSV...")
        return pd.read_csv("results/annotation/annotation_table.tsv",
                           sep="\t", comment="#")

    vcf = VCF(vcf_path)
    records = []

    for variant in vcf:
        # Skip non-PASS variants
        if variant.FILTER and variant.FILTER != "PASS":
            continue

        # Extract ANN field (SnpEff annotation)
        ann = variant.INFO.get("ANN", "")
        first_ann = ann.split(",")[0].split("|") if ann else [""] * 20

        record = {
            "CHROM":  variant.CHROM,
            "POS":    variant.POS,
            "REF":    variant.REF,
            "ALT":    ",".join(str(a) for a in variant.ALT),
            "QUAL":   variant.QUAL,
            "FILTER": variant.FILTER or "PASS",
            "GENE":   first_ann[3] if len(first_ann) > 3 else "",
            "EFFECT": first_ann[1] if len(first_ann) > 1 else "",
            "IMPACT": first_ann[2] if len(first_ann) > 2 else "",
            "HGVS_P": first_ann[10] if len(first_ann) > 10 else "",
        }

        # Extract genotypes per sample
        for i, sample in enumerate(vcf.samples):
            gt = variant.genotypes[i]
            record[f"GT_{sample}"] = f"{gt[0]}/{gt[1]}" if gt else "./."

        records.append(record)

    return pd.DataFrame(records)

print("Parsing VCF...")
df = parse_vcf(VCF_PATH)
print(f"Total PASS variants: {len(df)}")

# ============================================================
# SECTION 2: Variant type and substitution spectrum
# ============================================================

def classify_variant(ref: str, alt: str) -> str:
    """Classify variant as SNV, insertion, deletion, or complex."""
    if pd.isna(ref) or pd.isna(alt):
        return "Unknown"
    if len(ref) == 1 and len(alt) == 1:
        return "SNV"
    elif len(ref) < len(alt):
        return "Insertion"
    elif len(ref) > len(alt):
        return "Deletion"
    return "Complex"

COMPLEMENT = str.maketrans("ACGT", "TGCA")

def normalize_substitution(ref: str, alt: str) -> str:
    """Normalize to pyrimidine context (C or T as reference base)."""
    if ref in ("A", "G"):
        return f"{ref.translate(COMPLEMENT)}>{alt.translate(COMPLEMENT)}"
    return f"{ref}>{alt}"

df["var_type"]    = df.apply(lambda r: classify_variant(r["REF"], r["ALT"]), axis=1)
snvs = df[df["var_type"] == "SNV"].copy()
snvs["norm_sub"]  = snvs.apply(lambda r: normalize_substitution(r["REF"], r["ALT"]), axis=1)
snvs["ti_tv"]     = snvs["norm_sub"].apply(
    lambda s: "Transition" if s in ("C>T", "T>C") else "Transversion"
)

# Ti/Tv ratio
ti  = (snvs["ti_tv"] == "Transition").sum()
tv  = (snvs["ti_tv"] == "Transversion").sum()
titv = ti / tv if tv > 0 else float("inf")
print(f"Ti/Tv ratio: {titv:.3f}  (Transitions: {ti}, Transversions: {tv})")

# Substitution spectrum plot
sub_order = ["C>A", "C>G", "C>T", "T>A", "T>C", "T>G"]
sub_colors = {"C>A": "#00ADEF", "C>G": "#000000", "C>T": "#E62525",
              "T>A": "#BBBBBB", "T>C": "#A1CE63", "T>G": "#EFC4C0"}
sub_counts = snvs["norm_sub"].value_counts().reindex(sub_order, fill_value=0)

fig, ax = plt.subplots(figsize=(8, 5))
bars = ax.bar(sub_order, sub_counts.values,
              color=[sub_colors[s] for s in sub_order], edgecolor="black")
ax.set_xlabel("Substitution Type", fontsize=12)
ax.set_ylabel("Count", fontsize=12)
ax.set_title(f"SNV Substitution Spectrum (Ti/Tv = {titv:.2f})", fontsize=13)
ax.grid(axis="y", alpha=0.3)
fig.tight_layout()
fig.savefig(f"{OUTPUT_DIR}/substitution_spectrum.png", dpi=150)
plt.close()

# ============================================================
# SECTION 3: Impact distribution
# ============================================================

impact_order  = ["HIGH", "MODERATE", "LOW", "MODIFIER"]
impact_colors = {"HIGH": "#D73027", "MODERATE": "#FC8D59",
                 "LOW": "#91CF60", "MODIFIER": "#FFFFBF"}

impact_counts = df["IMPACT"].value_counts().reindex(impact_order, fill_value=0)

fig, ax = plt.subplots(figsize=(7, 4))
ax.bar(impact_order, impact_counts.values,
       color=[impact_colors[i] for i in impact_order], edgecolor="black")
for i, (imp, n) in enumerate(zip(impact_order, impact_counts.values)):
    ax.text(i, n + 20, str(n), ha="center", fontsize=10)
ax.set_title("Variant Functional Impact Distribution", fontsize=13)
ax.set_xlabel("Impact"); ax.set_ylabel("Number of Variants")
ax.grid(axis="y", alpha=0.3)
fig.tight_layout()
fig.savefig(f"{OUTPUT_DIR}/impact_distribution.png", dpi=150)
plt.close()

# ============================================================
# SECTION 4: Per-sample genotype statistics
# ============================================================

gt_cols = [c for c in df.columns if c.startswith("GT_")]
samples = [c.replace("GT_", "") for c in gt_cols]

gt_stats = []
for col, sample in zip(gt_cols, samples):
    gt_series = df[col].fillna("./.").astype(str)
    stats = {
        "sample":    sample,
        "hom_ref":   (gt_series == "0/0").sum(),
        "het":       (gt_series.isin(["0/1", "1/0"])).sum(),
        "hom_alt":   (gt_series == "1/1").sum(),
        "missing":   gt_series.str.contains(r"\.", regex=True).sum(),
        "total_var": (gt_series != "0/0").sum()
    }
    gt_stats.append(stats)

gt_df = pd.DataFrame(gt_stats)
gt_df.to_csv(f"{OUTPUT_DIR}/per_sample_genotype_stats.csv", index=False)
print("\nPer-sample genotype statistics:")
print(gt_df.to_string(index=False))

# ============================================================
# SECTION 5: Coverage analysis with pysam
# ============================================================

if PYSAM_AVAILABLE:
    print("\nAnalyzing coverage uniformity...")

    for bam_file in sorted(__import__("glob").glob("results/aligned/*.bqsr.bam")):
        sample = os.path.basename(bam_file).replace(".bqsr.bam", "")
        bam    = pysam.AlignmentFile(bam_file, "rb")

        depth_data = []
        for chrom in list(bam.references)[:5]:   # First 5 chromosomes
            for col in bam.pileup(chrom, max_depth=10000):
                depth_data.append(col.n)

        if depth_data:
            depth_arr = np.array(depth_data)
            mean_dp = depth_arr.mean()
            pct_10x = (depth_arr >= 10).mean() * 100
            pct_30x = (depth_arr >= 30).mean() * 100
            print(f"  {sample}: mean={mean_dp:.1f}x, ≥10x={pct_10x:.1f}%, ≥30x={pct_30x:.1f}%")
        bam.close()

# ============================================================
# SECTION 6: Export tables
# ============================================================

df.to_csv(f"{OUTPUT_DIR}/all_variants_parsed.csv", index=False)
df[df["IMPACT"] == "HIGH"].to_csv(f"{OUTPUT_DIR}/high_impact_variants.csv", index=False)
snvs[["CHROM", "POS", "REF", "ALT", "GENE", "norm_sub", "ti_tv", "IMPACT"]].to_csv(
    f"{OUTPUT_DIR}/snv_substitution_table.csv", index=False
)

print(f"\nAll outputs saved to: {OUTPUT_DIR}/")
print("WGS Python analysis COMPLETE.")
