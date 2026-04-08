# 🧬 Whole Genome Sequencing (WGS) Analysis Pipeline

> **Complete GATK4 Best Practices WGS workflow** — from raw reads through variant calling, annotation, and biological interpretation.

---

## 📌 Why Whole Genome Sequencing?

WGS sequences the **entire genome** of an organism, giving you access to:

- **All genetic variants** — SNPs, small insertions/deletions (Indels), structural variants (SVs), and copy number variants (CNVs)
- **Non-coding regions** — promoters, enhancers, UTRs, introns (missed by WES and RNA-seq)
- **Accurate allele frequencies** — critical for population genetics, evolutionary studies, and cancer
- **Phasing information** — determine which variants are on the same chromosome

**WGS vs Other Approaches:**
| Approach | Genome Coverage | Coding Regions | Non-coding | Expression | Cost |
|----------|----------------|----------------|------------|-----------|------|
| WGS | 100% | ✅ | ✅ | ❌ | High |
| WES | 1-2% | ✅ | ❌ | ❌ | Medium |
| RNA-seq | Expressed only | ✅ | Limited | ✅ | Medium |
| Targeted Panel | <0.1% | Selected | ❌ | ❌ | Low |

**Key applications:** pathogen genomics, evolutionary genomics, cancer mutation profiling, population studies, fungal genetics (*Fusarium solani*)

---

## 🔬 How the Pipeline Works

```
Raw FASTQ reads (WGS)
     │
     ▼
[1] QC → Trimming (FastQC + Trimmomatic)
     │
     ▼
[2] Alignment (BWA-MEM2, splice-unaware for DNA)
     │  Add Read Group tags (critical for GATK)
     ▼
[3] Preprocessing (GATK Best Practices)
     │  MarkDuplicates → BaseQSR (BQSR)
     ▼
[4] Variant Calling (GATK HaplotypeCaller)
     │  Per-sample GVCF → GenomicsDBImport → GenotypeGVCFs
     │  Hard filter SNPs (QD, FS, MQ) + Indels (QD, FS)
     ▼
[5] Variant Annotation (SnpEff + SnpSift)
     │  Functional effect, impact level, HGVS notation
     ▼
[6] R Analysis (vcfR, ggplot2)
     │  Spectrum, Ti/Tv, gene mutation burden, chromosome density
     ▼
[7] Python Analysis (cyvcf2, pysam)
     └  VCF parsing, per-sample stats, coverage analysis
```

---

## 📁 Repository Structure

```
repo_whole_genome_sequencing/
├── linux/
│   ├── 01_qc_alignment_bqsr.sh    # FastQC, BWA-MEM2, MarkDuplicates, BQSR
│   ├── 02_variant_calling.sh      # HaplotypeCaller, GenomicsDB, GenotypeGVCFs, hard filters
│   └── 03_variant_annotation.sh   # SnpEff annotation, SnpSift filtering, TSV export
├── rstudio/
│   └── 01_variant_analysis.R      # Spectrum, impact, gene burden, chromosome density
├── python/
│   └── 01_variant_analysis.py     # cyvcf2 parsing, Ti/Tv, per-sample genotypes, coverage
└── README.md
```

---

## 🛠️ Software Requirements

### Linux
| Tool | Purpose |
|------|---------|
| FastQC, Trimmomatic, MultiQC | QC |
| BWA-MEM2 ≥2.2 | DNA alignment (faster than BWA) |
| Samtools ≥1.17 | BAM manipulation |
| GATK4 ≥4.4 | Variant calling and preprocessing |
| Picard (bundled in GATK4) | Duplicate marking |
| bcftools ≥1.17 | VCF manipulation |
| SnpEff ≥5.1 | Variant annotation |
| SnpSift (bundled with SnpEff) | VCF filtering |

### R
```r
BiocManager::install(c("VariantAnnotation", "GenomicRanges", "maftools"))
install.packages(c("vcfR", "ggplot2", "dplyr", "readr",
                   "RColorBrewer", "patchwork", "viridis"))
```

### Python
```bash
conda install -c bioconda cyvcf2 pysam
pip install pandas numpy matplotlib seaborn
```

---

## 📂 Data Layout

```
data/raw/            ← WGS FASTQ files (*_R1.fastq.gz)
genome/
├── reference.fa     ← Reference genome (indexed by pipeline)
└── reference.dict   ← Sequence dictionary (created by pipeline)
resources/
├── dbsnp.vcf.gz     ← dbSNP for BQSR known sites
└── dbsnp.vcf.gz.tbi ← Tabix index
results/
├── aligned/         ← BAM files (sorted, markdup, BQSR)
├── gvcf/            ← Per-sample GVCFs
├── vcf/             ← Joint-called and filtered VCFs
├── annotation/      ← SnpEff-annotated VCF + TSV
├── variant_analysis/← R outputs
└── python_variant_analysis/ ← Python outputs
```

---

## 🚀 Quick Start

```bash
# Run all Linux steps
bash linux/01_qc_alignment_bqsr.sh     # ~3-6 hours per sample
bash linux/02_variant_calling.sh       # ~2-4 hours
bash linux/03_variant_annotation.sh    # ~30 min

# R analysis (RStudio)
# Open: rstudio/01_variant_analysis.R

# Python analysis
python python/01_variant_analysis.py
```

---

## 📊 Quality Metrics to Check

| Metric | Acceptable Range | Notes |
|--------|-----------------|-------|
| Mean coverage | ≥30× (germline) | Lower = miss variants |
| % bases ≥10× | >95% | Genome completeness |
| Duplicate rate | <20% | High = poor library |
| % mapped reads | >95% | Low = contamination? |
| Ti/Tv ratio (WGS) | 2.0–2.1 | Deviations suggest errors |
| Ts/Tv (exome) | 2.8–3.0 | Higher in coding regions |

---

## 📚 References

1. Li H et al. (2009) *The Sequence Alignment/Map format and SAMtools.* **Bioinformatics.**
2. Van der Auwera G, O'Connor B (2020) *Genomics in the Cloud.* O'Reilly.
3. Cingolani P et al. (2012) *A program for annotating and predicting the effects of single nucleotide polymorphisms, SnpEff.* **Fly.**
4. McKenna A et al. (2010) *The Genome Analysis Toolkit: A MapReduce framework for analyzing next-generation DNA sequencing data.* **Genome Research.**

---

## 👤 Author

**Apex** | M.Tech Biotechnology | MS University of Baroda | DBT-funded
