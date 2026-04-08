# ============================================================
# WGS STEP 4: VARIANT ANALYSIS & VISUALIZATION (R / RStudio)
# Tools: VariantAnnotation, maftools, ggplot2, vcfR, GenomicRanges
# ============================================================
# PURPOSE:
#   After annotation, we need to explore:
#     - Overall variant landscape (Ti/Tv ratio, variant spectrum)
#     - Mutation signatures (SBS signatures)
#     - Gene-level mutation burden
#     - MAF (Mutation Annotation Format) analysis for cancer genomics
#     - Population genetics metrics (if multiple samples)
# ============================================================

# ---- Load packages ----
pkgs_bioc <- c("VariantAnnotation", "GenomicRanges", "IRanges",
               "BiocGenerics", "maftools")
pkgs_cran <- c("vcfR", "ggplot2", "dplyr", "readr", "tidyr",
               "RColorBrewer", "ggridges", "viridis", "patchwork")

for (p in c(pkgs_bioc, pkgs_cran)) {
  if (!requireNamespace(p, quietly = TRUE)) {
    if (p %in% pkgs_bioc) BiocManager::install(p) else install.packages(p)
  }
}

suppressPackageStartupMessages({
  library(vcfR)
  library(ggplot2); library(dplyr); library(readr)
  library(tidyr); library(RColorBrewer); library(patchwork)
})

# ============================================================
# SECTION 1: Load annotation table
# ============================================================

annot <- read_tsv("results/annotation/annotation_table.tsv",
                  comment = "#", na = c(".", "NA"))

# Standardize column names (SnpSift may vary)
colnames(annot)[1:7] <- c("CHROM", "POS", "REF", "ALT", "FILTER",
                            "GENE", "EFFECT")

# Keep only PASS variants
annot_pass <- annot %>% filter(FILTER == "PASS" | is.na(FILTER))
message("Total PASS variants: ", nrow(annot_pass))

dir.create("results/variant_analysis", showWarnings = FALSE)

# ============================================================
# SECTION 2: Variant type distribution
# ============================================================

# Classify variant types
annot_pass <- annot_pass %>%
  mutate(
    var_type = case_when(
      nchar(REF) == 1 & nchar(ALT) == 1 ~ "SNV",
      nchar(REF) < nchar(ALT)            ~ "Insertion",
      nchar(REF) > nchar(ALT)            ~ "Deletion",
      TRUE                               ~ "Complex"
    )
  )

type_counts <- annot_pass %>%
  count(var_type) %>%
  mutate(pct = n / sum(n) * 100)

p_types <- ggplot(type_counts, aes(x = var_type, y = n, fill = var_type)) +
  geom_col(color = "black", width = 0.6) +
  geom_text(aes(label = paste0(round(pct, 1), "%")),
            vjust = -0.5, fontsize = 4) +
  scale_fill_brewer(palette = "Set2") +
  labs(title = "Variant Type Distribution",
       x = "Variant Type", y = "Count") +
  theme_classic(base_size = 13) +
  theme(legend.position = "none")

ggsave("results/variant_analysis/variant_type_distribution.pdf",
       p_types, width = 6, height = 4)

# ============================================================
# SECTION 3: SNV Substitution Spectrum (Ti/Tv)
# ============================================================

# Classify substitution type
snvs <- annot_pass %>%
  filter(var_type == "SNV") %>%
  mutate(
    substitution = paste0(REF, ">", ALT),
    # Normalize to pyrimidine base (C or T on reference strand)
    norm_sub = case_when(
      REF %in% c("A", "G") ~ paste0(chartr("ACGT", "TGCA", REF), ">",
                                      chartr("ACGT", "TGCA", ALT)),
      TRUE                  ~ substitution
    ),
    ti_tv = case_when(
      norm_sub %in% c("C>T", "T>C") ~ "Transition",
      TRUE                            ~ "Transversion"
    )
  )

titv_ratio <- snvs %>%
  count(ti_tv) %>%
  { sprintf("Ti/Tv ratio: %.2f", .$n[.$ti_tv == "Transition"] / .$n[.$ti_tv == "Transversion"]) }
message(titv_ratio)

sub_counts <- snvs %>% count(norm_sub) %>% arrange(desc(n))

p_sub <- ggplot(sub_counts, aes(x = reorder(norm_sub, -n), y = n, fill = norm_sub)) +
  geom_col(color = "black") +
  scale_fill_manual(values = c(
    "C>A" = "#00ADEF", "C>G" = "#000000", "C>T" = "#E62525",
    "T>A" = "#CCCCCC", "T>C" = "#A1CE63", "T>G" = "#EFC4C0"
  )) +
  labs(title = paste("SNV Substitution Spectrum —", titv_ratio),
       x = "Substitution", y = "Count") +
  theme_classic(base_size = 13) +
  theme(legend.position = "none")

ggsave("results/variant_analysis/substitution_spectrum.pdf",
       p_sub, width = 7, height = 4)

# ============================================================
# SECTION 4: Functional Impact Distribution
# ============================================================

impact_data <- annot_pass %>%
  filter(!is.na(IMPACT)) %>%
  count(IMPACT) %>%
  mutate(
    IMPACT = factor(IMPACT, levels = c("HIGH", "MODERATE", "LOW", "MODIFIER")),
    pct    = n / sum(n) * 100
  )

p_impact <- ggplot(impact_data, aes(x = IMPACT, y = n, fill = IMPACT)) +
  geom_col(width = 0.6, color = "black") +
  geom_text(aes(label = paste0(n, "\n(", round(pct, 1), "%)")),
            vjust = -0.3, size = 3.5) +
  scale_fill_manual(values = c(
    "HIGH"     = "#D73027",
    "MODERATE" = "#FC8D59",
    "LOW"      = "#91CF60",
    "MODIFIER" = "#D9EF8B"
  )) +
  labs(title = "Variant Functional Impact",
       x = "Impact Category", y = "Count") +
  theme_classic(base_size = 13) +
  theme(legend.position = "none")

ggsave("results/variant_analysis/impact_distribution.pdf",
       p_impact, width = 6, height = 4)

# ============================================================
# SECTION 5: Top mutated genes
# ============================================================

gene_mutations <- annot_pass %>%
  filter(!is.na(GENE), GENE != "") %>%
  group_by(GENE) %>%
  summarise(
    total       = n(),
    high_impact = sum(IMPACT == "HIGH", na.rm = TRUE),
    moderate    = sum(IMPACT == "MODERATE", na.rm = TRUE)
  ) %>%
  arrange(desc(high_impact), desc(total)) %>%
  head(30)

p_genes <- ggplot(head(gene_mutations, 20),
                  aes(x = reorder(GENE, total), y = total)) +
  geom_col(aes(fill = high_impact), color = "grey30") +
  coord_flip() +
  scale_fill_gradient(low = "#FDAE61", high = "#D73027",
                      name = "HIGH\nimpact") +
  labs(title = "Top 20 Mutated Genes",
       x = "Gene", y = "Number of Variants") +
  theme_classic(base_size = 11)

ggsave("results/variant_analysis/top_mutated_genes.pdf",
       p_genes, width = 7, height = 7)

# ============================================================
# SECTION 6: Chromosome variant density
# ============================================================

chrom_counts <- annot_pass %>%
  count(CHROM) %>%
  filter(grepl("^chr", CHROM) | grepl("^[0-9]", CHROM)) %>%
  mutate(CHROM = factor(CHROM, levels = unique(CHROM)))

p_chrom <- ggplot(chrom_counts, aes(x = CHROM, y = n)) +
  geom_col(fill = "steelblue", color = "white") +
  labs(title = "Variant Count per Chromosome",
       x = "Chromosome", y = "Variant Count") +
  theme_classic(base_size = 11) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))

ggsave("results/variant_analysis/chrom_distribution.pdf",
       p_chrom, width = 10, height = 4)

# ============================================================
# SECTION 7: Export summary tables
# ============================================================

write_csv(annot_pass, "results/variant_analysis/all_variants_annotated.csv")
write_csv(gene_mutations, "results/variant_analysis/gene_mutation_summary.csv")

high_impact_vars <- annot_pass %>%
  filter(IMPACT == "HIGH") %>%
  select(CHROM, POS, REF, ALT, GENE, EFFECT, IMPACT, starts_with("ANN"))
write_csv(high_impact_vars, "results/variant_analysis/high_impact_variants.csv")

message("Total HIGH impact variants exported: ", nrow(high_impact_vars))
message("All outputs in: results/variant_analysis/")
message("WGS R analysis COMPLETE.")
