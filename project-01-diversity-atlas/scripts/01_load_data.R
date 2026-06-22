# Project 1 — Step 2: Load Data & Explore the phyloseq Object
# Dataset: dietswap (built into the microbiome package)
# Source: Lahti et al. — African vs African-American diet intervention study
#         222 samples, 130 taxa, 8 metadata variables
# Note: HMP16SData skipped — AnnotationHub has no Windows binary for R 4.6.0

library(microbiome)
library(phyloseq)
library(tidyverse)

# ── 1. Load dataset ───────────────────────────────────────────────────────────
# dietswap loads directly as a phyloseq object — no download, no conversion.
data("dietswap")
ps <- dietswap

cat("=== phyloseq Object Overview ===\n")
print(ps)

# ── 2. Explore the three core components ──────────────────────────────────────

# A) OTU table — rows = taxa, columns = samples, values = read counts
# These are genus-level aggregated counts from 16S sequencing
cat("\n--- OTU Table (first 5 taxa, first 5 samples) ---\n")
print(otu_table(ps)[1:5, 1:5])

# B) Taxonomy table — what lineage each taxon belongs to
# dietswap is genus-level so we have: Phylum, Family, Genus
cat("\n--- Taxonomy Table (first 10 taxa) ---\n")
print(tax_table(ps)[1:10, ])

# C) Sample metadata — who each sample came from
cat("\n--- Sample Metadata (first 6 rows) ---\n")
print(head(as(sample_data(ps), "data.frame")))

# ── 3. Understand the metadata variables ──────────────────────────────────────
# This is crucial — these are what we'll compare diversity BETWEEN
cat("\n--- Metadata Variable Summary ---\n")
meta_df <- as(sample_data(ps), "data.frame")
glimpse(meta_df)

cat("\n--- Nationality (main grouping variable) ---\n")
print(table(meta_df$nationality))

cat("\n--- Sex ---\n")
print(table(meta_df$sex))

cat("\n--- Timepoint (before/after diet intervention) ---\n")
print(table(meta_df$timepoint))

cat("\n--- Bmi group ---\n")
print(table(meta_df$bmi_group))

# ── 4. Read depth check ───────────────────────────────────────────────────────
# How many total reads per sample? High variation = need rarefaction in Step 3.
read_counts <- sample_sums(ps)
cat("\n--- Read Depth Per Sample ---\n")
print(summary(read_counts))
cat(sprintf("Min:    %d reads\n", min(read_counts)))
cat(sprintf("Max:    %d reads\n", max(read_counts)))
cat(sprintf("Median: %d reads\n", median(read_counts) |> round()))

# ── 5. Taxa prevalence check ──────────────────────────────────────────────────
# How many samples does each taxon appear in?
# Rare taxa (appear in <10% of samples) add noise and are often filtered.
prevalence <- apply(otu_table(ps), 1, function(x) sum(x > 0))
cat("\n--- Taxa Prevalence (how many samples each taxon appears in) ---\n")
print(summary(prevalence))
cat(sprintf("\nTaxa present in >50%% of samples:  %d\n",
            sum(prevalence > nsamples(ps) * 0.5)))
cat(sprintf("Taxa present in <10%% of samples:  %d  (candidates for filtering)\n",
            sum(prevalence < nsamples(ps) * 0.1)))

# ── 6. Remove zero-count taxa (clean object) ──────────────────────────────────
ps_clean <- prune_taxa(taxa_sums(ps) > 0, ps)
cat(sprintf("\nTaxa before pruning zeros: %d\n", ntaxa(ps)))
cat(sprintf("Taxa after pruning zeros:  %d\n", ntaxa(ps_clean)))

# ── 7. Save clean object for all downstream steps ────────────────────────────
saveRDS(ps_clean,
        file = "project-01-diversity-atlas/data/dietswap_clean.rds")
cat("\nClean phyloseq object saved to: data/dietswap_clean.rds\n")
cat("Step 2 complete. Ready for Step 3 (rarefaction + alpha diversity).\n")
