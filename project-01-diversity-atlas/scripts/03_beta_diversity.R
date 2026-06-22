# Project 1 — Step 4: Beta Diversity & Ordination
# Goal: Calculate community dissimilarity between samples, visualise with PCoA,
#       and statistically test whether groups have distinct community compositions.

library(phyloseq)
library(vegan)
library(tidyverse)
library(patchwork)
library(RColorBrewer)

# ── 1. Load rarefied object from Step 3 ───────────────────────────────────────
ps <- readRDS("project-01-diversity-atlas/data/dietswap_rarefied.rds")
cat("Loaded:", nsamples(ps), "samples,", ntaxa(ps), "taxa\n")

# Extract metadata as a clean dataframe — needed for stats and plotting
meta_df <- as(sample_data(ps), "data.frame")

# ── 2. Calculate dissimilarity matrices ───────────────────────────────────────
# We compute two metrics — they capture different aspects of community difference.
#
# Bray-Curtis: considers ABUNDANCE — how many reads of each taxon.
#              Two samples are similar if they share taxa at similar proportions.
#              Most widely used in gut microbiome research.
#
# Jaccard: considers only PRESENCE/ABSENCE — ignores abundance.
#          Two samples are similar if they share the same taxa, regardless of count.
#          Useful for comparing which organisms are present vs which dominate.

# Extract OTU matrix (samples as rows)
otu_mat <- as(otu_table(ps), "matrix")
if (taxa_are_rows(ps)) otu_mat <- t(otu_mat)

# Bray-Curtis dissimilarity (values 0–1: 0 = identical, 1 = completely different)
dist_bc      <- vegdist(otu_mat, method = "bray")

# Jaccard dissimilarity (presence/absence)
dist_jaccard <- vegdist(otu_mat, method = "jaccard", binary = TRUE)

cat("Dissimilarity matrices computed.\n")
cat(sprintf("  Bray-Curtis:  mean dissimilarity = %.3f\n", mean(dist_bc)))
cat(sprintf("  Jaccard:      mean dissimilarity = %.3f\n", mean(dist_jaccard)))

# ── 3. Ordination — PCoA (Principal Coordinates Analysis) ────────────────────
# PCoA takes the full dissimilarity matrix (221x221 pairwise distances)
# and compresses it into 2D so we can visualise it as a scatter plot.
# Each point = one sample. Points close together = similar communities.
# Points far apart = different communities.

ord_bc      <- ordinate(ps, method = "PCoA", distance = dist_bc)
ord_jaccard <- ordinate(ps, method = "PCoA", distance = dist_jaccard)

# How much variance do the axes explain?
# Axis 1 (PCoA1) explains the most variation, Axis 2 the second most.
eig_bc <- ord_bc$values$Eigenvalues
var_explained_bc <- round(eig_bc / sum(eig_bc[eig_bc > 0]) * 100, 1)
cat(sprintf("\nBray-Curtis PCoA:\n  Axis 1 = %.1f%% variance\n  Axis 2 = %.1f%% variance\n",
            var_explained_bc[1], var_explained_bc[2]))

eig_jac <- ord_jaccard$values$Eigenvalues
var_explained_jac <- round(eig_jac / sum(eig_jac[eig_jac > 0]) * 100, 1)
cat(sprintf("Jaccard PCoA:\n  Axis 1 = %.1f%% variance\n  Axis 2 = %.1f%% variance\n",
            var_explained_jac[1], var_explained_jac[2]))

# ── 4. Build PCoA plot dataframes ─────────────────────────────────────────────
make_pcoa_df <- function(ord, metadata) {
  coords <- as.data.frame(ord$vectors[, 1:2])
  colnames(coords) <- c("PCoA1", "PCoA2")
  coords$sample <- rownames(coords)
  metadata$sample <- rownames(metadata)
  left_join(coords, metadata, by = "sample")
}

pcoa_bc_df  <- make_pcoa_df(ord_bc,      meta_df)
pcoa_jac_df <- make_pcoa_df(ord_jaccard, meta_df)

# ── 5. PCoA plots — Nationality ───────────────────────────────────────────────
nat_colours <- c("AAM" = "#E41A1C", "AFR" = "#377EB8")
nat_labels  <- c("AAM" = "African-American", "AFR" = "African")

make_pcoa_plot <- function(df, var1_pct, var2_pct, colour_var,
                            colour_vals, colour_labs, title_str) {
  ggplot(df, aes(x = PCoA1, y = PCoA2,
                  colour = .data[[colour_var]],
                  fill   = .data[[colour_var]])) +
    stat_ellipse(aes(group = .data[[colour_var]]),
                 type = "t", level = 0.95,
                 alpha = 0.15, geom = "polygon") +
    stat_ellipse(aes(group = .data[[colour_var]]),
                 type = "t", level = 0.95, linewidth = 0.8) +
    geom_point(alpha = 0.7, size = 2) +
    scale_colour_manual(values = colour_vals, labels = colour_labs) +
    scale_fill_manual(values   = colour_vals, labels = colour_labs) +
    labs(
      title    = title_str,
      x        = sprintf("PCoA1 [%.1f%% variance]", var1_pct),
      y        = sprintf("PCoA2 [%.1f%% variance]", var2_pct),
      colour   = NULL, fill = NULL
    ) +
    theme_bw(base_size = 12) +
    theme(legend.position  = "bottom",
          plot.title       = element_text(face = "bold", size = 11))
}

p_bc_nat <- make_pcoa_plot(
  pcoa_bc_df, var_explained_bc[1], var_explained_bc[2],
  "nationality", nat_colours, nat_labels,
  "Bray-Curtis PCoA — by Nationality"
)

p_jac_nat <- make_pcoa_plot(
  pcoa_jac_df, var_explained_jac[1], var_explained_jac[2],
  "nationality", nat_colours, nat_labels,
  "Jaccard PCoA — by Nationality"
)

p_nat_combined <- (p_bc_nat | p_jac_nat) +
  plot_annotation(
    title    = "Beta Diversity: African vs African-American Gut Communities",
    subtitle = "95% confidence ellipses | Rarefied to 2,000 reads",
    theme    = theme(plot.title    = element_text(face = "bold", size = 13),
                     plot.subtitle = element_text(size = 10, colour = "grey40"))
  )

ggsave("project-01-diversity-atlas/output/beta_diversity_nationality.png",
       p_nat_combined, width = 11, height = 5, dpi = 300)
cat("Nationality PCoA saved.\n")

# ── 6. PCoA plot — BMI group ──────────────────────────────────────────────────
pcoa_bc_df$bmi_group <- factor(pcoa_bc_df$bmi_group,
                                levels = c("lean", "overweight", "obese"))
bmi_colours <- c("lean" = "#1B9E77", "overweight" = "#D95F02", "obese" = "#7570B3")

p_bc_bmi <- make_pcoa_plot(
  pcoa_bc_df, var_explained_bc[1], var_explained_bc[2],
  "bmi_group", bmi_colours, waiver(),
  "Bray-Curtis PCoA — by BMI Group"
)

ggsave("project-01-diversity-atlas/output/beta_diversity_bmi.png",
       p_bc_bmi, width = 7, height = 5, dpi = 300)
cat("BMI PCoA saved.\n")

# ── 7. PERMANOVA — statistical test for community separation ──────────────────
# PERMANOVA (adonis2) tests: do group centroids differ significantly?
# It partitions variance in the dissimilarity matrix explained by each variable.
# R² = how much of total community variation is explained by that variable.
# p-value = is that separation beyond what chance would produce?
#
# set.seed() is essential — PERMANOVA uses random permutations (999 by default).

cat("\n=== PERMANOVA Results (Bray-Curtis) ===\n")
set.seed(42)
perm_bc <- adonis2(dist_bc ~ nationality + sex + bmi_group,
                   data    = meta_df,
                   permutations = 999,
                   by      = "margin")   # "margin" = each variable tested independently
print(perm_bc)

cat("\n=== PERMANOVA Results (Jaccard) ===\n")
set.seed(42)
perm_jac <- adonis2(dist_jaccard ~ nationality + sex + bmi_group,
                    data    = meta_df,
                    permutations = 999,
                    by      = "margin")
print(perm_jac)

# ── 8. PERMDISP — test for homogeneity of dispersion ─────────────────────────
# PERMANOVA can give a significant result for TWO reasons:
#   A) Groups have different CENTROIDS (true community difference) — what we want
#   B) Groups have different SPREAD (dispersion) — a statistical artefact
# PERMDISP tests whether dispersion differs. If it does, interpret PERMANOVA cautiously.

cat("\n=== PERMDISP: Homogeneity of Dispersion (Bray-Curtis, by Nationality) ===\n")
disp_bc <- betadisper(dist_bc, meta_df$nationality)
print(permutest(disp_bc, permutations = 999))
cat(sprintf("  AAM dispersion: %.4f\n", mean(disp_bc$distances[meta_df$nationality == "AAM"])))
cat(sprintf("  AFR dispersion: %.4f\n", mean(disp_bc$distances[meta_df$nationality == "AFR"])))

# ── 9. Save summary statistics ────────────────────────────────────────────────
sink("project-01-diversity-atlas/output/beta_diversity_stats.txt")
cat("=== Beta Diversity Statistics Summary ===\n\n")
cat("--- Mean Dissimilarities ---\n")
cat(sprintf("Bray-Curtis mean: %.3f\n", mean(dist_bc)))
cat(sprintf("Jaccard mean:     %.3f\n\n", mean(dist_jaccard)))
cat("--- PCoA Variance Explained ---\n")
cat(sprintf("Bray-Curtis:  Axis1=%.1f%%  Axis2=%.1f%%\n",
            var_explained_bc[1], var_explained_bc[2]))
cat(sprintf("Jaccard:      Axis1=%.1f%%  Axis2=%.1f%%\n\n",
            var_explained_jac[1], var_explained_jac[2]))
cat("--- PERMANOVA (Bray-Curtis) ---\n")
print(perm_bc)
cat("\n--- PERMANOVA (Jaccard) ---\n")
print(perm_jac)
cat("\n--- PERMDISP (Nationality, Bray-Curtis) ---\n")
print(permutest(disp_bc, permutations = 999))
sink()

cat("\nStep 4 complete.\n")
cat("Outputs saved:\n")
cat("  output/beta_diversity_nationality.png\n")
cat("  output/beta_diversity_bmi.png\n")
cat("  output/beta_diversity_stats.txt\n")

