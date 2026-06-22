# Project 1 — Step 3: Rarefaction & Alpha Diversity
# Goal: Normalize read depth across samples, calculate alpha diversity indices,
#       compare diversity between groups, and produce publication-ready figures.

library(phyloseq)
library(microbiome)
library(vegan)
library(tidyverse)
library(patchwork)
library(RColorBrewer)

# ── 1. Load the clean phyloseq object from Step 2 ─────────────────────────────
ps <- readRDS("project-01-diversity-atlas/data/dietswap_clean.rds")
cat("Loaded:", nsamples(ps), "samples,", ntaxa(ps), "taxa\n")

# ── 2. Rarefaction curve — BEFORE choosing a threshold ───────────────────────
# This plot shows: as we sequence more reads, how many new taxa do we discover?
# When the curve goes flat = we've captured most of the diversity.
# We use this to decide the rarefaction depth.

cat("\nPlotting rarefaction curves (this may take ~30 seconds)...\n")

# Extract OTU table as a matrix (samples as rows — required by vegan)
otu_mat <- as(otu_table(ps), "matrix")
if (taxa_are_rows(ps)) otu_mat <- t(otu_mat)

# Build rarefaction curve data
# step=200 means we sample at 200, 400, 600... reads per sample
rarecurve_data <- rarecurve(otu_mat, step = 200, tmax = 5000,
                             sample = min(sample_sums(ps)),
                             label = FALSE, plot = FALSE)

# Convert to tidy dataframe for ggplot
rare_df <- map_dfr(seq_along(rarecurve_data), function(i) {
  curve   <- rarecurve_data[[i]]
  reads   <- as.integer(gsub("N", "", names(curve)))
  tibble(
    sample    = rownames(otu_mat)[i],
    reads     = reads,
    taxa      = as.integer(curve),
    nationality = as(sample_data(ps), "data.frame")$nationality[i]
  )
})

# Plot rarefaction curves coloured by nationality
p_rarecurve <- ggplot(rare_df, aes(x = reads, y = taxa,
                                    group = sample, colour = nationality)) +
  geom_line(alpha = 0.4, linewidth = 0.4) +
  geom_vline(xintercept = 2000, linetype = "dashed",
             colour = "black", linewidth = 0.8) +
  annotate("text", x = 2200, y = max(rare_df$taxa) * 0.95,
           label = "Rarefaction\ndepth: 2000",
           hjust = 0, size = 3.5) +
  scale_colour_brewer(palette = "Set1",
                      labels = c("AAM" = "African-American",
                                 "AFR" = "African")) +
  labs(title    = "Rarefaction Curves",
       subtitle = "Each line = one sample | Dashed line = chosen rarefaction depth",
       x        = "Number of reads sampled",
       y        = "Number of taxa observed",
       colour   = "Nationality") +
  theme_bw(base_size = 12) +
  theme(legend.position = "bottom")

ggsave("project-01-diversity-atlas/output/rarefaction_curves.png",
       p_rarecurve, width = 8, height = 5, dpi = 300)
cat("Rarefaction curve saved to output/rarefaction_curves.png\n")

# ── 3. Rarefy all samples to 2000 reads ───────────────────────────────────────
# set.seed() is CRITICAL — rarefaction is random subsampling.
# Using a seed means your results are exactly reproducible.
# Anyone running your code gets the same result.
set.seed(42)
ps_rare <- rarefy_even_depth(ps,
                              sample.size = 2000,
                              rngseed     = FALSE,  # we already set seed above
                              replace     = FALSE,
                              trimOTUs    = TRUE,
                              verbose     = TRUE)

cat(sprintf("\nAfter rarefaction:\n  Samples: %d\n  Taxa:    %d\n",
            nsamples(ps_rare), ntaxa(ps_rare)))

# Save rarefied object
saveRDS(ps_rare, "project-01-diversity-atlas/data/dietswap_rarefied.rds")

# ── 4. Calculate alpha diversity indices ──────────────────────────────────────
# We calculate three complementary indices — each captures something different.
#
# Observed  = raw count of taxa detected (richness only)
# Shannon   = accounts for both richness AND evenness (most commonly reported)
# Chao1     = estimates TRUE richness including taxa we probably missed

alpha_df <- estimate_richness(ps_rare,
                               measures = c("Observed", "Shannon", "Chao1"))

# Add metadata columns for plotting
meta_df   <- as(sample_data(ps_rare), "data.frame")
alpha_df  <- alpha_df %>%
  rownames_to_column("sample") %>%
  bind_cols(meta_df %>% select(nationality, sex, bmi_group, timepoint))

cat("\n--- Alpha Diversity Summary ---\n")
print(summary(alpha_df[, c("Observed", "Shannon", "Chao1")]))

# Save diversity table
write_csv(alpha_df,
          "project-01-diversity-atlas/output/alpha_diversity_table.csv")
cat("Alpha diversity table saved.\n")

# ── 5. Visualise alpha diversity by nationality ────────────────────────────────
nat_colours <- c("AAM" = "#E41A1C", "AFR" = "#377EB8")
nat_labels  <- c("AAM" = "African-American", "AFR" = "African")

make_alpha_plot <- function(data, metric, title_label) {
  ggplot(data, aes(x = nationality, y = .data[[metric]],
                   fill = nationality)) +
    geom_boxplot(outlier.shape = NA, alpha = 0.7, width = 0.5) +
    geom_jitter(aes(colour = nationality), width = 0.15,
                alpha = 0.5, size = 1.2) +
    scale_fill_manual(values   = nat_colours, labels = nat_labels) +
    scale_colour_manual(values = nat_colours, labels = nat_labels) +
    scale_x_discrete(labels = nat_labels) +
    labs(title = title_label, x = NULL, y = metric) +
    theme_bw(base_size = 12) +
    theme(legend.position = "none",
          plot.title = element_text(face = "bold", size = 11))
}

p_observed <- make_alpha_plot(alpha_df, "Observed", "Observed Richness")
p_shannon  <- make_alpha_plot(alpha_df, "Shannon",  "Shannon Diversity")
p_chao1    <- make_alpha_plot(alpha_df, "Chao1",    "Chao1 Estimated Richness")

# Combine into one figure using patchwork
p_alpha_combined <- (p_observed | p_shannon | p_chao1) +
  plot_annotation(
    title    = "Alpha Diversity by Nationality",
    subtitle = "Rarefied to 2,000 reads | dietswap dataset",
    theme    = theme(plot.title    = element_text(face = "bold", size = 14),
                     plot.subtitle = element_text(size = 10, colour = "grey40"))
  )

ggsave("project-01-diversity-atlas/output/alpha_diversity_nationality.png",
       p_alpha_combined, width = 10, height = 5, dpi = 300)
cat("Alpha diversity plot saved to output/alpha_diversity_nationality.png\n")

# ── 6. Visualise alpha diversity by BMI group ─────────────────────────────────
alpha_df$bmi_group <- factor(alpha_df$bmi_group,
                              levels = c("lean", "overweight", "obese"))

p_bmi_shannon <- ggplot(alpha_df, aes(x = bmi_group, y = Shannon,
                                       fill = bmi_group)) +
  geom_boxplot(outlier.shape = NA, alpha = 0.7, width = 0.5) +
  geom_jitter(aes(colour = bmi_group), width = 0.15, alpha = 0.5, size = 1.2) +
  scale_fill_brewer(palette = "Greens")  +
  scale_colour_brewer(palette = "Greens") +
  labs(title    = "Shannon Diversity by BMI Group",
       subtitle = "Rarefied to 2,000 reads",
       x = NULL, y = "Shannon Diversity Index") +
  theme_bw(base_size = 12) +
  theme(legend.position = "none")

ggsave("project-01-diversity-atlas/output/alpha_diversity_bmi.png",
       p_bmi_shannon, width = 6, height = 5, dpi = 300)
cat("BMI diversity plot saved.\n")

# ── 7. Statistical testing ────────────────────────────────────────────────────
# We use Wilcoxon rank-sum test (non-parametric).
# WHY non-parametric: diversity indices are rarely normally distributed.
# Wilcoxon does not assume normality — it ranks values and compares rank sums.
# This is the correct choice for microbiome alpha diversity comparisons.

cat("\n=== Statistical Tests: AAM vs AFR ===\n")

for (metric in c("Observed", "Shannon", "Chao1")) {
  aam_vals <- alpha_df %>% filter(nationality == "AAM") %>% pull(metric)
  afr_vals <- alpha_df %>% filter(nationality == "AFR") %>% pull(metric)

  wt <- wilcox.test(aam_vals, afr_vals)

  # Effect size: rank-biserial correlation (r = Z / sqrt(N))
  n_total  <- length(aam_vals) + length(afr_vals)
  z_approx <- qnorm(wt$p.value / 2) * sign(mean(aam_vals) - mean(afr_vals))
  r_effect <- abs(z_approx) / sqrt(n_total)

  cat(sprintf(
    "\n%s:\n  AAM median = %.2f | AFR median = %.2f\n  W = %.0f | p = %.4f%s\n  Effect size r = %.3f (%s)\n",
    metric,
    median(aam_vals), median(afr_vals),
    wt$statistic, wt$p.value,
    ifelse(wt$p.value < 0.05, " *", ""),
    r_effect,
    case_when(r_effect < 0.1 ~ "negligible",
              r_effect < 0.3 ~ "small",
              r_effect < 0.5 ~ "medium",
              TRUE           ~ "large")
  ))
}

cat("\n=== Kruskal-Wallis Test: Shannon across BMI groups ===\n")
kw <- kruskal.test(Shannon ~ bmi_group, data = alpha_df)
cat(sprintf("Chi-squared = %.3f | df = %d | p = %.4f%s\n",
            kw$statistic, kw$parameter, kw$p.value,
            ifelse(kw$p.value < 0.05, " *", "")))

cat("\nStep 3 complete.\n")
cat("Outputs saved:\n")
cat("  output/rarefaction_curves.png\n")
cat("  output/alpha_diversity_nationality.png\n")
cat("  output/alpha_diversity_bmi.png\n")
cat("  output/alpha_diversity_table.csv\n")
cat("  data/dietswap_rarefied.rds\n")
