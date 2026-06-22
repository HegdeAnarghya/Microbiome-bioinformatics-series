# Project 1 — Step 5: Taxonomic Composition
# Goal: Identify which specific bacteria drive the community differences seen in
#       beta diversity. Visualise phylum-level composition, top genus abundances,
#       the Prevotella/Bacteroides ratio, and a core microbiome heatmap.

library(phyloseq)
library(microbiome)
library(tidyverse)
library(patchwork)
library(RColorBrewer)
library(pheatmap)

# ── 1. Load rarefied object ────────────────────────────────────────────────────
ps <- readRDS("project-01-diversity-atlas/data/dietswap_rarefied.rds")
cat("Loaded:", nsamples(ps), "samples,", ntaxa(ps), "taxa\n")

meta_df <- as(sample_data(ps), "data.frame")

# ── 2. Convert to relative abundance ──────────────────────────────────────────
# All downstream composition plots use proportions (0–1), not raw counts.
# This makes samples comparable regardless of read depth (even after rarefaction,
# small rounding differences can exist — proportions standardise everything).
ps_rel <- transform_sample_counts(ps, function(x) x / sum(x))

# ── 3. Aggregate to phylum level ───────────────────────────────────────────────
# Our data has 3 taxonomy levels: Phylum → Family → Genus.
# Phylum-level composition gives the broadest overview — the "big picture" of
# which major bacterial divisions dominate each community.
ps_phylum <- tax_glom(ps_rel, taxrank = "Phylum")
cat("After aggregating to Phylum level:", ntaxa(ps_phylum), "phyla\n")

# Build tidy dataframe for ggplot
phylum_df <- psmelt(ps_phylum) %>%
  rename(Phylum = Phylum) %>%
  mutate(
    bmi_group   = factor(bmi_group, levels = c("lean", "overweight", "obese")),
    nationality = factor(nationality, levels = c("AFR", "AAM"))
  )

# Keep only the top 6 phyla by mean abundance; lump the rest into "Other"
top_phyla <- phylum_df %>%
  group_by(Phylum) %>%
  summarise(mean_abund = mean(Abundance)) %>%
  arrange(desc(mean_abund)) %>%
  slice_head(n = 6) %>%
  pull(Phylum)

phylum_df <- phylum_df %>%
  mutate(Phylum_plot = ifelse(Phylum %in% top_phyla, Phylum, "Other")) %>%
  mutate(Phylum_plot = factor(Phylum_plot,
                               levels = c(top_phyla, "Other")))

# Phylum colour palette
phylum_colours <- c(
  brewer.pal(6, "Set2"),   # 6 named phyla
  "grey70"                 # Other
)
names(phylum_colours) <- c(top_phyla, "Other")

cat("\nTop 6 phyla:\n")
print(top_phyla)

# ── 4. Stacked bar plot — phylum composition by nationality ───────────────────
# Each bar = one sample. Bars sorted within each nationality group.
# Stacking shows the relative proportion of each phylum.

p_phylum_nat <- ggplot(phylum_df,
                        aes(x = Sample, y = Abundance, fill = Phylum_plot)) +
  geom_bar(stat = "identity", width = 1) +
  facet_wrap(~ nationality, scales = "free_x",
             labeller = labeller(nationality = c("AAM" = "African-American",
                                                  "AFR" = "African"))) +
  scale_fill_manual(values = phylum_colours) +
  scale_y_continuous(labels = scales::percent_format()) +
  labs(
    title    = "Phylum-Level Composition by Nationality",
    subtitle = "Each bar = one sample | Relative abundance",
    x        = NULL,
    y        = "Relative Abundance",
    fill     = "Phylum"
  ) +
  theme_bw(base_size = 11) +
  theme(
    axis.text.x  = element_blank(),
    axis.ticks.x = element_blank(),
    legend.position = "right",
    strip.text = element_text(face = "bold")
  )

ggsave("project-01-diversity-atlas/output/phylum_composition_nationality.png",
       p_phylum_nat, width = 12, height = 5, dpi = 300)
cat("Phylum composition (nationality) saved.\n")

# ── 5. Phylum mean abundance comparison — grouped bar chart ───────────────────
# Summarise mean phylum abundance per nationality for a cleaner comparison.

phylum_summary <- phylum_df %>%
  filter(Phylum_plot != "Other") %>%
  group_by(nationality, Phylum_plot) %>%
  summarise(mean_abund = mean(Abundance),
            se_abund   = sd(Abundance) / sqrt(n()),
            .groups = "drop") %>%
  mutate(nationality = factor(nationality,
                               levels = c("AFR", "AAM"),
                               labels = c("African", "African-American")))

p_phylum_bar <- ggplot(phylum_summary,
                        aes(x = Phylum_plot, y = mean_abund,
                            fill = nationality)) +
  geom_col(position = position_dodge(0.8), width = 0.7, alpha = 0.85) +
  geom_errorbar(aes(ymin = mean_abund - se_abund,
                    ymax = mean_abund + se_abund),
                position = position_dodge(0.8), width = 0.25) +
  scale_fill_manual(values = c("African" = "#377EB8",
                                "African-American" = "#E41A1C")) +
  scale_y_continuous(labels = scales::percent_format()) +
  labs(
    title    = "Mean Phylum Abundance: African vs African-American",
    subtitle = "Error bars = ± 1 SE",
    x        = NULL,
    y        = "Mean Relative Abundance",
    fill     = NULL
  ) +
  theme_bw(base_size = 12) +
  theme(legend.position = "bottom",
        axis.text.x = element_text(angle = 30, hjust = 1))

ggsave("project-01-diversity-atlas/output/phylum_comparison_bar.png",
       p_phylum_bar, width = 8, height = 5, dpi = 300)
cat("Phylum comparison bar chart saved.\n")

# ── 6. Top 15 genera — abundance boxplots by nationality ──────────────────────
# Genus level gives us named organisms — the most actionable biological result.
# We rank genera by mean abundance and plot the top 15.

ps_genus <- tax_glom(ps_rel, taxrank = "Genus")

genus_df <- psmelt(ps_genus) %>%
  rename(Genus = Genus)

top_genera <- genus_df %>%
  group_by(Genus) %>%
  summarise(mean_abund = mean(Abundance)) %>%
  arrange(desc(mean_abund)) %>%
  slice_head(n = 15) %>%
  pull(Genus)

genus_top_df <- genus_df %>%
  filter(Genus %in% top_genera) %>%
  mutate(
    Genus       = factor(Genus, levels = rev(top_genera)),
    nationality = factor(nationality, levels = c("AFR", "AAM"),
                         labels = c("African", "African-American"))
  )

p_genus_box <- ggplot(genus_top_df,
                       aes(x = Abundance, y = Genus, fill = nationality)) +
  geom_boxplot(outlier.shape = NA, alpha = 0.75,
               position = position_dodge(0.8), width = 0.65) +
  scale_fill_manual(values = c("African" = "#377EB8",
                                "African-American" = "#E41A1C")) +
  scale_x_continuous(labels = scales::percent_format()) +
  labs(
    title    = "Top 15 Genera: Relative Abundance by Nationality",
    subtitle = "Rarefied to 2,000 reads | Relative abundance",
    x        = "Relative Abundance",
    y        = NULL,
    fill     = NULL
  ) +
  theme_bw(base_size = 11) +
  theme(legend.position = "bottom")

ggsave("project-01-diversity-atlas/output/top_genera_nationality.png",
       p_genus_box, width = 9, height = 7, dpi = 300)
cat("Top genera boxplot saved.\n")

# ── 7. Prevotella / Bacteroides ratio ─────────────────────────────────────────
# The Prevotella:Bacteroides (P:B) ratio is one of the most studied markers in
# human gut microbiome research.
#
# - Prevotella dominates in people eating high-fibre, plant-rich diets (common
#   in traditional African, rural Asian, and other non-Western populations)
# - Bacteroides dominates in people eating Western (high-fat, high-protein) diets
#
# A high P:B ratio = "African-type" enterotype
# A low P:B ratio  = "Western-type" enterotype
#
# We compute this at the genus level from relative abundances.
# Samples where BOTH genera are zero are excluded (ratio is undefined).

# Dietswap genus names often carry suffixes like "Prevotella et rel." —
# use partial matching to find the right rows, then label them cleanly.
prevotella_name  <- unique(genus_df$Genus)[str_detect(unique(genus_df$Genus),
                                                       "^Prevotella")][1]
bacteroides_name <- unique(genus_df$Genus)[str_detect(unique(genus_df$Genus),
                                                       "^Bacteroides")][1]
cat(sprintf("Prevotella genus name in dataset:  '%s'\n", prevotella_name))
cat(sprintf("Bacteroides genus name in dataset: '%s'\n", bacteroides_name))

genus_wide <- genus_df %>%
  filter(Genus %in% c(prevotella_name, bacteroides_name)) %>%
  mutate(Genus = case_when(
    Genus == prevotella_name  ~ "Prevotella",
    Genus == bacteroides_name ~ "Bacteroides"
  )) %>%
  select(Sample, Genus, Abundance, nationality, bmi_group) %>%
  pivot_wider(names_from = Genus, values_from = Abundance,
              values_fill = 0)

# Only keep samples where at least one genus is detected
genus_wide <- genus_wide %>%
  filter(Prevotella + Bacteroides > 0) %>%
  mutate(
    PB_ratio    = (Prevotella + 1e-6) / (Bacteroides + 1e-6),  # pseudocount avoids /0
    log2_PB     = log2(PB_ratio),
    nationality = factor(nationality, levels = c("AFR", "AAM"),
                         labels = c("African", "African-American")),
    bmi_group   = factor(bmi_group, levels = c("lean", "overweight", "obese"))
  )

cat(sprintf("\nPrevotella/Bacteroides ratio:\n"))
cat(sprintf("  African median log2(P/B):           %.2f\n",
            median(genus_wide$log2_PB[genus_wide$nationality == "African"])))
cat(sprintf("  African-American median log2(P/B):  %.2f\n",
            median(genus_wide$log2_PB[genus_wide$nationality == "African-American"])))

wt_pb <- wilcox.test(log2_PB ~ nationality, data = genus_wide)
cat(sprintf("  Wilcoxon p = %.4f%s\n", wt_pb$p.value,
            ifelse(wt_pb$p.value < 0.05, " *", "")))

p_pb <- ggplot(genus_wide, aes(x = nationality, y = log2_PB, fill = nationality)) +
  geom_hline(yintercept = 0, linetype = "dashed", colour = "grey50") +
  geom_boxplot(outlier.shape = NA, alpha = 0.7, width = 0.5) +
  geom_jitter(aes(colour = nationality), width = 0.15, alpha = 0.5, size = 1.5) +
  annotate("text", x = 2.45, y = max(genus_wide$log2_PB) * 0.95,
           label = sprintf("Wilcoxon\np = %.4f", wt_pb$p.value),
           hjust = 1, size = 3.5, colour = "grey30") +
  scale_fill_manual(values  = c("African" = "#377EB8",
                                 "African-American" = "#E41A1C")) +
  scale_colour_manual(values = c("African" = "#377EB8",
                                  "African-American" = "#E41A1C")) +
  labs(
    title    = "Prevotella : Bacteroides Ratio by Nationality",
    subtitle = "Log₂ scale | Dashed line = equal abundance (ratio = 1)",
    x        = NULL,
    y        = "log₂(Prevotella / Bacteroides)",
    fill     = NULL, colour = NULL
  ) +
  theme_bw(base_size = 12) +
  theme(legend.position = "none")

ggsave("project-01-diversity-atlas/output/prevotella_bacteroides_ratio.png",
       p_pb, width = 6, height = 5, dpi = 300)
cat("P/B ratio plot saved.\n")

# ── 8. Core microbiome heatmap — top 20 genera ────────────────────────────────
# A heatmap shows abundance of the top 20 genera across all 221 samples.
# Samples are ordered by nationality so the nationality signal is visible.
# Using log10(relative abundance + 1e-4) to handle zeros and compress the scale.

top20_genera <- genus_df %>%
  group_by(Genus) %>%
  summarise(mean_abund = mean(Abundance)) %>%
  arrange(desc(mean_abund)) %>%
  slice_head(n = 20) %>%
  pull(Genus)

ps_top20 <- prune_taxa(taxa_names(ps_genus)[
  tax_table(ps_genus)[, "Genus"] %in% top20_genera
], ps_genus)

# Build matrix: rows = genera, columns = samples ordered by nationality
otu_heat <- as(otu_table(ps_top20), "matrix")
if (!taxa_are_rows(ps_top20)) otu_heat <- t(otu_heat)
rownames(otu_heat) <- tax_table(ps_top20)[rownames(otu_heat), "Genus"]

# Order samples: AFR first, then AAM
sample_order <- meta_df %>%
  mutate(.rn = rownames(meta_df)) %>%
  arrange(nationality, bmi_group) %>%
  pull(.rn)
otu_heat <- otu_heat[, sample_order]

# Log-transform for visualisation
otu_heat_log <- log10(otu_heat + 1e-4)

# Annotation bar on top of heatmap
annotation_col <- meta_df[sample_order, c("nationality", "bmi_group"), drop = FALSE]
annotation_col$bmi_group <- factor(annotation_col$bmi_group,
                                    levels = c("lean", "overweight", "obese"))

annotation_colours <- list(
  nationality = c("AFR" = "#377EB8", "AAM" = "#E41A1C"),
  bmi_group   = c("lean" = "#1B9E77", "overweight" = "#D95F02", "obese" = "#7570B3")
)

heatmap_path <- file.path(getwd(),
  "project-01-diversity-atlas/output/core_microbiome_heatmap.png")
pheatmap(
  otu_heat_log,
  annotation_col    = annotation_col,
  annotation_colors = annotation_colours,
  cluster_rows      = TRUE,
  cluster_cols      = FALSE,   # columns stay in nationality order
  show_colnames     = FALSE,
  color             = colorRampPalette(c("white", "#FEE08B", "#D73027"))(50),
  main              = "Core Microbiome Heatmap: Top 20 Genera\nlog10(relative abundance)",
  fontsize_row      = 9,
  border_color      = NA,
  filename          = heatmap_path,
  width             = 14,
  height            = 7
)
cat("Core microbiome heatmap saved.\n")

# ── 9. Save taxonomic summary statistics ──────────────────────────────────────
sink("project-01-diversity-atlas/output/taxonomic_composition_stats.txt")
cat("=== Taxonomic Composition Summary ===\n\n")

cat("--- Top 6 Phyla (mean relative abundance) ---\n")
phylum_df %>%
  filter(Phylum_plot != "Other") %>%
  group_by(Phylum_plot) %>%
  summarise(mean = mean(Abundance), .groups = "drop") %>%
  arrange(desc(mean)) %>%
  mutate(pct = sprintf("%.1f%%", mean * 100)) %>%
  select(Phylum_plot, pct) %>%
  as.data.frame() %>%
  print()

cat("\n--- Top 15 Genera (mean relative abundance across all samples) ---\n")
genus_df %>%
  filter(Genus %in% top_genera) %>%
  group_by(Genus) %>%
  summarise(mean = mean(Abundance), .groups = "drop") %>%
  arrange(desc(mean)) %>%
  mutate(pct = sprintf("%.2f%%", mean * 100)) %>%
  select(Genus, pct) %>%
  as.data.frame() %>%
  print()

cat("\n--- Prevotella / Bacteroides Ratio ---\n")
cat(sprintf("African median log2(P/B):           %.2f\n",
            median(genus_wide$log2_PB[genus_wide$nationality == "African"])))
cat(sprintf("African-American median log2(P/B):  %.2f\n",
            median(genus_wide$log2_PB[genus_wide$nationality == "African-American"])))
cat(sprintf("Wilcoxon W = %.0f | p = %.4f\n",
            wt_pb$statistic, wt_pb$p.value))
sink()

cat("\nStep 5 complete.\n")
cat("Outputs saved:\n")
cat("  output/phylum_composition_nationality.png\n")
cat("  output/phylum_comparison_bar.png\n")
cat("  output/top_genera_nationality.png\n")
cat("  output/prevotella_bacteroides_ratio.png\n")
cat("  output/core_microbiome_heatmap.png\n")
cat("  output/taxonomic_composition_stats.txt\n")
