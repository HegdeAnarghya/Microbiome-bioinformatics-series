# Project 1 — Environment Setup
# Run this script ONCE before starting the analysis.
# It installs all required packages in the correct order.

# ── 1. CRAN packages ──────────────────────────────────────────────────────────
cran_packages <- c(
  "tidyverse",   # data wrangling + ggplot2
  "vegan",       # core community ecology (diversity indices, ordination)
  "ggplot2",     # plotting (also inside tidyverse but good to be explicit)
  "patchwork",   # combining multiple plots into one figure
  "RColorBrewer",# colour palettes for publication figures
  "knitr",       # knitting RMarkdown reports
  "rmarkdown"    # RMarkdown engine
)

installed <- rownames(installed.packages())
to_install <- cran_packages[!cran_packages %in% installed]
if (length(to_install) > 0) install.packages(to_install)

# ── 2. Bioconductor packages ──────────────────────────────────────────────────
# BiocManager is the ONLY correct way to install Bioconductor packages.
# Never use install.packages() for these — version mismatches will break things.
if (!requireNamespace("BiocManager", quietly = TRUE))
  install.packages("BiocManager")

bioc_packages <- c(
  "phyloseq",      # the central data structure for microbiome analysis
  "microbiome",    # extends phyloseq with convenience functions
  "HMP16SData"     # curated HMP 16S rRNA data — directly loadable, no big downloads
)

bioc_installed <- rownames(installed.packages())
bioc_to_install <- bioc_packages[!bioc_packages %in% bioc_installed]
if (length(bioc_to_install) > 0) BiocManager::install(bioc_to_install)

# ── 3. Verify everything loaded ───────────────────────────────────────────────
all_packages <- c(cran_packages, bioc_packages)
results <- sapply(all_packages, requireNamespace, quietly = TRUE)

cat("\n=== Package Installation Status ===\n")
for (pkg in names(results)) {
  status <- ifelse(results[pkg], "OK", "FAILED")
  cat(sprintf("  %-20s %s\n", pkg, status))
}

if (all(results)) {
  cat("\nAll packages installed successfully. Ready for Step 2.\n")
} else {
  cat("\nSome packages failed. See above and re-run or install manually.\n")
}

BiocManager::install("HMP16SData", ask = FALSE, force = TRUE) # Install HMP16SData package from Bioconductor")
library(microbiome)
data("dietswap")
print(dietswap)
