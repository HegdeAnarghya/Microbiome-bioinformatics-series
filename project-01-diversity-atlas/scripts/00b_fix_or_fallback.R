# Step 2 fallback — if HMP16SData fails, use microbiome package's built-in data
# The 'dietswap' dataset is a real human gut 16S study (Smith et al.)
# 222 samples, African vs African-American diet intervention — fully valid for
# diversity analysis and actually better for teaching because it has a clear
# biological question built in.

library(microbiome)
library(phyloseq)

# ── Option A: retry HMP16SData with explicit dependencies ────────────────────
tryCatch({
  BiocManager::install(
    c("ExperimentHub", "AnnotationHub", "HMP16SData"),
    ask = FALSE,
    force = TRUE,
    dependencies = TRUE
  )
  cat("HMP16SData installed successfully.\n")
}, error = function(e) {
  cat("HMP16SData still failing. Error:\n")
  cat(conditionMessage(e), "\n")
  cat("Proceeding with fallback dataset.\n")
})

# ── Option B: use built-in dietswap dataset (fallback) ───────────────────────
# This is already on your machine — no download needed.
data("dietswap")   # loads as a phyloseq object directly

cat("\n=== Fallback Dataset: dietswap ===\n")
print(dietswap)

cat(sprintf("\nSamples:  %d\n", nsamples(dietswap)))
cat(sprintf("Taxa:     %d\n", ntaxa(dietswap)))
cat(sprintf("Metadata variables: %s\n",
    paste(colnames(sample_data(dietswap)), collapse = ", ")))

cat("\n--- Read depth summary ---\n")
print(summary(sample_sums(dietswap)))
