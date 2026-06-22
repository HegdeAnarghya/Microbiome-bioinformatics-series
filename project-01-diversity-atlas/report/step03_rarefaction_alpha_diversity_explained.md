# Step 3 — Rarefaction & Alpha Diversity Explained (Beginner Guide)
**Project 1: Gut Microbiome Diversity Atlas**

---

## What problem are we solving in this step?

In Step 2, we saw that read depth ranged from **1,776 to 28,883 reads** per sample.
That is a 16x difference. If we calculated diversity directly on these raw counts,
a sample with 28,000 reads would almost always look more diverse than one with 2,000
reads — not because the person's gut is actually more diverse, but simply because
we looked harder. This is a technical bias, not biology.

**Step 3 fixes this in two stages:**
1. Rarefaction — make all samples comparable by subsampling to the same depth
2. Alpha diversity — now calculate how diverse each sample truly is

---

## Part 1 — The Rarefaction Curve

### What is it?

A rarefaction curve is a diagnostic plot drawn **before** you choose a rarefaction depth.

- **X-axis:** Number of reads we're pretending to have sequenced
- **Y-axis:** Number of different taxa we would find at that read depth
- **Each line:** One sample

### How to read it

When a curve goes steep → you are still discovering new taxa with each extra read.
When a curve flattens → you have captured most of the diversity; extra reads add nothing new.

If all curves flatten before 2,000 reads, then rarefying to 2,000 captures the true
diversity without throwing away too many samples. That is exactly what we confirmed
with our plot.

### The dashed line at 2,000

This is our chosen rarefaction threshold. It was chosen because:
- It is just above the minimum read depth in our dataset (1,776)
- Rarefaction curves were already flattening at this depth
- Only 1 sample (Sample-56) fell below it and was removed — acceptable data loss

### Why not rarefy to the minimum (1,776)?

We could, but 1,776 is suspiciously low — likely a poor-quality sample. Rarefying
everything to match one bad sample wastes information. 2,000 is a slightly more
conservative, cleaner threshold.

---

## Part 2 — Rarefaction (the actual subsampling)

### What happened technically

`rarefy_even_depth()` went through every sample and randomly discarded reads until
each sample had exactly 2,000. It is like reaching into a bag of 28,000 coloured
balls (bacteria) and randomly pulling out exactly 2,000 — then counting how many
colours (taxa) you got.

### What `set.seed(42)` means

Rarefaction is random. If you run it twice without a seed, you get slightly different
results each time — your Shannon values change, your p-values shift. This is a
reproducibility disaster.

`set.seed(42)` locks the random number generator to a specific starting point.
Every time anyone runs your code with this seed, they get **identical** subsampling
results. The number 42 is arbitrary — what matters is that you record and use the
same number every time.

This is non-negotiable in published microbiome research.

### What was removed

- **1 sample removed:** Sample-56 (had fewer than 2,000 reads — below our threshold)
- **6 taxa removed:** After subsampling, 6 taxa had zero counts across all remaining
  samples. They only existed in Sample-56. Once that sample was gone, these taxa
  disappeared. They are automatically pruned.

Final dataset after rarefaction: **221 samples, 117 taxa**

---

## Part 3 — Alpha Diversity Indices

Alpha diversity = diversity **within** a single sample. It answers:
*How diverse is this one person's gut microbiome?*

We calculated three indices because each captures a different aspect of diversity.

---

### Index 1: Observed Richness

**What it is:** Simply count how many different taxa appear in the sample (count > 0).

**Formula in plain English:** Count the non-zero rows in the OTU table for that sample.

**Our results:**
```
Min: 55 taxa   |   Median: 73 taxa   |   Max: 91 taxa
```

**Limitation:** Treats all taxa equally. A gut with 73 taxa where one bacterium makes
up 99% of all reads gets the same score as a gut with 73 taxa perfectly evenly spread.
That is biologically misleading — which is why we need Shannon.

---

### Index 2: Shannon Diversity Index (H')

**What it is:** Measures both **richness** (how many taxa) AND **evenness** (how evenly
the reads are distributed across those taxa).

**Formula in plain English:**
For each taxon, calculate its proportion of total reads (p). Then compute:
```
H' = − Σ (p × log(p))
```

**What the values mean:**
- H' = 0 → one single taxon dominates completely (no diversity)
- H' = 1–2 → low diversity, one or two taxa dominate
- H' = 2–3 → moderate diversity (typical healthy gut)
- H' > 3 → high diversity, many taxa evenly present

**Our results:**
```
Min: 1.11   |   Median: 2.66   |   Max: 3.58
```
The median of 2.66 is consistent with a typical healthy adult gut. The minimum of
1.11 is notably low — that person has very few dominant bacteria with almost no
diversity, which may reflect a dysbiotic state or dietary effect.

**Why Shannon is the most important index:**
A person can have 90 taxa in their gut (high Observed) but if 95% of reads are
Bacteroides and everything else is a trace, their gut is functionally not diverse.
Shannon captures this by penalising domination.

---

### Index 3: Chao1 (Estimated True Richness)

**What it is:** Accounts for taxa we probably missed due to sampling limitations.

**The logic:** If many taxa appeared only once or twice in your sample (called
singletons and doubletons), that is a sign you are under-sampling. You likely have
more rare taxa that you did not detect. Chao1 mathematically estimates how many
taxa are really there.

**Formula in plain English:**
```
Chao1 = Observed + (singletons² / 2 × doubletons)
```

**Our results:**
```
Min: 61   |   Median: 87.2   |   Max: 162.6
```

The max of 162.6 is interesting — that sample appears to have many undetected rare
taxa, suggesting deeper sequencing would reveal much more diversity there.

**When to use Chao1:** When you suspect shallow sequencing missed rare community
members — common in 16S studies with low read depth.

---

## Part 4 — Why Wilcoxon, Not a t-test?

For comparing AAM vs AFR diversity, we used the **Wilcoxon rank-sum test**
(also called Mann-Whitney U test).

### The assumption problem with t-tests

A t-test assumes your data is **normally distributed** — that values cluster
symmetrically around a mean in a bell curve shape. Look at our Shannon values:
Min = 1.11, Median = 2.66, Max = 3.58. The distance from median to min (1.55)
is much larger than median to max (0.92). This is skewed — not a bell curve.

Using a t-test on skewed data gives you unreliable p-values. This is one of the
most common statistical errors in microbiome papers.

### What Wilcoxon does instead

Instead of using the actual values, Wilcoxon **ranks** all values from lowest to
highest (1st, 2nd, 3rd... 221st), then tests whether the AAM group's ranks
are systematically higher or lower than the AFR group's ranks. This is robust
to skewed distributions and outliers.

### Effect size (r) — why p-value alone is not enough

A p-value only tells you: *is this difference unlikely to be due to chance?*
It does NOT tell you: *is this difference meaningful?*

With 221 samples, even a tiny, biologically irrelevant difference can reach
p < 0.05. Effect size (r) tells you the magnitude:

| r value | Interpretation |
|---------|---------------|
| < 0.1   | Negligible    |
| 0.1–0.3 | Small         |
| 0.3–0.5 | Medium        |
| > 0.5   | Large         |

Always report both p-value AND effect size. Papers that only report p-values
are incomplete.

### Kruskal-Wallis for BMI groups

For BMI (3 groups: lean, overweight, obese), we cannot use Wilcoxon — that is only
for two groups. Kruskal-Wallis is the non-parametric equivalent of one-way ANOVA.
It tests whether at least one group differs from the others, without assuming
normality.

---

## Interpreting Our Results


### AAM vs AFR — What the numbers mean biologically

```
Observed:  AAM median = 74.00  |  AFR median = 71.50  |  p = 0.019 *  |  r = 0.158 (small)
Shannon:   AAM median = 2.81   |  AFR median = 2.33   |  p < 0.0001 * |  r = 0.367 (medium)
Chao1:     AAM median = 89.00  |  AFR median = 86.00  |  p = 0.034 *  |  r = 0.143 (small)
```

**Key insight from Shannon:** African-Americans have significantly HIGHER gut
microbiome diversity than Africans (p < 0.0001, medium effect size).

This seems counterintuitive — Western diets are generally associated with LOWER
diversity. But this dataset captures something more nuanced: the African participants
are on a diet that is high in fibre but also lower in caloric variety. The African-
Americans, despite a Western diet, are showing more evenness in their microbial
communities at this specific timepoint.

**Important caveat:** Observed and Chao1 differences are small effect sizes —
the number of taxa is similar between groups. The big story is in **evenness**
(Shannon), not richness. African-Americans have more evenly distributed communities,
not necessarily more taxa.

This is exactly the kind of nuance you can only detect by reporting all three
indices rather than just Observed richness.

### BMI — What the numbers mean

```
Kruskal-Wallis: Chi-squared = 13.956 | df = 2 | p = 0.0009 *
```

Shannon diversity differs significantly across BMI groups (lean vs overweight
vs obese). This is consistent with the well-established finding in the literature
that obesity is associated with reduced gut microbiome diversity (the "low diversity
hypothesis" — Turnbaugh et al., Le Chatelier et al.).

However, Kruskal-Wallis only tells you *something* differs — it does not tell you
*which* pairs differ. In a real manuscript, you would follow up with pairwise
Wilcoxon tests with correction for multiple comparisons (e.g., Benjamini-Hochberg).
We will use that approach in Project 2.

---

## What Was Produced

| File | What it contains |
|------|-----------------|
| `output/rarefaction_curves.png` | Diagnostic plot confirming 2,000 read threshold |
| `output/alpha_diversity_nationality.png` | 3-panel boxplot (Observed, Shannon, Chao1) by nationality |
| `output/alpha_diversity_bmi.png` | Shannon diversity by BMI group |
| `output/alpha_diversity_table.csv` | Full table of all diversity values per sample |
| `data/dietswap_rarefied.rds` | Rarefied phyloseq object for all downstream steps |

---

## Summary of Step 3

| What we did | Why we did it |
|---|---|
| Plotted rarefaction curves | Confirmed 2,000 reads captures diversity before choosing threshold |
| Rarefied to 2,000 reads | Removed technical bias from unequal sequencing depth |
| Set seed (42) | Made random subsampling reproducible |
| Calculated Observed, Shannon, Chao1 | Each captures a different dimension of diversity |
| Used Wilcoxon (not t-test) | Diversity data is skewed — non-parametric test is correct |
| Reported effect size (r) | p-value alone is insufficient; magnitude matters |
| Used Kruskal-Wallis for BMI | Correct test for 3+ group non-parametric comparison |

**Key finding:** African-Americans have significantly higher gut microbiome evenness
(Shannon, medium effect) than Africans, despite comparable taxon counts.
BMI group significantly predicts Shannon diversity (p = 0.0009).

**Next: Step 4 — Beta Diversity & Ordination**
We shift from "how diverse is each individual?" to "how similar or different are
communities between individuals and groups?" Using Bray-Curtis dissimilarity and
PCoA ordination plots.
