# Step 4 — Beta Diversity & Ordination Explained (Beginner Guide)
**Project 1: Gut Microbiome Diversity Atlas**

---

## What problem are we solving in this step?

Alpha diversity (Step 3) told us how diverse each individual sample is on its own.
But that only answers half the question. The other half is:

*Are the gut communities of African-Americans and Africans actually different from
each other — and if so, how different, and is it statistically real?*

Beta diversity answers this. Instead of measuring diversity **within** a sample,
it measures **dissimilarity between** samples. Two samples with identical bacteria
in identical proportions have beta diversity = 0. Two samples sharing almost no
bacteria have beta diversity close to 1.

This step does four things in order:

1. **Calculate** how different every pair of samples is (dissimilarity matrix)
2. **Visualise** those differences in 2D space (PCoA ordination)
3. **Test statistically** whether groups have distinct communities (PERMANOVA)
4. **Check** whether the statistical result is trustworthy (PERMDISP)

---

## Part 1 — Dissimilarity Metrics: Bray-Curtis vs Jaccard

We computed two different dissimilarity metrics because they ask subtly different
biological questions.

---

### Bray-Curtis Dissimilarity

**What it measures:** How different two samples are in terms of **abundance** — not just
which bacteria are present, but how many reads of each.

**Formula in plain English:**
```
BC = (sum of absolute differences in counts) / (sum of all counts in both samples)
```

If sample A has 1,000 Bacteroides reads and sample B has 10, Bray-Curtis
registers that as a large difference. If both have ~500, it registers as similar.

**Scale:** 0 (identical) to 1 (completely different — no shared taxa)

**Why it is the primary metric in gut microbiome research:**
Abundance matters biologically. A gut where Bacteroides makes up 60% of reads
is functionally very different from one where it makes up 2%, even if both
technically contain Bacteroides.

---

### Jaccard Dissimilarity (binary)

**What it measures:** How different two samples are in terms of **presence/absence** only.
It ignores how abundant each taxon is.

**Formula in plain English:**
```
Jaccard = 1 − (taxa shared by both samples) / (total taxa in either sample)
```

If sample A has taxa {X, Y, Z} and sample B has {X, Y, W}, they share 2 out of 4
unique taxa — Jaccard = 1 − (2/4) = 0.5.

**When Jaccard is useful:**
- To ask whether different people carry the same suite of organisms regardless of diet
- To detect whether groups differ in community membership, not just dominance patterns
- Cross-checking Bray-Curtis: if both metrics tell the same story, the pattern is robust

---

### Our Dissimilarity Results

```
Bray-Curtis mean dissimilarity: 0.557
Jaccard mean dissimilarity:     0.305
```

**Interpretation:**
On average, any two randomly chosen gut samples in this dataset differ by 55.7%
when abundance is considered (Bray-Curtis). When only presence/absence is considered
(Jaccard), the average pair shares about 70% of their taxa (dissimilarity = 0.305),
meaning communities are more similar in terms of *who is there* than in *how much
of each is there*. The higher Bray-Curtis value tells us that **abundance patterns
drive most of the community variation** in this dataset — the same bacteria tend to
be present in most people, but at very different proportions.

---

## Part 2 — PCoA Ordination

### What is PCoA?

PCoA stands for **Principal Coordinates Analysis**. It is a dimensionality reduction
technique — a way to take a large, complex dataset and compress it down to 2 dimensions
so we can draw it as a scatter plot.

**The input:** A 221 × 221 dissimilarity matrix — the distance between every possible
pair of samples (221 × 220 / 2 = 24,310 pairwise distances).

**The output:** A scatter plot where:
- Each dot = one sample (one person's gut at one timepoint)
- **Distance between dots ≈ dissimilarity** — dots close together = similar communities
- **Each axis** captures a fraction of the total variation

### What the axes mean

PCoA does not give axes any inherent biological meaning — it just finds the directions
that explain the most variation.

- **PCoA1 (X-axis):** The direction that explains the most community variation
- **PCoA2 (Y-axis):** The direction orthogonal to PCoA1 that explains the next most

The **percentage in square brackets** on each axis label tells you how much of the
total dissimilarity is captured by that axis.

### The 95% confidence ellipses

Each coloured ellipse encloses 95% of the points for that group. If the ellipses
separate cleanly, the groups have distinct communities. If they overlap heavily,
communities are mixed.

---

## Part 3 — Reading the PCoA Plots

### Plot 1: Beta Diversity by Nationality

**Bray-Curtis PCoA (left panel):**
- PCoA1 explains **40.5%** of variance — a high amount for a single axis
- PCoA2 explains **15.4%** — together, these two axes capture **55.9%** of all community variation
- The red (African-American) and blue (African) ellipses are **clearly separated** along PCoA1
- African samples cluster to the left of PCoA1; African-American samples cluster to the right
- There is moderate overlap in the ellipses, meaning some individuals from each group
  have more similar communities to the other group than to their own

**Jaccard PCoA (right panel):**
- PCoA1 explains only **5.4%** of variance, PCoA2 explains **4.9%**
- The ellipses overlap substantially — when only presence/absence is considered,
  communities are harder to separate by nationality
- This contrast between Bray-Curtis and Jaccard is meaningful: **the groups largely
  carry the same taxa, but at different abundances**. Nationality affects *how much*
  bacteria are present more than *which* bacteria are present.

**Overall interpretation:**
Nationality (African vs African-American) is the dominant driver of gut community
structure in this dataset. The separation on PCoA1 in Bray-Curtis is visually
striking and statistically backed up by PERMANOVA (see below). The diet swap
study design is revealing real biological differences between these populations.

---

### Plot 2: Beta Diversity by BMI Group

**Bray-Curtis PCoA (BMI):**
- Three BMI groups (lean, overweight, obese) plotted on the same ordination
- The three ellipses overlap substantially — there is no clean visual separation
- Lean samples (green) show a slightly tighter cluster; obese (purple) and overweight
  (orange) ellipses are broad and overlap each other and the lean ellipse
- The separation is far weaker than the nationality signal on PCoA1

**Interpretation:**
BMI affects community composition, but not as strongly or cleanly as nationality.
The PERMANOVA confirms the effect is real (p = 0.005), but it explains only 2.2%
of variation — much less than the 14.9% explained by nationality. The gut microbiome
differences associated with obesity in this dataset are subtle and secondary to
the large dietary/lifestyle differences between populations.

---

## Part 4 — PERMANOVA: The Statistical Test

### What is PERMANOVA?

PERMANOVA (**Per**mutational **M**ultivariate **AN**alysis **O**f **VA**riance)
is the statistical test for beta diversity. It tests:

> "Do these groups have significantly different community compositions, beyond what
> we would expect by random chance?"

It works by permuting (randomly shuffling) sample labels 999 times and asking:
*How often do random groups produce a separation as large as what we actually observed?*
If fewer than 5% of random shuffles match the real separation, p < 0.05.

**Key output columns explained:**

| Column | Meaning |
|--------|---------|
| `R²` | Fraction of total community variation explained by this variable |
| `F` | F-statistic — ratio of between-group to within-group variation |
| `Pr(>F)` | p-value — probability this result is due to chance |

**Important:** `by = "margin"` means each variable is tested independently of the
others (marginal effects). This is the correct approach when you want to know the
unique contribution of each variable.

---

### PERMANOVA Results — Bray-Curtis

```
nationality:  R² = 0.149  F = 41.18  p = 0.001 ***
sex:          R² = 0.013  F =  3.52  p = 0.013 *
bmi_group:    R² = 0.022  F =  2.99  p = 0.005 **
Residual:     R² = 0.779
```

**Interpretation:**

**Nationality** is the overwhelming driver of community composition. It explains
**14.9% of all community variation** (R² = 0.149) — the largest of any variable tested.
The F-statistic of 41.18 is extremely high, and the p-value of 0.001 is the lowest
resolvable with 999 permutations. This is a very strong, statistically robust result.
In the context of the dietswap study: decades of dietary and lifestyle difference
between African and African-American populations have left a measurable fingerprint
on their gut microbiomes that persists even within this cross-sectional snapshot.

**Sex** explains 1.3% of variation (p = 0.013). This is statistically significant
but a small effect. Sex differences in gut microbiome composition have been
reported in the literature, driven by hormonal differences and body composition.
The signal here is real but modest.

**BMI group** explains 2.2% of variation (p = 0.005). Significantly associated with
community composition, consistent with the obesity–gut microbiome literature. Leaner
individuals tend to have more diverse, distinct communities. However, the relatively
small R² means BMI captures only a minor fraction of the overall community structure.

**Residual (77.9%):** The majority of community variation is unexplained by these
three variables alone. This is typical in microbiome studies — individual-level
variation (person-to-person differences not captured by measured variables) dominates.
Timepoint, diet intervention arm, and host genetics are among the unmeasured factors
that contribute to the residual.

---

### PERMANOVA Results — Jaccard

```
nationality:  R² = 0.032  F = 7.27  p = 0.001 ***
sex:          R² = 0.006  F = 1.41  p = 0.083 (marginal)
bmi_group:    R² = 0.015  F = 1.75  p = 0.001 ***
Residual:     R² = 0.939
```

**Interpretation:**

All three R² values are much smaller under Jaccard than Bray-Curtis. This confirms
the story told by the PCoA plots: **nationality, sex, and BMI explain community
composition primarily through abundance patterns, not through presence/absence**.

The same bacteria tend to be present in most people (hence Jaccard R² is small),
but in very different proportions (hence Bray-Curtis R² is large). Sex loses
significance under Jaccard (p = 0.083), suggesting that sex differences are
entirely in abundance rather than in which bacteria are present.

**Key takeaway:** Always report both metrics. A result significant only in
Bray-Curtis tells you the biology is about dominance and competition, not
colonisation. A result significant in both suggests fundamental community membership
differences — which would be a stronger, more permanent signal.

---

## Part 5 — PERMDISP: Testing the Assumption Behind PERMANOVA

### Why PERMDISP is necessary

PERMANOVA can give a significant result for two completely different reasons:

1. **Different group centroids** — the groups actually occupy different regions of
   community space. This is what we biologically care about.
2. **Different group dispersions** — one group is tightly clustered, the other is
   spread out. Even if both groups have the same centroid, spread differences can
   produce a significant PERMANOVA.

If PERMDISP is significant, PERMANOVA's result is **ambiguous** — you cannot tell
whether you are seeing a real community difference or just a spread difference.

---

### PERMDISP Results (Bray-Curtis, Nationality)

```
PERMDISP: F = 18.85, p = 0.001 ***
```

**Interpretation:**

The dispersion test is significant (p = 0.001). This means African and African-
American groups differ not just in their community centroids but also in how
**spread out** their communities are. Looking at the PCoA plot confirms this visually:
the African (blue) ellipse is noticeably tighter and more compact than the African-
American (red) ellipse, which is broader and more dispersed.

**What this means biologically:**
African participants have more **consistent** gut communities — individuals within
that group are more similar to each other. African-American participants show more
**individual-to-individual variation** in their gut communities.

This is a meaningful biological finding in itself. African diets (high fibre, low
processed food) may impose a more constrained community structure — the diet
homogenises the microbiome. Western diets allow more individual variation because
they introduce diverse processed food inputs that affect each person differently.

**How to handle this in your interpretation:**
Report PERMANOVA results, then immediately note that PERMDISP was also significant.
State that the separation reflects both a centroid difference AND a dispersion
difference, and interpret both. Do not simply dismiss the PERMANOVA result — a
significant centroid difference alongside a dispersion difference is still
biologically real. It just adds a layer of nuance.

---

## Part 6 — What Was Produced

| File | Contents |
|------|---------|
| `output/beta_diversity_nationality.png` | Bray-Curtis and Jaccard PCoA side by side, coloured by nationality |
| `output/beta_diversity_bmi.png` | Bray-Curtis PCoA coloured by BMI group |
| `output/beta_diversity_stats.txt` | Full PERMANOVA and PERMDISP numerical results |

---

## Summary of Step 4

| What we did | Why we did it |
|---|---|
| Computed Bray-Curtis dissimilarity | Captures abundance-weighted community differences |
| Computed Jaccard dissimilarity | Captures presence/absence differences for comparison |
| Ran PCoA ordination | Compresses 221×221 distance matrix into interpretable 2D plot |
| Plotted by nationality and BMI | Visually assessed whether groups separate in community space |
| Ran PERMANOVA (`adonis2`, by = "margin") | Statistically tested each variable's independent contribution |
| Ran PERMDISP (`betadisper`) | Checked whether dispersion differences confound PERMANOVA |

**Key findings:**

- Nationality explains **14.9%** of Bray-Curtis community variation — the dominant signal
  in this dataset (p = 0.001)
- Sex (1.3%) and BMI group (2.2%) are both significant but minor contributors
- The nationality effect is **abundance-driven** — Jaccard R² drops to 3.2%, confirming
  the groups share similar taxa but in different proportions
- African participants have significantly **less dispersed** (more homogeneous) gut
  communities than African-Americans (PERMDISP p = 0.001)
- Combined: African and African-American gut microbiomes are genuinely different in both
  composition and community stability — consistent with the strong dietary and lifestyle
  contrast between these populations

**Next: Step 5 — Taxonomic Composition**
We will break open the community differences and ask: *which specific bacteria drive
the Bray-Curtis separation?* Bar plots, stacked compositions, and taxon-level
comparisons by nationality and BMI.
