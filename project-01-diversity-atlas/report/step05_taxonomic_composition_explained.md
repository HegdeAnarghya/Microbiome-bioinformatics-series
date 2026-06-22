# Step 5 — Taxonomic Composition Explained (Beginner Guide)
**Project 1: Gut Microbiome Diversity Atlas**

---

## What problem are we solving in this step?

Steps 3 and 4 told us **how diverse** communities are and **how different** they are
between groups. But they said nothing about *which bacteria* are actually responsible
for those differences.

Step 5 opens the black box. It answers:
- What phyla dominate the human gut in this dataset?
- Which genera are the most abundant, and do they differ by nationality?
- What is the single most diagnostic marker of a Western vs non-Western gut?
- Which specific bacteria drive the large Bray-Curtis separation we saw in PCoA?

We work at two taxonomic levels: **Phylum** (broad overview) and **Genus** (named organisms,
maximum biological resolution available from 16S data).

---

## Part 1 — Relative Abundance Transformation

Before any composition analysis, we convert raw read counts to **relative abundance**
(proportions summing to 1.0 per sample).

```r
ps_rel <- transform_sample_counts(ps, function(x) x / sum(x))
```

**Why:** After rarefaction, every sample has exactly 2,000 reads — so raw counts and
proportions tell the same story. But relative abundance is the standard for composition
plots and is required by many downstream tools. It also makes the numbers intuitive:
a value of 0.25 means that taxon makes up 25% of all reads in that sample.

**Important caveat — compositional data:**
Relative abundances are **constrained to sum to 1**. This means if one taxon increases,
all others must mathematically decrease — even if their absolute abundances did not change.
This is the "compositional problem" in microbiome statistics. It means you should never
interpret a decrease in taxon B as a true biological decrease without also checking whether
taxon A simply expanded. We will address this properly in Project 2 using compositionally-
aware methods (ANCOM-BC2, ALDEx2).

---

## Part 2 — Aggregation with `tax_glom()`

The rarefied object has 117 taxa at genus level. To get phylum-level data, we use
`tax_glom(taxrank = "Phylum")` which **merges all genera belonging to the same phylum**
into a single row by summing their counts.

```
117 genus-level taxa → aggregated to phylum level
```

This is equivalent to asking: "forget individual bacteria — what fraction of reads
belongs to each major bacterial division?"

---

## Part 3 — Phylum-Level Composition

### What are phyla?

The bacterial tree of life is divided into major branches called phyla (singular: phylum).
Each phylum contains many families, genera, and species. The human gut is dominated by
just a few phyla — knowing which ones tells you the broad community type.

### Our results

```
Bacteroidetes:   48.7%
Firmicutes:      47.5%
Proteobacteria:   1.8%
Verrucomicrobia:  1.1%
Actinobacteria:   0.7%
Fusobacteria:     0.0%
```

**Interpretation — the Bacteroidetes/Firmicutes split:**
The gut microbiome in all healthy adults is almost entirely made up of just two phyla:
Bacteroidetes and Firmicutes, which together account for **96.2%** of all reads.
This is entirely expected and consistent with every large-scale human gut microbiome
study published since 2006 (Human Microbiome Project, MetaHIT, etc.).

The remaining phyla each contribute less than 2%:
- **Proteobacteria (1.8%):** Normally a minor component. Elevated Proteobacteria is
  a marker of dysbiosis or inflammation — low levels here indicate a healthy baseline.
- **Verrucomicrobia (1.1%):** Almost entirely *Akkermansia muciniphila* — a mucus-layer
  specialist strongly linked to gut barrier integrity and metabolic health.
- **Actinobacteria (0.7%):** Includes *Bifidobacterium* — important for immune development,
  especially in infants. Low but normal in healthy adults.

**Stacked bar plot (phylum_composition_nationality.png):**
Looking at the per-sample stacked bars faceted by nationality, both panels show the same
dominant orange (Firmicutes) and teal (Bacteroidetes) pattern. The key visual difference
is the **ratio** between these two — which varies substantially from sample to sample.
The Bacteroidetes/Firmicutes (B/F) ratio is what shifts most between Africans and
African-Americans, and this becomes clearer at the genus level below.

**Grouped bar chart (phylum_comparison_bar.png):**
The error bars overlap substantially for both Bacteroidetes and Firmicutes — at the
phylum level, the groups look similar. This is expected: phylum-level data is too
coarse to detect the nationality signal. The real separation lives at the genus level,
which is why we always look at both resolutions.

---

## Part 4 — Top 15 Genera

### What `tax_glom` at genus level gives us

Aggregating to genus level keeps all 117 taxa (since our dataset is already at genus
resolution). We rank by mean relative abundance across all 221 samples to find the
most important community members.

### Our top 15 genera

```
1.  Prevotella melaninogenica et rel.    25.32%
2.  Oscillospira guillermondii et rel.   12.41%
3.  Bacteroides vulgatus et rel.         10.90%
4.  Clostridium cellulosi et rel.         5.37%
5.  Prevotella oralis et rel.             3.97%
6.  Faecalibacterium prausnitzii et rel.  3.71%
7.  Sporobacter termitidis et rel.        2.24%
8.  Allistipes et rel.                    2.17%
9.  Clostridium symbiosum et rel.         2.00%
10. Clostridium orbiscindens et rel.      1.93%
11. Subdoligranulum variable at rel.      1.79%
12. Ruminococcus obeum et rel.            1.75%
13. Bacteroides fragilis et rel.          1.57%
14. Butyrivibrio crossotus et rel.        1.49%
15. Akkermansia                           1.09%
```

**Note on naming:** The `et rel.` suffix means "and relatives" — this is how the dietswap
dataset labels genus-level groups that include multiple closely related species which 16S
sequencing cannot reliably separate. This is normal for 16S data and does not affect
biological interpretation.

### Key genera explained

**Prevotella melaninogenica et rel. (25.32%) — the dominant genus overall:**
Prevotella is a Bacteroidetes genus strongly associated with plant-rich, high-fibre diets.
It is the dominant genus in this dataset because the African participants (who eat a
traditional high-fibre diet) drive the overall mean up dramatically. This single genus
accounts for one in every four bacterial reads across the whole dataset.

**Oscillospira guillermondii et rel. (12.41%):**
A Firmicutes genus associated with leanness and high-fibre diets. Higher in lean
individuals and in populations eating traditional diets. Its high rank here is consistent
with the mixed African/African-American composition of the dataset.

**Bacteroides vulgatus et rel. (10.90%):**
Bacteroides is the canonical Western gut bacterium — thriving on a high-fat, high-protein
diet. It ranks 3rd overall, driven primarily by African-American samples (as confirmed
by the boxplot and the P:B ratio below).

**Faecalibacterium prausnitzii et rel. (3.71%):**
One of the most studied gut bacteria. A major butyrate producer — it feeds colonocytes
(gut lining cells) and is strongly anti-inflammatory. Lower abundance is consistently
associated with IBD, Crohn's disease, and colorectal cancer. Its presence at ~3.7% is
a healthy sign.

**Akkermansia (1.09%):**
Despite ranking 15th, Akkermansia deserves attention — it is the sole representative
of the Verrucomicrobia phylum and lives in the mucus layer of the gut. It is a biomarker
of gut barrier health and metabolic fitness. Low abundance is associated with obesity
and type 2 diabetes.

### Boxplot interpretation (top_genera_nationality.png)

The horizontal boxplot reveals the single most striking finding of this step:
**Prevotella melaninogenica et rel. shows a massive difference between groups.**
- African (blue) median is around 40–50% — Prevotella dominates many African samples
- African-American (red) median is near 0–5% — Prevotella is nearly absent

The reverse pattern holds for Bacteroides vulgatus et rel.:
- African (blue) median is close to 0%
- African-American (red) median is substantially higher

All other genera show much smaller or no visible differences between groups. This tells
us that the Bray-Curtis PCoA separation seen in Step 4 is **almost entirely driven by
the Prevotella vs Bacteroides switch** between populations.

---

## Part 5 — The Prevotella : Bacteroides Ratio

### Why this ratio matters

The Prevotella:Bacteroides (P:B) ratio is the most widely discussed single metric in
human dietary microbiome research. It was first described by Wu et al. (2011) and
Arumugam et al. (2011), who identified gut "enterotypes" — community types dominated
by either Prevotella (Enterotype 2, plant-based diet) or Bacteroides (Enterotype 1,
Western diet).

**Prevotella:**
- Thrives on dietary fibre and complex plant carbohydrates
- Ferments these into short-chain fatty acids (SCFAs) — butyrate, propionate, acetate
- Dominant in people from rural Africa, South America, and Southeast Asia
- Associated with plant-rich, low-fat dietary patterns

**Bacteroides:**
- Thrives on animal protein and saturated fat
- Metabolises bile acids and protein
- Dominant in people from Western countries (USA, Europe)
- Associated with Western dietary patterns

### Why we use log₂ scale

The raw P:B ratio spans several orders of magnitude — some samples have Prevotella
500× higher than Bacteroides (ratio = 500), others have Bacteroides 500× higher
(ratio = 0.002). Plotting these raw values would make the chart unreadable.

log₂ transformation compresses the scale symmetrically:
- log₂(1) = 0 → equal abundance (dashed reference line)
- log₂(32) = 5 → Prevotella is 32× more abundant than Bacteroides
- log₂(1/32) = −5 → Bacteroides is 32× more abundant than Prevotella

### Our results

```
African median log₂(P:B):           +5.86
African-American median log₂(P:B):  −3.94
Wilcoxon p < 0.0001
```

**Interpretation:**
This is a striking and clean result. The median African sample has Prevotella
**~58× more abundant** than Bacteroides (2^5.86 ≈ 58). The median African-American
sample has Bacteroides **~15× more abundant** than Prevotella (2^3.94 ≈ 15).

The two distributions sit almost entirely on opposite sides of the zero line:
- African boxplot: mostly above zero → Prevotella-dominant
- African-American boxplot: mostly below zero → Bacteroides-dominant

The Wilcoxon p-value is effectively zero — this is one of the most significant
differences in the entire dataset. This single ratio explains much of the PCoA
separation we saw in Step 4.

**Biological meaning:**
Africans eating a traditional high-fibre diet are in the Prevotella enterotype.
African-Americans eating a Western diet are in the Bacteroides enterotype.
These are fundamentally different metabolic states in the gut — different fermentation
products, different bile acid metabolism, different levels of inflammatory signalling.

The dietswap study was designed specifically to test whether diet or host genetics
determines this split. The cross-over design (swapping diets between groups for 2 weeks)
found that the enterotype can shift within weeks of dietary change — suggesting diet,
not genetics, is the primary driver.

---

## Part 6 — Core Microbiome Heatmap

### What it shows

The heatmap displays relative abundance (log₁₀ scale) of the top 20 genera across
all 221 samples simultaneously. Samples are ordered left-to-right: AFR first, then AAM.
Rows (genera) are clustered by their co-abundance patterns — genera that tend to be
high in the same samples are grouped together.

The annotation bar at the top shows nationality (blue = AFR, red = AAM) and BMI group.

### How to read the colour scale

- **White** → that genus is absent or near-zero in that sample
- **Yellow** → moderate abundance
- **Red/Dark red** → high abundance

Because we use log₁₀(abundance + 0.0001), the scale compresses the large range of
values: a cell showing deep red is not just slightly more abundant than yellow — it
is potentially 10× to 100× higher.

### What to look for

Two row clusters should be visible after hierarchical clustering:
1. **Prevotella cluster** — rows that are deep red on the left (AFR) and white/yellow
   on the right (AAM). These are the high-fibre diet bacteria.
2. **Bacteroides cluster** — rows that are white/yellow on the left (AFR) and deeper
   colour on the right (AAM). These are the Western diet bacteria.

The visual separation between the AFR and AAM halves of the heatmap is the same
signal as the PCoA Axis 1 separation — expressed now at the individual taxon level.

---

## What Was Produced

| File | Contents |
|------|---------|
| `output/phylum_composition_nationality.png` | Per-sample stacked bar chart by phylum, faceted by nationality |
| `output/phylum_comparison_bar.png` | Mean phylum abundance grouped bar chart with SE bars |
| `output/top_genera_nationality.png` | Top 15 genera horizontal boxplots, AFR vs AAM |
| `output/prevotella_bacteroides_ratio.png` | P:B ratio boxplot with Wilcoxon p-value |
| `output/core_microbiome_heatmap.png` | Top 20 genera heatmap across all 221 samples |
| `output/taxonomic_composition_stats.txt` | All numerical summaries |

---

## Interpreting Our Results

### The full picture so far

Combining Steps 3, 4, and 5, the story of this dataset is now clear:

| Finding | Step | Key number |
|---------|------|-----------|
| AAM have higher Shannon diversity | Step 3 | p < 0.0001, r = 0.37 (medium) |
| Nationality separates communities in PCoA | Step 4 | R² = 0.149, p = 0.001 |
| Prevotella dominates African gut | Step 5 | Median 40–50% of reads |
| Bacteroides dominates African-American gut | Step 5 | Median P:B log₂ = −3.94 |
| P:B ratio differs between groups | Step 5 | p < 0.0001 |

The gut microbiome differences between Africans and African-Americans in this dataset
are **large, consistent, and driven by a specific taxonomic switch** — not a diffuse
shift across many taxa, but primarily the Prevotella ↔ Bacteroides transition that
mirrors the dietary contrast between the two populations.

### Why the phylum level missed it

Bacteroidetes contains both Prevotella AND Bacteroides. At the phylum level these
cancel each other out — an African sample high in Prevotella and an African-American
sample high in Bacteroides both look like "high Bacteroidetes" samples. This is why
phylum-level analysis (still common in published papers) can miss biologically
important signals that only appear at genus level.

### BMI signal

No single genus showed a dramatic BMI-associated pattern comparable to the nationality
signal. The BMI effect (PERMANOVA R² = 0.022 from Step 4) is distributed across many
taxa at low effect sizes — consistent with the overlapping BMI ellipses in the PCoA.
The Faecalibacterium and Akkermansia signal associated with leanness is present but
requires differential abundance testing (Project 2) to confirm statistically.

---

## Summary of Step 5

| What we did | Why we did it |
|---|---|
| Converted to relative abundance | Standardises samples for composition analysis |
| Aggregated to phylum level (`tax_glom`) | Broad overview of community structure |
| Plotted per-sample stacked bars | Shows within-group variability at phylum level |
| Plotted grouped bar chart by nationality | Direct group-level phylum comparison |
| Ranked top 15 genera | Identifies the most biologically important community members |
| Plotted genus boxplots by nationality | Reveals which specific genera differ between groups |
| Computed P:B ratio (log₂) | The single most diagnostic marker of dietary enterotype |
| Built core microbiome heatmap | Simultaneous view of top 20 genera across all samples |

**Key finding:** The Bray-Curtis community separation between Africans and
African-Americans is driven primarily by a **Prevotella ↔ Bacteroides switch** —
Africans are Prevotella-dominant (high-fibre enterotype), African-Americans are
Bacteroides-dominant (Western enterotype). The P:B ratio differs by nearly 10 log₂
units between groups (p < 0.0001).

**Next: Step 6 — Final Report Assembly**
We compile all figures and findings into a single RMarkdown report — the deliverable
for Project 1. All outputs from Steps 2–5 are woven into a narrative document with
methods, results, and interpretation sections.
