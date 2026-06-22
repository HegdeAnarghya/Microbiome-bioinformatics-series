# Step 2 — Data Loading Explained (Beginner Guide)
**Project 1: Gut Microbiome Diversity Atlas**

---

## What dataset are we using?

We are using the **dietswap** dataset, which comes built into the `microbiome` R package.
This is real, published data from a human dietary intervention study.

**The study in plain English:**
Researchers took two groups of people — Africans living in Africa (AFR) and
African-Americans living in the USA (AAM) — and swapped their diets for two weeks.
Africans ate a Western diet, Americans ate a traditional African diet. Stool samples
were collected at multiple timepoints. The question was: does your gut microbiome
change when your diet changes?

**Why this dataset is ideal for beginners:**
- Already in the right format (phyloseq object — explained below)
- Small enough to run fast on 8 GB RAM
- Has a clear biological question built in
- Has multiple variables to compare (nationality, sex, BMI, timepoint)

---

## What is a phyloseq object?

Think of a phyloseq object as a **locked filing cabinet with three drawers**, where
all three drawers always stay in sync.

```
phyloseq object
├── Drawer 1: OTU Table      → the COUNT data (who is there and how many)
├── Drawer 2: Taxonomy Table → the IDENTITY data (what are they called)
└── Drawer 3: Sample Data    → the METADATA (who each sample came from)
```

If you remove a sample from one drawer, it automatically disappears from all three.
This prevents a very common mistake in bioinformatics: accidentally comparing the
wrong sample's counts to the wrong sample's metadata.

**Our dataset contains:**
- 130 taxa (bacterial genera detected across all samples)
- 222 samples (stool samples from study participants)
- 8 metadata variables (subject ID, sex, nationality, group, timepoint, BMI group, etc.)

---

## What is the OTU Table?

OTU stands for **Operational Taxonomic Unit** — a practical term for a group of
bacteria that are similar enough to be considered the same type.

The OTU table is structured like a spreadsheet:
- **Rows** = bacterial taxa (e.g., Akkermansia, Bacteroides)
- **Columns** = samples (e.g., Sample-1, Sample-2)
- **Each cell** = how many DNA reads of that bacterium were found in that sample

**Example from our output:**
```
                         Sample-1  Sample-2  Sample-3
Akkermansia                    18        97        67
Alcaligenes faecalis et rel.    1         2         3
```
This means: in Sample-1, we detected 18 DNA reads that matched Akkermansia.
In Sample-2, we detected 97 reads of the same bacterium.

**Why the counts differ so much:** This is partly real biology (more Akkermansia in that
person's gut) and partly technical (some samples were sequenced more deeply than others).
This is why we need rarefaction — covered in Step 3.

---

## What is the Taxonomy Table?

This is the **identification card** for each taxon. It tells you where each bacterium
sits in the tree of life.

Our dataset has 3 levels:
```
Phylum → Family → Genus
```

**Example:**
```
Akkermansia → Phylum: Verrucomicrobia → Family: Verrucomicrobia → Genus: Akkermansia
Bacteroides → Phylum: Bacteroidetes   → Family: Bacteroidetes   → Genus: Bacteroides
```

Think of it like classifying animals: Kingdom → Phylum → Class → Order → Family → Genus → Species.
Our data stops at Genus level because 16S sequencing (the method used here) typically
cannot reliably distinguish at the Species level.

---

## What is the Sample Metadata?

This is the clinical and demographic information about each sample. It answers:
*who gave this stool sample, and under what conditions?*

**Our 8 variables explained:**

| Variable | Example values | What it means |
|---|---|---|
| `subject` | byn, nms, olt | Anonymous ID for each person |
| `sex` | male, female | Biological sex of participant |
| `nationality` | AAM, AFR | African-American vs African — the main comparison group |
| `group` | DI, HE | Diet intervention (DI) vs habitual eating (HE) |
| `timepoint` | 1, 2, 3, 4, 5, 6 | When the sample was collected (6 collection points) |
| `timepoint.within.group` | 1, 2 | Timepoint within their specific group |
| `bmi_group` | lean, overweight, obese | BMI category of participant |
| `sample` | Sample-1, Sample-2 | Unique sample identifier |

**Key insight from the group distribution:**
- AAM: 123 samples (African-Americans)
- AFR: 99 samples (Africans)
- Roughly balanced — good for statistical comparisons

---

## What is Read Depth and why does it matter?

When a stool sample is processed in the lab, bacteria's DNA is extracted and sequenced.
The **sequencing machine reads DNA fragments** — each read is one count in the OTU table.

**Our read depth summary:**
```
Min:     1,776 reads  (least-sequenced sample)
Median: 13,255 reads
Max:    28,883 reads  (most-sequenced sample)
```

**The problem:** The most-sequenced sample got ~16x more reads than the least-sequenced
sample. This is NOT because that person had 16x more bacteria. It is a **technical
artefact** of the sequencing process.

**Why this matters for diversity:** If you compare the number of different bacteria
found in a sample with 28,000 reads vs one with 1,776 reads, the deeper sample will
ALWAYS appear more diverse — simply because you looked harder. This would be like
concluding a forest has more species because you spent 8 hours searching it instead
of 30 minutes. The observation is biased by effort, not by reality.

**Solution: Rarefaction** — we will randomly subsample every sample down to the same
number of reads (the minimum, or a chosen threshold) before calculating diversity.
This makes every sample comparable. We do this in Step 3.

---

## What is Taxa Prevalence?

Prevalence answers: **in how many samples does this taxon appear at all?**

**Our results:**
```
Taxa present in >50% of samples:  102  (core gut microbiome)
Taxa present in <10% of samples:   20  (rare taxa — candidates for filtering)
```

**Why filter rare taxa?**
A taxon appearing in only 10–20 out of 222 samples contributes almost no useful
information to group-level comparisons. Worse, it adds statistical noise — when you
test whether that taxon differs between AAM and AFR, most samples have zero counts,
making the test unreliable. Removing these is standard practice before diversity analysis.

**What are "core" taxa?** The 102 taxa present in >50% of samples are considered
the **core gut microbiome** — bacteria consistently present across most people.
These are the most biologically meaningful for comparison.

---

## Why did we go from 130 to 123 taxa after pruning zeros?

Seven taxa had zero counts across ALL 222 samples. These are ghost entries — they
appear in the reference database used to build the dataset, but were not actually
detected in any sample. Keeping them wastes memory and computation time for no
analytical benefit. We always remove them as a first cleaning step.

---

## What did we save and why?

We saved the cleaned phyloseq object as `data/dietswap_clean.rds`.

- `.rds` is R's native binary format — it loads back in with `readRDS()` in one line
- It is only a few MB on disk
- Every subsequent script in this project loads from this file — we never re-run
  the loading and cleaning process again

This is a reproducibility best practice: clean once, save, reuse.

---

## Interpreting Our Results

### Dataset composition

```
130 taxa (before pruning) → 123 taxa after removing 7 zero-count ghosts
222 samples
8 metadata variables
```

The dataset is well-sized for a beginner project: large enough to be statistically
meaningful, small enough to run in seconds on a laptop. 123 taxa is typical for
genus-level 16S data from healthy adults — most samples will carry 60–90 of these.

### Read depth — what the numbers tell us

```
Min:     1,776 reads
Median: 13,255 reads
Max:    28,883 reads
```

The 16x spread (1,776 to 28,883) immediately flags that rarefaction is mandatory.
A median of 13,255 is healthy — most samples have plenty of reads to characterise
the community accurately. Only one sample (Sample-56) falls dangerously low at 1,776,
and it will be dropped in Step 3. The rest of the dataset is high quality.

### Taxa prevalence — what the 102 vs 20 split means

```
Taxa in >50% of samples:  102  (core microbiome)
Taxa in <10% of samples:   20  (rare/sporadic)
```

Having 102 core taxa means this dataset has a **stable, well-characterised community
backbone**. These are the bacteria reliably present across most study participants —
Bacteroides, Prevotella, Ruminococcus and their relatives. They will drive the
diversity and differential abundance results in later steps.

The 20 rare taxa (present in fewer than 22 samples) are biologically ambiguous —
they could be real but uncommon commensals, dietary transients passing through the
gut, or low-level sequencing noise. Filtering them before analysis reduces false
positives in downstream statistical tests.

### Sample group balance

```
AAM (African-American): 123 samples
AFR (African):           99 samples
```

The groups are not perfectly balanced, but the ~1.25:1 ratio is acceptable. Statistical
tests will still work correctly. In a real study design you would note this imbalance
and confirm your test of choice handles unequal sample sizes (Wilcoxon and PERMANOVA
both do).

---

## Summary of Step 2

| What we did | Why we did it |
|---|---|
| Loaded dietswap dataset | Real human gut 16S data, no download needed |
| Inspected the 3 phyloseq components | Understand the data structure before any analysis |
| Checked metadata variables | Know what biological questions we can ask |
| Checked read depth range | Confirmed we need rarefaction (16x variation) |
| Checked taxa prevalence | Identified 20 rare taxa to filter in Step 3 |
| Pruned 7 zero-count taxa | Removed ghosts that add no information |
| Saved clean object | Reproducible starting point for all downstream steps |

**Next: Step 3 — Rarefaction and Alpha Diversity**
We will normalize for read depth, then calculate how diverse each sample is
(Shannon index, Observed species, Chao1) and compare diversity between
African and African-American participants.
