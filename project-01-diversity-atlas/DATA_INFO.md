# Data Information

## Dataset: dietswap

### Source
Built into the `microbiome` R package — **no download required**.

```r
library(microbiome)
data(dietswap)
```

### Study Details

| Property | Value |
|---|---|
| Publication | O'Keefe et al. 2015, *Nature Communications* |
| DOI | https://doi.org/10.1038/ncomms7342 |
| Study design | Dietary crossover intervention |
| Groups | Africans (AFR) + African-Americans (AAM) |
| Sequencing type | 16S rRNA amplicon |
| Taxonomy level | Phylum → Family → Genus |

### Study Design

Researchers swapped the diets of two groups for two weeks:
- **AFR participants** ate a Western (high-fat, low-fibre) diet
- **AAM participants** ate a traditional African (high-fibre, low-fat) diet

Stool samples were collected before, during, and after the swap. This dataset
provides a unique window into how dietary patterns shape gut community structure.

### Raw Dataset Dimensions

| Property | Value |
|---|---|
| Samples (raw) | 222 |
| Taxa (raw) | 130 genera |
| Taxa after zero-pruning | 123 |
| Samples after rarefaction | 221 |
| Taxa after rarefaction | 117 |

### Metadata Variables

| Variable | Values | Description |
|---|---|---|
| `nationality` | AAM, AFR | African-American vs African |
| `sex` | male, female | Biological sex |
| `bmi_group` | lean, overweight, obese | BMI category |
| `group` | DI, HE | Diet intervention vs habitual eating |
| `timepoint` | 1–6 | Sample collection timepoint |
| `subject` | anonymised IDs | Individual participant |

### Citation

```bibtex
@article{okeefe2015fat,
  title   = {Fat, fibre and cancer risk in African Americans and rural Africans},
  author  = {O'Keefe, Stephen JD and Li, Jia V and Lahti, Leo and others},
  journal = {Nature Communications},
  volume  = {6},
  pages   = {6342},
  year    = {2015},
  doi     = {10.1038/ncomms7342}
}
```
