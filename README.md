# Control genotype selection in Cx3cr1-CreERT2 microglial studies

Statistical analysis code accompanying:

> Borgonovo G, Coulomb É, Tiberi A, Capsoni S, Cattaneo A. *Defining the
> appropriate control for tamoxifen-inducible Cx3cr1^CreERT2 conditional knockout
> mice to study microglia*. eNeuro (2026).
> DOI: [10.1523/ENEURO.0450-25.2026](https://doi.org/10.1523/ENEURO.0450-25.2026)

This repository contains the R scripts used to analyse microglial density and
morphology across genotype, tamoxifen treatment, sex and brain region in
Cx3cr1-CreERT2 mice, together with the derived datasets required to reproduce
every statistic reported in the paper.

---

## What the study asks

Inducible Cx3cr1-CreERT2 lines are among the most widely used tools for
manipulating genes in microglia, but the field has no consensus on which control
genotype is appropriate. We compared three genotypes, each treated with either
tamoxifen or vehicle:

| Label | Genotype | Carries |
|-------|----------|---------|
| `FF++` | TrkA^flox/flox : Cx3cr1^+/+ | floxed gene only |
| `++E+` | TrkA^+/+ : Cx3cr1^CreERT2/+ | CreERT2 allele only |
| `FFE+` | TrkA^flox/flox : Cx3cr1^CreERT2/+ | both |

Induction used two oral gavages of tamoxifen at 500 mg/kg, 48 h apart, at P30 to
P32, with analysis at P56 to P64. This is the protocol described for the original
Cx3cr1tm2.1(cre/ERT2)Litt line (JAX 021160).

---

## Repository contents

```
.
├── README.md
├── LICENSE
├── scripts/
│   ├── 01_density_LMM.R          linear mixed models for Iba1+ density
│   └── 02_morphology_LMM.R       models for area, volume, sphericity, RI
├── data/
│   ├── Whole_dataset_density.xlsx
│   └── morphology/
│       ├── Area_Norm.xlsx
│       ├── Volume_Norm.xlsx
│       ├── Sphericity.xlsx
│       └── Ramification_Index.xlsx
├── results/                      generated output, not tracked
└── sessionInfo.txt               exact package versions used
```

---

## Analysis design

### Density

The unit of analysis is **one animal per brain region**. Values from the 2 to 6
ROIs measured per animal per region are averaged before modelling, so individual
ROIs are never treated as independent observations. This yields 406 observations
from 87 animals across five regions (ACC, M1, M2, S1, HP).

Density is **log10 transformed** before modelling. Model estimates and contrasts
are therefore differences of log10 values and are dimensionless; they can be
converted to percentage differences on the original scale as
`(10^(-estimate) - 1) * 100`. Plots display untransformed densities in cells/mm².

Two models are fitted:

```r
# sex pooled
log_mean_density ~ genotype * treatment * region + (1 | animal) + (1 | immuno)

# sex included
log_mean_density ~ genotype * treatment * sex * region + (1 | animal) + (1 | immuno)
```

The random intercept for `animal` accounts for the repeated measures structure,
since each animal contributes up to five regional observations. The random
intercept for `immuno` accounts for immunostaining batch; its inclusion is tested
by likelihood ratio against the otherwise identical model.

### Morphology

Area, volume, sphericity and ramification index are analysed separately. Area and
volume are normalized to the mean of their immunostaining batch upstream of the
analysis (input files ending `_Norm`). Outcomes are log10 transformed when
strictly positive. Models include genotype, treatment and sex with all
interactions, and immunostaining batch as a random intercept:

```r
log_value ~ Genotype * Treatment * Sex + (1 | Batch)
```

A linear model without the batch term is also fitted, but only to provide the
AIC and BIC values used to judge whether the batch term is worth keeping. All
reported ANOVA tables and post hoc contrasts come from the mixed model above.

### Inference

Fixed effects are tested by Type III ANOVA with Satterthwaite approximation of
denominator degrees of freedom (`lmerTest`). Post hoc comparisons are computed
from estimated marginal means (`emmeans`) in three families:

| Family | `emmeans` specification | Levels compared | FDR active |
|--------|------------------------|-----------------|------------|
| Treatment within genotype and region | `~ treatment \| genotype * region` | 2 | no (single contrast) |
| Genotype within treatment and region | `~ genotype \| treatment * region` | 3 | yes |
| Sex within genotype, treatment, region | `~ sex \| genotype * treatment * region` | 2 | no (single contrast) |

Because `pairs(adjust = "fdr")` corrects within each `by` group, families
containing a single contrast are reported unadjusted; this is stated explicitly
so that the p values can be reproduced exactly.

Model diagnostics use `performance::check_model()` and simulated residuals from
`DHARMa`, including uniformity and dispersion tests.

---

## Reproducing the analysis

### Requirements

R 4.3.2 or later, with:

```r
install.packages(c(
  "readxl", "dplyr", "stringr", "ggplot2",
  "lme4", "lmerTest", "emmeans",
  "performance", "DHARMa", "see",
  "openxlsx", "car"
))
```

The published analysis was run in R 4.3.2 under RStudio 2024.12.0 Build 467 on
Windows. Exact package versions are in `sessionInfo.txt`.

### Running

```r
# from the repository root
source("scripts/01_density_LMM.R")
source("scripts/02_morphology_LMM.R")
```

Both scripts read from `data/` using paths relative to the repository root and
write all output to `results/`. The density script produces
`LMM_microglial_density_full_analysis_global_and_sex.xlsx`, a workbook containing
the input data, sample sizes, batch balance, ANOVA tables, all post hoc contrasts
and the summary tables underlying each figure.

`DHARMa::simulateResiduals()` is stochastic; a seed is set at the top of each
script so that diagnostic plots reproduce exactly.

---

## Notes for anyone reusing this code

- **Estimates are on the log10 scale.** A contrast of 0.10 is a factor of
  10^0.10, roughly a 26 percent difference, not 0.10 cells/mm².
- **Averaging happens before modelling.** If you adapt this to a design where
  each animal contributes one observation, the `(1 | animal)` term becomes
  redundant and should be dropped.
- **Check `by` group sizes before trusting an FDR adjustment.** A correction
  applied within groups of one contrast leaves the p value unchanged.
- **Cell counts are unbalanced.** Group sizes range from 2 to 20 animals, and the
  number of animals contributing to a given region varies. The sex stratified
  analysis in particular rests on small cells and is treated as exploratory in
  the paper.

---

## Data

Derived datasets sufficient to reproduce every reported statistic are included in
`data/`. Raw confocal image stacks are large and are available from the
corresponding author on request.

The CounTastic MATLAB tool used for semi-automated soma counting is archived
separately at https://zenodo.org/records/14761458

---

## Citation

If you use this code, please cite the paper above.

## Licence

Code released under the MIT Licence, see `LICENSE`. Data released under CC BY
4.0, consistent with the article, which is open access under CC BY 4.0
(Copyright 2026 Borgonovo et al.).

## Contact

Questions about the code: Giulia Borgonovo, Department of Biomedical Sciences,
University of Lausanne — giulia.borgonovo@unil.ch / giulia.borgonovo@sns.it

Corresponding author for the article: Simona Capsoni, Section of Physiology,
Department of Neuroscience and Rehabilitation, University of Ferrara —
cpssmn@unife.it
