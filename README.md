# Multiple broods, multiple fathers: Superfetation facilitates multiple paternity in a placental fish

Code and figures accompanying the manuscript *"Multiple broods, multiple
fathers: Superfetation facilitates multiple paternity in a placental fish."*

The repository covers two study species — the least killifish *Heterandria
formosa* (a superfetatious, placental poeciliid) and the guppy *Poecilia
reticulata* (a non-superfetatious comparison) — and is organised in two stages:

1. **Pedigree reconstruction** — assigning offspring to candidate sires.
2. **Hypothesis testing** — the analyses in the main manuscript, which take the
   reconstructed pedigrees as input.

## Pedigree reconstruction

Paternity was assigned by a **Hamming genetic-distance exclusion** approach,
computed on MAF-filtered SNP genotypes. For every offspring we compute the
pairwise Hamming distance to each candidate sire; offspring are assigned to the
sire(s) below an exclusion threshold, ranking candidates from smallest to
largest distance. The Hamming-distance function is adapted from
[Vinogradov et al. 2025](https://doi.org/10.1038/s41559-025-02645-3).

Assignments were **cross-checked against [sequoia](https://cran.r-project.org/package=sequoia)**,
a likelihood-based pedigree-inference package, run on the same genotypes with an
assumed genotyping error rate of 0.01.

Reconstructed pedigrees for the two species:

| *Heterandria formosa* | *Poecilia reticulata* |
|:---:|:---:|
| ![Heterandria formosa pedigree](figures/pedigree_heterandria.svg) | ![Poecilia reticulata pedigree](figures/pedigree_guppy.svg) |

*Squares are sires, circles are dams, and small black points are genotyped
offspring; edge colour distinguishes the maternal and paternal links.* An
example of the underlying offspring × sire Hamming-distance matrix (guppy) is in
[`figures/hamming_distance_heatmap_guppy.svg`](figures/hamming_distance_heatmap_guppy.svg).

## Hypothesis testing (downstream analysis)

The reconstructed pedigrees, combined with each female's mating-event and
litter-birth dates, feed the main analyses in
[`code/hypothesis_testing/hypothesis_testing_illustrations.Rmd`](code/hypothesis_testing/hypothesis_testing_illustrations.Rmd).
Briefly, these include:

- **Mating / litter timeline** — per-female visualisation of competitor mating
  events against litter birth dates.
- **Number of unique sires per female** — a binomial GLMM (`glmmTMB`) comparing
  the two species, with female identity as a random effect.
- **Multiple paternity within a litter** — litter-level binomial GLMM of the
  number of unique sires per litter, by species, plus the litter-size
  relationship.
- **Multiple paternity across temporal stages** — GLMM contrasting litters
  fertilised from fresh sperm transfer versus stored sperm, with Bonferroni-
  corrected comparisons.
- **Last-male sperm precedence** — binomial tests and GLMMs comparing the
  proportion of a litter sired by the last competitor against a fair-raffle null,
  evaluated separately for fresh-sperm and stored-sperm litters in each species.

## Repository layout

```
.
├── code/
│   ├── pedigree_reconstruction/
│   │   ├── hamming_exclusion_heterandria.R   # Hamming-distance exclusion (Heterandria) + sequoia
│   │   ├── hamming_exclusion_guppy.R         # Hamming-distance exclusion (guppy) + sequoia
│   │   └── sequoia_crosscheck.R              # sequoia likelihood-based cross-check
│   └── hypothesis_testing/
│       └── hypothesis_testing_illustrations.Rmd
├── figures/
│   ├── pedigree_heterandria.svg
│   ├── pedigree_guppy.svg
│   └── hamming_distance_heatmap_guppy.svg
├── data/                                     # inputs (not tracked); see data/README.md
└── README.md
```

## Requirements

R with the following packages:

- Pedigree reconstruction: `sequoia`, `tidyverse`, `e1071`, `pheatmap`
- Hypothesis testing: `tidyverse`, `glmmTMB`, `emmeans`, `car`, `ggpattern`,
  `viridisLite`, `patchwork`

Input data are described in [`data/README.md`](data/README.md).

## Reference

Hamming-distance paternity assignment adapted from Vinogradov et al. (2025),
*Nature Ecology & Evolution*, <https://doi.org/10.1038/s41559-025-02645-3>.
