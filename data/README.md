# Data

Raw genomic and phenotypic input files are **not tracked** in this repository
(see `.gitignore`). Place them in this folder to reproduce the analyses. The
scripts expect the following inputs:

## Genotype files

| File | Format | Used by |
|------|--------|---------|
| `0.4maf_sequoia.raw` | PLINK `.raw` (MAF-filtered > 0.1) | `hamming_exclusion_heterandria.R`, `sequoia_crosscheck.R` |
| `merged_all_chrs_maf0.4.ped` | PLINK `.ped` (MAF-filtered > 0.1) | `hamming_exclusion_guppy.R` |

## Metadata / life-history files

| File | Description | Used by |
|------|-------------|---------|
| `processed_data.csv` | *Heterandria formosa* life-history table (`ID`, `Sex`, `BirthYear`, …) for sequoia | `hamming_exclusion_heterandria.R`, `sequoia_crosscheck.R` |
| `metadata.csv` | Sample roster labelling each individual as `Father` or `Offspring` | `hamming_exclusion_heterandria.R`, `sequoia_crosscheck.R` |

## Reconstructed pedigrees (inputs to the hypothesis testing)

| File | Description | Used by |
|------|-------------|---------|
| `guppy_pedigree.csv` | *Poecilia reticulata* reconstructed pedigree + mating/litter dates | `hypothesis_testing_illustrations.Rmd` |
| `het_pedi_updated.csv` | *Heterandria formosa* reconstructed pedigree + mating/litter dates | `hypothesis_testing_illustrations.Rmd` |
| `litter_level_temporal.csv` | Litter-level temporal categories / last-competitor assignments | `hypothesis_testing_illustrations.Rmd` |

Data are available from the authors on request / via the manuscript's data
availability statement.
