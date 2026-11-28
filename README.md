# Genetic and genomic evaluation: pedigree BLUP from first principles vs SNP-BLUP and GBLUP

How much does genotyping improve the accuracy of breeding values for young selection candidates
that have no phenotype yet? This project simulates a selected livestock population and compares
three evaluation methods on the same data:

1. **Pedigree BLUP implemented from first principles in R.** It builds the numerator relationship
   matrix **A** with the tabular method and its inverse directly with **Henderson's rules**
   (accounting for inbreeding). It then assembles and solves the mixed-model equations, and derives
   prediction error variances and individual reliabilities (CD).
2. **SNP-BLUP**, which estimates marker effects and sums them into genomic breeding values.
3. **GBLUP**, which uses a genomic relationship matrix with REML variance components (`rrBLUP`).

Accuracy is assessed against the **true breeding values** known from the simulation, by generation.

## Data: simulated breeding scheme (MoBPS)

| Parameter | Value |
|---|---|
| Founder population | Simulated with linkage disequilibrium: 4 chromosomes of 2 Morgans, 20,800 SNPs |
| Trait | One additive trait, 800 QTL, h² = 0.35 |
| Breeding scheme | 12 generations × 500 animals (6,000 in the pedigree) |
| Selection | On phenotype, 25 sires and 125 dams out of 250 male and 250 female candidates per generation |
| Genotyped | Generations 9–12 (2,000 animals); QTL removed from the marker set before evaluation |
| Phenotyped | Generations 9–11 (1,500 animals); generation 12 = 500 candidates without phenotype |

## Results

Running `02_genetic_genomic_evaluation.Rmd` writes the figures to `results/` and the full table
(r², regression slope of TBV on EBV, and mean theoretical CD) to `results/accuracy_by_generation.csv`.

What the comparison shows, from theory (the analysis reports the numbers):
- **For candidates without phenotypes (generation 12), pedigree BLUP can only use the parent average.**
  It cannot capture the Mendelian sampling term, which is half of the genetic variance.
- **Genomic models recover part of the Mendelian sampling from the candidates' own genotypes**, so
  they give more accurate breeding values for the candidates.
- **SNP-BLUP and GBLUP give near-identical EBV**, as expected because the two models are equivalent.
- **The theoretical CD and the realised r² differ.** CD is computed against the base-population
  genetic variance, while r² is computed within selected generations, where selection
  (Bulmer effect) and inbreeding have reduced genetic variance.

## Repository structure

```
├── R/functions.R                               # A (tabular method), A⁻¹ (Henderson's rules), incidence matrices, PLINK → dosage
├── analysis/
│   ├── 01_simulate_breeding_scheme.Rmd         # MoBPS simulation + runs of homozygosity (detectRUNS)
│   └── 02_genetic_genomic_evaluation.Rmd       # BLUP / SNP-BLUP / GBLUP and accuracy comparison
├── data/                                       # not included (private course data, see below)
└── results/                                    # Figures and accuracy table (created by the analysis)
```

## Data availability and disclaimer

The data used in this project (pedigree, phenotypes, genotypes and QTL effects) were provided
within the MSc PRIAM course (Université Paris-Saclay / AgroParisTech / INRAE) and are **not
publicly available**. They are therefore not included in this repository. The code is shared to
document the methods and the analysis workflow only.

This project was carried out **for academic training purposes only**. The results come from a
simulated population and do not describe any real animal population or breeding programme.
Course materials (practical structure and helper functions) remain the property of their authors
and are reproduced here with credit.

## How to run

With the course data placed in `data/`:

```r
install.packages(c("MoBPS", "detectRUNS", "rrBLUP", "dplyr", "tidyr", "ggplot2", "MASS", "rmarkdown"))
rmarkdown::render("analysis/01_simulate_breeding_scheme.Rmd")    # simulation (writes data/)
rmarkdown::render("analysis/02_genetic_genomic_evaluation.Rmd")  # evaluation (writes results/)
```

The pedigree BLUP inverts a 6,001 × 6,001 coefficient matrix, which takes about a minute and roughly
1.5 GB of RAM.

## Methods in brief

- **Model:** y = 1μ + Zu + e, with var(u) = Aσ²g (pedigree) or Gσ²g (genomic), and var(e) = Iσ²e.
- **Mixed-model equations:** [X'X X'Z; Z'X Z'Z + λA⁻¹] [μ; u] = [X'y; Z'y], with λ = σ²e/σ²g = (1 − h²)/h².
- **Reliability:** CD_i = 1 − PEV_i / (A_ii σ²g), with PEV taken from the inverse of the coefficient matrix.
- **Realised accuracy:** r²(EBV, TBV) within each generation.

## Context and credits

This work comes from the quantitative genetics practicals of the MSc Predictive and Integrative
Animal Biology (PRIAM, Université Paris-Saclay / AgroParisTech / INRAE, 2026). The practical
structure and the helper functions in `R/functions.R` were provided by the course instructors.
I ran the simulation and the analyses, reorganised them into a reproducible project, fixed a
column-name inconsistency, and added the accuracy and bias summary and the figures.

Author: **Ali ABADA** (DVM, MSc PRIAM) · [github.com/dr-abada](https://github.com/dr-abada)
