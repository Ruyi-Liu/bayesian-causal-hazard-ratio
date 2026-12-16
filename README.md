# bayesian-causal-hazard-ratio

R code for the data analysis in *Bayesian inference for the causal hazard ratio*.

## Contents

- `main_analysis/` estimates the causal hazard ratio under the AFT-Parametric, AFT-BART-SP, and AFT-BART-NP models.
- `always_survivor/` estimates the proportion of always-survivors under the three models.
- `covariate_benchmark/` computes the covariate benchmark for the copula parameter and the causal hazard ratio at the benchmark value. The three steps should be run in order.

## Data

The ACTG 175 data are publicly available in the R package `speff2trial`.

## Requirements

R packages `AFTrees` (Henderson et al., 2020), `speff2trial`, `truncnorm`, `coda`, `writexl`, `copula`, `survival`, `dplyr`, and `tidyr`.

## Usage

Run each script from the repository root. Results are saved to `output/`.
