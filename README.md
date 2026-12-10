# rffps: Random Fourier Feature Propensity Scores

**Random Fourier Feature Propensity Scores: Scalable Kernel-Based Estimation for Large Observational Studies**

**Author:** Jerson Cochancela (jerson@brown.edu)

> **Status: development version (v0.1.0 pre-release).** The revised R code and smoke tests have not yet been executed end to end. Exact numerical replication of the whitepaper results has not yet been established. Please report bugs through repository issues once published.

## Overview

`rffps` estimates nonlinear propensity scores using **Random Fourier Features (RFF)** to approximate an RBF kernel. It is intended for observational studies in economics, medicine, insurance, public policy and industry. It provides a propensity score estimation component for existing causal inference workflows, not a new causal identification strategy.

## Motivation

Main-effects logistic regression can miss nonlinear and nonadditive treatment assignment mechanisms. Exact dense kernel methods can require substantial memory as sample size increases. `rffps` addresses these challenges by:

1. Mapping numeric pretreatment covariates into a finite-dimensional random feature space.
2. Fitting ridge-regularized logistic regression in that space.
3. Optionally selecting the number of features D by cross-validated treatment log-loss.

The current implementation avoids a full pairwise kernel matrix but still materializes dense features. Large-scale comparative performance remains to be established.

## Installation

Download or clone the repository, then run from its root directory:

```sh
R CMD INSTALL .
```

In R, run `library(rffps)`. No third-party R packages are required. Package installation and checks are pending runtime validation.

## Quick Start

```r
library(rffps)

# 1. Simulate observational patient data with nonlinear confounding
dat <- simulate_patients(n = 800, true_ate = 2.0, nonlinearity = 1.0)

# 2. Estimate propensity scores (D selected by CV)
model <- rff_propensity(
  X         = dat$X,
  treatment = dat$treatment,
  D_grid    = c(50, 100, 200, 500),
  cv_folds  = 5,
  lambda    = 0.01,
  seed      = 42
)
print(model)

# 3. Estimate treatment effects
ests <- estimate_effects(model, dat$outcome,
                         methods = c("ipw", "matching", "dr"))
print(ests)

# 4. Check covariate balance
weights <- ipw_weights(model$ps, dat$treatment)
bal     <- balance_diagnostics(dat$X, dat$treatment, weights = weights)
plot_love(bal)

# 5. Sensitivity analysis for unmeasured confounding
bounds <- rosenbaum_bounds(dat$outcome, dat$treatment, model$ps,
                           gamma_seq = seq(1, 3, by = 0.25))
print_rosenbaum(bounds)

# 6. Predict using the fitted feature map
new_ps <- predict(model, newdata = dat$X)
```

## Methods

### Random Fourier Features

For the RBF kernel $k(x,x')=\exp(-\|x-x'\|^2/(2\sigma^2))$, draw independent frequencies $\omega_j\sim N(0,\sigma^{-2}I)$ and phases $b_j\sim\mathrm{Uniform}(0,2\pi)$. Define

$$z_j(x)=\sqrt{2/D}\cos(\omega_j^\top x+b_j),\quad j=1,\ldots,D.$$

By Bochner's theorem and the random-phase construction,

$$\mathbb E_{\omega,b}[z(x)^\top z(x')]=k(x,x').$$

Dense feature storage is $O(nD)$ rather than $O(n^2)$ for a full kernel matrix. Feature construction requires $O(npD)$ arithmetic for $p$ covariates. These are analytical costs, not measured runtime or peak memory.

The `lambda` argument controls ridge regularization on the summed logistic loss (intercept excluded). `standardize = TRUE` uses training-derived centering and scaling. `sigma = NULL` uses a median-distance heuristic. Cross-validation selects D, not the penalty or bandwidth jointly. Prediction reuses the fitted preprocessing and random feature map. Scores are clipped to [0.000001, 0.999999].

### Treatment Effect Estimators

| Method | Function | Target and options |
|---|---|---|
| IPW (Hájek) | `ipw_ate()` | ATE; normalized weighted means by default |
| IPW (Horvitz–Thompson) | `ipw_ate()` | ATE; `stabilized = FALSE` |
| Nearest-neighbor matching | `matching_att()` | ATT or matched-treated ATT; optional caliper and replacement |
| Augmented IPW | `dr_ate()` | ATE; propensity-only or full-covariate outcome regression |

```r
# Disjoint matching and full-covariate outcome regression
estimate_effects(model, dat$outcome,
                 matching_replace = FALSE,
                 outcome_predictors = "covariates")
```

Causal interpretation requires consistency, conditional exchangeability and positivity. Double robustness requires appropriate nuisance-model consistency and regularity conditions; propensity-only outcome regression is not automatically correctly specified. IPW and AIPW intervals use plug-in approximations; AIPW is not cross-fitted. Matching intervals are descriptive for disjoint pairs and unavailable when controls are reused. Clipping may introduce bias.

### Sensitivity Analysis

`rosenbaum_bounds()` uses disjoint matched pairs and approximate one-sided signed-rank sensitivity bounds. Gamma bounds the ratio of treatment odds within a matched pair due to hidden bias. Significance at Gamma = 2 means the upper-bound p-value remains below the chosen significance threshold under that sensitivity model; it does not establish that an actual confounder doubles treatment odds or eliminates the effect estimate.

## Repository Structure

```text
rffps/
├── DESCRIPTION
├── NAMESPACE
├── LICENSE
├── LICENSE.md
├── .gitignore
├── .Rbuildignore
├── CITATION.cff
├── NEWS.md
├── README.md
├── IMPLEMENTATION_NOTES.md
├── R/rffps.R
├── man/                 # Function help pages
├── inst/CITATION
├── examples/demo.R
├── tests/smoke_test.R
└── .github/workflows/r-tests.yml
```

## Running the tests and demonstration

From the repository root:

```sh
R CMD build .
R CMD check --no-manual rffps_0.1.0.tar.gz
R CMD INSTALL .
Rscript tests/smoke_test.R
Rscript examples/demo.R
```

The included GitHub Actions workflow builds, checks and installs the package and runs the tests and demo on pushes and pull requests. See [implementation notes](IMPLEMENTATION_NOTES.md) for additional limitations.

## To do

- Execute tests and demonstration in a clean R environment; review numerical results.
- Review package check results and confirm MIT licensing before publication.
- Investigate joint bandwidth, feature dimension and penalty selection.
- Develop batched feature generation, cross-fitting and improved inference.
- Benchmark against exact kernel logistic regression, Nyström and other estimators across sample sizes and heterogeneous covariate dependence structures.

No million-observation benchmark has been completed. Dense feature allocation and potentially quadratic greedy matching remain computational limitations.
