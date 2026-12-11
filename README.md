# rffps: Random Fourier Feature Propensity Scores

**Random Fourier Feature Propensity Scores: Scalable Kernel-Based Estimation for Large Observational Studies**

**Author:** Jerson Cochancela (jerson@brown.edu)

> **Development release (v0.1.0 pre-release).** RFFPS is research software under active development. Package runtime validation, replication of the working-paper results, and large-scale computational benchmarking remain pending. Contributions, feedback, and issue reports are welcome.

## Working Paper

**Random Fourier Feature Propensity Scores: Scalable Kernel-Based Estimation for Large Observational Studies**

Jerson Cochancela

[Read the working paper (PDF)](paper/RFFPS_working_paper.pdf)

The accompanying manuscript presents the mathematical foundations, statistical methodology, preliminary simulation evidence, and computational motivation underlying RFFPS.

*Working paper — not yet peer-reviewed.*

## Overview

`rffps` estimates nonlinear propensity scores with **random Fourier features (RFF)**, an explicit finite-dimensional approximation to an RBF kernel (Bochner's theorem). A ridge-penalised logistic regression on the features approximates kernel logistic regression, so nonlinear and interactive relationships between covariates and treatment can be captured without specifying interaction or polynomial terms.

It is intended for observational studies in medicine, economics, insurance, public policy, and industry. It is a propensity score estimation component for existing causal inference workflows (IPW, matching, augmented IPW, balance checks, sensitivity analysis), not a new causal identification strategy.

It does not claim to be the first kernel or random-feature propensity method; see *Related work*.

## Motivation

Main-effects logistic regression assumes the log-odds of treatment are linear in the supplied covariates and can miss nonlinear and nonadditive assignment mechanisms.

In medical data this is plausible on biological grounds: drug metabolism varies nonlinearly with age and weight, eligibility has thresholds, and socioeconomic variables interact with other characteristics.

Analogous nonlinear and nonadditive assignment mechanisms arise in economics, insurance, public policy, and other observational research settings.

Misspecification can leave residual confounding even when balance on the raw covariates looks good, because balance on the covariates themselves does not imply balance on their nonlinear functions.

Conventional dense kernel implementations address nonlinearity but require O(n²) kernel matrix storage. `rffps` addresses both concerns by:

1. Standardising numeric pretreatment covariates and mapping them into a random feature space.
2. Fitting a ridge-penalised logistic regression in that space.
3. Optionally selecting the number of features D by cross-validated treatment log-loss.

The current implementation avoids a full pairwise kernel matrix but still materialises the dense n × D feature matrix. Large-scale comparative performance remains to be established.

## Installation

Download or clone the repository, then run from its root directory:

```sh
R CMD INSTALL .
```

Alternatively, install directly from GitHub:

```r
# install.packages("remotes")
remotes::install_github("jcochanc/rffps")
```

Load the package in R:

```r
library(rffps)
```

The package has no third-party R dependencies (`remotes` is only needed for the GitHub installation route). Installation and package checks remain pending runtime validation.

## Quick Start

```r
library(rffps)

# 1. Simulate observational patient data with nonlinear confounding
#    (nonlinearity = 1 is moderate, 2 is strong, as in the paper)

dat <- simulate_patients(
  n = 800,
  true_ate = 2.0,
  nonlinearity = 1.0
)

# 2. Estimate propensity scores
#    D selected by cross-validation

model <- rff_propensity(
  X         = dat$X,
  treatment = dat$treatment,
  D_grid    = c(50, 100, 200, 500),
  cv_folds  = 5,
  lambda    = 0.1,
  seed      = 42
)

print(model)

# 3. Estimate treatment effects

ests <- estimate_effects(
  model,
  dat$outcome,
  methods = c("ipw", "matching", "dr")
)

print(ests)

# 4. Check covariate balance
#    Also examine nonlinear terms and interactions

weights <- ipw_weights(model$ps, dat$treatment)

bal <- balance_diagnostics(
  dat$X,
  dat$treatment,
  weights = weights
)

plot_love(bal)

# 5. Sensitivity analysis for unmeasured confounding

bounds <- rosenbaum_bounds(
  dat$outcome,
  dat$treatment,
  model$ps,
  gamma_seq = seq(1, 3, by = 0.25)
)

print_rosenbaum(bounds)

# 6. Predict using the fitted feature map

new_ps <- predict(model, newdata = dat$X)
```

Function-level documentation is available through the standard R help system:

```r
?rff_propensity
?estimate_effects
?balance_diagnostics
?rosenbaum_bounds

help(package = "rffps")
```

## Preliminary Evidence

The working paper examines synthetic observational data with n = 800, 200 replications per setting, four covariates, and a true average treatment effect (ATE) of 2.

The preliminary simulations used fixed hyperparameters (D = 500 and a ridge penalty corresponding to λ = 0.1 under the summed-loss formulation), rather than cross-validated feature selection. Exact numerical replication using the current R implementation has not yet been established.

### Inverse probability weighting

| Nonlinearity | Metric | Logistic PS | RFFPS | Reduction |
|---|---|---:|---:|---:|
| Moderate | Absolute bias | 0.107 | 0.033 | 69% |
| Moderate | RMSE | 0.132 | 0.087 | 34% |
| Strong | Absolute bias | 0.298 | 0.104 | 65% |
| Strong | RMSE | 0.309 | 0.134 | 57% |

### Augmented inverse probability weighting

| Nonlinearity | Metric | Logistic PS | RFFPS | Reduction |
|---|---|---:|---:|---:|
| Moderate | Absolute bias | 0.106 | 0.018 | 83% |
| Moderate | RMSE | 0.131 | 0.085 | 35% |
| Strong | Absolute bias | 0.296 | 0.074 | 75% |
| Strong | RMSE | 0.307 | 0.116 | 62% |

The augmented IPW outcome model in these simulations used only the estimated propensity score.

### Principal findings and limitations

- RFF propensity scores substantially reduced treatment effect estimation bias and RMSE relative to main-effects logistic propensity scores under the simulated nonlinear assignment mechanisms.
- Logistic propensity scores did little better than no adjustment, and slightly worse under strong nonlinearity.
- Raw covariate balance was similar for both methods. RFF improved balance on most nonlinear terms, but not on a high-frequency sinusoid in weight.
- Coverage remained imperfect under strong nonlinearity (approximately 87–89% for RFF IPW and augmented IPW).
- Matching standard errors were too small for every method.
- Only logistic regression was benchmarked; no GBM, random forest, Nyström, or exact kernel comparison has been completed.

These findings provide preliminary evidence for nonlinear propensity score estimation, not evidence of superiority over other flexible propensity score methods or demonstrated large-scale computational performance.

## Methods

### Random Fourier Features

For the RBF kernel

$$
k(x,x')=\exp\left(-\frac{\|x-x'\|^2}{2\sigma^2}\right),
$$

draw independent frequencies and phases:

$$
\omega_j\sim N(0,\sigma^{-2}I),
\qquad
b_j\sim\mathrm{Uniform}(0,2\pi).
$$

Define the random feature mapping:

$$
z_j(x)=\sqrt{\frac{2}{D}}
\cos(\omega_j^\top x+b_j),
\qquad j=1,\ldots,D.
$$

By Bochner's theorem and the random-phase construction,

$$
\mathbb{E}_{\omega,b}
\left[z(x)^\top z(x')\right]
=k(x,x').
$$

The random feature inner product therefore provides an unbiased approximation to the RBF kernel.

Dense feature storage is O(nD) rather than O(n²) for a full kernel matrix, and feature construction requires O(npD) arithmetic for p covariates. These are analytical complexity results, not measured runtime or peak memory.

### Propensity Model

The propensity score is estimated as

$$
\hat e(x)=\mathrm{expit}
\left(\hat\alpha_0+\hat\alpha^\top z(x)\right).
$$

The coefficients are estimated by minimising the ridge-penalised negative log-likelihood:

```math
(\hat\alpha_0,\hat\alpha)
= \arg\min_{\alpha_0,\alpha}
\left[ -\sum_{i=1}^{n}\left\{T_i\log e_i+(1-T_i)\log(1-e_i)\right\}
+\frac{\lambda}{2}\|\alpha\|_2^2 \right]
```

where

$$
e_i=\mathrm{expit}
\left(\alpha_0+\alpha^\top z(x_i)\right).
$$

The `lambda` argument controls regularisation under the summed-loss formulation, with the intercept excluded from the penalty.

- `standardize = TRUE` uses training-derived centring and scaling.
- `sigma = NULL` uses a median-distance bandwidth heuristic in standardised space.
- Cross-validation selects D only, not the penalty or bandwidth jointly.
- Prediction reuses the fitted preprocessing and random feature map.
- Estimated propensity scores are clipped to [0.000001, 0.999999].

Clipping limits extreme numerical weights but may introduce bias and does not resolve structural violations of positivity.

### Treatment Effect Estimators

| Method | Function | Target and options |
|---|---|---|
| IPW (Hájek) | `ipw_ate()` | ATE; normalised weighted means by default |
| IPW (Horvitz–Thompson) | `ipw_ate()` | ATE; `stabilized = FALSE` |
| Nearest-neighbour matching | `matching_att()` | ATT or matched-treated ATT; optional caliper and replacement |
| Augmented IPW | `dr_ate()` | ATE; propensity-only, full-covariate, or custom outcome regression |

For disjoint matching and full-covariate outcome regression:

```r
estimate_effects(
  model,
  dat$outcome,
  matching_replace = FALSE,
  outcome_predictors = "covariates"
)
```

Causal interpretation requires consistency, conditional exchangeability, and positivity.

Double robustness requires appropriate nuisance-model consistency and regularity conditions; a propensity-only outcome regression is not automatically correctly specified.

IPW and augmented IPW intervals use plug-in approximations, and augmented IPW is not cross-fitted. Matching intervals are descriptive for disjoint pairs and unavailable when controls are reused.

Matching targets the ATT or the effect among matched treated units, rather than the population ATE. These estimands need not coincide under heterogeneous treatment effects.

### Covariate Balance

Covariate balance diagnostics are provided through `balance_diagnostics()` and `plot_love()`.

Balance should be examined not only on the original covariates but also on substantively relevant nonlinear transformations and interactions.

For example:

```r
X_augmented <- cbind(
  dat$X,
  age_squared = dat$X[, "age"]^2,
  age_weight = dat$X[, "age"] * dat$X[, "weight"]
)

bal_augmented <- balance_diagnostics(
  X_augmented,
  dat$treatment,
  weights = weights
)

plot_love(bal_augmented)
```

Balance on marginal covariate means does not establish distributional balance or the absence of residual confounding.

### Sensitivity Analysis

`rosenbaum_bounds()` forms disjoint greedy 1:1 matched pairs and computes approximate one-sided signed-rank bounds using a continuity-corrected normal approximation.

Because matching is greedy, results can depend on the order of treated units.

Gamma bounds the ratio of treatment odds within a matched pair due to hidden bias. Significance at Gamma = 2 means the upper-bound p-value stays below the chosen significance threshold under that sensitivity model; it does not establish that an actual confounder doubles treatment odds or eliminates the effect.

The bounds also reflect effect size relative to noise. A large critical Gamma in a simulation with a strong effect is therefore not evidence of robustness in real observational data.

## Computational Scalability

Conventional dense kernel implementations require O(n²) kernel matrix storage. The random Fourier feature representation requires O(nD) feature matrix storage.

The following table illustrates the analytical storage requirements for double-precision matrices with D = 500.

| Observations | Dense kernel matrix | RFF feature matrix |
|---:|---:|---:|
| 1,000 | 8 MB | 4 MB |
| 10,000 | 800 MB | 40 MB |
| 100,000 | 80 GB | 400 MB |
| 1,000,000 | 8 TB | 4 GB |
| 10,000,000 | 800 TB | 40 GB |

These figures represent matrix storage alone, using decimal units, and exclude covariates, temporary allocations, optimisation overhead, and other computational requirements.

At one million observations and 500 random features, the feature matrix requires approximately 2,000 times less storage than the corresponding dense kernel matrix.

**Runtime and peak memory have not yet been benchmarked.** No million-observation run has been completed, and batched or out-of-core fitting is a proposed extension, not a current feature.

Nyström approximation and split-and-merge methods address related scaling problems and are natural comparators.

The central computational research question is whether random Fourier feature approximations can preserve the treatment effect estimation and covariate balance properties of flexible kernel-based methods while reducing computational and memory requirements.

## Related Work

RFFPS builds upon established research in random feature approximations, kernel learning, propensity score estimation, and covariate balancing.

- **Rahimi and Recht (2007).** *Random Features for Large-Scale Kernel Machines.* Introduces random feature approximations for scalable kernel learning.
- **Li et al. (2021).** *Towards a Unified Analysis of Random Fourier Features.* Examines learning-risk properties of random feature methods.
- **Zou et al. (2021).** *On Kernel Machine Learning for Propensity Score Estimation under Complex Confounding Structures.* Develops kernel propensity estimation with a split-and-merge algorithm for large datasets.
- **Sant'Anna, Song and Xu (2022).** *Covariate Distribution Balance via Propensity Scores.* Develops propensity score estimation targeting distributional covariate balance.
- **Kim, Niknam and Zubizarreta (2024).** *Scalable Kernel Balancing Weights in a Nationwide Observational Study of Hospital Profit Status and Heart Attack Outcomes.* Develops scalable kernel balancing weights using Nyström approximation and ADMM, rather than explicit propensity score estimation.

RFFPS investigates an explicit random-feature representation for nonlinear propensity score estimation within conventional causal inference workflows. Its comparative statistical and computational properties relative to these existing approaches remain an active research question.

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
├── R/
│   └── rffps.R
├── man/
│   └── *.Rd
├── inst/
│   └── CITATION
├── paper/
│   └── RFFPS_working_paper.pdf
├── examples/
│   └── demo.R
├── tests/
│   └── smoke_test.R
└── .github/
    └── workflows/
        └── r-tests.yml
```

The repository separates the statistical implementation, scientific manuscript, package documentation, examples, and automated validation.

## Testing and Validation

From the repository root:

```sh
R CMD build .
R CMD check --no-manual rffps_0.1.0.tar.gz
R CMD INSTALL .
Rscript tests/smoke_test.R
Rscript examples/demo.R
```

The GitHub Actions workflow is configured to build, check, and install the package and run the tests and demonstration on pushes and pull requests.

Successful runtime validation remains pending.

See [Implementation Notes](IMPLEMENTATION_NOTES.md) for additional technical decisions and limitations.

## Implementation Notes

- Functions that take `seed` restore the caller's RNG state on exit.
- Matching with replacement uses an O(n log n) approach.
- Matching without replacement, also used by `rosenbaum_bounds()`, uses a greedy O(n_t × n_c) loop and depends on treated-unit order.
- Very small `lambda` can give a near-separable fit when D is large relative to n.
- The current implementation materialises the random feature matrix during fitting.
- The current inferential procedures should be interpreted in light of their stated assumptions and limitations.

## Citation

If you use RFFPS in your research, please cite:

Cochancela, J. (2026). *Random Fourier Feature Propensity Scores: Scalable Kernel-Based Estimation for Large Observational Studies*. Working paper and accompanying R software, version 0.1.0.

Citation information is also available through:

```r
citation("rffps")
```

## License

The proposed license for RFFPS is the MIT License, pending final confirmation before public distribution.

See [LICENSE](LICENSE) and [LICENSE.md](LICENSE.md) for details.

## Author

**Jerson Cochancela**

Email: jerson@brown.edu

Feedback, methodological discussions, contributions, and issue reports are welcome.
