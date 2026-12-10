# RFFPS implementation notes — pre-release

From the repository root, first run `R CMD INSTALL .`, then run `Rscript tests/smoke_test.R` and `Rscript examples/demo.R`. Base R only. GitHub Actions runs both commands on pushes and pull requests.

- `lambda` is a positive ridge penalty on the **summed** logistic loss, excluding the intercept; divide by training sample size to obtain its mean-loss equivalent. Default 0.0001 retained from the corrected implementation. The demo uses 0.01. CV uses the supplied penalty, not a tuned penalty. `standardize=TRUE` is optional and fitted within each training fold.
- `predict(model, newdata)` uses training preprocessing, bandwidth, frequencies and coefficients. Named columns must match training order. Scores are clipped to [1e-6, 1-1e-6].
- `matching_replace=TRUE` defaults to the paper's matching strategy. Set FALSE for greedy disjoint matching. Caliper is on the probability scale. Ties use first control in input order. Unmatched treated units change the target to the matched-treated subset. Reused controls yield NA for SE and intervals; disjoint-pair SE is descriptive, not validated matching inference. Rosenbaum analysis separately uses disjoint pairs and approximate one-sided signed-rank bounds.
- `outcome_predictors="ps"` defaults to the paper's propensity-only outcome regression; use `"covariates"` for original covariates. `outcome_model` selects linear or logistic regression. AIPW uses in-sample nuisance estimates, not cross-fitting; double robustness and valid inference require additional assumptions. IPW and AIPW intervals are plug-in approximations, not guaranteed coverage. Clipping can introduce bias.
- Current implementation materializes dense n-by-D features and temporary matrices; no streaming/batched fitting. L-BFGS-B limits optimizer memory, but does not eliminate feature storage. Greedy matching and Rosenbaum matching can take quadratic time. No million-row benchmark has been run.
- Exact numerical replication of the original simulation tables has not been established.
- R was unavailable in the editing environment; tests are supplied but not executed. Run CI before release. Package metadata and documentation are supplied; MIT license is provisional pending author approval.

- The committed NAMESPACE and Rd files are maintained directly; legacy Roxygen comments are not a complete regeneration specification.
