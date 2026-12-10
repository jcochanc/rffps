# ─────────────────────────────────────────────────────────────────
# rffps demo: Random Fourier Feature Propensity Scores
# ─────────────────────────────────────────────────────────────────

library(rffps)

cat("=======================================================\n")
cat(" rffps: Random Fourier Feature Propensity Score Demo\n")
cat("=======================================================\n\n")

# ── 1. Simulate patient data with nonlinear confounding ──────────
cat("── Step 1: Simulating patient data ─────────────────────\n")
dat <- simulate_patients(n = 800, true_ate = 2.0, nonlinearity = 1.0, seed = 42)
cat(sprintf("  N = %d  |  Treated = %d  |  Control = %d\n",
            nrow(dat$X), sum(dat$treatment), sum(1 - dat$treatment)))
cat(sprintf("  True ATE = %.2f\n\n", dat$true_ate))

# ── 2. Fit logistic propensity score (standard method) ──────────
cat("── Step 2: Logistic regression propensity score ────────\n")
logit_fit <- glm(dat$treatment ~ ., data = as.data.frame(dat$X), family = binomial())
ps_logit  <- fitted(logit_fit)
cat(sprintf("  PS range: [%.3f, %.3f]\n\n", min(ps_logit), max(ps_logit)))

# ── 3. Fit RFF propensity score ──────────────────────────────────
cat("── Step 3: RFF propensity score (cross-validated D) ────\n")
rff_model <- rff_propensity(
  X         = dat$X,
  treatment = dat$treatment,
  D_grid    = c(50, 100, 200, 500),
  cv_folds  = 5,
  lambda    = 0.01,
  seed      = 42
)
print(rff_model)
stopifnot(isTRUE(all.equal(predict(rff_model, dat$X), rff_model$ps)))
cat("\n")

# ── 4. Estimate treatment effects ────────────────────────────────
cat("── Step 4: Treatment effect estimation ─────────────────\n")

# RFF-based estimates
rff_ests <- estimate_effects(rff_model, dat$outcome,
                             methods = c("ipw", "matching", "dr"),
                             matching_replace = TRUE, outcome_predictors = "ps")
cat("\nRFF Method:\n")
print(rff_ests)

# Logistic-based IPW for comparison
logit_ipw <- ipw_ate(dat$outcome, dat$treatment, ps_logit)
cat(sprintf("\nLogistic IPW:             ATE = %6.4f  SE = %6.4f  95%% CI [%6.4f, %6.4f]\n",
            logit_ipw$estimate, logit_ipw$se,
            logit_ipw$ci_lower, logit_ipw$ci_upper))
cat(sprintf("True ATE:                 %.4f\n\n", dat$true_ate))

# ── 5. Balance diagnostics ───────────────────────────────────────
cat("── Step 5: Covariate balance diagnostics ───────────────\n")
w_rff   <- ipw_weights(rff_model$ps, dat$treatment)
w_logit <- ipw_weights(ps_logit, dat$treatment)

bal_rff   <- balance_diagnostics(dat$X, dat$treatment, weights = w_rff)
bal_logit <- balance_diagnostics(dat$X, dat$treatment, weights = w_logit)

cat("\nBalance (RFF weighted):\n")
print(bal_rff)
cat("\nBalance (Logistic weighted):\n")
print(bal_logit)

# ── 6. Love plot ─────────────────────────────────────────────────
cat("\n── Step 6: Saving Love Plot ─────────────────────────────\n")
dir.create("outputs", showWarnings = FALSE, recursive = TRUE)
png(file.path("outputs", "love_plot.png"), width = 800, height = 500)
tryCatch(plot_love(bal_rff, threshold = 0.1),
         finally = grDevices::dev.off())
cat("  Saved: outputs/love_plot.png\n\n")

# ── 7. Rosenbaum sensitivity analysis ───────────────────────────
cat("── Step 7: Rosenbaum sensitivity analysis ──────────────\n")
bounds <- rosenbaum_bounds(
  dat$outcome, dat$treatment, rff_model$ps,
  gamma_seq = seq(1, 3, by = 0.25),
  caliper   = 0.1
)
print_rosenbaum(bounds)

# ── 8. Summary comparison table ─────────────────────────────────
# The simulated treatment effect is constant, so the true ATT equals the true ATE.
cat("\n── Summary: Bias Comparison ────────────────────────────\n")
true <- dat$true_ate
cat(sprintf("%-30s  Estimand  Estimate  Abs. difference from true ATE\n", "Method"))
cat(strrep("-", 45), "\n")
cat(sprintf("%-30s  %-8s  %.4f    %.4f\n", "RFF IPW", "ATE",
            rff_ests$results$ipw$estimate,
            abs(rff_ests$results$ipw$estimate - true)))
cat(sprintf("%-30s  %-8s  %.4f    %.4f\n", "RFF Matching", rff_ests$results$matching$estimand,
            rff_ests$results$matching$estimate,
            abs(rff_ests$results$matching$estimate - true)))
cat(sprintf("%-30s  %-8s  %.4f    %.4f\n", "RFF Doubly Robust", "ATE",
            rff_ests$results$dr$estimate,
            abs(rff_ests$results$dr$estimate - true)))
cat(sprintf("%-30s  %-8s  %.4f    %.4f\n", "Logistic IPW", "ATE",
            logit_ipw$estimate,
            abs(logit_ipw$estimate - true)))
cat(sprintf("%-30s  %-8s  %.4f\n", "True treatment effect", "ATE", true))
