#' rffps: Random Fourier Feature Propensity Scores
#'
#' Estimates propensity scores using random Fourier features (kernel approximation)
#' to capture nonlinear relationships between covariates and treatment assignment.
#'
#' @docType package
#' @name rffps
#' @importFrom stats dist median rnorm runif rbinom plogis glm glm.fit binomial pnorm var sd lm predict
#' @importFrom graphics par plot axis abline points legend
NULL

# ─────────────────────────────────────────────
# 1. Random Fourier Feature Map
# ─────────────────────────────────────────────

#' Generate Random Fourier Feature Map
#'
#' Approximates an RBF kernel via Bochner's theorem using random frequency sampling.
#'
#' @param X Numeric matrix of covariates (n x p)
#' @param D Number of random Fourier features
#' @param sigma Bandwidth parameter for the RBF kernel in standardized covariate space. If NULL, uses the median heuristic.
#' @param seed Random seed for reproducibility
#' @return A list with the transformed feature matrix Z (n x D) and the RFF parameters
#' @export
rff_features <- function(X, D, sigma = NULL, seed = NULL, standardize = TRUE) {
  X <- as.matrix(X)
  if (!is.numeric(X) || length(dim(X)) != 2L || nrow(X) < 2L || ncol(X) < 1L)
    stop("X must be a numeric matrix with at least two rows and one column.")
  if (any(!is.finite(X))) stop("X must not contain missing or non-finite values.")
  if (length(D) != 1L || is.na(D) || D < 1 || D != as.integer(D))
    stop("D must be a single positive integer.")
  D <- as.integer(D)
  if (!is.null(sigma) && (length(sigma) != 1L || !is.finite(sigma) || sigma <= 0))
    stop("sigma must be NULL or a single positive finite number.")
  if (!is.null(seed)) set.seed(seed)

  # Standardize on the training data; retain parameters for future transforms.
  if (!is.logical(standardize) || length(standardize) != 1L || is.na(standardize)) stop("standardize must be TRUE or FALSE.")
  center <- if (standardize) colMeans(X) else rep(0, ncol(X))
  scale_values <- if (standardize) apply(X, 2, stats::sd) else rep(1, ncol(X))
  scale_values[!is.finite(scale_values) | scale_values == 0] <- 1
  X_scaled <- sweep(sweep(X, 2, center, "-"), 2, scale_values, "/")

  # Median heuristic is computed in standardized covariate space.
  if (is.null(sigma)) {
    sample_idx <- sample(seq_len(nrow(X_scaled)), min(nrow(X_scaled), 500L))
    dists <- as.numeric(stats::dist(X_scaled[sample_idx, , drop = FALSE]))
    positive_dists <- dists[is.finite(dists) & dists > 0]
    sigma <- if (length(positive_dists)) stats::median(positive_dists) else 1
  }
  if (!is.finite(sigma) || sigma <= 0) sigma <- 1

  omega <- matrix(stats::rnorm(ncol(X_scaled) * D, sd = 1 / sigma),
                  nrow = ncol(X_scaled), ncol = D)
  b <- stats::runif(D, 0, 2 * pi)
  proj_shifted <- sweep(X_scaled %*% omega, 2, b, "+")
  Z <- sqrt(2 / D) * cos(proj_shifted)

  list(Z = Z, omega = omega, b = b, sigma = sigma, D = D,
       center = center, scale = scale_values, columns = colnames(X))
}

#' Apply Existing RFF Parameters to New Data
#'
#' @param X Numeric matrix of new covariates
#' @param rff_params List returned by rff_features()
#' @return Feature matrix Z
#' @export
rff_transform <- function(X, rff_params) {
  X <- as.matrix(X)
  if (!is.numeric(X) || ncol(X) != nrow(rff_params$omega))
    stop("X must be numeric and have the same number of columns used to fit rff_params.")
  if (any(!is.finite(X))) stop("X must not contain missing or non-finite values.")
  if (is.null(rff_params$center) || is.null(rff_params$scale))
    stop("rff_params does not contain the training centering and scaling values.")
  if (!is.null(rff_params$columns) && !identical(colnames(X), rff_params$columns))
    stop("New data column names and order must match training data.")
  X_scaled <- sweep(sweep(X, 2, rff_params$center, "-"), 2, rff_params$scale, "/")
  proj_shifted <- sweep(X_scaled %*% rff_params$omega, 2, rff_params$b, "+")
  sqrt(2 / rff_params$D) * cos(proj_shifted)
}


# Internal validation and stable ridge-logistic helpers (base R only).
.validate_binary_data <- function(X, treatment) {
  X <- as.matrix(X)
  if (!is.numeric(X) || nrow(X) != length(treatment) || nrow(X) < 2L || ncol(X) < 1L)
    stop("X must be a numeric matrix with one row per treatment observation.")
  if (any(!is.finite(X))) stop("X must not contain missing or non-finite values.")
  if (anyNA(treatment) || !all(treatment %in% c(0, 1)))
    stop("treatment must contain only non-missing 0/1 values.")
  if (length(unique(treatment)) != 2L) stop("Both treatment groups must be present.")
  list(X = X, treatment = as.numeric(treatment))
}

.fit_rff_logistic <- function(Z, y, lambda = 1e-4) {
  if (length(lambda) != 1L || !is.finite(lambda) || lambda <= 0) stop("lambda must be positive and finite.")
  design <- cbind(`(Intercept)` = 1, Z)
  objective <- function(beta) {
    eta <- drop(design %*% beta)
    sum(pmax(eta, 0) + log1p(exp(-abs(eta))) - y * eta) +
      0.5 * lambda * sum(beta[-1L]^2)
  }
  gradient <- function(beta) {
    eta <- drop(design %*% beta)
    prob <- plogis(eta)
    drop(crossprod(design, prob - y)) + c(0, lambda * beta[-1L])
  }
  fit <- stats::optim(rep(0, ncol(design)), objective, gradient, method = "L-BFGS-B",
               control = list(maxit = 2000, factr = 1e5, pgtol = 1e-7))
  if (fit$convergence != 0L || any(!is.finite(fit$par)))
    stop("Penalized logistic regression failed to converge.")
  list(coefficients = fit$par, convergence = fit$convergence,
       objective = fit$value, lambda = lambda)
}

# ─────────────────────────────────────────────
# 2. Cross-Validation for D
# ─────────────────────────────────────────────

#' Cross-Validate Number of Random Fourier Features
#'
#' Selects optimal D via k-fold cross-validation on propensity score log-loss.
#'
#' @param X Numeric matrix of covariates
#' @param treatment Binary treatment vector (0/1)
#' @param D_grid Vector of candidate D values
#' @param k Number of CV folds
#' @param sigma Bandwidth in standardized covariate space. If NULL, uses the median heuristic.
#' @param seed Random seed
#' @return List with best_D, cv_results data frame
#' @export
cv_rff <- function(X, treatment,
                   D_grid = c(50, 100, 200, 500, 1000),
                   k = 5, sigma = NULL, seed = 42, lambda = 1e-4, standardize = TRUE) {
  checked <- .validate_binary_data(X, treatment)
  X <- checked$X; treatment <- checked$treatment
  if (length(k) != 1L || is.na(k) || k < 2 || k != as.integer(k))
    stop("k must be an integer of at least 2.")
  k <- as.integer(k)
  if (any(table(treatment) < k))
    stop("Each treatment group must contain at least k observations for stratified CV.")
  if (!length(D_grid) || any(!is.finite(D_grid)) || any(D_grid < 1) ||
      any(D_grid != as.integer(D_grid))) stop("D_grid must contain positive integers.")
  D_grid <- as.integer(D_grid)
  set.seed(seed)
  folds <- integer(length(treatment))
  for (g in 0:1) {
    idx <- which(treatment == g)
    folds[idx] <- sample(rep(seq_len(k), length.out = length(idx)))
  }

  cv_loss <- rep(NA_real_, length(D_grid))
  for (di in seq_along(D_grid)) {
    D <- D_grid[di]
    fold_losses <- rep(NA_real_, k)
    for (fold in seq_len(k)) {
      train_idx <- which(folds != fold)
      test_idx <- which(folds == fold)
      rff_p <- rff_features(X[train_idx, , drop = FALSE], D = D,
                            sigma = sigma, seed = seed + fold, standardize = standardize)
      Z_train <- rff_p$Z
      Z_test <- rff_transform(X[test_idx, , drop = FALSE], rff_p)
      fit <- .fit_rff_logistic(Z_train, treatment[train_idx], lambda = lambda)
      p_hat <- plogis(cbind(1, Z_test) %*% fit$coefficients)
      p_hat <- pmax(pmin(as.numeric(p_hat), 1 - 1e-8), 1e-8)
      y_test <- treatment[test_idx]
      fold_losses[fold] <- -mean(y_test * log(p_hat) + (1 - y_test) * log(1 - p_hat))
    }
    cv_loss[di] <- mean(fold_losses)
    message(sprintf("  D = %4d  |  CV log-loss = %.4f", D, cv_loss[di]))
  }
  best_D <- D_grid[which.min(cv_loss)]
  message(sprintf("\nBest D = %d", best_D))
  list(best_D = best_D, cv_results = data.frame(D = D_grid, cv_logloss = cv_loss))
}


# ─────────────────────────────────────────────
# 3. Propensity Score Estimation
# ─────────────────────────────────────────────

#' Estimate Propensity Scores via Random Fourier Features
#'
#' @param X Numeric matrix of covariates
#' @param treatment Binary treatment vector (0/1)
#' @param D Number of RFF features. If NULL, selected by cross-validation.
#' @param D_grid Grid of D values for CV (used if D is NULL)
#' @param sigma RBF bandwidth. If NULL, median heuristic is used.
#' @param cv_folds Number of CV folds
#' @param seed Random seed
#' @return An rffps_model object
#' @export
rff_propensity <- function(X, treatment,
                           D = NULL, D_grid = c(50, 100, 200, 500),
                           sigma = NULL, cv_folds = 5, seed = 42,
                           lambda = 1e-4, standardize = TRUE) {
  checked <- .validate_binary_data(X, treatment)
  X <- checked$X; treatment <- checked$treatment
  cv_result <- NULL
  if (is.null(D)) {
    message("Cross-validating number of RFF features...")
    cv_result <- cv_rff(X, treatment, D_grid = D_grid, k = cv_folds,
                        sigma = sigma, seed = seed, lambda = lambda, standardize = standardize)
    D <- cv_result$best_D
  }
  if (length(D) != 1L || is.na(D) || D < 1 || D != as.integer(D))
    stop("D must be NULL or a positive integer.")
  rff_p <- rff_features(X, D = as.integer(D), sigma = sigma, seed = seed, standardize = standardize)
  fit <- .fit_rff_logistic(rff_p$Z, treatment, lambda = lambda)
  ps <- as.numeric(plogis(cbind(1, rff_p$Z) %*% fit$coefficients))
  ps <- pmax(pmin(ps, 1 - 1e-6), 1e-6)
  rff_p$Z <- NULL # retain mapping, not the training feature matrix
  structure(list(ps = ps, rff_params = rff_p, logistic_fit = fit,
                 glm_fit = fit, # legacy alias; this is a penalized logistic fit, not a glm object
                 D = as.integer(D), cv_result = cv_result,
                 treatment = treatment, X = X), class = "rffps_model")
}

# Predict treatment probabilities using the fitted feature map.
predict.rffps_model <- function(object, newdata = NULL, ...) {
  if (is.null(newdata)) return(object$ps)
  Z <- rff_transform(newdata, object$rff_params)
  pmax(pmin(drop(plogis(cbind(1, Z) %*% object$logistic_fit$coefficients)), 1 - 1e-6), 1e-6)
}

#' Print method for rffps_model
#' @export
print.rffps_model <- function(x, ...) {
  cat("── RFF Propensity Score Model ──\n")
  cat(sprintf("  RFF features (D)  : %d\n", x$D))
  cat(sprintf("  RBF bandwidth     : %.4f\n", x$rff_params$sigma))
  cat(sprintf("  N treated         : %d\n", sum(x$treatment)))
  cat(sprintf("  N control         : %d\n", sum(1 - x$treatment)))
  cat(sprintf("  PS range          : [%.3f, %.3f]\n",
              min(x$ps), max(x$ps)))
  invisible(x)
}


# ─────────────────────────────────────────────
# 4. Treatment Effect Estimators
# ─────────────────────────────────────────────

#' Estimate Average Treatment Effect via IPW
#'
#' @param outcome Numeric outcome vector
#' @param treatment Binary treatment vector
#' @param ps Propensity score vector
#' @param stabilized Use normalized (Hájek) weighted means; FALSE uses the Horvitz-Thompson form
#' @return List with ATE estimate and standard error
#' @export
ipw_ate <- function(outcome, treatment, ps, stabilized = TRUE) {
  if (length(outcome) != length(treatment) || length(ps) != length(treatment) ||
      anyNA(outcome) || any(!is.finite(outcome)) || anyNA(ps) || any(!is.finite(ps)))
    stop("outcome, treatment, and ps must have equal lengths and finite values.")
  if (anyNA(treatment) || !all(treatment %in% c(0, 1)) || length(unique(treatment)) != 2L)
    stop("treatment must contain both 0 and 1 only.")
  if (any(ps <= 0 | ps >= 1)) stop("ps values must be strictly between 0 and 1.")
  if (length(stabilized) != 1L || is.na(stabilized)) stop("stabilized must be TRUE or FALSE.")
  if (stabilized) {
    w1 <- treatment / ps
    w0 <- (1 - treatment) / (1 - ps)
    ate <- mean(w1 * outcome) / mean(w1) - mean(w0 * outcome) / mean(w0)
  } else {
    n <- length(outcome)
    ate <- mean(treatment * outcome / ps) - mean((1 - treatment) * outcome / (1 - ps))
  }

  # Sandwich SE via influence function
  n <- length(outcome)
  if (stabilized) {
    mu1 <- mean(w1 * outcome) / mean(w1)
    mu0 <- mean(w0 * outcome) / mean(w0)
    IF  <- (w1 * (outcome - mu1) / mean(w1)) - (w0 * (outcome - mu0) / mean(w0))
  } else {
    IF <- treatment * outcome / ps - (1 - treatment) * outcome / (1 - ps) - ate
  }
  se <- sqrt(var(IF) / n)

  list(estimate = ate, se = se,
       ci_lower = ate - 1.96 * se,
       ci_upper = ate + 1.96 * se,
       method = "IPW", estimand = "ATE", inference = "Plug-in SE treating propensity scores as fixed.")
}

#' Estimate ATT via Greedy 1:1 Nearest-Neighbor Matching on Propensity Score
#'
#' @param outcome Numeric outcome vector
#' @param treatment Binary treatment vector
#' @param ps Propensity score vector
#' @param caliper Maximum allowable PS distance. If NULL, no caliper.
#' Matching supports replacement; without replacement the treated-unit processing order can affect
#' the greedy matches. The reported standard error is a simple paired-difference
#' approximation and does not account for propensity-score estimation.
#' @return List with ATT estimate and approximate standard error
#' @export
matching_att <- function(outcome, treatment, ps, caliper = NULL, replace = TRUE) {
  if (!is.logical(replace) || length(replace) != 1L || is.na(replace)) stop("replace must be TRUE or FALSE.")
  if (length(outcome) != length(treatment) || length(ps) != length(treatment) ||
      anyNA(outcome) || any(!is.finite(outcome)) || anyNA(ps) || any(!is.finite(ps)))
    stop("outcome, treatment, and ps must have equal lengths and finite values.")
  if (anyNA(treatment) || !all(treatment %in% c(0, 1)) || length(unique(treatment)) != 2L)
    stop("treatment must contain both 0 and 1 only.")
  if (any(ps <= 0 | ps >= 1)) stop("ps values must be strictly between 0 and 1.")
  if (!is.null(caliper) && (length(caliper) != 1L || !is.finite(caliper) || caliper < 0))
    stop("caliper must be NULL or a non-negative finite number.")

  treated_idx <- which(treatment == 1)
  control_idx <- which(treatment == 0)
  used <- rep(FALSE, length(control_idx))
  differences <- numeric(0)
  matched_t <- matched_c <- integer(0)
  for (ti in treated_idx) {
    distances <- abs(ps[ti] - ps[control_idx])
    if (!replace) distances[used] <- Inf
    j <- which.min(distances)
    if (!length(j) || !is.finite(distances[j])) next
    if (!is.null(caliper) && distances[j] > caliper) next
    used[j] <- TRUE
    matched_t <- c(matched_t, ti)
    matched_c <- c(matched_c, control_idx[j])
    differences <- c(differences, outcome[ti] - outcome[control_idx[j]])
  }
  n_matched <- length(differences)
  if (n_matched == 0L) stop("No matched pairs found; increase the caliper or check propensity-score overlap.")
  estimate <- mean(differences)
  se <- if (!anyDuplicated(matched_c) && n_matched > 1L) stats::sd(differences) / sqrt(n_matched) else NA_real_
  list(estimate = estimate, se = se,
       ci_lower = estimate - 1.96 * se, ci_upper = estimate + 1.96 * se,
       n_matched = n_matched, n_treated = length(treated_idx),
       pairs = data.frame(treated = matched_t, control = matched_c),
       replacement = replace, estimand = if (n_matched == length(treated_idx)) "ATT" else "Matched-treated ATT",
       inference = "Paired SE is descriptive only; unavailable when controls are reused.",
       method = "Nearest-neighbor matching (ATT; approximate SE)")
}

#' Backward-compatible alias for matching_att(). This estimates ATT, not ATE.
#' @inheritParams matching_att
#' @return List with ATT estimate and approximate standard error
#' @export
matching_ate <- function(outcome, treatment, ps, caliper = NULL, replace = TRUE) {
  warning("matching_ate is a legacy alias; matching targets ATT, not ATE.")
  matching_att(outcome, treatment, ps, caliper, replace)
}

#' Estimate Treatment Effect via Augmented Inverse Probability Weighting
#'
#' Outcome regressions are fitted separately by treatment group using
#' propensity scores (default) or original covariates. The supplied propensity scores and outcome models form
#' the usual AIPW estimating equation.
#'
#' @param outcome Numeric outcome vector
#' @param treatment Binary treatment vector
#' @param ps Propensity score vector
#' @param X Numeric covariate matrix used to estimate the propensity scores
#' @param outcome_model Character: "linear" or "logistic"
#' @return List with ATE estimate and influence-function standard error
#' @export
dr_ate <- function(outcome, treatment, ps, X = NULL, outcome_model = "linear", outcome_predictors = c("ps", "covariates")) {
  outcome_predictors <- match.arg(outcome_predictors)
  if (outcome_predictors == "ps") X <- matrix(ps, ncol = 1L)
  if (is.null(X)) stop("X is required for covariate outcome models.")
  checked <- .validate_binary_data(X, treatment)
  X <- checked$X; treatment <- checked$treatment
  if (length(outcome) != length(treatment) || length(ps) != length(treatment) ||
      anyNA(outcome) || any(!is.finite(outcome)) || anyNA(ps) || any(!is.finite(ps)))
    stop("outcome, treatment, and ps must have equal lengths and finite values.")
  if (any(ps <= 0 | ps >= 1)) stop("ps values must be strictly between 0 and 1.")
  if (!outcome_model %in% c("linear", "logistic"))
    stop("outcome_model must be either 'linear' or 'logistic'.")
  if (outcome_model == "logistic" && !all(outcome %in% c(0, 1)))
    stop("Logistic outcome_model requires a binary 0/1 outcome.")
  if (outcome_model == "logistic" &&
      any(vapply(0:1, function(g) length(unique(outcome[treatment == g])) < 2L, logical(1))))
    stop("Each treatment group must contain both outcome classes for logistic outcome models.")

  X_model <- as.data.frame(X)
  names(X_model) <- make.unique(paste0("covariate_", seq_len(ncol(X_model))))
  train1 <- data.frame(y = outcome[treatment == 1], X_model[treatment == 1, , drop = FALSE])
  train0 <- data.frame(y = outcome[treatment == 0], X_model[treatment == 0, , drop = FALSE])
  newdata <- X_model
  if (outcome_model == "logistic") {
    m1 <- stats::glm(y ~ ., data = train1, family = stats::binomial())
    m0 <- stats::glm(y ~ ., data = train0, family = stats::binomial())
    mu1 <- stats::predict(m1, newdata = newdata, type = "response")
    mu0 <- stats::predict(m0, newdata = newdata, type = "response")
  } else {
    m1 <- stats::lm(y ~ ., data = train1)
    m0 <- stats::lm(y ~ ., data = train0)
    mu1 <- stats::predict(m1, newdata = newdata)
    mu0 <- stats::predict(m0, newdata = newdata)
  }
  if (any(!is.finite(mu1)) || any(!is.finite(mu0)))
    stop("Outcome-model predictions were non-finite; inspect covariates and model fit.")

  n <- length(outcome)
  IF <- (treatment * (outcome - mu1) / ps) -
        ((1 - treatment) * (outcome - mu0) / (1 - ps)) + (mu1 - mu0)
  estimate <- mean(IF)
  se <- sqrt(stats::var(IF) / n)
  list(estimate = estimate, se = se,
       ci_lower = estimate - 1.96 * se, ci_upper = estimate + 1.96 * se,
       method = "Doubly Robust (AIPW)", estimand = "ATE",
       outcome_predictors = outcome_predictors,
       inference = "Plug-in influence-function SE; no cross-fitting or nuisance uncertainty adjustment.",
       outcome_models = list(treated = m1, control = m0))
}

#' Estimate Treatment Effects Using RFF Propensity Score Model
#'
#' @param model An rffps_model object
#' @param outcome Numeric outcome vector
#' @param methods Character vector of methods to use
#' @param caliper Caliper for matching (NULL = no caliper)
#' @param outcome_model Outcome model type for DR estimator
#' @return An rffps_estimates object
#' @export
estimate_effects <- function(model,
                             outcome,
                             methods = c("ipw", "matching", "dr"),
                             caliper = 0.1,
                             outcome_model = "linear", matching_replace = TRUE,
                             outcome_predictors = c("ps", "covariates")) {
  outcome_predictors <- match.arg(outcome_predictors)
  if (!length(methods) || anyNA(methods) || !all(methods %in% c("ipw", "matching", "dr"))) stop("Unknown estimation method.")
  stopifnot(inherits(model, "rffps_model"))
  ps        <- model$ps
  treatment <- model$treatment
  results   <- list()

  if ("ipw" %in% methods)
    results$ipw <- ipw_ate(outcome, treatment, ps)

  if ("matching" %in% methods)
    results$matching <- matching_att(outcome, treatment, ps, caliper = caliper, replace = matching_replace)

  if ("dr" %in% methods)
    results$dr <- dr_ate(outcome, treatment, ps, X = model$X, outcome_model = outcome_model, outcome_predictors = outcome_predictors)

  structure(
    list(results = results, model = model, outcome = outcome),
    class = "rffps_estimates"
  )
}

#' Print method for rffps_estimates
#' @export
print.rffps_estimates <- function(x, ...) {
  cat("── RFF Propensity Score: Treatment Effect Estimates ──\n\n")
  for (nm in names(x$results)) {
    r <- x$results[[nm]]
    estimand <- if (!is.null(r$estimand)) r$estimand else "ATE"
    cat(sprintf("%-38s %-3s = %6.4f  SE = %6.4f  95%% CI [%6.4f, %6.4f]\n",
                r$method, estimand, r$estimate, r$se, r$ci_lower, r$ci_upper))
  }
  cat("Intervals are approximate; see each result inference field. NA indicates unavailable inference.\n")
  invisible(x)
}


# ─────────────────────────────────────────────
# 5. Balance Diagnostics
# ─────────────────────────────────────────────

#' Compute Standardized Mean Differences
#'
#' @param X Covariate matrix
#' @param treatment Binary treatment vector
#' @param weights Optional weight vector (for IPW balance check)
#' @return Data frame of SMDs per covariate
#' @export
balance_diagnostics <- function(X, treatment, weights = NULL) {
  checked <- .validate_binary_data(X, treatment)
  X <- checked$X; treatment <- checked$treatment
  if (!is.null(weights) && (length(weights) != length(treatment) ||
      anyNA(weights) || any(!is.finite(weights)) || any(weights < 0)))
    stop("weights must be a finite, non-negative vector with one value per observation.")
  p <- ncol(X)
  nms <- if (!is.null(colnames(X))) colnames(X) else paste0("X", seq_len(p))
  smd_raw <- smd_wtd <- rep(NA_real_, p)
  for (j in seq_len(p)) {
    x1 <- X[treatment == 1, j]; x0 <- X[treatment == 0, j]
    pooled_sd <- sqrt((stats::var(x1) + stats::var(x0)) / 2)
    if (is.finite(pooled_sd) && pooled_sd > 0)
      smd_raw[j] <- (mean(x1) - mean(x0)) / pooled_sd
    if (!is.null(weights)) {
      w1 <- weights[treatment == 1]; w0 <- weights[treatment == 0]
      if (sum(w1) > 0 && sum(w0) > 0 && is.finite(pooled_sd) && pooled_sd > 0) {
        wm1 <- sum(w1 * x1) / sum(w1)
        wm0 <- sum(w0 * x0) / sum(w0)
        smd_wtd[j] <- (wm1 - wm0) / pooled_sd
      }
    }
  }
  df <- data.frame(covariate = nms, smd_raw = smd_raw)
  if (!is.null(weights)) df$smd_weighted <- smd_wtd
  df
}

#' Compute IPW Weights from Propensity Scores
#'
#' @param ps Propensity score vector
#' @param treatment Binary treatment vector
#' @param stabilized Use stabilized weights
#' @return Numeric weight vector
#' @export
ipw_weights <- function(ps, treatment, stabilized = TRUE) {
  if (length(ps) != length(treatment) || anyNA(ps) || any(!is.finite(ps)) ||
      any(ps <= 0 | ps >= 1))
    stop("ps must be a finite vector strictly between 0 and 1, matching treatment length.")
  if (anyNA(treatment) || !all(treatment %in% c(0, 1)) || length(unique(treatment)) != 2L)
    stop("treatment must contain both 0 and 1 only.")
  if (length(stabilized) != 1L || is.na(stabilized)) stop("stabilized must be TRUE or FALSE.")
  if (stabilized) {
    p_t <- mean(treatment)
    w   <- ifelse(treatment == 1, p_t / ps, (1 - p_t) / (1 - ps))
  } else {
    w <- ifelse(treatment == 1, 1 / ps, 1 / (1 - ps))
  }
  w
}

#' Plot Love Plot (Standardized Mean Differences)
#'
#' @param balance_df Data frame from balance_diagnostics()
#' @param threshold SMD threshold line (default 0.1)
#' @export
plot_love <- function(balance_df, threshold = 0.1) {
  if (!is.data.frame(balance_df) || !all(c("covariate", "smd_raw") %in% names(balance_df)))
    stop("balance_df must contain covariate and smd_raw columns.")
  if (length(threshold) != 1L || !is.finite(threshold) || threshold <= 0)
    stop("threshold must be a positive finite number.")
  has_weighted <- "smd_weighted" %in% names(balance_df)
  keep <- is.finite(balance_df$smd_raw)
  if (has_weighted) keep <- keep | is.finite(balance_df$smd_weighted)
  balance_df <- balance_df[keep, , drop = FALSE]
  if (!nrow(balance_df)) stop("No finite standardized mean differences are available to plot.")

  ord <- order(abs(balance_df$smd_raw))
  df  <- balance_df[ord, ]
  df$covariate <- factor(df$covariate, levels = df$covariate)

  old_par <- par(no.readonly = TRUE)
  on.exit(par(old_par))
  par(mar = c(4, 8, 3, 2))

  xlim <- range(c(df$smd_raw,
                  if (has_weighted) df$smd_weighted else NULL,
                  -threshold, threshold), na.rm = TRUE) * 1.2

  plot(df$smd_raw, seq_len(nrow(df)),
       xlim = xlim, yaxt = "n",
       xlab = "Standardized Mean Difference",
       ylab = "", main = "Love Plot: Covariate Balance",
       pch = 16, col = "#E74C3C", cex = 1.2)

  axis(2, at = seq_len(nrow(df)), labels = df$covariate, las = 1, cex.axis = 0.85)
  abline(v = c(-threshold, threshold), lty = 2, col = "grey40")
  abline(v = 0, col = "grey70")

  if (has_weighted) {
    points(df$smd_weighted, seq_len(nrow(df)),
           pch = 17, col = "#2ECC71", cex = 1.2)
    legend("topright",
           legend = c("Unadjusted", "IPW Weighted"),
           pch = c(16, 17),
           col = c("#E74C3C", "#2ECC71"),
           bty = "n")
  }
}


# ─────────────────────────────────────────────
# 6. Sensitivity Analysis (Rosenbaum Bounds)
# ─────────────────────────────────────────────

#' Rosenbaum Sensitivity Analysis for Matched Pairs
#'
#' Tests how strong unmeasured confounding would need to be to explain away
#' the estimated treatment effect, using the Wilcoxon signed-rank test.
#'
#' @param outcome Numeric outcome vector
#' @param treatment Binary treatment vector
#' @param ps Propensity score vector
#' @param gamma_seq Sequence of Gamma values (odds ratio of hidden bias) to test
#' @param caliper Caliper for matching
#' @return Data frame of p-value bounds across Gamma values
#' @export
rosenbaum_bounds <- function(outcome, treatment, ps,
                             gamma_seq = seq(1, 3, by = 0.25),
                             caliper = 0.1) {
  if (length(outcome) != length(treatment) || length(ps) != length(treatment) ||
      anyNA(outcome) || any(!is.finite(outcome)) || anyNA(ps) || any(!is.finite(ps)))
    stop("outcome, treatment, and ps must have equal lengths and finite values.")
  if (anyNA(treatment) || !all(treatment %in% c(0, 1)) || length(unique(treatment)) != 2L)
    stop("treatment must contain both 0 and 1 only.")
  if (any(ps <= 0 | ps >= 1)) stop("ps values must be strictly between 0 and 1.")
  if (!is.null(caliper) && (length(caliper) != 1L || !is.finite(caliper) || caliper < 0))
    stop("caliper must be NULL or a non-negative finite number.")
  if (!length(gamma_seq) || any(!is.finite(gamma_seq)) || any(gamma_seq < 1) ||
      is.unsorted(gamma_seq, strictly = TRUE))
    stop("gamma_seq must be strictly increasing and contain finite values greater than or equal to 1.")

  treated_idx <- which(treatment == 1)
  control_idx <- which(treatment == 0)
  used <- rep(FALSE, length(control_idx))
  pair_diffs <- numeric(0)
  for (ti in treated_idx) {
    distances <- abs(ps[ti] - ps[control_idx])
    distances[used] <- Inf
    j <- which.min(distances)
    if (!length(j) || !is.finite(distances[j])) next
    if (!is.null(caliper) && distances[j] > caliper) next
    used[j] <- TRUE
    pair_diffs <- c(pair_diffs, outcome[ti] - outcome[control_idx[j]])
  }
  if (!length(pair_diffs)) stop("No matched pairs found. Increase caliper or check overlap.")
  d <- pair_diffs[pair_diffs != 0]
  if (!length(d)) stop("All matched differences are zero.")
  ranks <- rank(abs(d), ties.method = "average")
  t_plus <- sum(ranks[d > 0])
  rank_sum <- sum(ranks)
  rank_sq_sum <- sum(ranks^2)

  results <- lapply(gamma_seq, function(gamma) {
    p_max <- gamma / (1 + gamma)
    p_min <- 1 / (1 + gamma)
    mu_max <- p_max * rank_sum
    var_max <- p_max * (1 - p_max) * rank_sq_sum
    mu_min <- p_min * rank_sum
    var_min <- p_min * (1 - p_min) * rank_sq_sum
    # Continuity-corrected normal approximation to the one-sided upper tail.
    z_upper <- (t_plus - 0.5 - mu_max) / sqrt(var_max)
    z_lower <- (t_plus - 0.5 - mu_min) / sqrt(var_min)
    p_upper <- min(1, max(0, 1 - stats::pnorm(z_upper)))
    p_lower <- min(1, max(0, 1 - stats::pnorm(z_lower)))
    data.frame(gamma = gamma, p_upper = signif(p_upper, 4),
               p_lower = signif(p_lower, 4), significant = p_upper < 0.05)
  })
  out <- do.call(rbind, results)
  attr(out, "n_pairs") <- length(pair_diffs)
  attr(out, "n_nonzero_pairs") <- length(d)
  attr(out, "alternative") <- "one-sided: treatment increases outcome"
  out
}

#' Print Rosenbaum Bounds Summary
#'
#' @param bounds Data frame from rosenbaum_bounds()
#' @export
print_rosenbaum <- function(bounds) {
  cat("── Rosenbaum Sensitivity Analysis (normal approximation) ──\n\n")
  if (!is.null(attr(bounds, "n_pairs")))
    cat(sprintf("Matched pairs: %d (%d nonzero differences)\n\n",
                attr(bounds, "n_pairs"), attr(bounds, "n_nonzero_pairs")))
  cat(sprintf("%-8s %-12s %-12s %-12s\n",
              "Gamma", "p (upper)", "p (lower)", "Sig. at 0.05"))
  cat(strrep("-", 48), "\n")
  for (i in seq_len(nrow(bounds))) {
    r <- bounds[i, ]
    cat(sprintf("%-8.2f %-12.4f %-12.4f %-12s\n",
                r$gamma, r$p_upper, r$p_lower,
                ifelse(r$significant, "Yes", "No")))
  }

  # Find critical gamma
  nonsig <- which(!bounds$significant)
  if (length(nonsig) > 0) {
    critical <- bounds$gamma[min(nonsig)]
    cat(sprintf("\nResult becomes non-significant at Gamma = %.2f\n", critical))
    cat(sprintf("(upper-bound p-value is non-significant at a within-pair treatment odds ratio bound of %.2f)\n", critical))
  } else {
    cat("\nResult remains significant across all tested Gamma values.\n")
  }
}


# ─────────────────────────────────────────────
# 7. Simulation Helper
# ─────────────────────────────────────────────

#' Simulate Observational Medical Data with Nonlinear Confounding
#'
#' Generates synthetic patient data where treatment assignment depends on
#' covariates through nonlinear relationships, mimicking biological mechanisms.
#'
#' @param n Number of patients
#' @param true_ate True average treatment effect
#' @param nonlinearity Strength of nonlinear confounding (0 = linear, 1 = strong)
#' @param seed Random seed
#' @return A list with X (covariates), treatment, outcome, true_ps, true_ate
#' @export
simulate_patients <- function(n = 1000, true_ate = 2.0,
                              nonlinearity = 1.0, seed = 42) {
  set.seed(seed)

  # Patient characteristics
  age    <- rnorm(n, mean = 55, sd = 12)
  weight <- rnorm(n, mean = 80, sd = 15)
  ses    <- runif(n, 0, 1)         # socioeconomic score
  bp     <- rnorm(n, mean = 120, sd = 15)  # blood pressure

  X <- cbind(age = age, weight = weight, ses = ses, bp = bp)
  X_scaled <- scale(X)

  # Nonlinear propensity score: biological mechanisms
  log_odds <- -0.5 +
    0.4  * X_scaled[, "age"] +
    0.3  * X_scaled[, "weight"] +
    -0.5 * X_scaled[, "ses"] +
    nonlinearity * (
      0.3 * X_scaled[, "age"]^2 +
      0.4 * sin(X_scaled[, "weight"] * pi) +
      0.3 * X_scaled[, "age"] * X_scaled[, "ses"] +
      0.2 * exp(-X_scaled[, "bp"]^2)
    )

  true_ps  <- plogis(log_odds)
  treatment <- rbinom(n, 1, true_ps)

  # Outcome: treatment effect + confounding
  outcome <- true_ate * treatment +
    0.5  * X_scaled[, "age"] +
    0.3  * X_scaled[, "ses"] +
    nonlinearity * 0.2 * X_scaled[, "age"]^2 +
    rnorm(n, 0, 1)

  list(
    X          = X,
    treatment  = treatment,
    outcome    = outcome,
    true_ps    = true_ps,
    true_ate   = true_ate,
    X_scaled   = X_scaled
  )
}
