#!/usr/bin/env Rscript
root <- normalizePath(".")
input_dir <- file.path(root, "outputs", "rq23_imputation_inputs")
rq2_dir <- file.path(root, "outputs", "rq2_ic_standardization_analysis")
mi_dir <- file.path(rq2_dir, "mi_objects")
out_dir <- file.path(root, "outputs", "rq2_domain_accounting_analysis")
unit_dir <- file.path(out_dir, "unit_objects")
dir.create(unit_dir, recursive = TRUE, showWarnings = FALSE)

domains <- c(
  cognition = "ic_cognition_0_100",
  psychological = "ic_psychological_0_100",
  sensory = "ic_sensory_0_100",
  locomotion = "ic_locomotion_0_100"
)
vitality <- "ic_vitality_level_0_3"
model_names <- c("base", names(domains), "vitality", "all_five")
knots <- c(60, 66, 73, 85)

read_input <- function(study) {
  f <- file.path(input_dir, sprintf("rq23_mi_input_%s_v1.csv.gz", tolower(study)))
  read.csv(gzfile(f), stringsAsFactors = FALSE, check.names = FALSE)
}

make_units <- function() {
  units <- list(CHARLS = read_input("CHARLS"), ELSA = read_input("ELSA"), HRS = read_input("HRS"))
  sh <- read_input("SHARE")
  for (cc in sort(unique(sh$country_code))) {
    z <- sh[sh$country_code == cc, , drop = FALSE]
    if (length(unique(z$wave)) >= 2) units[[paste0("SHARE_", cc)]] <- z
  }
  units
}

age_basis <- function(age) {
  # Equivalent to rms::rcspline.eval(age, knots=knots, inclx=TRUE, norm=2).
  # Implemented locally so this frozen analysis does not depend on a changing
  # binary R package stack.
  k1 <- knots[1]
  kp <- knots[length(knots) - 1]
  kl <- knots[length(knots)]
  truncated_cube <- function(x, knot) pmax(x - knot, 0)^3
  nonlinear <- sapply(knots[seq_len(length(knots) - 2)], function(kj) {
    (truncated_cube(age, kj) -
       ((kl - kj) / (kl - kp)) * truncated_cube(age, kp) +
       ((kp - kj) / (kl - kp)) * truncated_cube(age, kl)) /
      (kl - k1)^2
  })
  b <- cbind(age, nonlinear)
  colnames(b) <- paste0("age_rcs", seq_len(ncol(b)))
  b
}

complete_mids <- function(imp, imputation) {
  d <- imp$data
  for (v in names(imp$imp)) {
    replacements <- imp$imp[[v]]
    if (nrow(replacements) == 0) next
    # Country-specific SHARE mids objects retain source-row names, so match
    # them to the stored data rather than treating them as 1:n positions.
    rows <- match(rownames(replacements), rownames(d))
    if (anyNA(rows)) stop("Could not align imputed rows for ", v)
    d[rows, v] <- replacements[, imputation]
  }
  d
}

target_weights <- function(d) {
  age_integer <- pmin(89L, pmax(60L, as.integer(round(d$age))))
  cell <- interaction(age_integer, d$sex_male, drop = TRUE)
  w <- 1 / as.numeric(table(cell)[cell])
  w / sum(w)
}

prepare_completed <- function(raw, completed) {
  d <- raw
  for (v in unname(domains)) d[[v]] <- completed[[v]]
  d[[vitality]] <- factor(as.character(completed[[vitality]]), levels = as.character(0:3))
  d <- cbind(d, age_basis(d$age))
  d$wave_f <- factor(d$wave, levels = sort(unique(d$wave)))
  d$analysis_w <- ave(d$rq23_analysis_weight_mean1, d$wave, FUN = function(x) x / mean(x))
  d
}

model_formula <- function(d, model) {
  age_terms <- paste(colnames(age_basis(d$age)), collapse = " + ")
  rhs <- paste("wave_f +", age_terms, "+ sex_male")
  if (model %in% names(domains)) {
    rhs <- paste(rhs, "+ I(", domains[[model]], "/10)")
  } else if (model == "vitality") {
    rhs <- paste(rhs, "+", vitality)
  } else if (model == "all_five") {
    continuous_terms <- paste(sprintf("I(%s/10)", unname(domains)), collapse = " + ")
    rhs <- paste(rhs, "+", continuous_terms, "+", vitality)
  }
  as.formula(paste("adl5_limitation_free ~", rhs))
}

fit_model <- function(d, model) {
  suppressWarnings(glm(
    model_formula(d, model), data = d, family = binomial(), weights = analysis_w,
    control = glm.control(maxit = 100, epsilon = 1e-8), x = TRUE, y = TRUE
  ))
}

prediction_design <- function(fit, d, wave_value) {
  nd <- d
  nd$wave_f <- factor(wave_value, levels = levels(d$wave_f))
  model.matrix(delete.response(terms(fit)), nd, contrasts.arg = fit$contrasts)
}

contrast_if <- function(fit, d, earliest, latest, tw) {
  xl <- prediction_design(fit, d, latest)
  xe <- prediction_design(fit, d, earliest)
  beta <- coef(fit)
  pl <- plogis(drop(xl %*% beta))
  pe <- plogis(drop(xe %*% beta))
  estimate <- sum(tw * (pl - pe))
  gradient <- colSums(xl * (tw * pl * (1 - pl))) - colSums(xe * (tw * pe * (1 - pe)))
  X <- fit$x
  mu <- fitted(fit)
  pw <- fit$prior.weights
  bread_inverse <- solve(crossprod(X, X * (pw * mu * (1 - mu))))
  score <- X * (pw * (fit$y - mu))
  score_cluster <- rowsum(score, as.character(d$person_id), reorder = FALSE)
  beta_if <- score_cluster %*% t(bread_inverse)
  estimate_if <- drop(beta_if %*% gradient)
  G <- nrow(score_cluster)
  n <- nrow(d)
  p <- length(beta)
  hc1 <- (G / (G - 1)) * ((n - 1) / (n - p))
  list(
    estimate = estimate,
    estimate_if = estimate_if,
    hc1 = hc1,
    probability_earliest = sum(tw * pe),
    probability_latest = sum(tw * pl),
    converged = fit$converged,
    rank = fit$rank,
    ncoef = length(beta)
  )
}

pool_multivariate <- function(Q, U) {
  qbar <- colMeans(Q)
  ubar <- apply(U, c(1, 2), mean)
  between <- cov(Q)
  total <- ubar + (1 + 1 / nrow(Q)) * between
  list(q = qbar, ubar = ubar, between = between, total = total)
}

analyse_unit <- function(key, raw, imp) {
  m <- imp$m
  waves <- sort(unique(raw$wave))
  earliest <- waves[1]
  latest <- tail(waves, 1)
  Q <- matrix(NA_real_, nrow = m, ncol = length(model_names), dimnames = list(NULL, model_names))
  U <- array(NA_real_, dim = c(length(model_names), length(model_names), m),
             dimnames = list(model_names, model_names, NULL))
  probability_rows <- list()
  diagnostic_rows <- list()

  for (i in seq_len(m)) {
    completed <- complete_mids(imp, i)
    d <- prepare_completed(raw, completed)
    tw <- target_weights(d)
    fits <- lapply(model_names, function(model) fit_model(d, model))
    names(fits) <- model_names
    influence <- lapply(fits, contrast_if, d = d, earliest = earliest, latest = latest, tw = tw)
    Q[i, ] <- vapply(influence, `[[`, numeric(1), "estimate")
    for (j in seq_along(model_names)) {
      for (k in seq_along(model_names)) {
        U[j, k, i] <- sqrt(influence[[j]]$hc1 * influence[[k]]$hc1) *
          sum(influence[[j]]$estimate_if * influence[[k]]$estimate_if)
      }
    }
    probability_rows[[i]] <- data.frame(
      unit = key, imputation = i, model = model_names,
      probability_earliest = vapply(influence, `[[`, numeric(1), "probability_earliest"),
      probability_latest = vapply(influence, `[[`, numeric(1), "probability_latest")
    )
    diagnostic_rows[[i]] <- data.frame(
      unit = key, imputation = i, model = model_names,
      converged = vapply(influence, `[[`, logical(1), "converged"),
      rank = vapply(influence, `[[`, integer(1), "rank"),
      ncoef = vapply(influence, `[[`, integer(1), "ncoef")
    )
  }

  pooled <- pool_multivariate(Q, U)
  estimates <- pooled$q
  ses <- sqrt(diag(pooled$total))
  estimate_table <- data.frame(
    unit = key, study = raw$study[1], country_code = raw$country_code[1],
    country_name = raw$country_name[1], n = nrow(raw),
    participants = length(unique(raw$person_id)), earliest_wave = earliest,
    latest_wave = latest, model = model_names,
    difference = estimates, se = ses,
    lcl = estimates - 1.96 * ses, ucl = estimates + 1.96 * ses,
    stringsAsFactors = FALSE
  )

  shift_models <- setdiff(model_names, "base")
  shift_table <- do.call(rbind, lapply(shift_models, function(model) {
    contrast <- rep(0, length(model_names)); names(contrast) <- model_names
    contrast[model] <- 1; contrast["base"] <- -1
    estimate <- sum(contrast * pooled$q)
    se <- sqrt(drop(t(contrast) %*% pooled$total %*% contrast))
    data.frame(
      unit = key, study = raw$study[1], country_code = raw$country_code[1],
      country_name = raw$country_name[1], n = nrow(raw),
      participants = length(unique(raw$person_id)), model = model,
      shift_adjusted_minus_base = estimate, shift_se = se,
      shift_lcl = estimate - 1.96 * se, shift_ucl = estimate + 1.96 * se,
      stringsAsFactors = FALSE
    )
  }))

  list(
    estimates = estimate_table,
    shifts = shift_table,
    probabilities = do.call(rbind, probability_rows),
    diagnostics = do.call(rbind, diagnostic_rows),
    Q = Q, U = U, pooled = pooled,
    metadata = list(models = model_names, imputations = m, sample_n = nrow(raw),
                    participants = length(unique(raw$person_id)))
  )
}

units <- make_units()
limit_unit <- Sys.getenv("RQ2_DOMAIN_LIMIT_UNIT", "")
if (nzchar(limit_unit)) units <- units[names(units) == limit_unit]
if (length(units) == 0) stop("Requested unit was not found")

for (key in names(units)) {
  raw <- units[[key]]
  mi_file <- file.path(mi_dir, paste0(tolower(key), "_mids.rds"))
  if (!file.exists(mi_file)) stop("Missing imputation object: ", mi_file)
  imp <- readRDS(mi_file)
  message(sprintf("%s: n=%d, participants=%d, m=%d", key, nrow(raw),
                  length(unique(raw$person_id)), imp$m))
  result <- analyse_unit(key, raw, imp)
  saveRDS(result, file.path(unit_dir, paste0(tolower(key), "_domain_accounting.rds")), compress = "xz")
}

message("Domain-specific accounting unit analysis complete")
