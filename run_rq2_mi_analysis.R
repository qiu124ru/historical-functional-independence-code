#!/usr/bin/env Rscript
suppressPackageStartupMessages({
  library(mice)
  library(rms)
})

root <- normalizePath(".")
input_dir <- file.path(root, "outputs", "rq23_imputation_inputs")
out_dir <- file.path(root, "outputs", "rq2_ic_standardization_analysis")
mi_dir <- file.path(out_dir, "mi_objects")
dir.create(mi_dir, recursive = TRUE, showWarnings = FALSE)

m <- as.integer(Sys.getenv("RQ2_M", "50"))
maxit <- as.integer(Sys.getenv("RQ2_MAXIT", "10"))
mi_cores <- as.integer(Sys.getenv("RQ2_MI_CORES", "1"))
seed0 <- 20260912L
domains <- c("ic_cognition_0_100", "ic_psychological_0_100", "ic_sensory_0_100", "ic_locomotion_0_100")
vital <- "ic_vitality_level_0_3"
knots <- c(60, 66, 73, 85)

read_input <- function(study) {
  f <- file.path(input_dir, sprintf("rq23_mi_input_%s_v1.csv.gz", tolower(study)))
  read.csv(gzfile(f), stringsAsFactors = FALSE, check.names = FALSE)
}

make_units <- function() {
  units <- list()
  for (s in c("CHARLS", "ELSA", "HRS")) units[[s]] <- read_input(s)
  sh <- read_input("SHARE")
  for (cc in sort(unique(sh$country_code))) {
    z <- sh[sh$country_code == cc, , drop = FALSE]
    if (length(unique(z$wave)) >= 2) units[[paste0("SHARE_", cc)]] <- z
  }
  units
}

prepare_mi <- function(d) {
  d$wave <- factor(d$wave, levels = sort(unique(d$wave)))
  d[[vital]] <- ordered(d[[vital]], levels = 0:3)
  d$log_weight <- log(d$rq23_analysis_weight_mean1)
  counts <- table(d$person_id)
  d$person_n <- as.numeric(counts[as.character(d$person_id)])
  for (v in c(domains, vital)) {
    x <- if (v == vital) as.numeric(as.character(d[[v]])) else d[[v]]
    pm <- ave(x, d$person_id, FUN = function(y) if (all(is.na(y))) NA_real_ else mean(y, na.rm = TRUE))
    d[[paste0("pm_", v)]] <- pm
    pm[is.na(pm)] <- mean(x, na.rm = TRUE)
    d[[paste0("pm_", v)]] <- pm
  }
  keep <- c("age", "sex_male", "adl5_limitation_free", "wave", "log_weight", "person_n",
            domains, vital,
            paste0("pm_", c(domains, vital)))
  d[, keep, drop = FALSE]
}

impute_unit <- function(key, d, seed) {
  outfile <- file.path(mi_dir, paste0(tolower(key), "_mids.rds"))
  if (file.exists(outfile)) {
    old <- readRDS(outfile)
    if (old$m == m && old$iteration >= maxit) return(old)
    if (old$m == m && old$iteration < maxit) {
      old <- mice.mids(old, maxit = maxit - old$iteration, printFlag = FALSE)
      saveRDS(old, outfile, compress = "xz")
      return(old)
    }
  }
  x <- prepare_mi(d)
  meth <- make.method(x)
  meth[] <- ""
  meth[domains] <- "pmm"
  meth[vital] <- "polr"
  pred <- make.predictorMatrix(x)
  pred[,] <- 0
  targets <- c(domains, vital)
  predictors <- setdiff(names(x), targets)
  pred[targets, predictors] <- 1
  pred[targets, setdiff(targets, rownames(pred))] <- 0
  for (v in targets) pred[v, setdiff(targets, v)] <- 1
  diag(pred) <- 0
  if (mi_cores > 1) {
    imp <- futuremice(x, m = m, maxit = maxit, method = meth, predictorMatrix = pred,
                      parallelseed = seed, n.core = mi_cores, future.plan = "multisession",
                      printFlag = FALSE, remove.constant = TRUE, remove.collinear = TRUE)
  } else {
    imp <- mice(x, m = m, maxit = maxit, method = meth, predictorMatrix = pred,
                seed = seed, printFlag = FALSE, remove.constant = TRUE, remove.collinear = TRUE)
  }
  saveRDS(imp, outfile, compress = "xz")
  imp
}

age_basis <- function(age) {
  b <- rcspline.eval(age, knots = knots, inclx = TRUE)
  colnames(b) <- paste0("age_rcs", seq_len(ncol(b)))
  b
}

normalize_wave_weights <- function(d) {
  d$analysis_w <- d$rq23_analysis_weight_mean1
  d$analysis_w <- ave(d$analysis_w, d$wave, FUN = function(x) x / mean(x))
  d
}

add_model_fields <- function(d, completed) {
  for (v in domains) d[[v]] <- completed[[v]]
  d[[vital]] <- factor(as.character(completed[[vital]]), levels = as.character(0:3))
  b <- age_basis(d$age)
  d <- cbind(d, b)
  d$wave_f <- factor(d$wave, levels = sort(unique(d$wave)))
  d <- normalize_wave_weights(d)
  d
}

fit_one <- function(d, adjusted = FALSE) {
  age_terms <- paste(colnames(age_basis(d$age)), collapse = " + ")
  rhs <- paste("wave_f +", age_terms, "+ sex_male")
  if (adjusted) rhs <- paste(rhs, "+", paste(sprintf("I(%s/10)", domains), collapse = " + "), "+", vital)
  f <- as.formula(paste("adl5_limitation_free ~", rhs))
  suppressWarnings(glm(f, data = d, family = binomial(), weights = analysis_w,
                       control = glm.control(maxit = 80, epsilon = 1e-8), x = TRUE, y = TRUE))
}

target_weights <- function(d) {
  a <- pmin(89L, pmax(60L, as.integer(round(d$age))))
  cell <- interaction(a, d$sex_male, drop = TRUE)
  w <- 1 / as.numeric(table(cell)[cell])
  w / sum(w)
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
  q <- sum(tw * (pl - pe))
  grad <- colSums(xl * (tw * pl * (1 - pl))) - colSums(xe * (tw * pe * (1 - pe)))
  X <- fit$x
  mu <- fitted(fit)
  pw <- fit$prior.weights
  H <- crossprod(X, X * (pw * mu * (1 - mu)))
  Hinv <- solve(H)
  score <- X * (pw * (fit$y - mu))
  score_g <- rowsum(score, as.character(d$person_id), reorder = FALSE)
  beta_if <- score_g %*% t(Hinv)
  q_if <- drop(beta_if %*% grad)
  G <- nrow(score_g); n <- nrow(d); p <- length(beta)
  hc1 <- (G / (G - 1)) * ((n - 1) / (n - p))
  list(q = q, q_if = q_if, hc1 = hc1, converged = fit$converged,
       rank = fit$rank, ncoef = length(beta), probability_earliest = sum(tw * pe),
       probability_latest = sum(tw * pl))
}

pool_pair <- function(Q, U) {
  m0 <- nrow(Q)
  qbar <- colMeans(Q)
  ubar <- apply(U, c(1, 2), mean)
  B <- stats::cov(Q)
  T <- ubar + (1 + 1/m0) * B
  list(q = qbar, ubar = ubar, B = B, T = T)
}

analyse_unit <- function(key, raw, imp) {
  waves <- sort(unique(raw$wave)); earliest <- waves[1]; latest <- waves[length(waves)]
  Q <- matrix(NA_real_, m, 2, dimnames = list(NULL, c("base", "adjusted")))
  U <- array(NA_real_, dim = c(2, 2, m))
  probs <- list(); diagnostics <- list()
  for (i in seq_len(m)) {
    completed <- complete(imp, i)
    d <- add_model_fields(raw, completed)
    tw <- target_weights(d)
    fb <- fit_one(d, FALSE); fa <- fit_one(d, TRUE)
    ib <- contrast_if(fb, d, earliest, latest, tw)
    ia <- contrast_if(fa, d, earliest, latest, tw)
    ids_b <- rownames(rowsum(matrix(0, nrow(d), 1), as.character(d$person_id), reorder = FALSE))
    ids_a <- ids_b
    stopifnot(identical(ids_b, ids_a), length(ib$q_if) == length(ia$q_if))
    Q[i, ] <- c(ib$q, ia$q)
    U[1, 1, i] <- ib$hc1 * sum(ib$q_if^2)
    U[2, 2, i] <- ia$hc1 * sum(ia$q_if^2)
    U[1, 2, i] <- U[2, 1, i] <- sqrt(ib$hc1 * ia$hc1) * sum(ib$q_if * ia$q_if)
    probs[[i]] <- data.frame(imputation = i, model = c("base", "adjusted"),
                             earliest = c(ib$probability_earliest, ia$probability_earliest),
                             latest = c(ib$probability_latest, ia$probability_latest))
    diagnostics[[i]] <- data.frame(imputation = i, base_converged = ib$converged,
                                    adjusted_converged = ia$converged, base_rank = ib$rank,
                                    base_ncoef = ib$ncoef, adjusted_rank = ia$rank,
                                    adjusted_ncoef = ia$ncoef)
  }
  pooled <- pool_pair(Q, U)
  L <- rbind(base = c(1, 0), adjusted = c(0, 1), reduction = c(1, -1))
  est <- drop(L %*% pooled$q)
  vv <- diag(L %*% pooled$T %*% t(L))
  se <- sqrt(vv)
  rel <- if (abs(est[1]) > 0.005) est[3] / est[1] else NA_real_
  summary <- data.frame(unit = key, study = raw$study[1], country_code = raw$country_code[1],
                        country_name = raw$country_name[1], n = nrow(raw), participants = length(unique(raw$person_id)),
                        earliest_wave = earliest, latest_wave = latest,
                        base_difference = est[1], base_se = se[1], base_lcl = est[1] - 1.96*se[1], base_ucl = est[1] + 1.96*se[1],
                        adjusted_difference = est[2], adjusted_se = se[2], adjusted_lcl = est[2] - 1.96*se[2], adjusted_ucl = est[2] + 1.96*se[2],
                        signed_change_base_minus_adjusted = est[3], change_se = se[3], change_lcl = est[3] - 1.96*se[3], change_ucl = est[3] + 1.96*se[3],
                        magnitude_reduction = abs(est[1]) - abs(est[2]),
                        relative_reduction = rel, stringsAsFactors = FALSE)
  list(summary = summary, Q = Q, U = U, pooled = pooled,
       probabilities = do.call(rbind, probs), diagnostics = do.call(rbind, diagnostics))
}

units <- make_units()
limit_unit <- Sys.getenv("RQ2_LIMIT_UNIT", "")
if (nzchar(limit_unit)) units <- units[names(units) == limit_unit]
all_summaries <- list(); all_probs <- list(); all_diag <- list(); mi_audit <- list()
for (j in seq_along(units)) {
  key <- names(units)[j]; raw <- units[[j]]
  message(sprintf("[%d/%d] %s: n=%d, m=%d", j, length(units), key, nrow(raw), m))
  imp <- impute_unit(key, raw, seed0 + j)
  ana_file <- file.path(out_dir, paste0(tolower(key), "_analysis.rds"))
  ans <- analyse_unit(key, raw, imp)
  saveRDS(ans, ana_file, compress = "xz")
  all_summaries[[key]] <- ans$summary
  p <- ans$probabilities; p$unit <- key; all_probs[[key]] <- p
  z <- ans$diagnostics; z$unit <- key; all_diag[[key]] <- z
  mi_audit[[key]] <- data.frame(unit = key, m = imp$m, iterations = imp$iteration,
                                logged_events = if (is.null(imp$loggedEvents)) 0 else nrow(imp$loggedEvents),
                                stringsAsFactors = FALSE)
}

write.csv(do.call(rbind, all_summaries), file.path(out_dir, "rq2_primary_latest_vs_earliest.csv"), row.names = FALSE)
write.csv(do.call(rbind, all_probs), file.path(out_dir, "rq2_imputation_specific_probabilities.csv"), row.names = FALSE)
write.csv(do.call(rbind, all_diag), file.path(out_dir, "rq2_model_diagnostics.csv"), row.names = FALSE)
write.csv(do.call(rbind, mi_audit), file.path(out_dir, "rq2_mi_audit.csv"), row.names = FALSE)
message("RQ2 primary MI analysis complete")
