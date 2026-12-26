options(survey.lonely.psu = "adjust")
suppressPackageStartupMessages(library(splines))

input <- "work/rq1_main_slim.csv.gz"
outdir <- "outputs/rq1_phenomenon_analysis"
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
d <- read.csv(gzfile(input), stringsAsFactors = FALSE)
d$unit <- ifelse(d$study == "SHARE", paste0("SHARE-", d$country_code), d$study)
d$wave_f <- factor(d$wave)
d$person_cluster <- interaction(d$unit, d$person_id, drop = TRUE)
# Re-normalize after final RQ1 eligibility restrictions. Scaling constants are
# arbitrary within a cross-section, so every estimation unit-wave contributes
# on a comparable mean-one scale to the pooled age and sex coefficients.
d$analysis_weight <- ave(d$rq1_analysis_weight_mean1, interaction(d$unit, d$wave),
                         FUN=function(z) z/mean(z))

# Common, fully prespecified standardization target: equal mass at every integer
# age from 60 to 89 and equal mass for women and men. This avoids allowing the
# sample size or age composition of any one cohort to define the target.
std_grid <- expand.grid(age = 60:89, sex_male = c(0, 1))

safe_num <- function(x) suppressWarnings(as.numeric(as.character(x)))
units <- sort(unique(d$unit))
all_est <- list(); all_diag <- list(); all_std_sens <- list()

for (u in units) {
  x <- d[d$unit == u, , drop = FALSE]
  x$wave_f <- droplevels(factor(x$wave, levels = sort(unique(x$wave))))
  x <- x[order(x$person_cluster, safe_num(x$wave)), ]
  fml <- adl5_limitation_free ~ wave_f + ns(age, knots = c(66, 73),
      Boundary.knots = c(60, 85)) + sex_male
  fit <- glm(fml, data=x, weights=analysis_weight,
    family=quasibinomial("logit"), model=TRUE, x=TRUE, y=TRUE)
  b <- coef(fit)
  Xfit <- fit$x; pfit <- fitted(fit); wfit <- x$analysis_weight
  score_i <- Xfit * as.vector(wfit * (fit$y - pfit))
  # The common primary covariance clusters repeated observations by person.
  # Full PSU/stratum replication is retained as a separate design sensitivity
  # because those fields are unavailable or incomplete in several cohorts.
  cluster <- x$person_cluster
  variance_method <- "person-cluster robust"
  score_g <- rowsum(score_i, cluster, reorder=FALSE)
  bread <- solve(crossprod(Xfit, Xfit * as.vector(wfit * pfit * (1-pfit))))
  G <- nrow(score_g); n <- nrow(Xfit); k <- ncol(Xfit)
  correction <- (G/(G-1))*((n-1)/(n-k))
  V <- correction * bread %*% crossprod(score_g) %*% bread
  waves <- levels(x$wave_f); ref <- waves[1]
  est_u <- list(); grads <- list()
  for (w in waves) {
    nd <- std_grid; nd$wave_f <- factor(w, levels = waves)
    X <- model.matrix(delete.response(terms(fit)), nd,
                      contrasts.arg = fit$contrasts)
    X <- X[, names(b), drop = FALSE]
    eta <- drop(X %*% b); p <- plogis(eta)
    g <- colMeans(X * as.vector(p * (1 - p)))
    prob <- mean(p); se <- sqrt(drop(t(g) %*% V %*% g))
    grads[[w]] <- g
    year_vals <- x$interview_year[x$wave == safe_num(w) & is.finite(x$interview_year)]
    yr <- if (length(year_vals)) median(year_vals) else NA_real_
    est_u[[w]] <- data.frame(unit=u, study=x$study[1], country_code=x$country_code[1], country_name=x$country_name[1],
      wave=safe_num(w), interview_year_median=yr, reference_wave=safe_num(ref),
      n=nrow(x[x$wave == safe_num(w),]), participants=length(unique(x$person_id[x$wave == safe_num(w)])),
      probability=prob, probability_se=se,
      probability_lcl=max(0, prob-1.96*se), probability_ucl=min(1, prob+1.96*se))
  }
  eu <- do.call(rbind, est_u)
  g0 <- grads[[ref]]; p0 <- eu$probability[eu$wave == safe_num(ref)]
  eu$difference <- eu$difference_se <- eu$difference_lcl <- eu$difference_ucl <- NA_real_
  for (i in seq_len(nrow(eu))) {
    gd <- grads[[as.character(eu$wave[i])]] - g0
    sed <- sqrt(max(0, drop(t(gd) %*% V %*% gd)))
    diff <- eu$probability[i] - p0
    eu$difference[i] <- if (eu$wave[i] == safe_num(ref)) 0 else diff
    eu$difference_se[i] <- if (eu$wave[i] == safe_num(ref)) 0 else sed
    eu$difference_lcl[i] <- if (eu$wave[i] == safe_num(ref)) 0 else diff-1.96*sed
    eu$difference_ucl[i] <- if (eu$wave[i] == safe_num(ref)) 0 else diff+1.96*sed
  }
  all_est[[u]] <- eu
  pred_mean <- function(grid, w) {
    nd <- grid[,c("age","sex_male")]; nd$wave_f <- factor(w, levels=waves)
    Xm <- model.matrix(delete.response(terms(fit)), nd, contrasts.arg=fit$contrasts)
    mean(plogis(drop(Xm[,names(b),drop=FALSE] %*% b)))
  }
  w_last <- tail(waves,1)
  pooled_emp <- d[,c("age","sex_male")]
  unit_emp <- x[,c("age","sex_male")]
  all_std_sens[[u]] <- data.frame(
    unit=u,
    balanced_difference=eu$difference[eu$wave==safe_num(w_last)],
    pooled_empirical_difference=pred_mean(pooled_emp,w_last)-pred_mean(pooled_emp,ref),
    unit_empirical_difference=pred_mean(unit_emp,w_last)-pred_mean(unit_emp,ref)
  )
  wi <- grep("^wave_f", names(b))
  wave_wald <- if (length(wi)) drop(t(b[wi]) %*% solve(V[wi,wi,drop=FALSE], b[wi])) else NA_real_
  wave_p <- if (length(wi)) pchisq(wave_wald, df=length(wi), lower.tail=FALSE) else NA_real_
  all_diag[[u]] <- data.frame(unit=u, observations=nrow(x), participants=length(unique(x$person_id)), variance_method=variance_method,
    waves=length(waves), events=sum(x$adl5_limitation_free==1), non_events=sum(x$adl5_limitation_free==0),
    converged=isTRUE(fit$converged), wave_wald=wave_wald, wave_df=length(wi), wave_omnibus_p=wave_p,
    max_abs_beta=max(abs(b)), min_eigen_vcov=min(eigen(V, symmetric=TRUE, only.values=TRUE)$values))
}

est <- do.call(rbind, all_est); rownames(est) <- NULL
diag <- do.call(rbind, all_diag); rownames(diag) <- NULL
std_sens <- do.call(rbind, all_std_sens); rownames(std_sens) <- NULL
write.csv(est, file.path(outdir, "rq1_standardized_probabilities_and_differences.csv"), row.names=FALSE)
write.csv(diag, file.path(outdir, "rq1_model_diagnostics.csv"), row.names=FALSE)
write.csv(std_sens, file.path(outdir, "rq1_standardization_target_sensitivity.csv"), row.names=FALSE)

# Study-level compact summary: earliest and latest eligible wave. SHARE remains
# country-specific to preserve its sampling targets.
latest <- do.call(rbind, lapply(split(est, est$unit), function(z) z[which.max(z$wave),]))
write.csv(latest, file.path(outdir, "rq1_latest_vs_earliest_summary.csv"), row.names=FALSE)

saveRDS(list(estimates=est, diagnostics=diag, standardization_grid=std_grid),
        file.path(outdir, "rq1_model_results.rds"))
