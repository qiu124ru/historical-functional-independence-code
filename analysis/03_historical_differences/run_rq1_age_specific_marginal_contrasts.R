suppressPackageStartupMessages(library(splines))

input_file <- "work/rq1_sensitivity_slim.csv.gz"
prior_dir <- "outputs/rq1_phenomenon_analysis/sensitivity"
outdir <- "outputs/rq1_age_specific_analysis"
figdir <- file.path(outdir, "figures")
dir.create(figdir, recursive = TRUE, showWarnings = FALSE)

d <- read.csv(gzfile(input_file), stringsAsFactors = FALSE)
d$unit <- ifelse(d$study == "SHARE", paste0("SHARE-", d$country_code), d$study)
main <- d[d$eligible_rq1_main == 1, ]
stopifnot(nrow(main) == 437590L, length(unique(main$unit)) == 22L)

renorm <- function(x) {
  ave(x$rq1_analysis_weight, interaction(x$unit, x$wave),
      FUN = function(z) z / mean(z))
}

fit_age_interaction <- function(x) {
  x$wave_f <- factor(x$wave, levels = sort(unique(x$wave)))
  x$w <- renorm(x)
  x <- x[order(x$person_id, x$wave), ]
  fit <- glm(
    adl5_limitation_free ~ wave_f * ns(age, knots = c(66, 73),
      Boundary.knots = c(60, 85)) + sex_male,
    data = x, weights = w, family = quasibinomial(), x = TRUE, y = TRUE
  )
  X <- fit$x
  p <- fitted(fit)
  b <- coef(fit)
  score <- X * as.vector(x$w * (fit$y - p))
  score_cluster <- rowsum(score, x$person_id, reorder = FALSE)
  bread <- solve(crossprod(X, X * as.vector(x$w * p * (1 - p))))
  G <- nrow(score_cluster); n <- nrow(X); k <- ncol(X)
  V <- (G / (G - 1)) * ((n - 1) / (n - k)) *
    bread %*% crossprod(score_cluster) %*% bread
  list(fit = fit, b = b, V = V, x = x)
}

pred_at_age <- function(obj, wave, age) {
  nd <- data.frame(
    age = c(age, age), sex_male = c(0, 1),
    wave_f = factor(c(wave, wave), levels = levels(obj$x$wave_f))
  )
  X <- model.matrix(delete.response(terms(obj$fit)), nd)
  X <- X[, names(obj$b), drop = FALSE]
  p <- as.vector(plogis(X %*% obj$b))
  g <- colMeans(X * as.vector(p * (1 - p)))
  list(estimate = mean(p), gradient = g)
}

ci <- function(est, se, probability = FALSE) {
  z <- c(est - 1.96 * se, est + 1.96 * se)
  if (probability) z <- pmin(1, pmax(0, z))
  z
}

all_curves <- list()
all_tests <- list()

for (u in sort(unique(main$unit))) {
  x <- main[main$unit == u, ]
  obj <- fit_age_interaction(x)
  waves <- sort(unique(x$wave))
  w0 <- waves[1]
  w1 <- tail(waves, 1)
  y0 <- suppressWarnings(as.numeric(x$interview_year[x$wave == w0]))
  y1 <- suppressWarnings(as.numeric(x$interview_year[x$wave == w1]))
  year0 <- if (all(is.na(y0))) NA_real_ else median(y0, na.rm = TRUE)
  year1 <- if (all(is.na(y1))) NA_real_ else median(y1, na.rm = TRUE)

  rows <- lapply(60:89, function(a) {
    ref <- pred_at_age(obj, w0, a)
    lat <- pred_at_age(obj, w1, a)
    se0 <- sqrt(drop(t(ref$gradient) %*% obj$V %*% ref$gradient))
    se1 <- sqrt(drop(t(lat$gradient) %*% obj$V %*% lat$gradient))
    gd <- lat$gradient - ref$gradient
    sed <- sqrt(drop(t(gd) %*% obj$V %*% gd))
    c0 <- ci(ref$estimate, se0, TRUE)
    c1 <- ci(lat$estimate, se1, TRUE)
    cd <- ci(lat$estimate - ref$estimate, sed, FALSE)
    s0 <- obj$x[obj$x$wave == w0 & obj$x$age == a, ]
    s1 <- obj$x[obj$x$wave == w1 & obj$x$age == a, ]
    ess0 <- if (nrow(s0)) sum(s0$w)^2 / sum(s0$w^2) else 0
    ess1 <- if (nrow(s1)) sum(s1$w)^2 / sum(s1$w^2) else 0
    data.frame(
      unit = u, study = x$study[1], country_code = x$country_code[1],
      population = x$country_name[1], n_person_waves = nrow(x),
      n_participants = length(unique(x$person_id)),
      earliest_wave = w0, latest_wave = w1,
      earliest_year = year0, latest_year = year1, age = a,
      earliest_age_n = nrow(s0), latest_age_n = nrow(s1),
      earliest_age_weighted_ess = ess0, latest_age_weighted_ess = ess1,
      earliest_probability = ref$estimate,
      earliest_lcl = c0[1], earliest_ucl = c0[2],
      latest_probability = lat$estimate,
      latest_lcl = c1[1], latest_ucl = c1[2],
      difference = lat$estimate - ref$estimate,
      difference_se = sed, difference_lcl = cd[1], difference_ucl = cd[2]
    )
  })
  all_curves[[u]] <- do.call(rbind, rows)

  b <- obj$b; V <- obj$V
  ii <- grep("wave_f.*:ns\\(age", names(b))
  W <- drop(t(b[ii]) %*% solve(V[ii, ii, drop = FALSE], b[ii]))
  all_tests[[u]] <- data.frame(
    unit = u, study = x$study[1], country_code = x$country_code[1],
    population = x$country_name[1], df = length(ii), wald = W,
    p_value = pchisq(W, length(ii), lower.tail = FALSE)
  )
}

curves <- do.call(rbind, all_curves)
tests <- do.call(rbind, all_tests)
tests$q_bh <- p.adjust(tests$p_value, method = "BH")

# Convert probability-scale quantities to percentage points in the Source Data.
source_data <- curves
pp_cols <- c("earliest_probability", "earliest_lcl", "earliest_ucl",
             "latest_probability", "latest_lcl", "latest_ucl",
             "difference", "difference_se", "difference_lcl", "difference_ucl")
source_data[pp_cols] <- lapply(source_data[pp_cols], function(z) 100 * z)
names(source_data)[match(pp_cols, names(source_data))] <- paste0(pp_cols, "_pp")

# Descriptive summaries only; no age-point-specific hypothesis-testing family is created.
curve_summary <- do.call(rbind, lapply(split(source_data, source_data$unit), function(z) {
  z <- z[order(z$age), ]
  data.frame(
    unit = z$unit[1], study = z$study[1], population = z$population[1],
    earliest_wave = z$earliest_wave[1], latest_wave = z$latest_wave[1],
    difference_age60_pp = z$difference_pp[z$age == 60],
    difference_age70_pp = z$difference_pp[z$age == 70],
    difference_age80_pp = z$difference_pp[z$age == 80],
    difference_age89_pp = z$difference_pp[z$age == 89],
    minimum_difference_pp = min(z$difference_pp),
    maximum_difference_pp = max(z$difference_pp),
    age89_minus_age60_pp = z$difference_pp[z$age == 89] - z$difference_pp[z$age == 60],
    ages_positive_n = sum(z$difference_pp > 0),
    ages_negative_n = sum(z$difference_pp < 0),
    ages_ci_positive_n = sum(z$difference_lcl_pp > 0),
    ages_ci_negative_n = sum(z$difference_ucl_pp < 0),
    sign_changes_n = sum(sign(z$difference_pp[-1]) != sign(z$difference_pp[-nrow(z)])),
    interaction_p = tests$p_value[match(z$unit[1], tests$unit)],
    interaction_q_bh = tests$q_bh[match(z$unit[1], tests$unit)]
  )
}))

cross_age <- do.call(rbind, lapply(split(source_data, source_data$age), function(z) {
  data.frame(
    age = z$age[1], populations_n = nrow(z),
    median_difference_pp = median(z$difference_pp),
    q25_difference_pp = unname(quantile(z$difference_pp, 0.25)),
    q75_difference_pp = unname(quantile(z$difference_pp, 0.75)),
    minimum_difference_pp = min(z$difference_pp),
    maximum_difference_pp = max(z$difference_pp),
    populations_positive_n = sum(z$difference_pp > 0),
    populations_negative_n = sum(z$difference_pp < 0),
    populations_ci_positive_n = sum(z$difference_lcl_pp > 0),
    populations_ci_negative_n = sum(z$difference_ucl_pp < 0)
  )
}))

write.csv(source_data, file.path(outdir, "age_specific_marginal_contrasts.csv"), row.names = FALSE)
write.csv(tests, file.path(outdir, "wave_by_age_omnibus_tests.csv"), row.names = FALSE)
write.csv(curve_summary, file.path(outdir, "age_specific_curve_summary.csv"), row.names = FALSE)
write.csv(cross_age, file.path(outdir, "cross_population_age_summary.csv"), row.names = FALSE)

# Exact audit against the previously frozen four-age output and omnibus tests.
old_curve <- read.csv(file.path(prior_dir, "wave_by_age_latest_contrasts.csv"), stringsAsFactors = FALSE)
old_test <- read.csv(file.path(prior_dir, "wave_by_age_interaction_tests.csv"), stringsAsFactors = FALSE)
chk <- merge(
  source_data[source_data$age %in% c(60, 70, 80, 89),
              c("unit", "age", "difference_pp", "difference_se_pp", "difference_lcl_pp", "difference_ucl_pp")],
  transform(old_curve,
            difference_old_pp = 100 * difference,
            se_old_pp = 100 * se,
            lcl_old_pp = 100 * lcl,
            ucl_old_pp = 100 * ucl)[, c("unit", "age", "difference_old_pp", "se_old_pp", "lcl_old_pp", "ucl_old_pp")],
  by = c("unit", "age")
)
chk$max_abs_error_pp <- apply(abs(cbind(
  chk$difference_pp - chk$difference_old_pp,
  chk$difference_se_pp - chk$se_old_pp,
  chk$difference_lcl_pp - chk$lcl_old_pp,
  chk$difference_ucl_pp - chk$ucl_old_pp
)), 1, max)
test_chk <- merge(tests[, c("unit", "wald", "p_value", "q_bh")],
                  old_test[, c("unit", "wald", "p", "q_bh")], by = "unit",
                  suffixes = c("_new", "_old"))
test_chk$max_abs_error <- apply(abs(cbind(
  test_chk$wald_new - test_chk$wald_old,
  test_chk$p_value - test_chk$p,
  test_chk$q_bh_new - test_chk$q_bh_old
)), 1, max)
write.csv(chk, file.path(outdir, "anchor_age_reproduction_audit.csv"), row.names = FALSE)
write.csv(test_chk, file.path(outdir, "omnibus_test_reproduction_audit.csv"), row.names = FALSE)
if (max(chk$max_abs_error_pp) > 1e-8 || max(test_chk$max_abs_error) > 1e-10) {
  stop("New age-specific results do not reproduce the frozen sensitivity outputs")
}

# Candidate diagnostic heatmap. This is not yet the replacement manuscript figure.
ord <- aggregate(difference_pp ~ unit + population + study, source_data, mean)
ord <- ord[order(ord$difference_pp), ]
units <- ord$unit
zmat <- sapply(units, function(u) source_data$difference_pp[source_data$unit == u])
zmat <- t(zmat)
rownames(zmat) <- ord$population
lim <- max(abs(zmat), na.rm = TRUE)
lim <- ceiling(lim / 5) * 5
cols <- colorRampPalette(c("#8C3F2B", "#E9C8B6", "#F7F7F7", "#C7DCEA", "#2F6689"))(201)
png(file.path(figdir, "candidate_age_specific_heatmap.png"), width = 4322, height = 3400, res = 600)
par(mar = c(3.5, 7.6, 1.0, 3.3), family = "sans")
image(60:89, seq_along(units), t(zmat), col = cols, zlim = c(-lim, lim),
      axes = FALSE, xlab = "Age, years", ylab = "")
axis(1, at = c(60, 65, 70, 75, 80, 85, 89), cex.axis = 0.72, tck = -0.02)
axis(2, at = seq_along(units), labels = rownames(zmat), las = 1,
     cex.axis = 0.62, tck = 0)
box(col = "#555555", lwd = 0.5)
legend_y <- seq(1, length(units), length.out = 201)
par(new = TRUE, fig = c(0.91, 0.935, 0.15, 0.86), mar = c(0, 0, 0, 0))
image(1, legend_y, matrix(seq(-lim, lim, length.out = 201), nrow = 1),
      col = cols, zlim = c(-lim, lim), axes = FALSE, xlab = "", ylab = "")
axis(4, at = seq(1, length(units), length.out = 5),
     labels = round(seq(-lim, lim, length.out = 5)), las = 1, cex.axis = 0.58, tck = -0.15)
mtext("Difference (pp)", side = 4, line = 2.2, cex = 0.62)
dev.off()

pdf(file.path(figdir, "candidate_age_specific_heatmap.pdf"), width = 183 / 25.4, height = 144 / 25.4,
    family = "Helvetica", useDingbats = FALSE)
par(mar = c(3.5, 7.6, 1.0, 3.3), family = "sans")
image(60:89, seq_along(units), t(zmat), col = cols, zlim = c(-lim, lim),
      axes = FALSE, xlab = "Age, years", ylab = "")
axis(1, at = c(60, 65, 70, 75, 80, 85, 89), cex.axis = 0.72, tck = -0.02)
axis(2, at = seq_along(units), labels = rownames(zmat), las = 1,
     cex.axis = 0.62, tck = 0)
box(col = "#555555", lwd = 0.5)
par(new = TRUE, fig = c(0.91, 0.935, 0.15, 0.86), mar = c(0, 0, 0, 0))
image(1, legend_y, matrix(seq(-lim, lim, length.out = 201), nrow = 1),
      col = cols, zlim = c(-lim, lim), axes = FALSE, xlab = "", ylab = "")
axis(4, at = seq(1, length(units), length.out = 5),
     labels = round(seq(-lim, lim, length.out = 5)), las = 1, cex.axis = 0.58, tck = -0.15)
mtext("Difference (pp)", side = 4, line = 2.2, cex = 0.62)
dev.off()

# Candidate four-cohort curve view for assessing whether the heatmap needs a companion.
sel <- c("CHARLS", "ELSA", "HRS", "MHAS")
png(file.path(figdir, "candidate_age_specific_four_cohort_curves.png"),
    width = 4322, height = 2600, res = 600)
par(mfrow = c(2, 2), mar = c(3.2, 3.6, 1.8, 0.8), oma = c(0, 0, 0, 0), family = "sans")
for (u in sel) {
  z <- source_data[source_data$unit == u, ]
  ylim <- range(c(z$difference_lcl_pp, z$difference_ucl_pp, 0))
  plot(z$age, z$difference_pp, type = "n", xlab = "Age, years",
       ylab = "Latest minus earliest (pp)", ylim = ylim, axes = FALSE)
  polygon(c(z$age, rev(z$age)), c(z$difference_lcl_pp, rev(z$difference_ucl_pp)),
          col = "#B9D1E2", border = NA)
  abline(h = 0, col = "#777777", lty = 2, lwd = 0.7)
  lines(z$age, z$difference_pp, col = "#2F6689", lwd = 1.4)
  axis(1, at = c(60, 70, 80, 89), cex.axis = 0.72)
  axis(2, las = 1, cex.axis = 0.72)
  box(col = "#555555", lwd = 0.5)
  title(z$population[1], adj = 0, cex.main = 0.82)
}
dev.off()

pdf(file.path(figdir, "candidate_age_specific_four_cohort_curves.pdf"),
    width = 183 / 25.4, height = 110 / 25.4, family = "Helvetica", useDingbats = FALSE)
par(mfrow = c(2, 2), mar = c(3.2, 3.6, 1.8, 0.8), family = "sans")
for (u in sel) {
  z <- source_data[source_data$unit == u, ]
  ylim <- range(c(z$difference_lcl_pp, z$difference_ucl_pp, 0))
  plot(z$age, z$difference_pp, type = "n", xlab = "Age, years",
       ylab = "Latest minus earliest (pp)", ylim = ylim, axes = FALSE)
  polygon(c(z$age, rev(z$age)), c(z$difference_lcl_pp, rev(z$difference_ucl_pp)),
          col = "#B9D1E2", border = NA)
  abline(h = 0, col = "#777777", lty = 2, lwd = 0.7)
  lines(z$age, z$difference_pp, col = "#2F6689", lwd = 1.4)
  axis(1, at = c(60, 70, 80, 89), cex.axis = 0.72)
  axis(2, las = 1, cex.axis = 0.72)
  box(col = "#555555", lwd = 0.5)
  title(z$population[1], adj = 0, cex.main = 0.82)
}
dev.off()

cat("Completed", nrow(source_data), "population-age estimates across",
    length(unique(source_data$unit)), "populations\n")
