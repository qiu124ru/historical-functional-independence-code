options(warn = 1)
suppressPackageStartupMessages({
  library(splines)
  library(nnet)
})

input <- "work/rq6_severity_main_slim.csv.gz"
outdir <- "outputs/rq6_functional_limitation_severity_analysis"
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

d <- read.csv(gzfile(input), stringsAsFactors = FALSE)
d$unit <- ifelse(d$study == "SHARE", paste0("SHARE-", d$country_code), d$study)
d$severity4 <- factor(d$adl5_limit_severity_group,
                      levels = c("0", "1", "2", "3+"))
d$analysis_weight <- ave(
  d$rq1_analysis_weight_mean1,
  interaction(d$unit, d$wave),
  FUN = function(z) z / mean(z)
)
std_grid <- expand.grid(age = 60:89, sex_male = c(0, 1))

fit_unit <- function(x) {
  x$wave_f <- factor(x$wave, levels = sort(unique(x$wave)))
  waves <- levels(x$wave_f)
  fit <- multinom(
    severity4 ~ wave_f + ns(age, knots = c(66, 73),
                            Boundary.knots = c(60, 85)) + sex_male,
    data = x,
    weights = analysis_weight,
    trace = FALSE,
    maxit = 500,
    MaxNWts = 10000
  )

  rows <- lapply(waves, function(w) {
    nd <- std_grid
    nd$wave_f <- factor(w, levels = waves)
    pr <- predict(fit, newdata = nd, type = "probs")
    if (is.null(dim(pr))) {
      stop("Multinomial prediction did not return a matrix for ", x$unit[1])
    }
    pr <- pr[, c("0", "1", "2", "3+"), drop = FALSE]
    m <- colMeans(pr)
    data.frame(
      unit = x$unit[1], study = x$study[1],
      country_code = x$country_code[1], country_name = x$country_name[1],
      wave = as.numeric(w),
      interview_year = median(x$interview_year[x$wave == as.numeric(w)], na.rm = TRUE),
      n = sum(x$wave == as.numeric(w)),
      participants = length(unique(x$person_id[x$wave == as.numeric(w)])),
      category = names(m), probability = as.numeric(m),
      stringsAsFactors = FALSE
    )
  })
  out <- do.call(rbind, rows)
  attr(out, "converged") <- fit$convergence == 0
  out
}

fits <- lapply(sort(unique(d$unit)), function(u) fit_unit(d[d$unit == u, ]))
convergence <- data.frame(
  unit = vapply(fits, function(z) z$unit[1], character(1)),
  converged = vapply(fits, function(z) isTRUE(attr(z, "converged")), logical(1))
)
est <- do.call(rbind, fits)

endpoint <- do.call(rbind, lapply(split(est, est$unit), function(z) {
  early <- min(z$wave)
  late <- max(z$wave)
  z[z$wave %in% c(early, late), , drop = FALSE]
}))
endpoint$period <- ifelse(
  endpoint$wave == ave(endpoint$wave, endpoint$unit, FUN = min),
  "Earliest", "Latest"
)

wide <- reshape(
  endpoint[, c("unit", "study", "country_code", "country_name", "wave",
               "interview_year", "category", "period", "probability")],
  idvar = c("unit", "study", "country_code", "country_name", "category"),
  timevar = "period", direction = "wide"
)
names(wide) <- sub("^wave\\.", "wave_", names(wide))
names(wide) <- sub("^interview_year\\.", "year_", names(wide))
names(wide) <- sub("^probability\\.", "probability_", names(wide))
wide$change_latest_minus_earliest <-
  wide$probability_Latest - wide$probability_Earliest

qa <- do.call(rbind, lapply(split(endpoint, list(endpoint$unit, endpoint$period), drop = TRUE),
                            function(z) data.frame(
                              unit = z$unit[1], period = z$period[1],
                              probability_sum = sum(z$probability),
                              minimum_probability = min(z$probability),
                              maximum_probability = max(z$probability)
                            )))
qa <- merge(qa, convergence, by = "unit", all.x = TRUE, sort = FALSE)

write.csv(est, file.path(outdir, "rq6_standardized_four_category_by_wave.csv"), row.names = FALSE)
write.csv(endpoint, file.path(outdir, "rq6_standardized_four_category_endpoints.csv"), row.names = FALSE)
write.csv(wide, file.path(outdir, "rq6_four_category_endpoint_changes.csv"), row.names = FALSE)
write.csv(qa, file.path(outdir, "rq6_four_category_qa.csv"), row.names = FALSE)

cat("Fitted", length(fits), "population-specific multinomial models.\n")
cat("Converged:", sum(convergence$converged), "of", nrow(convergence), "models.\n")
cat("Maximum absolute probability-sum error:",
    max(abs(qa$probability_sum - 1)), "\n")
