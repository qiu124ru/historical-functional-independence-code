# Synthetic demonstration for the historical functional independence code.
# This script uses base R only. It does NOT reproduce the manuscript's full analyses.
# Run from the repository root:
#   Rscript demo/scripts/run_demo.R

options(stringsAsFactors = FALSE)

repo_root <- normalizePath(getwd(), winslash = "/", mustWork = TRUE)
demo_dir <- file.path(repo_root, "demo")
input_file <- file.path(demo_dir, "data", "simulated_functional_data.csv")
expected_file <- file.path(demo_dir, "expected_output", "demo_summary_expected.csv")
results_dir <- file.path(demo_dir, "results")

if (!file.exists(input_file)) {
  stop("Input file not found. Run this script from the repository root.")
}
if (!file.exists(expected_file)) {
  stop("Expected output file not found: ", expected_file)
}
dir.create(results_dir, recursive = TRUE, showWarnings = FALSE)

d <- read.csv(input_file, stringsAsFactors = FALSE, check.names = FALSE)

required <- c(
  "person_id", "wave", "age", "sex_male", "adl5_limitation_free",
  "ic_cognition_0_100", "ic_psychological_0_100",
  "ic_sensory_0_100", "ic_locomotion_0_100",
  "ic_vitality_level_0_3", "rq23_analysis_weight_mean1"
)
missing_cols <- setdiff(required, names(d))
if (length(missing_cols) > 0) {
  stop("Missing required columns: ", paste(missing_cols, collapse = ", "))
}
has_missing <- any(vapply(d[, required, drop = FALSE], anyNA, logical(1)))
if (has_missing) {
  stop("Missing values detected in required demo variables.")
}
if (anyDuplicated(d[c("person_id", "wave")])) {
  stop("Duplicate person-wave records detected.")
}
if (!all(d$wave %in% c(1, 2, 3))) stop("Unexpected wave values.")
if (!all(d$age >= 60 & d$age < 100)) stop("Age values outside expected range.")
if (!all(d$sex_male %in% c(0, 1))) stop("sex_male must be coded 0/1.")
if (!all(d$adl5_limitation_free %in% c(0, 1))) stop("ADL outcome must be coded 0/1.")
if (!all(is.finite(d$rq23_analysis_weight_mean1) &
         d$rq23_analysis_weight_mean1 > 0)) {
  stop("Analysis weights must be finite and positive.")
}
ic_continuous <- c(
  "ic_cognition_0_100", "ic_psychological_0_100",
  "ic_sensory_0_100", "ic_locomotion_0_100"
)
for (v in ic_continuous) {
  if (!all(d[[v]] >= 0 & d[[v]] <= 100)) stop(v, " must be between 0 and 100.")
}
if (!all(d$ic_vitality_level_0_3 %in% 0:3)) {
  stop("Vitality must be coded 0-3.")
}

d$age_band <- cut(
  d$age,
  breaks = c(60, 70, 80, Inf),
  right = FALSE,
  labels = c("60-69", "70-79", "80+")
)
if (anyNA(d$age_band)) stop("Could not classify all ages.")

# Use a fixed pooled, weighted age-by-sex reference distribution.
ref <- aggregate(
  rq23_analysis_weight_mean1 ~ age_band + sex_male,
  data = d,
  FUN = sum
)
names(ref)[3] <- "reference_weight"
ref$reference_proportion <- ref$reference_weight / sum(ref$reference_weight)

waves <- sort(unique(d$wave))
out <- lapply(waves, function(w) {
  dw <- d[d$wave == w, , drop = FALSE]
  total_w <- sum(dw$rq23_analysis_weight_mean1)

  crude <- sum(
    dw$adl5_limitation_free * dw$rq23_analysis_weight_mean1
  ) / total_w

  stratum_prevalence <- numeric(nrow(ref))
  for (i in seq_len(nrow(ref))) {
    idx <- dw$age_band == ref$age_band[i] &
      dw$sex_male == ref$sex_male[i]
    ds <- dw[idx, , drop = FALSE]
    if (nrow(ds) == 0) {
      stop("Empty age-sex stratum in wave ", w,
           ": ", as.character(ref$age_band[i]),
           ", sex_male=", ref$sex_male[i])
    }
    stratum_prevalence[i] <- sum(
      ds$adl5_limitation_free * ds$rq23_analysis_weight_mean1
    ) / sum(ds$rq23_analysis_weight_mean1)
  }

  standardized <- sum(ref$reference_proportion * stratum_prevalence)

  weighted_mean <- function(x) {
    sum(x * dw$rq23_analysis_weight_mean1) / total_w
  }

  data.frame(
    wave = w,
    observations = nrow(dw),
    participants = length(unique(dw$person_id)),
    weighted_adl5_independence_pct = round(100 * crude, 2),
    age_sex_standardized_adl5_independence_pct = round(100 * standardized, 2),
    weighted_mean_ic_cognition = round(weighted_mean(dw$ic_cognition_0_100), 2),
    weighted_mean_ic_psychological = round(weighted_mean(dw$ic_psychological_0_100), 2),
    weighted_mean_ic_sensory = round(weighted_mean(dw$ic_sensory_0_100), 2),
    weighted_mean_ic_locomotion = round(weighted_mean(dw$ic_locomotion_0_100), 2),
    weighted_mean_ic_vitality_level = round(weighted_mean(dw$ic_vitality_level_0_3), 2)
  )
})

result <- do.call(rbind, out)
result_file <- file.path(results_dir, "demo_summary.csv")
write.csv(result, result_file, row.names = FALSE, na = "")

# Compare the reproducible numerical output with the supplied expected output.
expected <- read.csv(expected_file, stringsAsFactors = FALSE)
if (!identical(names(result), names(expected)) ||
    nrow(result) != nrow(expected)) {
  stop("Output structure does not match the expected output.")
}
numeric_cols <- names(result)[vapply(result, is.numeric, logical(1))]
for (v in numeric_cols) {
  if (any(abs(result[[v]] - expected[[v]]) > 0.011)) {
    stop("Output differs from expected values in column: ", v)
  }
}

plot_file <- file.path(results_dir, "demo_trend.png")
png(plot_file, width = 1200, height = 800, res = 150)
plot(
  result$wave, result$weighted_adl5_independence_pct,
  type = "b", pch = 16, lty = 1,
  ylim = range(c(
    result$weighted_adl5_independence_pct,
    result$age_sex_standardized_adl5_independence_pct
  )),
  xaxt = "n",
  xlab = "Synthetic survey wave",
  ylab = "ADL limitation-free (%)",
  main = "Synthetic demonstration: weighted functional independence"
)
axis(1, at = result$wave, labels = result$wave)
lines(
  result$wave, result$age_sex_standardized_adl5_independence_pct,
  type = "b", pch = 17, lty = 2
)
legend(
  "bottomleft",
  legend = c("Weighted crude", "Age-sex standardized"),
  pch = c(16, 17), lty = c(1, 2), bty = "n"
)
dev.off()

cat("Synthetic demo completed successfully.\n")
cat("Rows:", nrow(d), "\n")
cat("Synthetic participants:", length(unique(d$person_id)), "\n")
cat("Output:", result_file, "\n")
cat("Plot:", plot_file, "\n")
cat("Expected-output comparison: PASS\n")
cat("Note: These simulated results are not manuscript findings.\n")
