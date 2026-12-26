#!/usr/bin/env Rscript
root <- normalizePath(".")
out_dir <- file.path(root, "outputs", "rq2_domain_accounting_analysis")
unit_dir <- file.path(out_dir, "unit_objects")
files <- list.files(unit_dir, pattern = "_domain_accounting\\.rds$", full.names = TRUE)
if (length(files) != 21) stop("Expected 21 unit objects; found ", length(files))

objects <- lapply(files, readRDS)
estimates <- do.call(rbind, lapply(objects, `[[`, "estimates"))
shifts <- do.call(rbind, lapply(objects, `[[`, "shifts"))
probabilities <- do.call(rbind, lapply(objects, `[[`, "probabilities"))
diagnostics <- do.call(rbind, lapply(objects, `[[`, "diagnostics"))

study_order <- c("CHARLS", "ELSA", "HRS", "SHARE")
estimates <- estimates[order(match(estimates$study, study_order), estimates$country_code, match(estimates$model, c("base", "cognition", "psychological", "sensory", "locomotion", "vitality", "all_five"))), ]
shifts <- shifts[order(match(shifts$study, study_order), shifts$country_code, match(shifts$model, c("cognition", "psychological", "sensory", "locomotion", "vitality", "all_five"))), ]

write.csv(estimates, file.path(out_dir, "domain_accounting_model_contrasts.csv"), row.names = FALSE)
write.csv(shifts, file.path(out_dir, "domain_accounting_paired_shifts.csv"), row.names = FALSE)
write.csv(probabilities, file.path(out_dir, "domain_accounting_imputation_probabilities.csv"), row.names = FALSE)
write.csv(diagnostics, file.path(out_dir, "domain_accounting_model_diagnostics.csv"), row.names = FALSE)

base_rows <- estimates[estimates$model == "base", c("unit", "difference", "lcl", "ucl")]
names(base_rows)[2:4] <- c("base_difference", "base_lcl", "base_ucl")
exact <- merge(
  shifts,
  estimates[estimates$model != "base", c("unit", "model", "difference", "lcl", "ucl")],
  by = c("unit", "model"), sort = FALSE
)
names(exact)[names(exact) == "difference"] <- "adjusted_difference"
names(exact)[names(exact) == "lcl"] <- "adjusted_lcl"
names(exact)[names(exact) == "ucl"] <- "adjusted_ucl"
exact <- merge(exact, base_rows, by = "unit", sort = FALSE)
percentage_columns <- c("base_difference", "base_lcl", "base_ucl", "adjusted_difference", "adjusted_lcl", "adjusted_ucl",
                        "shift_adjusted_minus_base", "shift_lcl", "shift_ucl")
exact[percentage_columns] <- lapply(exact[percentage_columns], function(x) 100 * x)
exact <- exact[order(match(exact$study, study_order), exact$country_code,
                     match(exact$model, c("cognition", "psychological", "sensory", "locomotion", "vitality", "all_five"))), ]
write.csv(exact, file.path(out_dir, "domain_accounting_exact_numeric_summary_pp.csv"), row.names = FALSE)

stopifnot(
  length(unique(estimates$unit)) == 21,
  nrow(estimates) == 21 * 7,
  nrow(shifts) == 21 * 6,
  nrow(diagnostics) == 21 * 50 * 7,
  all(diagnostics$converged),
  all(diagnostics$rank == diagnostics$ncoef),
  length(unique(estimates$n)) == length(unique(estimates$unit[estimates$study != "SHARE"])) + length(unique(estimates$n[estimates$study == "SHARE"]))
)

sample_check <- unique(estimates[c("unit", "n", "participants")])
stopifnot(sum(sample_check$n) == 234950, sum(sample_check$participants) == 109783)

old <- read.csv(file.path(root, "outputs", "rq2_ic_standardization_analysis", "rq2_primary_latest_vs_earliest.csv"), stringsAsFactors = FALSE)
new_base <- estimates[estimates$model == "base", c("unit", "difference")]
new_all <- estimates[estimates$model == "all_five", c("unit", "difference")]
names(new_base)[2] <- "new_base"
names(new_all)[2] <- "new_all_five"
audit <- merge(merge(old[c("unit", "base_difference", "adjusted_difference")], new_base, by = "unit"), new_all, by = "unit")
audit$absolute_delta_base <- abs(audit$new_base - audit$base_difference)
audit$absolute_delta_all_five <- abs(audit$new_all_five - audit$adjusted_difference)
write.csv(audit, file.path(out_dir, "domain_accounting_reproduction_audit.csv"), row.names = FALSE)
stopifnot(max(audit$absolute_delta_base) < 1e-10, max(audit$absolute_delta_all_five) < 1e-10)

cat("units=21 models=7 imputations=50 fits=7350 n=234950 participants=109783 max_reproduction_delta=",
    max(c(audit$absolute_delta_base, audit$absolute_delta_all_five)), "\n", sep = "")
