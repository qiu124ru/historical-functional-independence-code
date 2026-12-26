#!/usr/bin/env Rscript
suppressPackageStartupMessages(library(mice))
root <- normalizePath(".")
out <- file.path(root, "outputs", "rq2_ic_standardization_analysis")
mi_dir <- file.path(out, "mi_objects")
analysis_files <- list.files(out, pattern = "_analysis\\.rds$", full.names = TRUE)
analysis_files <- analysis_files[!grepl("complete_case|nonlinear", analysis_files)]

summaries <- list(); probs <- list(); diagnostics <- list()
for (f in analysis_files) {
  x <- readRDS(f)
  key <- x$summary$unit[1]
  summaries[[key]] <- x$summary
  z <- x$probabilities; z$unit <- key; probs[[key]] <- z
  d <- x$diagnostics; d$unit <- key; diagnostics[[key]] <- d
}
summary_df <- do.call(rbind, summaries)
summary_df <- summary_df[order(summary_df$study, summary_df$country_code), ]
diag_df <- do.call(rbind, diagnostics)
prob_df <- do.call(rbind, probs)
write.csv(summary_df, file.path(out, "rq2_primary_latest_vs_earliest.csv"), row.names = FALSE)
write.csv(diag_df, file.path(out, "rq2_model_diagnostics.csv"), row.names = FALSE)
write.csv(prob_df, file.path(out, "rq2_imputation_specific_probabilities.csv"), row.names = FALSE)

mi_files <- list.files(mi_dir, pattern = "_mids\\.rds$", full.names = TRUE)
audit <- list(); convergence_rows <- list(); support_rows <- list()
for (f in mi_files) {
  key <- sub("_mids$", "", tools::file_path_sans_ext(basename(f)))
  imp <- readRDS(f)
  conv <- suppressWarnings(convergence(imp))
  final <- conv[conv$.it == max(conv$.it), , drop = FALSE]
  finite_psrf <- final$psrf[is.finite(final$psrf)]
  finite_ac <- final$ac[is.finite(final$ac)]
  audit[[key]] <- data.frame(
    unit = toupper(key), m = imp$m, iterations = imp$iteration,
    logged_events = if (is.null(imp$loggedEvents)) 0 else nrow(imp$loggedEvents),
    final_psrf_median = if (length(finite_psrf)) median(finite_psrf) else NA,
    final_psrf_max = if (length(finite_psrf)) max(finite_psrf) else NA,
    final_abs_autocorrelation_max = if (length(finite_ac)) max(abs(finite_ac)) else NA,
    stringsAsFactors = FALSE)
  conv$unit <- toupper(key); convergence_rows[[key]] <- conv
  completed <- complete(imp, "long", include = FALSE)
  for (v in c("ic_cognition_0_100", "ic_psychological_0_100", "ic_sensory_0_100", "ic_locomotion_0_100")) {
    support_rows[[paste(key, v)]] <- data.frame(unit = toupper(key), variable = v,
      minimum = min(completed[[v]], na.rm = TRUE), maximum = max(completed[[v]], na.rm = TRUE),
      missing_n = sum(is.na(completed[[v]])), invalid_n = sum(completed[[v]] < 0 | completed[[v]] > 100, na.rm = TRUE))
  }
  vv <- as.numeric(as.character(completed$ic_vitality_level_0_3))
  support_rows[[paste(key, "vitality")]] <- data.frame(unit = toupper(key), variable = "ic_vitality_level_0_3",
    minimum = min(vv, na.rm = TRUE), maximum = max(vv, na.rm = TRUE), missing_n = sum(is.na(vv)),
    invalid_n = sum(!(vv %in% 0:3), na.rm = TRUE))
}
audit_df <- do.call(rbind, audit)
conv_df <- do.call(rbind, convergence_rows)
support_df <- do.call(rbind, support_rows)
write.csv(audit_df, file.path(out, "rq2_mi_convergence_audit.csv"), row.names = FALSE)
write.csv(conv_df, file.path(out, "rq2_mi_convergence_trace.csv"), row.names = FALSE)
write.csv(support_df, file.path(out, "rq2_imputed_support_audit.csv"), row.names = FALSE)

stopifnot(nrow(summary_df) == 21, nrow(diag_df) == 21 * 50,
          all(diag_df$base_converged), all(diag_df$adjusted_converged),
          all(diag_df$base_rank == diag_df$base_ncoef),
          all(diag_df$adjusted_rank == diag_df$adjusted_ncoef),
          all(support_df$missing_n == 0), all(support_df$invalid_n == 0),
          all(audit_df$m == 50), all(audit_df$iterations >= 5),
          max(audit_df$final_psrf_max, na.rm = TRUE) < 1.10)
cat("units=", nrow(summary_df), " model_fits=", nrow(diag_df) * 2,
    " max_psrf=", max(audit_df$final_psrf_max, na.rm = TRUE), "\n", sep = "")
