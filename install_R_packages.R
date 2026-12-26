required <- c("mice", "rms", "geepack", "lme4", "survey", "nnet", "MASS", "ggplot2")
missing <- required[!vapply(required, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing)) install.packages(missing, repos = "https://cloud.r-project.org")
cat("R version:", R.version.string, "\n")
sessionInfo()

