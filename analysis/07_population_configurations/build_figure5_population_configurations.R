root <- normalizePath(file.path(getwd(), "outputs"), mustWork = TRUE)
figdir <- file.path(root, "manuscript_figures")
dir.create(figdir, recursive = TRUE, showWarnings = FALSE)

rq1 <- read.csv(file.path(root, "results5_heterogeneity_analysis",
                          "rq1_population_estimates_pp.csv"),
                stringsAsFactors = FALSE, check.names = FALSE)
rq3 <- read.csv(file.path(root, "results5_heterogeneity_analysis",
                          "rq3_population_estimates_pp.csv"),
                stringsAsFactors = FALSE, check.names = FALSE)
sev <- read.csv(file.path(root, "rq6_functional_limitation_severity_analysis",
                          "rq6_exact_numeric_summary.csv"),
                stringsAsFactors = FALSE, check.names = FALSE)
sev <- sev[sev$estimand == "Mean ADL5 limitation count", ]

# Figure contract
# Core conclusion: populations occupied different combinations of historical
# change at the complete-independence threshold, within the limitation-severity
# distribution, and in capacity-to-function translation. These are descriptive
# configurations, not clusters or causal phenotypes.
# Evidence chain: panel a compares the threshold and severity dimensions;
# panel b compares the threshold and IC-translation dimensions.
# Archetype: quantitative grid with two equally weighted scatter maps.

a <- merge(
  rq1[, c("country_name", "study", "yi", "lcl", "ucl")],
  sev[, c("country_name", "display_difference", "display_lcl", "display_ucl")],
  by = "country_name", all = FALSE
)
names(a)[names(a) == "yi"] <- "fi_difference_pp"
names(a)[names(a) == "lcl"] <- "fi_lcl_pp"
names(a)[names(a) == "ucl"] <- "fi_ucl_pp"
a$severity_improvement <- -a$display_difference
a$severity_improvement_lcl <- -a$display_ucl
a$severity_improvement_ucl <- -a$display_lcl

b <- merge(
  rq1[, c("country_name", "study", "yi", "lcl", "ucl")],
  rq3[, c("country_name", "yi", "lcl", "ucl")],
  by = "country_name", all = FALSE, suffixes = c("_fi", "_ic")
)
names(b)[names(b) == "yi_fi"] <- "fi_difference_pp"
names(b)[names(b) == "lcl_fi"] <- "fi_lcl_pp"
names(b)[names(b) == "ucl_fi"] <- "fi_ucl_pp"
names(b)[names(b) == "yi_ic"] <- "ic_penalty_change_pp"
names(b)[names(b) == "lcl_ic"] <- "ic_penalty_lcl_pp"
names(b)[names(b) == "ucl_ic"] <- "ic_penalty_ucl_pp"

rho_a <- suppressWarnings(cor.test(a$fi_difference_pp, a$severity_improvement,
                                   method = "spearman", exact = FALSE))
rho_b <- suppressWarnings(cor.test(b$fi_difference_pp, b$ic_penalty_change_pp,
                                   method = "spearman", exact = FALSE))

study_cols <- c(
  "CHARLS" = "#1F78B4",
  "ELSA" = "#E87518",
  "HRS" = "#15935F",
  "MHAS" = "#7B45A5",
  "SHARE" = "#747A80"
)
text_col <- "#202326"
grid_col <- "#D8DDE1"
share_fill <- "#8A9095"

point_style <- function(study) {
  list(
    pch = ifelse(study == "SHARE", 21, 22),
    bg = unname(study_cols[study]),
    col = "white"
  )
}

draw_points <- function(d, x, y) {
  st <- point_style(d$study)
  points(x, y, pch = st$pch, bg = st$bg, col = st$col,
         cex = ifelse(d$study == "SHARE", 1.13, 1.25), lwd = 0.65)
}

label_selected <- function(d, xvar, yvar, specs) {
  for (nm in names(specs)) {
    i <- which(d$country_name == nm)
    if (!length(i)) next
    dx <- specs[[nm]][1]
    dy <- specs[[nm]][2]
    x0 <- d[[xvar]][i]
    y0 <- d[[yvar]][i]
    segments(x0, y0, x0 + 0.78 * dx, y0 + 0.78 * dy,
             col = "#A7ADB2", lwd = 0.45)
    text(x0 + dx, y0 + dy, nm,
         adj = c(ifelse(dx < 0, 1, 0), 0.5),
         cex = 0.56, col = text_col, xpd = NA)
  }
}

draw_panel_a <- function() {
  par(mar = c(3.5, 5.0, 3.7, 1.0), family = "sans", cex.lab = 0.74)
  plot(a$fi_difference_pp, a$severity_improvement,
       type = "n", xlim = c(-8.5, 18.3), ylim = c(-0.18, 0.44),
       xlab = "",
       ylab = "Reduction in mean limitation count\n(positive = fewer limitations later)",
       axes = FALSE, bty = "n")
  abline(h = seq(-0.1, 0.4, 0.1), v = seq(-5, 15, 5),
         col = grid_col, lwd = 0.45)
  abline(h = 0, v = 0, col = "#6F757A", lty = 2, lwd = 0.75)
  axis(1, at = seq(-5, 15, 5), cex.axis = 0.67, col.axis = text_col,
       col.ticks = text_col, lwd = 0, lwd.ticks = 0.45)
  axis(2, at = seq(-0.1, 0.4, 0.1), las = 1, cex.axis = 0.67,
       col.axis = text_col, col.ticks = text_col, lwd = 0, lwd.ticks = 0.45)
  draw_points(a, a$fi_difference_pp, a$severity_improvement)
  specs <- list(
    "Poland" = c(-0.8, 0.030),
    "Israel" = c(0.65, 0.027),
    "Greece" = c(0.65, -0.028),
    "England" = c(0.60, 0.030),
    "China" = c(0.58, 0.030),
    "United States" = c(0.58, -0.030),
    "Mexico" = c(0.62, -0.028),
    "Slovenia" = c(0.62, 0.028)
  )
  label_selected(a, "fi_difference_pp", "severity_improvement", specs)
  mtext("a", side = 3, line = 2.2, adj = -0.11, font = 2, cex = 1.22)
  title("Independence and limitation severity", adj = 0, line = 1.60,
        cex.main = 0.85, font.main = 2)
  mtext("Right, more independent; up, less severe",
        side = 3, line = 0.55, adj = 0, cex = 0.60, col = "#596067")
  text(17.3, -0.155, sprintf("Spearman ρ = %.3f", unname(rho_a$estimate)),
       adj = 1, cex = 0.61, col = "#596067")
}

draw_panel_b <- function() {
  par(mar = c(3.5, 5.1, 3.7, 1.0), family = "sans", cex.lab = 0.74)
  plot(b$fi_difference_pp, b$ic_penalty_change_pp,
       type = "n", xlim = c(-8.5, 18.3), ylim = c(-3.5, 1.75),
       xlab = "",
       ylab = "Change in 10-point IC-associated penalty\n(percentage points)",
       axes = FALSE, bty = "n")
  abline(h = -3:1, v = seq(-5, 15, 5), col = grid_col, lwd = 0.45)
  abline(h = 0, v = 0, col = "#6F757A", lty = 2, lwd = 0.75)
  axis(1, at = seq(-5, 15, 5), cex.axis = 0.67, col.axis = text_col,
       col.ticks = text_col, lwd = 0, lwd.ticks = 0.45)
  axis(2, at = -3:1, las = 1, cex.axis = 0.67, col.axis = text_col,
       col.ticks = text_col, lwd = 0, lwd.ticks = 0.45)
  draw_points(b, b$fi_difference_pp, b$ic_penalty_change_pp)
  specs <- list(
    "Poland" = c(-0.8, 0.23),
    "Israel" = c(0.62, 0.18),
    "Greece" = c(0.62, -0.18),
    "England" = c(0.62, 0.18),
    "Italy" = c(0.62, 0.18),
    "Estonia" = c(-0.55, 0.23),
    "China" = c(0.62, 0.18),
    "United States" = c(0.62, -0.22),
    "Portugal" = c(0.62, 0.20),
    "Slovenia" = c(0.62, -0.22)
  )
  label_selected(b, "fi_difference_pp", "ic_penalty_change_pp", specs)
  mtext("b", side = 3, line = 2.2, adj = -0.11, font = 2, cex = 1.22)
  title("Independence and IC–function modification", adj = 0, line = 1.60,
        cex.main = 0.85, font.main = 2)
  mtext("Right, more independent; up, smaller IC-associated functional penalty",
        side = 3, line = 0.55, adj = 0, cex = 0.60, col = "#596067")
  text(17.3, -3.25, sprintf("Spearman ρ = %.3f", unname(rho_b$estimate)),
       adj = 1, cex = 0.61, col = "#596067")
}

draw_figure <- function() {
  par(oma = c(2.4, 0, 0, 0))
  layout(matrix(1:2, nrow = 1), widths = c(1, 1))
  draw_panel_a()
  draw_panel_b()
  mtext("Latest − earliest difference in functional independence (percentage points)",
        side = 1, outer = TRUE, line = 0.35, cex = 0.76, col = text_col)
}

base <- file.path(figdir, "Figure_5_population_level_configurations")
grDevices::cairo_pdf(paste0(base, ".pdf"), width = 183 / 25.4,
                     height = 105 / 25.4, family = "Arial")
draw_figure(); dev.off()

png(paste0(base, ".png"), width = 183 / 25.4, height = 105 / 25.4,
    units = "in", res = 600, type = "cairo", bg = "white")
draw_figure(); dev.off()

svg(paste0(base, ".svg"), width = 183 / 25.4, height = 105 / 25.4,
    family = "Arial", onefile = TRUE)
draw_figure(); dev.off()

source <- merge(a[, c("country_name", "study", "fi_difference_pp",
                      "fi_lcl_pp", "fi_ucl_pp", "severity_improvement",
                      "severity_improvement_lcl", "severity_improvement_ucl")],
                b[, c("country_name", "ic_penalty_change_pp",
                      "ic_penalty_lcl_pp", "ic_penalty_ucl_pp")],
                by = "country_name", all.x = TRUE)
source$panel_a <- TRUE
source$panel_b <- !is.na(source$ic_penalty_change_pp)
write.csv(source, file.path(figdir, "Source_Data_Figure_5_population_configurations.csv"),
          row.names = FALSE)

corr <- data.frame(
  comparison = c("Functional independence vs reduction in mean limitation count",
                 "Functional independence vs IC-penalty change"),
  k = c(nrow(a), nrow(b)),
  spearman_rho = c(unname(rho_a$estimate), unname(rho_b$estimate)),
  p_value = c(rho_a$p.value, rho_b$p.value)
)
write.csv(corr, file.path(figdir, "Source_Data_Figure_5_correlations.csv"),
          row.names = FALSE)

cat("Figure 5 generated\n")
print(corr)
