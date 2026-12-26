root <- normalizePath(file.path(getwd(), "outputs"), mustWork = TRUE)
ana <- file.path(root, "rq6_functional_limitation_severity_analysis")
out <- file.path(root, "manuscript_figures")
dir.create(out, recursive = TRUE, showWarnings = FALSE)

dist <- read.csv(file.path(ana, "rq6_standardized_four_category_endpoints.csv"),
                 stringsAsFactors = FALSE, check.names = FALSE)
sev <- read.csv(file.path(ana, "rq6_exact_numeric_summary.csv"),
                stringsAsFactors = FALSE, check.names = FALSE)
fi <- read.csv(file.path(out, "Source_Data_Figure_1_V2.csv"),
               stringsAsFactors = FALSE, check.names = FALSE)
severity_outcomes <- c("Mean ADL5 limitation count",
                       "Probability of 2+ ADL5 limitations",
                       "Probability of 3+ ADL5 limitations")
sev_figure <- sev[sev$estimand %in% severity_outcomes, ]

# Figure contract:
# Core conclusion: historical change can redistribute limitation severity even
# when the binary probability of complete independence changes little.
# Archetype: quantitative grid; panel a is the illustrative hero evidence and
# panel b is the cross-population validation.

blue <- "#2C7FB8"
blue_light <- "#A6CEE3"
ochre_light <- "#E6C58A"
ochre <- "#B56A1D"
grey <- "#ECEFF1"
text_col <- "#202326"
grid_col <- "#E4E7E9"
cat_cols <- c("0" = blue, "1" = blue_light, "2" = ochre_light, "3+" = ochre)
cat_labels <- c("0" = "0 limitations", "1" = "1 limitation",
                "2" = "2 limitations", "3+" = "3–5 limitations")

mix_col <- function(z) {
  z <- max(-1, min(1, z))
  target <- if (z < 0) blue else ochre
  a <- abs(z)
  rgb0 <- col2rgb("#FFFFFF") / 255
  rgb1 <- col2rgb(target) / 255
  rgb((1 - a) * rgb0[1] + a * rgb1[1],
      (1 - a) * rgb0[2] + a * rgb1[2],
      (1 - a) * rgb0[3] + a * rgb1[3])
}

draw_distribution <- function(country) {
  z <- dist[dist$country_name == country, ]
  z$category <- factor(z$category, levels = c("0", "1", "2", "3+"))
  z <- z[order(factor(z$period, levels = c("Latest", "Earliest")), z$category), ]
  mat <- tapply(z$probability, list(z$category, z$period), identity)
  mat <- mat[c("0", "1", "2", "3+"), c("Latest", "Earliest"), drop = FALSE]
  par(mar = c(1.1, 4.0, 2.0, 0.7), family = "sans")
  bp <- barplot(mat, horiz = TRUE, col = cat_cols[rownames(mat)], border = NA,
                axes = FALSE, names.arg = rep("", ncol(mat)), xlim = c(0, 1),
                space = 0.38, width = 0.72)
  axis(1, at = seq(0, 1, 0.25), labels = paste0(seq(0, 100, 25), "%"),
       cex.axis = 0.66, col.axis = text_col, col.ticks = text_col,
       lwd = 0, lwd.ticks = 0.5)
  axis(2, at = bp, labels = c("Latest", "Earliest"), las = 1,
       tick = FALSE, cex.axis = 0.70, col.axis = text_col)
  abline(v = seq(0, 1, 0.25), col = grid_col, lwd = 0.55)
  # Redraw bars above grid.
  barplot(mat, horiz = TRUE, col = cat_cols[rownames(mat)], border = "white",
          axes = FALSE, names.arg = rep("", ncol(mat)), xlim = c(0, 1),
          space = 0.38, width = 0.72, add = TRUE)
  for (j in seq_len(ncol(mat))) {
    cum <- cumsum(mat[, j]); left <- c(0, head(cum, -1)); mid <- left + mat[, j] / 2
    keep <- mat[, j] >= 0.045
    lab_col <- ifelse(rownames(mat) %in% c("0", "3+"), "white", text_col)
    labels <- sprintf("%.1f", 100 * mat[, j])
    text(mid[keep], bp[j], labels[keep],
         cex = 0.58,
         col = lab_col[keep], font = 2)
  }
  title(country, adj = 0, line = 0.45, cex.main = 0.78, font.main = 2)
  box(bty = "l", col = text_col, lwd = 0.55)
}

draw_heatmap <- function() {
  outcomes <- severity_outcomes
  headers <- c("Mean count", "≥2 limitations", "≥3 limitations")
  caps <- c(0.40, 12, 6)
  units <- c("count", "pp", "pp")
  order_b <- fi$population[fi$panel == "b"]
  z <- sev_figure
  M <- matrix(NA_real_, nrow = length(order_b), ncol = 3,
              dimnames = list(order_b, headers))
  supported <- matrix(FALSE, nrow = length(order_b), ncol = 3)
  raw <- matrix(NA_real_, nrow = length(order_b), ncol = 3)
  for (j in seq_along(outcomes)) {
    q <- z[z$estimand == outcomes[j], ]
    idx <- match(order_b, q$country_name)
    raw[, j] <- q$display_difference[idx]
    M[, j] <- pmax(-1, pmin(1, raw[, j] / caps[j]))
    supported[, j] <- q$display_lcl[idx] > 0 | q$display_ucl[idx] < 0
  }
  par(mar = c(3.5, 6.6, 4.0, 1.1), family = "sans", xaxs = "i", yaxs = "i")
  plot(c(0.5, 3.5), c(0.5, length(order_b) + 1.45), type = "n",
       axes = FALSE, xlab = "", ylab = "")
  for (i in seq_len(nrow(M))) for (j in seq_len(ncol(M))) {
    rect(j - 0.48, i - 0.48, j + 0.48, i + 0.48,
         col = mix_col(M[i, j]), border = "white", lwd = 0.6)
    if (supported[i, j])
      rect(j - 0.46, i - 0.46, j + 0.46, i + 0.46,
           border = text_col, lwd = 0.75)
  }
  axis(2, at = seq_along(order_b), labels = order_b, las = 1,
       tick = FALSE, cex.axis = 0.61, col.axis = text_col)
  axis(1, at = 1:3,
       labels = paste0(headers, "\n(scale ±", caps, " ", units, ")"),
       tick = FALSE, cex.axis = 0.62, line = -0.35, col.axis = text_col)
  title("Cross-population severity differences", adj = 0, line = 2.15,
        cex.main = 0.80, font.main = 2)
  # Compact direction key; intensity is column-specific.
  x0 <- 0.62; y0 <- length(order_b) + 0.72
  rect(x0, y0, x0 + 0.28, y0 + 0.44, col = blue, border = NA, xpd = NA)
  text(x0 + 0.34, y0 + 0.22, "fewer", adj = 0, cex = 0.56, xpd = NA)
  rect(x0 + 1.05, y0, x0 + 1.33, y0 + 0.44, col = "white", border = grid_col, xpd = NA)
  text(x0 + 1.39, y0 + 0.22, "near zero", adj = 0, cex = 0.56, xpd = NA)
  rect(x0 + 2.28, y0, x0 + 2.56, y0 + 0.44, col = ochre, border = NA, xpd = NA)
  text(x0 + 2.62, y0 + 0.22, "more", adj = 0, cex = 0.56, xpd = NA)
}

draw_a_header <- function() {
  par(mar = c(0, 4.0, 0, 0.7), family = "sans")
  plot.new()
  text(0, 0.82, "a", adj = 0, font = 2, cex = 1.25, xpd = NA)
  text(0.095, 0.82, "Illustrative distributional differences",
       adj = 0, font = 2, cex = 0.80, xpd = NA)
  x <- c(0.12, 0.38, 0.62, 0.82)
  widths <- c(0.035, 0.035, 0.035, 0.035)
  for (i in seq_along(x)) {
    rect(x[i], 0.18, x[i] + widths[i], 0.42,
         col = cat_cols[i], border = NA, xpd = NA)
    text(x[i] + widths[i] + 0.012, 0.30, cat_labels[i],
         adj = 0, cex = 0.52, xpd = NA)
  }
}

draw_figure <- function() {
  layout(matrix(c(1, 5, 2, 5, 3, 5, 4, 5), nrow = 4, byrow = TRUE),
         widths = c(1.02, 1.28), heights = c(0.18, 1, 1, 1))
  draw_a_header()
  draw_distribution("China")
  draw_distribution("England")
  draw_distribution("Mexico")
  draw_heatmap()
  mtext("b", side = 3, line = 2.15, adj = -0.19, font = 2, cex = 1.25, xpd = NA)
}

base <- file.path(out, "Figure_4_functional_limitation_distribution")
grDevices::cairo_pdf(paste0(base, ".pdf"), width = 183 / 25.4,
                     height = 160 / 25.4, family = "Arial")
draw_figure(); dev.off()

png(paste0(base, ".png"), width = 183 / 25.4, height = 160 / 25.4,
    units = "in", res = 600, type = "cairo", bg = "white")
draw_figure(); dev.off()

svg(paste0(base, ".svg"), width = 183 / 25.4, height = 160 / 25.4,
    family = "Arial", onefile = TRUE)
draw_figure(); dev.off()

panel_a <- dist[dist$country_name %in% c("China", "England", "Mexico") &
                  dist$period %in% c("Earliest", "Latest"), ]
panel_a$panel <- "a"
panel_a$estimand <- "Standardized probability in limitation category"
panel_b <- sev_figure[, c("unit", "study", "country_code", "country_name", "estimand",
                 "display_difference", "display_lcl", "display_ucl")]
panel_b$panel <- "b"
panel_b$display_unit <- ifelse(panel_b$estimand == severity_outcomes[1],
                              "limitation count", "percentage points")
write.csv(panel_a, file.path(out, "Source_Data_Figure_4a_distribution.csv"), row.names = FALSE)
write.csv(panel_b, file.path(out, "Source_Data_Figure_4b_severity.csv"), row.names = FALSE)
