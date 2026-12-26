#!/usr/bin/env Rscript

root <- normalizePath(".")
fig_dir <- file.path(root, "outputs", "manuscript_figures")
curves <- read.csv(file.path(fig_dir, "Source_Data_Figure_3a.csv"), check.names = FALSE)
effects <- read.csv(file.path(fig_dir, "Source_Data_Figure_3b.csv"), check.names = FALSE)
heterogeneity <- read.csv(file.path(root, "outputs", "results5_heterogeneity_analysis", "heterogeneity_summary.csv"), check.names = FALSE)
summary_row <- heterogeneity[heterogeneity$outcome == "RQ3 capacity penalty change" & heterogeneity$label == "All populations", ][1, ]

blue <- "#356A86"
ochre <- "#B97424"
share_orange <- "#E87812"
green <- "#2E9B3B"
grid_col <- "#E7EAED"
axis_col <- "#505050"

draw_figure <- function() {
  layout(matrix(1:4, nrow = 1), widths = c(0.72, 0.72, 0.72, 1.70))
  par(family = "sans", las = 1, xaxs = "i", yaxs = "i", mgp = c(1.65, 0.40, 0), tcl = -0.18)

  countries <- c("China", "England", "United States")
  for (i in seq_along(countries)) {
    z <- curves[curves$country_name == countries[i], ]
    par(mar = c(3.15, if (i == 1) 4.2 else 0.55, 2.45, 0.35), xpd = FALSE)
    xr <- range(z$ic)
    xt <- pretty(xr, n = 4)
    xt <- xt[xt >= xr[1] & xt <= xr[2]]
    plot(xr, c(0, 1), type = "n", axes = FALSE, xlab = "", ylab = "", bty = "n")
    abline(h = seq(0, 1, 0.25), v = xt, col = grid_col, lwd = 0.55)
    polygon(c(z$ic, rev(z$ic)), c(z$earliest_lcl, rev(z$earliest_ucl)),
            col = adjustcolor(blue, 0.15), border = NA)
    polygon(c(z$ic, rev(z$ic)), c(z$latest_lcl, rev(z$latest_ucl)),
            col = adjustcolor(ochre, 0.15), border = NA)
    lines(z$ic, z$earliest_probability, col = blue, lwd = 1.65)
    lines(z$ic, z$latest_probability, col = ochre, lwd = 1.65)
    axis(1, at = xt, labels = xt, cex.axis = 0.55, col = axis_col, col.axis = "#202020")
    if (i == 1) {
      axis(2, at = seq(0, 1, 0.25), labels = paste0(seq(0, 100, 25), "%"),
           cex.axis = 0.55, col = axis_col, col.axis = "#202020")
      mtext("Functional independence probability", side = 2, line = 2.9, cex = 0.58, las = 0)
      mtext("a", side = 3, adj = -0.20, line = 0.72, font = 2, cex = 1.0)
    }
    box(bty = "l", col = axis_col, lwd = 0.55)
    title(main = countries[i], cex.main = 0.68, font.main = 2, line = 0.45)
    if (i == 2) {
      mtext("Composite intrinsic capacity", side = 1, line = 2.05, cex = 0.62)
      legend("bottomright", inset = c(0.02, 0.018),
             legend = c("Earliest wave", "Latest wave"), col = c(blue, ochre),
             lwd = 1.65, bty = "n", cex = 0.46, seg.len = 1.45)
    }
  }

  z <- effects[order(effects$penalty_change, decreasing = TRUE), ]
  y <- rev(seq_len(nrow(z)))
  cols <- ifelse(z$study == "SHARE", share_orange, "#2477B3")
  xlim <- c(-7, 6)
  ylim <- c(-1.25, 23.05)
  par(mar = c(3.25, 5.45, 3.25, 0.50), xpd = FALSE)
  plot(xlim, ylim, type = "n", axes = FALSE, xlab = "", ylab = "", bty = "n")
  abline(v = seq(-6, 6, 3), col = grid_col, lwd = 0.55)
  abline(v = 0, col = "#5FA7D8", lty = 2, lwd = 0.9)
  segments(z$change_lcl, y, z$change_ucl, y, col = adjustcolor(cols, 0.82), lwd = 1.05)
  points(z$penalty_change, y, pch = 16, col = cols, cex = 0.66)
  axis(1, at = seq(-6, 6, 3), cex.axis = 0.54, col = axis_col, col.axis = "#202020")
  axis(2, at = y, labels = z$country_name, tick = FALSE, cex.axis = 0.45, line = -0.10)
  box(bty = "l", col = axis_col, lwd = 0.55)

  # Reserve a dedicated strip above the population rows for the legend so it
  # never overlays a population confidence interval.
  legend(1.9, 22.85, legend = c("Single-country cohort", "SHARE country"),
         col = c("#2477B3", share_orange), pch = 16, bty = "n", cex = 0.48,
         horiz = FALSE, x.intersp = 0.65)

  # Descriptive random-effects summary is visually separated from the
  # population-specific estimates. The prediction interval is deliberately
  # lighter than the point estimate and confidence interval.
  abline(h = 0.55, col = "#B8D5E8", lwd = 0.65)
  sy <- -0.45
  segments(summary_row$pi_l, sy, summary_row$pi_u, sy,
           col = adjustcolor("#6CA6CE", 0.58), lwd = 1.6)
  segments(summary_row$ci_l, sy, summary_row$ci_u, sy, col = green, lwd = 1.15)
  polygon(c(summary_row$estimate - 0.16, summary_row$estimate,
            summary_row$estimate + 0.16, summary_row$estimate),
          c(sy, sy + 0.16, sy, sy - 0.16), col = green, border = green)
  axis(2, at = sy, labels = "Random-effects mean", tick = FALSE,
       cex.axis = 0.44, line = -0.10)

  mtext("Latest minus earliest change in 10-point IC-associated\nfunctional penalty (percentage points)",
        side = 1, line = 2.05, cex = 0.56)
  mtext("Historical modification of the\nIC–function relationship", side = 3,
        adj = 0, line = 1.15, font = 2, cex = 0.68)
  mtext("Positive values indicate a smaller later-wave functional penalty", side = 3,
        adj = 0, line = 0.48, cex = 0.50)
  mtext("b", side = 3, adj = -0.15, line = 2.35, font = 2, cex = 1.0)
}

pdf(file.path(fig_dir, "Figure_3_historical_stability_IC_function_FINAL.pdf"),
    width = 183 / 25.4, height = 100 / 25.4, family = "Helvetica", useDingbats = FALSE)
draw_figure()
dev.off()

png(file.path(fig_dir, "Figure_3_historical_stability_IC_function_FINAL.png"),
    width = 183 / 25.4, height = 100 / 25.4, units = "in", res = 600,
    type = "cairo", bg = "white")
draw_figure()
dev.off()
