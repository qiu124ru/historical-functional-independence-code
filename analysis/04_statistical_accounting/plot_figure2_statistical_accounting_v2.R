#!/usr/bin/env Rscript
root <- normalizePath(".")
out <- file.path(root, "outputs", "manuscript_figures")
dir.create(out, recursive = TRUE, showWarnings = FALSE)

ic <- read.csv(file.path(root, "outputs", "rq2_ic_standardization_analysis", "rq2_primary_latest_vs_earliest.csv"), stringsAsFactors = FALSE)
domains <- read.csv(file.path(root, "outputs", "rq2_domain_accounting_analysis", "domain_accounting_paired_shifts.csv"), stringsAsFactors = FALSE)
social <- read.csv(file.path(root, "outputs", "results7_social_composition_analysis", "results7_model_contrasts.csv"), stringsAsFactors = FALSE)

m0 <- social[social$model == "M0 age and sex", ]
m3 <- social[social$model == "M3 education and partner", ]
ord <- m0$country_name[order(m0$difference, decreasing = TRUE)]
y <- setNames(rev(seq_along(ord)), ord)

domain_models <- c("cognition", "psychological", "sensory", "locomotion", "vitality", "all_five")
domain_labels <- c("Cognition", "Psychological", "Sensory", "Locomotion", "Vitality", "All five")
heat <- matrix(NA_real_, nrow = length(ord), ncol = length(domain_models), dimnames = list(ord, domain_models))
for (i in seq_len(nrow(domains))) heat[domains$country_name[i], domains$model[i]] <- 100 * domains$shift_adjusted_minus_base[i]

ochre <- "#B87825"
blue <- "#2B7DA8"
grey <- "#A6A6A6"
dark <- "#202020"
grid <- "#E7E9EC"
na_col <- "#EFEFEF"
limit <- 4
palette <- colorRampPalette(c("#A95E08", "#EDB86F", "#FFFFFF", "#B9DDF0", "#176DA4"))(245)
colour_for <- function(x) {
  ifelse(is.na(x), na_col, palette[round((pmax(-limit, pmin(limit, x)) + limit) / (2 * limit) * (length(palette) - 1)) + 1])
}

draw_dumbbell <- function(base, adjusted, panel, title, xlim = c(-12, 20), show_na = FALSE) {
  par(mar = c(5.3, 1.0, 4.4, 1.0), family = "sans", xpd = FALSE)
  plot(xlim, c(0.5, length(ord) + 0.5), type = "n", axes = FALSE, xlab = "", ylab = "", bty = "n")
  abline(v = 0, lty = 2, lwd = 0.8, col = "#8C8C8C")
  abline(h = seq_along(ord), lwd = 0.35, col = grid)
  for (pop in ord) {
    b <- base[base$country_name == pop, , drop = FALSE]
    a <- adjusted[adjusted$country_name == pop, , drop = FALSE]
    if (nrow(b) == 0 || nrow(a) == 0) {
      if (show_na && pop == "Mexico") {
        yy <- y[[pop]]
        text(0.8, yy, "NA", cex = 0.62, font = 2, col = "#AAAAAA")
      }
      next
    }
    yy <- y[[pop]]
    bv <- 100 * b$difference; av <- 100 * a$difference
    bl <- 100 * b$lcl; bu <- 100 * b$ucl; al <- 100 * a$lcl; au <- 100 * a$ucl
    shift_col <- if (av < bv) ochre else blue
    segments(bl, yy - 0.12, bu, yy - 0.12, col = "#D0D0D0", lwd = 0.52)
    segments(al, yy + 0.12, au, yy + 0.12, col = shift_col, lwd = 0.68)
    arrows(bv, yy, av, yy, length = 0.048, angle = 24, code = 2, col = shift_col, lwd = 1.28)
    points(bv, yy, pch = 21, bg = "white", col = "#707070", cex = 0.84, lwd = 0.92)
    points(av, yy, pch = 16, col = shift_col, cex = 0.84)
  }
  x_ticks <- c(-10, -5, 0, 5, 10, 15, 20)
  axis(1, at = x_ticks, labels = x_ticks, cex.axis = 0.72, tck = -0.018)
  mtext("Latest − earliest difference (percentage points)", side = 1, line = 3.1, cex = 0.72)
  par(xpd = NA)
  title(main = title, adj = 0, line = 1.1, cex.main = 0.92, font.main = 2)
  mtext(panel, side = 3, adj = -0.08, line = 2.45, font = 2, cex = 1.18)
  legend("topright", inset = c(-0.01, -0.005), legend = c("Base", "Standardized"),
         pch = c(21, 16), pt.bg = c("white", dark), col = c("#6F6F6F", dark),
         pt.cex = 0.84, cex = 0.62, bty = "n", horiz = TRUE, x.intersp = 0.65)
}

draw_heatmap <- function() {
  xpos <- c(1, 2, 3, 4, 5, 6.18)
  par(mar = c(8.1, 8.2, 5.0, 0.7), family = "sans", xpd = FALSE)
  plot(c(0.5, 6.68), c(0.5, length(ord) + 0.5), type = "n", axes = FALSE, xlab = "", ylab = "", bty = "n")
  for (r in seq_along(ord)) {
    yy <- y[[ord[r]]]
    if (ord[r] == "Mexico") {
      rect(0.5, yy - 0.5, 5.5, yy + 0.5, col = "#D6D6D6", border = "white", lwd = 0.7)
      rect(5.68, yy - 0.5, 6.68, yy + 0.5, col = "#D6D6D6", border = "white", lwd = 0.7)
      text(3, yy, "Not available (no comparable intrinsic-capacity data)", cex = 0.43, col = dark)
    } else {
      for (c in seq_along(domain_models)) {
        rect(xpos[c] - 0.5, yy - 0.5, xpos[c] + 0.5, yy + 0.5,
             col = colour_for(heat[ord[r], c]), border = "white", lwd = 0.7)
      }
    }
  }
  segments(5.59, 0.35, 5.59, length(ord) + 1.75, col = "#555555", lwd = 0.8)
  axis(2, at = unname(y[ord]), labels = ord, las = 1, tick = FALSE, cex.axis = 0.67, line = -0.25)
  par(xpd = NA)
  display_labels <- c("Cognition", "Psychological\ncapacity", "Sensory", "Locomotion", "Vitality", "All five")
  for (c in seq_along(display_labels)) {
    text(xpos[c], -0.05, display_labels[c], cex = 0.53, font = if (c == 6) 2 else 1)
  }
  segments(0.55, length(ord) + 0.92, 5.48, length(ord) + 0.92, col = "#555555", lwd = 0.55)
  text(3, length(ord) + 1.22, "Single domains", cex = 0.62, col = dark)
  text(6.18, length(ord) + 1.22, "Joint", cex = 0.62, col = dark, font = 2)
  title(main = "Domain-specific statistical accounting", adj = 0, line = 1.25, cex.main = 0.92, font.main = 2)
  mtext("b", side = 3, adj = -0.15, line = 2.45, font = 2, cex = 1.18)
}

draw_colourbar <- function() {
  par(mar = c(3.0, 0.2, 0.1, 0.2), family = "sans", xpd = FALSE)
  z <- matrix(seq_along(palette), nrow = 1)
  image(seq(-limit, limit, length.out = length(palette)), 1, t(z), col = palette,
        axes = FALSE, xlab = "", ylab = "", useRaster = TRUE)
  abline(v = 0, col = "#454545", lwd = 1.05)
  ticks <- seq(-4, 4, by = 1)
  axis(1, at = ticks, labels = ifelse(ticks == 0, "", ticks), cex.axis = 0.62, tck = -0.14)
  axis(1, at = 0, labels = "0", cex.axis = 0.64, font.axis = 2, tck = -0.17)
  mtext("Change in historical contrast after standardization (percentage points)", side = 1, line = 2.25, cex = 0.64)
}

draw_all <- function() {
  par(oma = c(0, 0, 0, 0), bg = "white")
  par(fig = c(0.020, 0.265, 0.12, 0.96), new = FALSE)
  ic_base <- data.frame(country_name = ic$country_name, difference = ic$base_difference,
                        lcl = ic$base_lcl, ucl = ic$base_ucl)
  ic_adj <- data.frame(country_name = ic$country_name, difference = ic$adjusted_difference,
                       lcl = ic$adjusted_lcl, ucl = ic$adjusted_ucl)
  draw_dumbbell(ic_base, ic_adj, "a", "Joint IC accounting", xlim = c(-12, 20), show_na = TRUE)

  par(fig = c(0.285, 0.720, 0.12, 0.96), new = TRUE)
  draw_heatmap()
  par(fig = c(0.365, 0.675, 0.020, 0.105), new = TRUE)
  draw_colourbar()

  par(fig = c(0.740, 0.985, 0.12, 0.96), new = TRUE)
  draw_dumbbell(m0, m3, "c", "Social-composition accounting", xlim = c(-12, 20))
}

png(file.path(out, "Figure_2_V2_statistical_accounting.png"), width = 5400, height = 3400, res = 400, type = "cairo", bg = "white")
draw_all(); dev.off()
pdf(file.path(out, "Figure_2_V2_statistical_accounting.pdf"), width = 13.5, height = 8.5, family = "Helvetica", useDingbats = FALSE)
draw_all(); dev.off()

source_a <- data.frame(panel = "a", population = ic$country_name, measure = "joint_IC",
                       base = 100 * ic$base_difference, base_lcl = 100 * ic$base_lcl, base_ucl = 100 * ic$base_ucl,
                       standardized = 100 * ic$adjusted_difference, standardized_lcl = 100 * ic$adjusted_lcl,
                       standardized_ucl = 100 * ic$adjusted_ucl,
                       change_adjusted_minus_base = 100 * (ic$adjusted_difference - ic$base_difference))
source_b <- data.frame(panel = "b", population = rep(ord, each = length(domain_models)),
                       measure = rep(domain_models, times = length(ord)),
                       base = NA_real_, base_lcl = NA_real_, base_ucl = NA_real_,
                       standardized = NA_real_, standardized_lcl = NA_real_, standardized_ucl = NA_real_,
                       change_adjusted_minus_base = as.vector(t(heat)))
source_c <- data.frame(panel = "c", population = m0$country_name, measure = "education_partner",
                       base = 100 * m0$difference, base_lcl = 100 * m0$lcl, base_ucl = 100 * m0$ucl,
                       standardized = 100 * m3$difference, standardized_lcl = 100 * m3$lcl,
                       standardized_ucl = 100 * m3$ucl,
                       change_adjusted_minus_base = 100 * (m3$difference - m0$difference))
write.csv(rbind(source_a, source_b, source_c), file.path(out, "Source_Data_Figure_2_V2.csv"), row.names = FALSE)
