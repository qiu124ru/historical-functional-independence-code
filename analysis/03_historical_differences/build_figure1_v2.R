outdir <- "outputs/manuscript_figures"
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

traj <- read.csv("outputs/rq1_phenomenon_analysis/rq1_standardized_probabilities_and_differences.csv",
                 stringsAsFactors = FALSE)
latest <- read.csv("outputs/rq1_phenomenon_analysis/rq1_latest_vs_earliest_summary.csv",
                   stringsAsFactors = FALSE)
age <- read.csv("outputs/rq1_age_specific_analysis/age_specific_marginal_contrasts.csv",
                stringsAsFactors = FALSE)
tests <- read.csv("outputs/rq1_age_specific_analysis/wave_by_age_omnibus_tests.csv",
                  stringsAsFactors = FALSE)

single <- traj[traj$study != "SHARE", ]
latest <- latest[order(latest$difference), ]
age$population <- as.character(age$population)

# Complete figure source data in a single long file.
src_a <- data.frame(
  panel = "a", unit = traj$unit, study = traj$study,
  population = traj$country_name, wave = traj$wave,
  year = traj$interview_year_median, age = NA_real_,
  estimate_pp = 100 * traj$probability,
  lcl_pp = 100 * traj$probability_lcl,
  ucl_pp = 100 * traj$probability_ucl,
  estimand = "Standardized probability of functional independence",
  stringsAsFactors = FALSE
)
src_b <- data.frame(
  panel = "b", unit = latest$unit, study = latest$study,
  population = latest$country_name, wave = latest$wave,
  year = latest$interview_year_median, age = NA_real_,
  estimate_pp = 100 * latest$difference,
  lcl_pp = 100 * latest$difference_lcl,
  ucl_pp = 100 * latest$difference_ucl,
  estimand = "Latest minus earliest standardized probability difference",
  stringsAsFactors = FALSE
)
src_c <- data.frame(
  panel = "c", unit = age$unit[age$unit %in% c("CHARLS","ELSA","HRS","MHAS")], study = age$study[age$unit %in% c("CHARLS","ELSA","HRS","MHAS")],
  population = age$population[age$unit %in% c("CHARLS","ELSA","HRS","MHAS")], wave = age$latest_wave[age$unit %in% c("CHARLS","ELSA","HRS","MHAS")],
  year = age$latest_year[age$unit %in% c("CHARLS","ELSA","HRS","MHAS")], age = age$age[age$unit %in% c("CHARLS","ELSA","HRS","MHAS")],
  estimate_pp = age$difference_pp[age$unit %in% c("CHARLS","ELSA","HRS","MHAS")],
  lcl_pp = age$difference_lcl_pp[age$unit %in% c("CHARLS","ELSA","HRS","MHAS")],
  ucl_pp = age$difference_ucl_pp[age$unit %in% c("CHARLS","ELSA","HRS","MHAS")],
  estimand = "Age-specific latest minus earliest standardized probability difference",
  stringsAsFactors = FALSE
)
src_s10 <- src_c
src_s10$panel <- "Supplementary Fig. 10"
src_s10 <- rbind(src_s10, data.frame(
  panel = "Supplementary Fig. 10", unit = age$unit[!age$unit %in% c("CHARLS","ELSA","HRS","MHAS")],
  study = age$study[!age$unit %in% c("CHARLS","ELSA","HRS","MHAS")], population = age$population[!age$unit %in% c("CHARLS","ELSA","HRS","MHAS")],
  wave = age$latest_wave[!age$unit %in% c("CHARLS","ELSA","HRS","MHAS")], year = age$latest_year[!age$unit %in% c("CHARLS","ELSA","HRS","MHAS")],
  age = age$age[!age$unit %in% c("CHARLS","ELSA","HRS","MHAS")], estimate_pp = age$difference_pp[!age$unit %in% c("CHARLS","ELSA","HRS","MHAS")],
  lcl_pp = age$difference_lcl_pp[!age$unit %in% c("CHARLS","ELSA","HRS","MHAS")], ucl_pp = age$difference_ucl_pp[!age$unit %in% c("CHARLS","ELSA","HRS","MHAS")],
  estimand = "Age-specific latest minus earliest standardized probability difference", stringsAsFactors = FALSE
))
write.csv(rbind(src_a, src_b, src_c, src_s10),
          file.path(outdir, "Source_Data_Figure_1_V2.csv"), row.names = FALSE)

cohort_col <- c(CHARLS = "#356C8C", ELSA = "#D17C21", HRS = "#3F8C72", MHAS = "#8E5AA5")
display_name <- c(CHARLS = "China", ELSA = "England", HRS = "United States", MHAS = "Mexico")

draw_trajectory <- function(study, show_y = TRUE, panel_label = NULL) {
  z <- single[single$study == study, ]
  z <- z[order(z$interview_year_median, z$wave), ]
  xlim <- range(z$interview_year_median) + c(-0.6, 0.6)
  plot(xlim, c(0.55, 0.97), type = "n", axes = FALSE,
       xlab = "", ylab = "")
  abline(h = seq(0.6, 0.9, 0.1), col = "#E8EAEC", lwd = 0.55)
  polygon(c(z$interview_year_median, rev(z$interview_year_median)),
          c(z$probability_lcl, rev(z$probability_ucl)),
          border = NA, col = adjustcolor(cohort_col[study], alpha.f = 0.13))
  lines(z$interview_year_median, z$probability, col = cohort_col[study], lwd = 1.5)
  points(z$interview_year_median, z$probability, col = cohort_col[study], pch = 16, cex = 0.52)
  axis(1, at = pretty(range(z$interview_year_median), 3), cex.axis = 0.55, tck = -0.025)
  if (show_y) axis(2, at = seq(0.6, 0.9, 0.1), labels = seq(60, 90, 10),
                   cex.axis = 0.55, tck = -0.025)
  box(bty = "l", lwd = 0.55)
  title(display_name[study], adj = 0, cex.main = 0.66, font.main = 2, line = 0.25)
  q <- latest[latest$study == study, ]
  lab <- sprintf("%+.1f pp", 100 * q$difference)
  text(par("usr")[2], par("usr")[4] - 0.02, lab, adj = c(1, 1), cex = 0.54,
       col = "#333333")
  if (!is.null(panel_label)) mtext(panel_label, side = 3, adj = -0.18,
                                  line = 1.05, font = 2, cex = 0.95)
}

draw_contrasts <- function() {
  y <- seq_len(nrow(latest))
  plot(latest$difference * 100, y, type = "n", axes = FALSE,
       xlim = c(-12, 22),
       ylim = c(0.4, nrow(latest) + 0.6), xlab = "", ylab = "")
  abline(v = 0, col = "#777777", lty = 2, lwd = 0.65)
  segments(latest$difference_lcl * 100, y, latest$difference_ucl * 100, y,
           col = "#7A838B", lwd = 0.85)
  pcol <- ifelse(latest$difference_lcl > 0, "#356C8C",
                 ifelse(latest$difference_ucl < 0, "#B47A3C", "#9AA0A5"))
  pch <- ifelse(latest$study == "SHARE", 16, 15)
  points(latest$difference * 100, y, pch = pch, col = pcol, cex = 0.55)
  axis(1, at = seq(-10, 20, 5), cex.axis = 0.55, tck = -0.025)
  axis(2, at = y, labels = latest$country_name, tick = FALSE,
       las = 1, cex.axis = 0.62, padj = 0.2)
  box(bty = "l", lwd = 0.55)
  mtext("Latest minus earliest (percentage points)", side = 1, line = 1.8, cex = 0.58)
  mtext("b", side = 3, adj = -0.18, line = 1.55, font = 2, cex = 0.95)
  mtext("Latest-versus-earliest contrasts", side = 3, adj = 0,
        line = 0.70, font = 2, cex = 0.62)
  mtext("across 22 populations", side = 3, adj = 0,
        line = -0.05, font = 2, cex = 0.62)
}

draw_heatmap <- function(show_panel = FALSE) {
  units <- latest$unit
  mat <- sapply(units, function(u) age$difference_pp[age$unit == u])
  mat <- t(mat)
  rownames(mat) <- latest$country_name
  cap <- 15
  cols <- colorRampPalette(c("#A66F38", "#E4C8AB", "#F7F7F7", "#C7DDEB", "#2E6689"))(201)
  clipped <- mat
  clipped[clipped < -cap] <- -cap
  clipped[clipped > cap] <- cap
  image(60:89, seq_along(units), t(clipped),
        col = cols, zlim = c(-cap, cap), axes = FALSE, xlab = "", ylab = "")
  axis(1, at = c(60, 65, 70, 75, 80, 85, 89), cex.axis = 0.55, tck = -0.025)
  axis(2, at = seq_along(units), labels = rownames(mat), tick = FALSE,
       las = 1, cex.axis = 0.47, padj = 0.2)
  box(col = "#555555", lwd = 0.55)
  mtext("Age, years", side = 1, line = 1.8, cex = 0.58)
  if (show_panel) mtext("c", side = 3, adj = -0.18, line = 1.05, font = 2, cex = 0.95)
  mtext("Age-specific later-wave differences across 22 populations", side = 3, adj = 0,
        line = 0.35, font = 2, cex = 0.70)
}

draw_age_panel <- function(study, show_y = TRUE, panel_label = NULL, ylim = c(-20, 30)) {
  z <- age[age$unit == study, ][order(age$age[age$unit == study]), ]
  plot(z$age, z$difference_pp, type = "n", axes = FALSE, ylim = ylim,
       xlim = c(60, 89), xlab = "", ylab = "")
  abline(h = seq(-20, 30, 10), col = "#E8EAEC", lwd = 0.55)
  polygon(c(z$age, rev(z$age)), c(z$difference_lcl_pp, rev(z$difference_ucl_pp)),
          border = NA, col = adjustcolor(cohort_col[study], alpha.f = 0.16))
  abline(h = 0, col = "#777777", lty = 2, lwd = 0.65)
  lines(z$age, z$difference_pp, col = cohort_col[study], lwd = 1.5)
  points(z$age, z$difference_pp, col = cohort_col[study], pch = 16, cex = 0.38)
  axis(1, at = c(60, 70, 80, 89), cex.axis = 0.52, tck = -0.025)
  if (show_y) axis(2, at = seq(-20, 30, 10), labels = seq(-20, 30, 10), cex.axis = 0.52, tck = -0.025)
  box(bty = "l", lwd = 0.55)
  title(display_name[study], adj = 0, cex.main = 0.64, font.main = 2, line = 0.25)
  if (!is.null(panel_label)) mtext(panel_label, side = 3, adj = -0.18, line = 1.05, font = 2, cex = 0.95)
}

draw_age_curves <- function() {
  layout(matrix(1:4, nrow = 2, byrow = TRUE))
  par(family = "sans", las = 1, mgp = c(1.7, 0.42, 0), tcl = -0.2,
      mar = c(2.8, 4.0, 1.6, 0.5))
  draw_age_panel("CHARLS", TRUE, "c")
  par(mar = c(2.8, 2.0, 1.6, 0.5)); draw_age_panel("ELSA", FALSE)
  par(mar = c(2.8, 4.0, 2.0, 0.5)); draw_age_panel("HRS", TRUE)
  par(mar = c(2.8, 2.0, 2.0, 0.5)); draw_age_panel("MHAS", FALSE)
  mtext("Age-specific latest-minus-earliest difference (percentage points)", side = 1, outer = TRUE, line = 0.1, cex = 0.60)
}

draw_main <- function() {
  layout(matrix(c(1, 2, 5, 5,
                  3, 4, 5, 5,
                  6, 6, 7, 7,
                  8, 8, 9, 9), nrow = 4, byrow = TRUE),
         widths = c(1.10, 1.10, 0.90, 0.90), heights = c(1, 1, 1, 1))
  par(family = "sans", las = 1, mgp = c(1.7, 0.42, 0), tcl = -0.2,
      mar = c(2.8, 4.0, 1.6, 0.5))
  draw_trajectory("CHARLS", TRUE, "a")
  par(mar = c(2.8, 2.0, 1.6, 0.5)); draw_trajectory("ELSA", FALSE)
  par(mar = c(2.8, 4.0, 1.6, 0.5)); draw_trajectory("HRS", TRUE)
  par(mar = c(2.8, 2.0, 1.6, 0.5)); draw_trajectory("MHAS", FALSE)
  par(mar = c(3.0, 5.9, 2.2, 0.7)); draw_contrasts()
  par(mar = c(2.4, 4.0, 1.6, 0.5)); draw_age_panel("CHARLS", TRUE, "c")
  par(mar = c(2.4, 2.0, 1.6, 0.5)); draw_age_panel("ELSA", FALSE)
  par(mar = c(3.0, 4.0, 1.6, 0.5)); draw_age_panel("HRS", TRUE)
  par(mar = c(3.0, 2.0, 1.6, 0.5)); draw_age_panel("MHAS", FALSE)
  par(fig = c(0, 1, 0, 1), new = TRUE, mar = c(0, 0, 0, 0), xpd = NA)
  plot.new()
  text(0.012, 0.76, "Standardized functional independence (%)", srt = 90, cex = 0.62)
  text(0.012, 0.25, "Latest minus earliest difference (percentage points)", srt = 90, cex = 0.62)
  text(0.50, 0.008, "Age (years)", cex = 0.62)
}

png(file.path(outdir, "Figure_1_V2_historical_functional_independence.png"),
    width = 183, height = 170, units = "mm", res = 600, type = "cairo")
par(oma = c(1.2, 0.8, 0.1, 0.1)); draw_main(); dev.off()
cairo_pdf(file.path(outdir, "Figure_1_V2_historical_functional_independence.pdf"),
          width = 183 / 25.4, height = 170 / 25.4, family = "sans")
par(oma = c(1.2, 0.8, 0.1, 0.1)); draw_main(); dev.off()

# Supplementary Fig. 9: population-specific curves split across two readable pages.
test_q <- setNames(tests$q_bh, tests$unit)
draw_supp <- function(units_to_plot) {
  par(mfrow = c(3, 4), family = "sans", las = 1,
      mar = c(2.2, 2.5, 1.55, 0.45), oma = c(1.1, 2.8, 0.2, 0.2),
      mgp = c(1.25, 0.32, 0), tcl = -0.16)
  for (u in units_to_plot) {
    z <- age[age$unit == u, ]
    ylim <- range(c(z$difference_lcl_pp, z$difference_ucl_pp, 0), finite = TRUE)
    pad <- max(diff(ylim) * 0.05, 0.4); ylim <- ylim + c(-pad, pad)
    plot(z$age, z$difference_pp, type = "n", axes = FALSE,
         xlab = "", ylab = "", ylim = ylim)
    polygon(c(z$age, rev(z$age)),
            c(z$difference_lcl_pp, rev(z$difference_ucl_pp)),
            col = "#C9DDEB", border = NA)
    abline(h = 0, col = "#777777", lty = 2, lwd = 0.5)
    lines(z$age, z$difference_pp, col = "#2F6689", lwd = 1.0)
    axis(1, at = c(60, 70, 80, 89), cex.axis = 0.43)
    axis(2, at = pretty(ylim, 3), cex.axis = 0.40)
    box(bty = "l", lwd = 0.45)
    title(sprintf("%s  q=%.3f", z$population[1], test_q[u]),
          adj = 0, cex.main = 0.48, font.main = 2, line = 0.15)
  }
  if (length(units_to_plot) < 12) plot.new()
  mtext("Age, years", side = 1, outer = TRUE, line = 0.15, cex = 0.58)
}

u1 <- latest$unit[1:11]; u2 <- latest$unit[12:22]
for (part in c("9a", "9b")) {
  uu <- if (part == "9a") u1 else u2
  png(file.path(outdir, sprintf("Supplementary_Figure_%s_V2_age_specific_curves.png", part)),
      width = 183, height = 150, units = "mm", res = 600, type = "cairo")
  draw_supp(uu); dev.off()
  cairo_pdf(file.path(outdir, sprintf("Supplementary_Figure_%s_V2_age_specific_curves.pdf", part)),
            width = 183 / 25.4, height = 150 / 25.4, family = "sans")
  draw_supp(uu); dev.off()
}

# Supplementary Fig. 10: complete 22-population by age surface.
png(file.path(outdir, "Supplementary_Figure_10_V2_age_surface_heatmap.png"),
    width = 183, height = 145, units = "mm", res = 600, type = "cairo")
layout(matrix(c(1,2), nrow=2), heights=c(8.2,1.8))
par(mar = c(2.8, 5.2, 1.8, 0.7), family = "sans", las = 1, mgp = c(1.7, 0.42, 0), tcl = -0.2)
draw_heatmap(FALSE)
par(mar = c(3.3, 8.0, 0.2, 8.0))
cols_cb <- colorRampPalette(c("#A66F38", "#E4C8AB", "#F7F7F7", "#C7DDEB", "#2E6689"))(201)
cbx <- seq(-15,15,length.out=201)
image(cbx, c(0,1), matrix(rep(cbx, 2), nrow=201, ncol=2), col=cols_cb,
      axes=FALSE, xlab="", ylab="")
axis(1, at=seq(-15,15,5), labels=c("-15","-10","-5","0","+5","+10","+15"), cex.axis=0.60, tck=-0.18)
mtext("Latest minus earliest difference (percentage points)", side=1, line=2.0, cex=0.62)
box(lwd=0.45); dev.off()
cairo_pdf(file.path(outdir, "Supplementary_Figure_10_V2_age_surface_heatmap.pdf"),
          width = 183 / 25.4, height = 145 / 25.4, family = "sans")
layout(matrix(c(1,2), nrow=2), heights=c(8.2,1.8))
par(mar = c(2.8, 5.2, 1.8, 0.7), family = "sans", las = 1, mgp = c(1.7, 0.42, 0), tcl = -0.2)
draw_heatmap(FALSE)
par(mar = c(3.3, 8.0, 0.2, 8.0))
image(cbx, c(0,1), matrix(rep(cbx, 2), nrow=201, ncol=2), col=cols_cb,
      axes=FALSE, xlab="", ylab="")
axis(1, at=seq(-15,15,5), labels=c("-15","-10","-5","0","+5","+10","+15"), cex.axis=0.60, tck=-0.18)
mtext("Latest minus earliest difference (percentage points)", side=1, line=2.0, cex=0.62)
box(lwd=0.45); dev.off()

cat("Wrote Figure 1 V2, Supplementary Figures 9a-9b and 10 V2 and Source Data\n")
