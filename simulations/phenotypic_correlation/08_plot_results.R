plot_results <- function(perf, traj, estimates) {
  dir.create("figures", showWarnings = FALSE)
  methods <- c("prevalence", "holst_ipcw", "dual_cif")
  labels <- c("Recorded prevalence", "Holst IPCW", "Dual CIF")
  colours <- c("#A44522", "#236982", "#426936")
  symbols <- c(16, 17, 15)
  open_plot <- function(name, width, height) {
    grDevices::png(file.path("figures", paste0(name, ".png")), width, height, res = 150,
                   pointsize = 11, bg = "white")
    par(family = "sans", bty = "l", las = 1, col.axis = "#30424B", col.lab = "#24313C",
        mar = c(4, 4.7, 2.5, 1.0))
  }

  open_plot("censoring", 1450, 840)
  regimes <- c("complete","uniform05","uniform20","uniform50","early50","late50")
  e1 <- perf[experiment == "E1"]
  band <- qt(.975, e1$attempts - 1) * e1$mcse_paired_error
  limits <- range(c(e1$paired_error - band, e1$paired_error + band))
  plot(NA, xlim = c(.6, 6.4), ylim = limits + c(-.005, .012), xaxt = "n", xlab = "",
       ylab = "Estimate minus paired complete correlation")
  abline(h = axTicks(2), col = "#E8ECEE")
  abline(h = 0, col = "#52636E", lty = 2)
  axis(1, 1:6, c("Complete", "5% uniform", "20% uniform", "50% uniform", "50% early", "50% late"),
       tick = FALSE)
  for (j in 1:3) {
    z <- e1[method == methods[j]][match(regimes, regime)]
    x <- seq_along(regimes) + (j-2) * .17
    b <- qt(.975, z$attempts-1) * z$mcse_paired_error
    segments(x, z$paired_error-b, x, z$paired_error+b, col = colours[j], lwd = 2)
    points(x, z$paired_error, col = colours[j], pch = symbols[j], cex = 1.25)
  }
  legend("topleft", labels, col = colours, pch = symbols, bty = "n", horiz = TRUE)
  dev.off()

  open_plot("mechanisms", 1550, 820)
  par(mfrow = c(1,3), cex = .9, mar = c(4,4.2,2.4,.6), oma = c(.4,0,0,0))
  models <- c("ltm","cure","frailty")
  titles <- c("Deterministic LTM","Cure-frailty","Pure frailty")
  for (j in 1:3) {
    z <- traj[phenotype == models[j] & generation == 3 & age %in% c(5,10,15,20,30)][order(age)]
    plot(NA, xlim = c(4,31), ylim = c(.045,.65), xlab = "Attained age (years)", ylab = "Correlation",
         main = titles[j], xaxt = "n")
    axis(1, z$age)
    abline(h = axTicks(2), col = "#E8ECEE")
    abline(h = z$theoretical_liability[1], lty = 2, col = "#596D76")
    lines(z$age, z$complete_rp, col = "#192E40", lwd = 2)
    points(z$age, z$complete_rp, col = "#192E40", pch = 1)
    for (m in 1:3) {
      f <- perf[experiment == "E2" & phenotype == models[j] & method == methods[m] & regime == "uniform20"]
      points(f$age + (m-2)*.5, f$mean_rp, col = colours[m], pch = symbols[m])
    }
    if (j == 1) legend("bottomleft", c("ACE liability","Complete", labels),
                       lty = c(2,1,NA,NA,NA), pch = c(NA,1,symbols),
                       col = c("#596D76","#192E40",colours), bty = "n", cex = .85)
  }
  dev.off()

  open_plot("cohorts", 1500, 820)
  par(mfrow = c(1,2), mar = c(5.2,4.5,2.5,.7))
  for (ph in c("ltm","rising_ltm")) {
    z <- perf[experiment == "E3" & phenotype == ph & selection == "explicit" & regime == "uniform20"]
    plot(NA, xlim = c(.7,3.3), ylim = c(.48,.62), xaxt = "n", xlab = "Cohort and administrative horizon",
         ylab = "Mean diagnostic correlation", main = if (ph == "ltm") "Constant susceptibility" else
           "Increasing susceptibility")
    axis(1, 1:3, c("Oldest\n35 years", "Middle\n20 years", "Youngest\n4 years"), tick = FALSE, line = .5)
    abline(h = axTicks(2), col = "#E8ECEE")
    for (m in 1:3) {
      f <- z[method == methods[m]][order(generation)]
      x <- f$generation + (m-2)*.07
      points(x, f$mean_rp, pch = symbols[m], col = colours[m], cex = 1.2)
      if (m == 1) points(f$generation, f$mean_complete_rp, pch = 1, cex = 1.5, lwd = 1.5)
    }
    if (ph == "ltm") legend("bottomleft", c("Complete at attained age", labels),
                            col = c("#192E40", colours), pch = c(1,symbols), bty = "n", cex = .9)
  }
  dev.off()

  open_plot("rare_joint_counts", 1400, 760)
  par(mfrow = c(1,2), mar = c(4.2,4.5,2.5,.8))
  for (a in c(5,20)) {
    z <- estimates[experiment == "rare" & method == "prevalence" & age == a]
    plot(NA, xlim = c(.5,10.5), ylim = c(-.7,max(z$recorded_joint) + 2), xlab = "Replicate",
         ylab = "Joint diagnoses per 10,000", main = paste("Autism and ID at age", a), xaxt = "n")
    axis(1, 1:10)
    abline(h = axTicks(2), col = "#E8ECEE")
    left <- z[regime == "complete"][order(replicate)]
    right <- z[regime == "uniform20"][order(replicate)]
    segments(1:10-.14, left$recorded_joint, 1:10+.14, right$recorded_joint, col = "#60727E")
    points(1:10-.14, left$recorded_joint, pch = 1, cex = 1.15)
    points(1:10+.14, right$recorded_joint, pch = 16, col = colours[1], cex = 1.1)
    if (a == 5) legend("topright", c("Complete", "20% uniform loss"), pch = c(1,16),
                       col = c("#192E40", colours[1]), bty = "n", cex = .85)
  }
  dev.off()
}
