# ==============================================================================
# make_figures.R (v1.0.0)
#
# Draws Figures 3 to 5 of the article from the estimation outputs of
# did_medical_expenditure_pipeline.R, each as PDF (vector, fonts embedded) and
# PNG (600 dpi), at a width of 190 mm. Nothing is re-estimated, so it runs in
# seconds. Figure 1 (location map) and Figure 2 (sample flow chart) are drawn
# separately; the numbers in Figure 2 are in output/figure2_sample_flow.csv.
#
#   report/figure3_placebo_distribution         Figure 3: estimates for Toyono against the pseudo-district placebo distribution
#                                               (a) total (b) non-inpatient medical expenditure (c) outpatient visit days (d) daily steps
#   report/figure4_event_study_expenditure      Figure 4: event study of (a) total and (b) non-inpatient medical expenditure
#   report/figure5_behavioral_outcomes          Figure 5: (a) daily steps (b) self-monitoring (c) outpatient visit days (event studies)
#                                               (d) share with a check-up result recorded in the app, by fiscal year
#
# Usage: run_all() calls make_figures() as its last step. To redraw only:
#   source("make_figures.R", encoding = "UTF-8"); make_figures("output", "report")
#   make_figures("output", "report", show_service_dates = TRUE) adds dotted lines for the first
#   resident-facing activities (December 2021) and the national grant (June 2022) to the event studies.
# Required package: data.table (plots use base graphics).
# ==============================================================================
suppressPackageStartupMessages(library(data.table))

make_figures <- function(dir_out = "output", dir_rep = "report", show_service_dates = FALSE) {
  dir.create(dir_rep, showWarnings = FALSE)
  rd <- function(f) fread(file.path(dir_out, f), encoding = "UTF-8")
  S <- rd("did_summary.csv"); PD <- rd("placebo_distribution.csv"); FY <- rd("checkup_by_fy.csv"); E <- rd("event_study.csv")

  INK <- "#222222"; AX <- "#666666"; GREY <- "#888888"; MARK <- "#1F4E79"; BAND <- "#7BA7CC"; BAR <- "#BDBDBD"; GRID <- "#E6E6E6"
  WIDTH <- 7.48                                                  # 190 mm
  minus <- function(s) gsub("-", "\u2212", s, fixed = TRUE)      # true minus sign
  num   <- function(v, d = 0) minus(formatC(v, format = "f", digits = d, big.mark = ","))
  SERV <- 3; GRANT <- 9                                          # December 2021 and June 2022: 3 and 9 months after September 2021

  # The same drawing function is sent to a PDF and a PNG device
  save_fig <- function(name, width, height, draw, pointsize = 8) {
    f <- file.path(dir_rep, name); cairo <- isTRUE(capabilities("cairo"))
    if (cairo) grDevices::cairo_pdf(paste0(f, ".pdf"), width = width, height = height, pointsize = pointsize)
    else       grDevices::pdf(paste0(f, ".pdf"), width = width, height = height, pointsize = pointsize)
    tryCatch(draw(), finally = dev.off())
    if (cairo) png(paste0(f, ".png"), width = width, height = height, units = "in", res = 600, pointsize = pointsize, type = "cairo")
    else       png(paste0(f, ".png"), width = width, height = height, units = "in", res = 600, pointsize = pointsize)
    tryCatch(draw(), finally = dev.off())
    cat("saved:", paste0(name, ".pdf / .png"), "\n")
  }
  head_panel <- function(letter, title) mtext(sprintf("(%s)  %s", letter, title), side = 3, adj = 0, line = 0.5, col = INK, font = 2, cex = par("cex") * 1.06)
  axis_x <- function(at, labels = at, ...) axis(1, at = at, labels = labels, col = AX, col.axis = AX, lwd = 0.7, ...)
  axis_y <- function(at, labels) axis(2, at = at, labels = labels, las = 1, col = AX, col.axis = AX, lwd = 0.7)
  boxed <- function(x, y, s, adj, cex = 0.85) {                  # text on a white box, so that it stays legible over a vertical line
    w <- strwidth(s, cex = cex); h <- strheight(s, cex = cex); x0 <- x - adj * w
    rect(x0 - 0.3, y - h - 0.25 * strheight("M", cex = cex), x0 + w + 0.3, y + 0.25 * strheight("M", cex = cex), col = "white", border = NA); text(x0, y, s, adj = c(0, 1), cex = cex, col = INK)
  }

  # ---------------------------------------------------------------------------- one event-study panel
  #   Points: Toyono minus the weighted controls, relative to the reference bin (March-August 2021).
  #   Bars: 95% CIs from standard errors clustered by person; they reflect person-level sampling error only
  #   and are narrower than the placebo-based intervals of Tables 3 and 4. The x position is the middle of
  #   each six-month bin. Dashed line: policy onset (September 2021).
  ev_panel <- function(part_, y, letter, title, ylab, d = 0, label = FALSE, ticks = seq(-42, 42, 12), ptop = FALSE) {
    e <- E[part == part_ & outcome == y][order(k)]; x <- e$k * 6 + 3; lo <- e$beta - 1.96 * e$se; hi <- e$beta + 1.96 * e$se
    rg <- range(c(lo, hi)); yl <- c(rg[1] - 0.20 * diff(rg), rg[2] + 0.24 * diff(rg))
    plot(NA, xlim = c(-45, 45), ylim = yl, axes = FALSE, xlab = "", ylab = "", xaxs = "i", yaxs = "i")
    at <- pretty(yl, n = 5); at <- at[at > yl[1] & at < yl[2]]; segments(-45, at, 45, at, col = GRID, lwd = 0.6)
    segments(-45, 0, 45, 0, col = GREY, lwd = 0.7); abline(v = 0, col = INK, lwd = 0.8, lty = 2)
    if (show_service_dates) abline(v = c(SERV, GRANT), col = GREY, lwd = 0.7, lty = 3)
    i <- e$se > 0; arrows(x[i], lo[i], x[i], hi[i], angle = 90, code = 3, length = 0.022, col = BAND, lwd = 1.3)
    lines(x, e$beta, col = MARK, lwd = 1); points(x, e$beta, pch = 16, col = MARK, cex = 0.95)
    axis_x(ticks, minus(as.character(ticks))); axis(1, at = seq(-42, 42, 6), labels = FALSE, tcl = -0.15, col = AX, lwd = 0.7); axis_y(at, num(at, d)); head_panel(letter, title)
    mtext("Months from September 2021", side = 1, line = 1.9, col = INK, cex = par("cex")); mtext(ylab, side = 2, line = 3.5, col = INK, cex = par("cex"))
    pt <- sprintf(if (ptop) "Pre-trend\np = %.2f" else "Pre-trend p = %.2f", e$pretrend_p[1]); u <- par("usr")
    text(u[1] + 0.03 * (u[2] - u[1]), if (ptop) u[4] - 0.04 * (u[4] - u[3]) else u[3] + 0.04 * (u[4] - u[3]), pt, adj = c(0, if (ptop) 1 else 0), col = AX, cex = 0.9)
    if (label) { top <- u[4] - 0.015 * (u[4] - u[3]); step <- 0.08 * (u[4] - u[3])
      if (show_service_dates) { boxed(-1.5, top, "Project start\nSep 2021", 1); boxed(GRANT + 1.5, top, "National grant, Jun 2022", 0); boxed(SERV + 1.5, top - step, "Services begin, Dec 2021", 0) }
      else boxed(1.5, top, "Project start, Sep 2021", 0) }
    box(bty = "l", col = AX, lwd = 0.7)
  }
  YL <- function(unit) sprintf("Toyono minus controls (%s)", unit)

  # ---------------------------------------------------------------------------- one placebo-distribution panel
  #   Grey bars: estimates obtained when as many persons as in the Toyono group are drawn from a pseudo-district
  #   of the control municipalities and treated as a placebo exposure group. Blue line: the estimate for Toyono,
  #   labeled with the placebo p-value (dist_p in did_summary.csv).
  hist_panel <- function(part_, y, letter, title, unit, d = 0, ylab = TRUE) {
    pl <- PD[part == part_ & outcome == y, placebo]; r <- S[part == part_ & outcome == y]; est <- r$drdid
    h <- hist(pl, breaks = seq(min(pl), max(pl), length.out = 41), plot = FALSE); top <- max(h$counts) * 1.05; m <- max(abs(pl), abs(est)) * 1.08
    plot(NA, xlim = c(-m, m), ylim = c(0, top * 1.22), axes = FALSE, xlab = "", ylab = "", xaxs = "i", yaxs = "i")
    aty <- pretty(c(0, top), n = 5); aty <- aty[aty <= top * 1.22]; segments(-m, aty, m, aty, col = GRID, lwd = 0.6)
    rect(h$breaks[-length(h$breaks)], 0, h$breaks[-1], h$counts, col = BAR, border = "white", lwd = 0.4)
    segments(est, 0, est, top * 1.02, col = MARK, lwd = 1.8, lend = 1)
    left <- est < 0; lab <- sprintf("Toyono %s\np = %.3f", if (est > 0) paste0("+", num(est, d)) else num(est, d), r$dist_p)
    text(est, top * 1.05, lab, adj = c(if (left) 0 else 1, 0), col = MARK, font = 2, cex = 0.95)
    u <- par("usr"); text(if (left) u[2] - 0.02 * (u[2] - u[1]) else u[1] + 0.02 * (u[2] - u[1]), u[4] * 0.97, sprintf("%d pseudo-districts\n%s placebo draws", r$n_districts, format(length(pl), big.mark = ",")), adj = c(if (left) 1 else 0, 1), col = AX, cex = 0.88)
    atx <- pretty(c(-m, m), n = 5); atx <- atx[abs(atx) <= 0.93 * m]; axis_x(atx, num(atx, d)); axis_y(aty, format(aty, big.mark = ",")); head_panel(letter, title)
    mtext(sprintf("Placebo estimate (%s)", unit), side = 1, line = 1.9, col = INK, cex = par("cex")); if (ylab) mtext("Placebo draws", side = 2, line = 3.0, col = INK, cex = par("cex"))
    box(bty = "l", col = AX, lwd = 0.7)
  }

  # ---------------------------------------------------------------------------- Figure 3: placebo distributions
  save_fig("figure3_placebo_distribution", WIDTH, 4.6, function() {
    par(mfrow = c(2, 2), mar = c(3.3, 4.4, 2.0, 0.8), mgp = c(2, 0.5, 0), tcl = -0.3, cex = 1)
    hist_panel("expenditure", "total_expenditure", "a", "Total medical expenditure", "JPY per person-month")
    hist_panel("expenditure", "noninpatient_expenditure", "b", "Non-inpatient medical expenditure", "JPY per person-month", ylab = FALSE)
    hist_panel("expenditure", "outpatient_days", "c", "Outpatient visit days", "days per month", d = 2)
    hist_panel("steps", "daily_steps", "d", "Daily steps", "steps per day", ylab = FALSE)
  })

  # ---------------------------------------------------------------------------- Figure 4: event study of medical expenditure
  save_fig("figure4_event_study_expenditure", WIDTH, 3.0, function() {
    par(mfrow = c(1, 2), mar = c(3.1, 4.9, 2.0, 0.8), mgp = c(2, 0.5, 0), tcl = -0.3, cex = 1)
    ev_panel("expenditure", "total_expenditure", "a", "Total medical expenditure", YL("JPY per person-month"), label = TRUE)
    ev_panel("expenditure", "noninpatient_expenditure", "b", "Non-inpatient medical expenditure", YL("JPY per person-month"), label = !show_service_dates)
  })

  # ---------------------------------------------------------------------------- Figure 5: behavioral outcomes
  save_fig("figure5_behavioral_outcomes", WIDTH, 5.2, function() {
    par(mfrow = c(2, 2), mar = c(3.1, 4.8, 2.0, 0.8), mgp = c(2, 0.5, 0), tcl = -0.3, cex = 1)
    T3 <- seq(-36, 36, 12)
    ev_panel("steps", "daily_steps", "a", "Daily steps", YL("steps per day"), ticks = T3, ptop = TRUE)
    ev_panel("self_monitoring", "self_monitoring_days", "b", "Self-monitoring", YL("days per month"), d = 1, ticks = T3, ptop = TRUE)
    ev_panel("expenditure", "outpatient_days", "c", "Outpatient visit days", YL("days per month"), d = 1, ticks = T3, ptop = TRUE)
    # (d) Share with a check-up result recorded in the app, by fiscal year. FY2021 contains policy onset
    #     and is not used in the estimate (grey band)
    par(mar = c(3.1, 4.8, 2.0, 0.8)); plot(NA, xlim = c(2019.6, 2024.4), ylim = c(0, 40), axes = FALSE, xlab = "", ylab = "", xaxs = "i", yaxs = "i")
    rect(2020.5, 0, 2021.5, 40, col = "#EEEEEE", border = NA); segments(2019.6, seq(5, 35, 5), 2024.4, seq(5, 35, 5), col = GRID, lwd = 0.6)
    lines(FY$fy, 100 * FY$controls_w, col = GREY, lwd = 1.2); points(FY$fy, 100 * FY$controls_w, pch = 21, bg = "white", col = GREY, cex = 1.05, lwd = 1.2)
    lines(FY$fy, 100 * FY$toyono, col = MARK, lwd = 1.2); points(FY$fy, 100 * FY$toyono, pch = 16, col = MARK, cex = 1.05)
    text(2021, 39, "FY2021\nnot used", adj = c(0.5, 1), col = AX, cex = 0.85)
    axis_x(FY$fy, sprintf("'%02d", FY$fy %% 100)); axis_y(seq(0, 40, 10), seq(0, 40, 10)); head_panel("d", "Check-up record")
    mtext("Fiscal year", side = 1, line = 1.9, col = INK, cex = par("cex")); mtext("Members with a record (%)", side = 2, line = 2.9, col = INK, cex = par("cex"))
    legend("bottomright", legend = c("Toyono", "Controls, weighted"), col = c(MARK, GREY), lty = 1, lwd = 1.2, pch = c(16, 21), pt.bg = c(MARK, "white"), bty = "n", cex = 0.85, text.col = INK, inset = c(0, 0.01))
    box(bty = "l", col = AX, lwd = 0.7)
  })
  cat("figures ->", dir_rep, "\n")
  invisible(NULL)
}
