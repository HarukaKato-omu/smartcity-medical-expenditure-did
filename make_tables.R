# ==============================================================================
# make_tables.R (v1.0.0)
#
# Builds the article's tables from the estimation outputs of
# did_medical_expenditure_pipeline.R. Nothing is re-estimated.
#
#   output/figure2_sample_flow.csv              Figure 2 (numbers in the sample flow)
#   output/table2_cohort_characteristics.csv    Table 2
#   output/table3_medical_expenditure.csv       Table 3
#   output/table4_behavioral_outcomes.csv       Table 4
#   output/table5_onset_placebo_followup.csv    Table 5
#   output/tableS1_further_checks.csv           Table S1
#   output/tableS2_control_municipalities.csv   Table S2
#   output/text_numbers.csv                     numbers quoted in the text, with the section that uses them
#
# The table files hold the cells as printed in the article (thousands
# separators, a true minus sign, intervals in brackets) and are written as
# UTF-8 with a byte-order mark; unrounded values are in the estimation outputs.
# Table 1 (implementation timeline) is compiled from public documents and is
# not produced here.
#
# Usage: run_all() calls make_tables() as its last step. To rebuild the tables
#   only: source("make_tables.R", encoding = "UTF-8"); make_tables("output")
# ==============================================================================
suppressPackageStartupMessages(library(data.table))

make_tables <- function(dir_out = "output") {
  rd <- function(f, ...) fread(file.path(dir_out, f), encoding = "UTF-8", ...)
  wr <- function(x, f) fwrite(x, file.path(dir_out, f), bom = TRUE)

  ## ---- formats --------------------------------------------------------------
  MINUS <- "\u2212"; DASH <- "\u2014"; EN <- "\u2013"; TIMES <- "\u00d7"
  mn  <- function(s) gsub("-", MINUS, s, fixed = TRUE)
  f0  <- function(v, plus = FALSE) { r <- round(v); paste0(if (r < 0) MINUS else if (plus && r > 0) "+" else "", format(abs(r), big.mark = ",", scientific = FALSE, trim = TRUE)) }
  fd  <- function(v, d) { s <- sprintf(paste0("%.", d, "f"), v); if (as.numeric(s) == 0) s <- sub("^-", "", s); mn(s) }   # a negative zero is written 0.00
  sp  <- function(v) f0(v, TRUE); f2 <- function(v) fd(v, 2); f3 <- function(v) fd(v, 3)
  f2p <- function(v) paste0(if (round(v, 2) > 0) "+" else "", fd(v, 2))
  est <- function(e, lo, hi, f = f0) sprintf("%s [%s to %s]", f(e), f(lo), f(hi))
  p3  <- function(p) if (is.na(p)) DASH else if (p < 0.001) "<0.001" else sprintf("%.3f", p)
  pct <- function(v, d = 1) paste0(if (v > 0) "+" else "", mn(sprintf(paste0("%.", d, "f%%"), v)))
  ic  <- function(v) format(as.integer(v), big.mark = ",", trim = TRUE)
  tab <- function(rows, cols) { x <- as.data.table(do.call(rbind, rows)); setnames(x, cols); x }   # rows: character vectors of equal length
  panel <- function(label, k) c(label, rep("", k - 1))

  ## ---- estimation outputs ---------------------------------------------------
  S <- rd("did_summary.csv"); E <- rd("event_study.csv"); TP <- rd("onset_followup.csv"); PT <- rd("placebo_in_time.csv")
  BAL <- rd("balance_expenditure.csv"); TW <- rd("robustness_twfe.csv"); OQ <- rd("other_quantities.csv"); ROB <- rd("robustness.csv")
  CU <- rd("checkup_did.csv"); FL <- rd("sample_flow.csv"); FX <- rd("sample_flow_exclusion.csv"); FS <- rd("followup_summary.csv")
  DS <- rd("pseudo_district_summary.csv"); SEL <- rd("control_selection.csv", colClasses = list(character = "city_code"))
  g  <- function(part_, y) S[part == part_ & outcome == y]
  tot <- g("expenditure", "total_expenditure"); no <- g("expenditure", "noninpatient_expenditure"); dd <- g("expenditure", "outpatient_days")
  sa <- g("steps", "daily_steps"); sc <- g("steps_expenditure_cohort", "daily_steps"); sm <- g("self_monitoring", "self_monitoring_days")
  cu <- CU[1]; cu21 <- CU[grepl("^FY2021", spec)][1]
  pt <- function(part_, y) E[part == part_ & outcome == y, pretrend_p][1]
  rob <- function(key, y = "total_expenditure") ROB[spec == key & outcome == y]
  oq  <- function(q) OQ[quantity == q, value]
  fl  <- function(code) FL[step == code]
  nT <- tot$n_treat; nC <- tot$n_ctrl

  ## ---- Figure 2: sample flow ------------------------------------------------
  late <- SEL[role == "excluded" & late_start == 1, sum(registrants)]; nat <- SEL[role == "excluded" & (is.na(late_start) | late_start != 1), sum(registrants)]
  flow <- rbind(
    data.table(box = "App registrants (Toyono; other 36 municipalities)", toyono = fl("R0")$toyono, others = fl("R0")$controls),
    data.table(box = "Excluded: claims only from January 2019 (five cities)", toyono = NA, others = late),
    data.table(box = "Excluded: district selected for national smart city programs (two cities)", toyono = NA, others = nat),
    data.table(box = "Excluded: postal codes of Minami Ward, Sakai City", toyono = NA, others = fl("R0")$controls - fl("R1")$controls - late - nat),
    data.table(box = "Toyono and 29 control municipalities", toyono = fl("R1")$toyono, others = fl("R1")$controls),
    data.table(box = "Excluded: no NHI enrollment", toyono = fl("R1")$toyono - fl("1")$toyono, others = fl("R1")$controls - fl("1")$controls),
    data.table(box = "Excluded: under 12 eligible months before the 75th birthday in the pre- or post-period", toyono = fl("1")$toyono - fl("3")$toyono, others = fl("1")$controls - fl("3")$controls),
    data.table(box = "Medical-expenditure cohort", toyono = fl("3")$toyono, others = fl("3")$controls),
    data.table(box = "Excluded: no step records", toyono = fl("R1")$toyono - fl("S0")$toyono, others = fl("R1")$controls - fl("S0")$controls),
    data.table(box = "Excluded: under 6 valid months in the pre- or post-period", toyono = fl("S0")$toyono - fl("S")$toyono, others = fl("S0")$controls - fl("S")$controls),
    data.table(box = "Step cohort", toyono = fl("S")$toyono, others = fl("S")$controls),
    data.table(box = "Members of both the medical-expenditure cohort and the step cohort", toyono = sc$n_treat, others = sc$n_ctrl),
    data.table(box = "Excluded from the check-up cohort: registered after March 2021, aged under 40, or no countable fiscal year", toyono = nT - cu$n_treat, others = nC - cu$n_ctrl),
    data.table(box = "Check-up cohort", toyono = cu$n_treat, others = cu$n_ctrl))
  fwrite(flow, file.path(dir_out, "figure2_sample_flow.csv"))

  ## ---- Table 2: characteristics of the medical-expenditure cohort -----------
  lab_a <- list(c("age", "Age (years, May 2022)", 2), c("female", "Female (share)", 2), c("agecell_0", "Aged 54 or under (share)", 2),
                c("agecell_1", paste0("Aged 55", EN, "64 (share)"), 2), c("agecell_2", paste0("Aged 65", EN, "69 (share)"), 2),
                c("agecell_3", paste0("Aged 70", EN, "71 (share)"), 2), c("age_72_74", paste0("Aged 72", EN, "74 (share)"), 2))
  lab_b <- list(c("reg_pre", "Registered in app before Sep 2021 (share)", 2), c("pre_total_expenditure", "Pre-period total medical expenditure (JPY per month)", 0),
                c("pre_any_claim", "Pre-period months with any claim (share)", 2), c("pre_outpatient_days", "Pre-period outpatient visit days (per month)", 2))
  brow <- function(x) { b <- BAL[var == x[1]]; if (!nrow(b)) return(NULL); d <- as.integer(x[3]); f <- function(v) if (d == 0) f0(v) else fd(v, d)
    c(x[2], f(b$mean_T), f(b$mean_C), f(b$mean_C_weighted), fd(b$smd_raw, 2), fd(b$smd_weighted, 2)) }
  t2 <- c(list(panel("(a) Adjusted for", 6)), Filter(Negate(is.null), lapply(lab_a, brow)), list(panel("(b) Not adjusted for", 6)), Filter(Negate(is.null), lapply(lab_b, brow)))
  wr(tab(t2, c("Characteristic", sprintf("Toyono (n = %s)", ic(nT)), sprintf("Controls, unweighted (n = %s)", ic(nC)), "Controls, weighted", "SMD, unweighted", "SMD, weighted")), "table2_cohort_characteristics.csv")

  ## ---- Table 3: Part 1, medical expenditure ---------------------------------
  mrow <- function(l, r, f = f0) c(l, ic(r$n_treat), ic(r$n_ctrl), ic(r$n_districts), est(r$drdid, r$dist_lo, r$dist_hi, f), p3(r$dist_p))
  rrow <- function(l, key, f = f0) { r <- rob(key); c(l, ic(r$n_treat), ic(r$n_ctrl), ic(r$n_districts), est(r$est, r$dist_lo, r$dist_hi, f), p3(r$dist_p)) }
  t3 <- list(panel("(a) Main estimates", 6), mrow("Total medical expenditure (JPY per month)", tot), mrow("Non-inpatient medical expenditure (JPY per month)", no),
             panel("(b) Robustness of the total medical expenditure estimate", 6),
             rrow("Aged 71 or under in May 2022", "Aged 71 or under in May 2022 (never reach 75 in follow-up)"),
             rrow("Adding pre-period medical expenditure and claim share as covariates", "Adding pre-period medical expenditure and claim share as covariates"),
             rrow("Registered in the app before Sep 2021", "Registered in the app before Sep 2021"))
  wr(tab(t3, c("Specification", "Toyono (n)", "Controls (n)", "Pseudo-districts (n)", "Estimate [95% CI]", "p")), "table3_medical_expenditure.csv")

  ## ---- Table 4: Part 2, behavioral outcomes ---------------------------------
  prow <- function(l, r, f, pre = NA) c(l, ic(r$n_treat), ic(r$n_ctrl), ic(r$n_districts), est(r$drdid, r$dist_lo, r$dist_hi, f), p3(r$dist_p), pct(100 * r$drdid / r$pre_T), if (is.na(pre)) DASH else sprintf("%.2f", pre))
  t4 <- list(panel("(a) Behavioral outcomes", 8),
             prow("Daily steps", sa, sp, pt("steps", "daily_steps")), prow("Self-monitoring days per month", sm, f2p, pt("self_monitoring", "self_monitoring_days")),
             prow("Outpatient visit days per month", dd, f2, pt("expenditure", "outpatient_days")),
             prow("Check-up result recorded in the app (share of fiscal years)", cu, f3),
             panel("(b) Supplementary", 8), prow("Daily steps, members of the medical-expenditure cohort", sc, sp), prow("Check-up record, FY2021 counted as post-period", cu21, f3))
  wr(tab(t4, c("Outcome", "Toyono (n)", "Controls (n)", "Pseudo-districts (n)", "Estimate [95% CI]", "p", "Relative change", "Pre-trend p")), "table4_behavioral_outcomes.csv")

  ## ---- Table 5: policy onset, placebo tests in time, follow-up period -------
  # The main row repeats the values of Tables 3 and 4. Rows without step data are marked with a dash
  # (step data start in October 2019).
  c5 <- function(l, D = NULL, key = NULL, skey = NULL, main = FALSE) {
    if (main) { cc <- c(ic(tot$n_treat), est(tot$drdid, tot$dist_lo, tot$dist_hi), p3(tot$dist_p), f2(dd$drdid), p3(dd$dist_p)); ss <- c(ic(sa$n_treat), sp(sa$drdid), p3(sa$dist_p)) }
    else { c_ <- D[spec == key & outcome == "total_expenditure"]; d_ <- D[spec == key & outcome == "outpatient_days"]
      cc <- c(ic(c_$n_treat), est(c_$est, c_$dist_lo, c_$dist_hi), p3(c_$dist_p), f2(d_$est), p3(d_$dist_p))
      s_ <- if (is.null(skey)) TP[0] else TP[spec == skey & outcome == "daily_steps"]
      ss <- if (nrow(s_)) c(ic(s_$n_treat), sp(s_$est), p3(s_$dist_p)) else rep(DASH, 3) }
    c(l, cc, ss)
  }
  F18 <- "Follow-up: first 18 months (Sep 2021-Feb 2023)"; F19 <- "Follow-up: months 19-43 (Mar 2023-Mar 2025)"
  t5 <- list(panel("(a) Alternative definitions of policy onset", 9),
             c5("Onset Sep 2021 (main)", main = TRUE),
             c5("Onset Mar 2021 (six months earlier)", TP, "Onset 2021-03 (six months earlier)", "Onset 2021-03 (six months earlier)"),
             c5("Onset Jun 2022 (national grant)", TP, "Onset 2022-06 (national grant)", "Onset 2022-06 (national grant)"),
             c5(paste0("Mar", EN, "Aug 2021 excluded"), TP, "Mar-Aug 2021 excluded", "Mar-Aug 2021 excluded"),
             c5(paste0("Pre-period Mar", EN, "Aug 2021 only"), TP, "Pre-period Mar-Aug 2021 only"),
             panel("(b) Placebo tests in time (pre-period data only)", 9),
             c5("Fake onset Sep 2020", PT, "Fake onset 2020-09 (data to Aug 2021)", "Fake onset 2020-09 (data to Aug 2021)"),
             c5("Fake onset Mar 2020", PT, "Fake onset 2020-03 (data to Feb 2021)"), c5("Fake onset Sep 2019", PT, "Fake onset 2019-09 (data to Aug 2020)"),
             panel("(c) Follow-up period", 9),
             c5(paste0("First 18 months (Sep 2021", EN, "Feb 2023)"), TP, F18, F18), c5(paste0("Months 19", EN, "43 (Mar 2023", EN, "Mar 2025)"), TP, F19, F19))
  wr(tab(t5, c("Specification", "Total medical expenditure: n", "Total medical expenditure: estimate [95% CI]", "Total medical expenditure: p",
               "Outpatient visit days: estimate", "Outpatient visit days: p", "Daily steps: n", "Daily steps: estimate", "Daily steps: p")), "table5_onset_placebo_followup.csv")

  ## ---- Table S1: further checks of the total medical expenditure estimate ---
  srow <- function(l, key, y = "total_expenditure", f = f0, who = "n") { r <- rob(key, y)
    c(sprintf("%s (%s)", l, if (who == "n") paste("n =", ic(r$n_treat)) else paste(ic(r$n_ctrl), "controls")), est(r$est, r$dist_lo, r$dist_hi, f), p3(r$dist_p)) }
  se <- function(l, key) { r <- TW[spec == key]; c(l, est(r$est, r$est - 1.96 * r$se, r$est + 1.96 * r$se), DASH) }   # cluster-robust 95% CI (person-level sampling error only)
  tS1 <- list(panel("(a) Alternative samples and outcome scales", 3),
              srow("Observed in all 87 months", "Observed in all 87 months"), srow("Follow-up truncated at the last claim month", "Follow-up truncated at the last claim month"),
              srow("Without winsorization", "Total medical expenditure without winsorization", "total_expenditure_raw"),
              panel("(b) Definition of the control group", 3),
              srow("Not excluding the two nationally selected cities", "Controls: not excluding the two nationally selected cities", who = "c"),
              srow("Excluding only the two selected districts (postal codes)", "Controls: excluding only the Nankadai and Tawara districts", who = "c"),
              srow("Adding the four group (i) cities without national selection (pre-period from January 2019)", "Pre-period from Jan 2019, adding four cities with claims from Jan 2019", who = "c"),
              panel("(c) Other checks", 3),
              se("Two-way fixed effects (person and month)", "twfe"), se(paste("Age cell", TIMES, "month fixed effects"), "twfe_agecell_month"), se("Two-way fixed effects with weights", "twfe_weighted"),
              c("Leaving out one Toyono resident (range)", paste(f0(oq("leave_one_resident_out_min")), "to", f0(oq("leave_one_resident_out_max"))), DASH),
              c("Leaving out one control municipality (range)", paste(f0(oq("leave_one_municipality_out_min")), "to", f0(oq("leave_one_municipality_out_max"))), DASH),
              c("Excluding the three largest decreases in Toyono", f0(oq("drop_3_largest_decreases")), DASH))
  wr(tab(tS1, c("Specification", "Estimate [95% CI]", "p")), "tableS1_further_checks.csv")

  ## ---- Table S2: municipalities ---------------------------------------------
  s2 <- SEL[, .(city_code, municipality, group = role,
                reason = fifelse(role != "excluded", "", fifelse(late_start %in% 1 & national == 1, "Claims only from January 2019; national smart city selection",
                                 fifelse(late_start %in% 1, "Claims only from January 2019", "National smart city selection"))),
                adjacent_to_toyono = adjacent, registrants, expenditure_cohort)]
  s2[, ord := match(group, c("exposure", "control", "excluded"))]; setorder(s2, ord, municipality); s2[, ord := NULL]
  fwrite(s2, file.path(dir_out, "tableS2_control_municipalities.csv"))

  ## ---- Numbers quoted in the text -------------------------------------------
  fx <- function(r, tr) { v <- FX[reason == r & treat == tr, N]; if (length(v)) v else 0L }
  fs <- function(tr, col) FS[treat == tr][[col]]
  b  <- function(v, col) BAL[var == v][[col]]
  num <- function(where, item, value) data.table(section = where, item = item, value = as.character(value))
  txt <- rbind(
    num("2.4", "Pseudo-districts in the medical-expenditure cohort", DS$n_districts),
    num("2.4", "Persons per pseudo-district: minimum", DS$size_min), num("2.4", "Persons per pseudo-district: maximum", DS$size_max),
    num("2.4", "Persons per pseudo-district: median", DS$size_median),
    num("2.4", "Placebo estimates in the main analysis", nrow(rd("placebo_distribution.csv")[part == "expenditure" & outcome == "total_expenditure"])),
    num("3.1", "Registrants: Toyono", fl("R1")$toyono), num("3.1", "Registrants: controls", fl("R1")$controls),
    num("3.1", "Medical-expenditure cohort: Toyono", nT), num("3.1", "Medical-expenditure cohort: controls", nC),
    num("3.1", "Step cohort: Toyono", sa$n_treat), num("3.1", "Step cohort: controls", sa$n_ctrl),
    num("3.1", "Toyono residents in both cohorts", sc$n_treat),
    num("3.1", "Check-up cohort: Toyono", cu$n_treat), num("3.1", "Check-up cohort: controls", cu$n_ctrl),
    num("3.1", "Toyono registrants with eligible months before age 75 but fewer than 12 in the pre- or post-period", fx("pre_short", 1) + fx("post_short", 1) + fx("both_short", 1)),
    num("3.1", "of whom short only in the pre-period", fx("pre_short", 1)),
    num("3.1", "Mean age: Toyono", sprintf("%.1f", b("age", "mean_T"))), num("3.1", "Mean age: controls", sprintf("%.1f", b("age", "mean_C"))),
    num("3.1", "Largest absolute SMD after weighting, age cells and sex", sprintf("%.2f", BAL[var == "age" | var == "female" | grepl("^agecell_", var), max(abs(smd_weighted))])),
    num("3.1", "Registered before policy onset: Toyono (%)", sprintf("%.0f", 100 * b("reg_pre", "mean_T"))),
    num("3.1", "Registered before policy onset: controls (%)", sprintf("%.0f", 100 * b("reg_pre", "mean_C"))),
    num("3.1", "Mean eligible months, pre-period: Toyono", sprintf("%.1f", fs(1, "mean_pre_months"))), num("3.1", "Mean eligible months, post-period: Toyono", sprintf("%.1f", fs(1, "mean_post_months"))),
    num("3.1", "Mean eligible months, pre-period: controls", sprintf("%.1f", fs(0, "mean_pre_months"))), num("3.1", "Mean eligible months, post-period: controls", sprintf("%.1f", fs(0, "mean_post_months"))),
    num("3.1", "Reached age 75 during follow-up: Toyono (%)", sprintf("%.0f", 100 * fs(1, "share_reach75"))), num("3.1", "Reached age 75 during follow-up: controls (%)", sprintf("%.0f", 100 * fs(0, "share_reach75"))),
    num("3.2", "Unadjusted difference in total medical expenditure (JPY per month)", f0(tot$did_raw)),
    num("3.2", "Estimate as a share of the Toyono pre-period mean (%)", sprintf("%.1f", abs(100 * tot$drdid / tot$pre_T))),
    num("3.4.1", "Median change in total medical expenditure: Toyono (JPY per month)", sp(oq("median_change_toyono"))),
    num("3.4.1", "Median change in total medical expenditure: controls (JPY per month)", sp(oq("median_change_controls"))),
    num("3.4.1", "Estimate excluding the three largest decreases in Toyono (JPY per month)", f0(oq("drop_3_largest_decreases"))))
  wr(txt, "text_numbers.csv")
  cat("tables ->", dir_out, "\n")
  invisible(NULL)
}
