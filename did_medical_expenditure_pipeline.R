# ==============================================================================
# Evaluating a smart city project in a small-sized city through residents'
# medical expenditure - full estimation pipeline (v1.0.0)
#
# Replication code for:
#   Kato, H. "Evaluating a smart city project in a small-sized city through
#   residents' medical expenditure: A difference-in-differences study of
#   Toyono Town, Japan" (manuscript under review).
#
# NOTE ON THIS PUBLIC VERSION
#   v1.0.0 is a cleaned public release of the internal pipeline (9th version,
#   2026-11-26) that produced the manuscript results. Relative to the internal
#   version: comments and console messages were translated into English; input
#   files, variables, outcome labels and output files were renamed to follow
#   the terminology and the table and figure numbers of the article;
#   specifications, outcomes and summary quantities that the article does not
#   report were removed; and the script was reorganized into run_all(). The
#   estimation logic, the order of the estimation steps and the single random
#   seed are unchanged, so the placebo-based intervals and p-values are those
#   of the article (see DESIGN NOTES).
#
# WHAT THIS SCRIPT DOES
#   S1  Inputs, control municipalities and cohorts .. Figure 2; Table S2
#   S2  Doubly robust DID with pseudo-district placebo
#       inference; covariate balance ................ Tables 2, 3(a), 4; Figure 3
#   S3  Alternative samples, outcome scales, control
#       groups and leave-one-out estimates .......... Tables 3(b), S1
#   S4  Event study and fixed-effects models ........ Figures 4, 5(a-c);
#                                                     Table 4 (pre-trend p); Table S1(c)
#   S5  Alternative definitions of policy onset ..... Table 5(a)
#   S6  Follow-up period (months 1-18 and 19-43) .... Table 5(c)
#   S7  Placebo tests in time ....................... Table 5(b)
#   S8  Check-up result recorded in the app ......... Table 4; Figure 5(d)
#   S9  Article tables and figures .................. make_tables.R, make_figures.R
#
# INPUT (not redistributed; see data/schema.csv)
#   data/registrants.csv     one row per app registrant
#   data/claims_panel.csv    person x month, National Health Insurance claims
#   data/steps_panel.csv     person x month, daily steps
#   data/records_panel.csv   person x month x record type, daily records in the app
#   data/checkups.csv        person x fiscal year, check-up results recorded in the app
#   Each file may also be supplied as .csv.gz (reading it requires R.utils).
#
# FILE WRITTEN FOR THE WEB TOOL (individual-level; data/ only, not redistributed)
#   data/did_web_panel_cohort.csv   person x month, medical-expenditure cohort:
#       winsorized total medical expenditure, outpatient days, exposure group,
#       age cell, sex, municipality and postal code. S1 writes it; the web tool
#       (docs/index.html) reads it and returns the main estimate of S2.
#
# USAGE
#   source("did_medical_expenditure_pipeline.R", encoding = "UTF-8")
#                              # loads the functions, validates the inputs,
#                              # then prints the status
#   run_all(force = TRUE)      # full pipeline (100 placebo draws per pseudo-district)
#   ## Quick smoke test (does NOT reproduce the published values):
#   options(DID_QUICK = TRUE); run_all(force = TRUE)
#   ## Other option (set before run_all()):
#   options(DID_USE_FIXEST = TRUE)    # event study and fixed-effects models with fixest instead of feols2()
#
# DESIGN NOTES (aligned with the Methods section of the article)
#   * Policy onset T0 = September 2021, the first full month after the national
#     selection of 24 August 2021. Pre-period January 2018 - August 2021
#     (44 months); post-period September 2021 - March 2025 (43 months).
#   * Medical expenditure uses only months before the month of the 75th
#     birthday, when residents move to the Medical Care System for Elderly
#     People and leave the National Health Insurance (NHI) claims. Eligible
#     months are approximated in the extract as the months from the first claim
#     to the recorded loss of eligibility or the end of the data, so months
#     after the 75th birthday would otherwise remain as months with JPY 0. The
#     month of the birthday itself is excluded.
#   * Medical-expenditure cohort: at least 12 eligible months in each of the
#     pre- and post-periods. Step cohort: at least 6 valid months (mean of
#     30,000 steps per day or fewer) in each period from October 2019,
#     regardless of insurer.
#   * Covariates: age cell (54 or under, 55-64, 65-69, 70-71, 72, 73, 74 years
#     in May 2022) and sex for the medical-expenditure cohort; age group, sex,
#     device type and NHI linkage for the step cohort. Pre-period outcomes and
#     the timing of app registration are used only for balance checks and
#     sensitivity analyses.
#   * Non-inpatient medical expenditure = total - inpatient. Months above the
#     winsorization cap are scaled down proportionally, so the components still
#     sum to the winsorized total.
#   * The analyses of policy onset, follow-up period and placebo tests in time
#     rebuild the cohort from the unrestricted panel for each specification.
#   * Control municipalities: of the 36 municipalities other than Toyono with
#     linked claims, five whose claims start in January 2019 and two with a
#     district selected for national smart city programs during the observation
#     window are excluded (29 controls). Registrants with a postal code in
#     Minami Ward of Sakai City, the site of another smart city project, are
#     excluded under every definition of the control group.
#   * Random numbers: one seed (SEED) is set at the start of run_all() and all
#     placebo draws consume the same stream in a fixed order. Point estimates
#     do not depend on it; intervals and p-values do, so the estimation steps
#     cannot be run in isolation or in another order. At a few points the
#     stream is advanced without estimating anything (n_skip in S2 and
#     skip_placebo_draws() in S3 and S5): the internal version drew placebos
#     there for specifications that the article does not report, and skipping
#     the same draws keeps the reported intervals and p-values unchanged.
# ==============================================================================

# ==============================================================================
# S0 Configuration
# ==============================================================================
suppressPackageStartupMessages(library(data.table))
source("did_functions.R", encoding = "UTF-8")
source("make_tables.R", encoding = "UTF-8")
source("make_figures.R", encoding = "UTF-8")

DIR_DATA <- "data"
DIR_OUT  <- "output"; dir.create(DIR_OUT, showWarnings = FALSE)
DIR_REP  <- "report"; dir.create(DIR_REP, showWarnings = FALSE)
INPUTS <- list(   # file stem (data/<stem>.csv or .csv.gz) and the columns the pipeline reads
  registrants   = c("person_id", "city_code", "postal_code", "sex", "age_2205", "birth_ym", "reg_ym", "nhi_ever_linked"),
  claims_panel  = c("person_id", "ym", "eligible", "any_claim", "expenditure_total", "expenditure_inpatient", "outpatient_days"),
  steps_panel   = c("person_id", "ym", "valid_month", "steps_mean", "device_main"),
  records_panel = c("person_id", "ym", "record_type", "n_days"),
  checkups      = c("person_id", "fy"))

SEED <- 20261126
CAP  <- 385000     # winsorization cap for monthly total medical expenditure (JPY): 99th percentile of monthly values
AGE_MAX <- 71L     # sensitivity analysis: residents who do not reach 75 during follow-up (71 or under in May 2022)
WINDOW  <- c("2018-01", "2025-03")   # observation window
STEPS_FROM <- "2019-10"              # step data are used from October 2019

## Municipalities (six-digit codes as supplied in the extract).
TOYONO    <- "270520"
LATE_CITY <- c("270041", "270066", "270140", "270181", "270280")   # claims only from January 2019: Toyonaka, Suita, Izumisano, Matsubara, Higashiosaka (verified against the data in S1)
ADJ_CITY  <- c("270215", "270538")                                 # adjacent to Toyono: Minoh, Nose (kept as controls; flag in control_selection.csv only)
NAT_CITY  <- c("270173", "270306", "270041")                       # district selected for national smart city programs, FY2018-2024: Kawachinagano (Nankadai), Shijonawate (Tawara), Toyonaka
EXCL_CITY <- unique(c(LATE_CITY, NAT_CITY))                        # excluded from the controls in the main analysis
EXCL_POSTAL <- "^590-01"                                           # postal codes of Minami Ward, Sakai City (Senboku New Town)
DIST_POSTAL <- c("586-0077", "575-0012", "575-0013", "575-0014", "575-0015", "575-0016")   # postal codes of the Nankadai and Tawara districts
MUNICIPALITY <- c(
  "270520" = "Toyono",
  "270033" = "Kishiwada", "270074" = "Izumiotsu", "270090" = "Kaizuka", "270116" = "Hirakata", "270132" = "Yao",
  "270157" = "Tondabayashi", "270165" = "Neyagawa", "270199" = "Daito", "270207" = "Izumi", "270215" = "Minoh",
  "270223" = "Kashiwara", "270231" = "Habikino", "270249" = "Kadoma", "270256" = "Settsu", "270264" = "Takaishi",
  "270272" = "Fujiidera", "270298" = "Sennan", "270314" = "Katano", "270512" = "Shimamoto", "270538" = "Nose",
  "270546" = "Tadaoka", "270553" = "Kumatori", "270561" = "Tajiri", "270579" = "Hannan", "270587" = "Misaki",
  "270595" = "Taishi", "270603" = "Kanan", "270611" = "Chihayaakasaka", "270629" = "Osakasayama",
  "270041" = "Toyonaka", "270066" = "Suita", "270140" = "Izumisano", "270181" = "Matsubara", "270280" = "Higashiosaka",
  "270173" = "Kawachinagano", "270306" = "Shijonawate")

say <- function(...) cat(format(Sys.time(), "%H:%M:%S"), ..., "\n")

# ==============================================================================
# S0b Input files
# ==============================================================================
input_path <- function(stem) {
  f <- file.path(DIR_DATA, paste0(stem, c(".csv", ".csv.gz"))); f <- f[file.exists(f)]
  if (length(f)) f[1] else NA_character_
}
read_input <- function(stem, ...) {
  f <- input_path(stem)
  if (grepl("\\.gz$", f) && !requireNamespace("R.utils", quietly = TRUE)) stop("Reading ", basename(f), " requires the R.utils package (or supply the file as .csv)")
  fread(f, encoding = "UTF-8", ...)
}
## Checks that the five input files exist and hold the documented columns.
prepare_inputs <- function() {
  paths <- vapply(names(INPUTS), input_path, character(1))
  if (anyNA(paths)) {
    message("Input file(s) not found in ", DIR_DATA, "/: ", paste0(names(INPUTS)[is.na(paths)], ".csv", collapse = ", "),
            " - see README.md and data/schema.csv, then re-source this file.")
    return(NULL)
  }
  for (s in names(INPUTS)) {
    cols <- names(read_input(s, nrows = 0)); miss <- setdiff(INPUTS[[s]], cols)
    if (length(miss)) stop(basename(paths[[s]]), ": missing column(s) ", paste(miss, collapse = ", "), " (see data/schema.csv)")
  }
  paths
}

## Web-tool panel (data/did_web_panel_cohort.csv): the medical-expenditure cohort as one person-by-month file,
## the format read by the web tool (docs/index.html). Individual-level data: it is written to data/, which git
## ignores, never to output/. Persons are numbered in the order of person_id; the identifier itself is not written.
## Page settings: person_id / month / total_expenditure (or outpatient_days) / exposed / covariates age_cell, sex /
## area city_code / sub-area postal_code / policy onset 2021-09.
WEB_PANEL <- file.path(DIR_DATA, "did_web_panel_cohort.csv")
AGE_CELL  <- c("54 or under", "55-64", "65-69", "70-71", "72", "73", "74")   # labels of agecell 0-6
write_web_panel <- function(panel, p, file = WEB_PANEL) {
  x <- merge(panel[, .(person_id, t, total_expenditure, outpatient_days, exposed = treat, city_code)],
             p[, .(person_id, agecell, sex, postal_code)], by = "person_id")
  setorder(x, person_id, t)
  x[, `:=`(n = rleid(person_id), month = sprintf("%04d-%02d", (t - 1L) %/% 12L, (t - 1L) %% 12L + 1L))]
  fwrite(x[, .(person_id = n, month, total_expenditure, outpatient_days, exposed, age_cell = AGE_CELL[agecell + 1L], sex, city_code, postal_code)], file)
  invisible(x[, .(rows = .N, persons = uniqueN(n), exposed = uniqueN(n[exposed == 1]))])
}

# ==============================================================================
# Execution
# ==============================================================================
run_all <- function(force = FALSE) {
  if (is.null(prepare_inputs())) return(invisible(NULL))
  if (!force && file.exists(file.path(DIR_OUT, "run_settings.txt"))) {
    say("Estimation outputs found in", DIR_OUT, "- rebuilding the tables and figures only. Use run_all(force = TRUE) to re-estimate.")
    make_tables(DIR_OUT); make_figures(DIR_OUT, DIR_REP)
    return(invisible(NULL))
  }
  tic <- Sys.time()
  QUICK   <- isTRUE(getOption("DID_QUICK", FALSE))
  N_DIST  <- if (QUICK) 2L else 100L      # postal-code-scale placebo: draws per pseudo-district (main analysis)
  N_DIST2 <- if (QUICK) 1L else 100L      # same, for the sensitivity analyses, policy onset, follow-up period and placebo tests in time
  N_DIST3 <- if (QUICK) 1L else 20L       # same, for the row version with continuous covariates (slow)
  N_SKIP  <- if (QUICK) 5L else 200L      # draws per control municipality skipped before the placebo draws of the main analysis (see DESIGN NOTES)
  USE_FIXEST <- isTRUE(getOption("DID_USE_FIXEST", FALSE))   # default: feols2(), with which the article's values were computed
  W <- function(x, f) fwrite(x, file.path(DIR_OUT, f))
  set.seed(SEED)

  # ============================================================================
  # S1 Inputs, control municipalities and cohorts (Figure 2; Table S2)
  # ============================================================================
  p <- read_input("registrants", colClasses = "character")
  p[, treat   := as.integer(city_code == TOYONO)]                           # exposure group: residence in Toyono Town
  p[, a       := as.integer(age_2205)]                                      # age in May 2022 (integer)
  p[, female  := as.integer(sex == "F")]
  p[, reg_pre := as.integer(!is.na(reg_ym) & reg_ym != "" & reg_ym <= "2021-08")]   # registered in the app before policy onset
  p[, nhi     := as.integer(nhi_ever_linked == "1")]
  p <- p[!is.na(a)]
  cnt <- function(x, code, label) data.table(step = code, description = label, toyono = x[treat == 1, uniqueN(person_id)], controls = x[treat == 0, uniqueN(person_id)])   # sample flow
  flow <- cnt(p, "R0", "App registrants (Toyono and the 36 other municipalities with linked claims)")
  p <- p[treat == 1 | !grepl(EXCL_POSTAL, postal_code)]                     # Minami Ward of Sakai City: excluded under every definition of the control group
  p[, excl_city := as.integer(treat == 0 & city_code %chin% EXCL_CITY)]     # registrants of the seven excluded municipalities
  p[, excl_dist := as.integer(treat == 0 & postal_code %chin% DIST_POSTAL)] # of whom: postal codes of the Nankadai and Tawara districts
  flow <- rbind(flow, cnt(p[excl_city == 0], "R1", "App registrants (Toyono and the 29 control municipalities)"))
  setkey(p, person_id)
  p[, t75 := ym_index(birth_ym) + 75L * 12L]                                # month of the 75th birthday (running index)
  p[, ageband := findInterval(a, c(55, 65, 70, 75))]                        # step cohort.   0: -54, 1: 55-64, 2: 65-69, 3: 70-74, 4: 75-
  p[, agecell := findInterval(a, c(55, 65, 70, 72, 73, 74))]                # expenditure.   0: -54, 1: 55-64, 2: 65-69, 3: 70-71, 4: 72, 5: 73, 6: 74-

  cm <- read_input("claims_panel", colClasses = c(person_id = "character", ym = "character"))
  cm <- cm[eligible == 1 & ym >= WINDOW[1] & ym <= WINDOW[2]]
  cm <- merge(cm, p[, .(person_id, treat, city_code, a, t75)], by = "person_id")
  cm[, t := ym_index(ym)][, post := as.integer(t >= T0)]
  cm[, f := pmin(1, CAP / fifelse(expenditure_total > 0, as.numeric(expenditure_total), 1))]   # months above the cap: all components scaled by the same factor
  cm[, `:=`(total_expenditure = expenditure_total * f, inpatient_w = expenditure_inpatient * f, total_expenditure_raw = as.numeric(expenditure_total))]
  cm[, noninpatient_expenditure := total_expenditure - inpatient_w]
  cm <- cm[, .(person_id, t, post, treat, city_code, a, t75, total_expenditure, noninpatient_expenditure, any_claim, outpatient_days, total_expenditure_raw)]
  flow <- rbind(flow, cnt(cm, "0", "Registrants with eligible NHI months (Toyono and 36 municipalities, before excluding municipalities)"))
  # Registrants by municipality and start of the claims: a municipality is "late start" (claims from January 2019)
  # when fewer persons have an eligible month in June 2018 than half the number in June 2019
  nc <- cm[, .(n_2018_06 = uniqueN(person_id[t == mi(2018, 6)]), n_2019_06 = uniqueN(person_id[t == mi(2019, 6)]), n_2021_08 = uniqueN(person_id[t == mi(2021, 8)])), keyby = city_code]
  SEL <- merge(p[, .(registrants = .N), keyby = city_code], nc, by = "city_code", all.x = TRUE)
  SEL[, municipality := unname(MUNICIPALITY[city_code])]
  SEL[, late_start := as.integer(n_2018_06 < 0.5 * n_2019_06)][, adjacent := as.integer(city_code %chin% ADJ_CITY)][, national := as.integer(city_code %chin% NAT_CITY)]
  SEL[, role := fifelse(city_code == TOYONO, "exposure", fifelse(city_code %chin% EXCL_CITY, "excluded", "control"))]
  if (!setequal(SEL[late_start == 1, city_code], LATE_CITY)) stop("Municipalities whose claims start in January 2019 do not match LATE_CITY: ", paste(SEL[late_start == 1, city_code], collapse = ", "))
  p_all <- p; cm_all <- cm[t < t75]                                         # all municipalities (for the alternative control groups in S3)
  p <- p[excl_city == 0]; cm <- cm[person_id %chin% p$person_id]            # main analysis: Toyono and the 29 control municipalities
  flow <- rbind(flow, cnt(cm, "1", "Registrants with eligible NHI months (Toyono and 29 control municipalities)"))
  cm <- cm[t < t75]                                                         # months before the month of the 75th birthday
  flow <- rbind(flow, cnt(cm, "2", "Registrants with eligible months before the 75th birthday"))
  keep12 <- function(dt) { n <- dcast(dt[, .N, by = .(person_id, post)], person_id ~ post, value.var = "N", fill = 0); dt[person_id %in% n[`0` >= 12 & `1` >= 12, person_id]] }
  panel_exp <- keep12(cm); panel_exp_all <- keep12(cm_all)                  # at least 12 eligible months in each period
  # Reasons for not entering the cohort: short pre-period only / short post-period only / both
  n12 <- dcast(cm[, .N, by = .(person_id, treat, post)], person_id + treat ~ post, value.var = "N", fill = 0)
  W(n12[, .(treat, reason = fifelse(`0` < 12 & `1` < 12, "both_short", fifelse(`0` < 12, "pre_short", fifelse(`1` < 12, "post_short", "in_cohort"))))][, .N, keyby = .(reason, treat)], "sample_flow_exclusion.csv")
  flow <- rbind(flow, cnt(panel_exp, "3", "Medical-expenditure cohort: at least 12 eligible months before the 75th birthday in each period"))

  st <- read_input("steps_panel", colClasses = c(person_id = "character", ym = "character"))
  st <- merge(st[valid_month == 1 & ym <= WINDOW[2] & steps_mean <= 30000 & ym >= STEPS_FROM], p[, .(person_id, treat, city_code)], by = "person_id")   # p holds Toyono and the 29 controls
  st[, daily_steps := steps_mean][, t := ym_index(ym)][, post := as.integer(t >= T0)]
  n6 <- dcast(st[, .N, by = .(person_id, post)], person_id ~ post, value.var = "N", fill = 0)
  panel_steps <- st[person_id %in% n6[`0` >= 6 & `1` >= 6, person_id]]      # at least 6 valid months in each period
  dev_tab <- st[post == 0, .(main_dev = { tb <- table(device_main); if (length(tb)) names(tb)[which.max(tb)] else NA_character_ }), by = person_id]   # device used most in the pre-period
  p[, ios := as.integer(dev_tab$main_dev[match(person_id, dev_tab$person_id)] == "ios_health")]; p[is.na(ios), ios := 0L]
  setkey(p, person_id); setkey(p_all, person_id)

  # Self-monitoring: the larger of the monthly counts of days with a body-weight record and days with a
  # blood-pressure record, capped at the number of days in the month. Counted over the valid months of the
  # step cohort; valid months with neither record are zero days.
  ms <- read_input("records_panel", colClasses = c(person_id = "character", ym = "character", record_type = "character"))
  dim_ym <- function(ym) { y <- as.integer(substr(ym, 1, 4)); m <- as.integer(substr(ym, 6, 7)); c(31L, 28L, 31L, 30L, 31L, 30L, 31L, 31L, 30L, 31L, 30L, 31L)[m] + as.integer(m == 2L & y %% 4L == 0L) }   # days in the month
  wb <- ms[record_type %chin% c("body_weight", "blood_pressure"), .(nrec = as.numeric(max(n_days))), by = .(person_id, ym)]
  if (!nrow(wb)) stop("records_panel: no rows with record_type 'body_weight' or 'blood_pressure' (see data/schema.csv)")
  panel_steps <- merge(panel_steps, wb, by = c("person_id", "ym"), all.x = TRUE); panel_steps[, self_monitoring_days := pmin(fcoalesce(nrec, 0), dim_ym(ym))][, nrec := NULL]
  rm(ms, wb); invisible(gc())
  flow <- rbind(flow, cnt(st, "S0", "Registrants with valid step months (Toyono and 29 control municipalities)"),
                cnt(panel_steps, "S", "Step cohort: at least 6 valid months in each period (also used for self-monitoring)"))
  W(flow, "sample_flow.csv"); print(flow[, .(step, toyono, controls)])
  SEL <- merge(SEL, panel_exp[, .(expenditure_cohort = uniqueN(person_id)), keyby = city_code], by = "city_code", all.x = TRUE); W(SEL, "control_selection.csv")
  # Follow-up of the medical-expenditure cohort: mean eligible months per person and share reaching age 75 during follow-up
  FS <- panel_exp[, .(pre = sum(post == 0), post = sum(post == 1), r75 = t75[1] <= mi(2025, 3)), by = .(person_id, treat)][, .(n = .N, mean_pre_months = mean(pre), mean_post_months = mean(post), share_reach75 = mean(r75)), keyby = treat]
  W(FS, "followup_summary.csv")
  wp <- write_web_panel(panel_exp, p)                                       # input of the web tool (individual-level; data/ only)
  say("S1 done: cohorts built;", WEB_PANEL, "written:", format(wp$rows, big.mark = ","), "rows,", wp$persons, "persons")

  # ============================================================================
  # S2 Main analysis: doubly robust DID (Tables 2, 3(a), 4; Figure 3)
  #    any_claim (share of months with a claim) is carried only as a pre-period
  #    characteristic (Table 2) and as a covariate in S3; its estimate is not written.
  # ============================================================================
  YC <- c("total_expenditure", "noninpatient_expenditure", "any_claim", "outpatient_days")
  cv <- c("agecell", "female"); sv <- c("ageband", "female", "ios", "nhi")
  r_exp   <- run_did(panel_exp, p, YC, cv, "expenditure", N_DIST, n_skip = N_SKIP); say("S2: medical expenditure done")
  r_steps <- run_did(panel_steps, p, "daily_steps", sv, "steps", N_DIST, n_skip = N_SKIP)
  r_scc   <- run_did(panel_steps[person_id %in% r_exp$B$person_id], p, "daily_steps", c("ageband", "female", "ios"), "steps_expenditure_cohort", N_DIST)   # daily steps of members of the medical-expenditure cohort
  r_sm    <- run_did(panel_steps, p, "self_monitoring_days", sv, "self_monitoring", N_DIST); say("S2: behavioral outcomes done")
  S <- rbind(r_exp$summary[outcome != "any_claim"], r_steps$summary, r_scc$summary, r_sm$summary)
  W(S, "did_summary.csv")
  # Size of the pseudo-districts (medical-expenditure cohort): number, persons per district, postal codes per district
  dl <- make_districts(r_exp$B$city_code, r_exp$B$postal_code, which(r_exp$d == 0), sum(r_exp$d == 1)); dn <- lengths(dl); dp <- vapply(dl, function(ii) uniqueN(r_exp$B$postal_code[ii]), integer(1))
  W(data.table(n_postal_codes = uniqueN(r_exp$B$postal_code[r_exp$d == 0]), n_districts = length(dl), size_min = min(dn), size_median = median(dn), size_max = max(dn), postal_min = min(dp), postal_median = median(dp), postal_max = max(dp)), "pseudo_district_summary.csv")
  # Pseudo-district placebo estimates (Figure 3)
  pd_long <- function(r, tag, ys) rbindlist(lapply(ys, function(y) data.table(part = tag, outcome = y, placebo = r$dist[, match(y, colnames(r$DY))])))
  W(rbind(pd_long(r_exp, "expenditure", c("total_expenditure", "noninpatient_expenditure", "outpatient_days")), pd_long(r_steps, "steps", "daily_steps")), "placebo_distribution.csv")
  print(S[, .(part, outcome, n_treat, n_ctrl, drdid = round(drdid, 2), dist_lo = round(dist_lo, 2), dist_hi = round(dist_hi, 2), dist_p = round(dist_p, 3), n_districts)])

  # Covariate balance of the medical-expenditure cohort (standardized mean differences; variables used for
  # adjustment and variables not used)
  bal_tab <- function(r, extra) {
    B <- r$B; d <- r$d; w <- r$weights[.(B$person_id), w]; g <- B$agecell; V <- cbind(as.matrix(B[, .(age = a, female, reg_pre)]), sapply(sort(unique(g)), function(k) as.numeric(g == k)), extra)
    colnames(V)[4:(3 + uniqueN(g))] <- paste0("agecell_", sort(unique(g)))
    data.table(var = colnames(V), mean_T = colMeans(V[d == 1, , drop = FALSE]), mean_C = colMeans(V[d == 0, , drop = FALSE]), mean_C_weighted = apply(V[d == 0, , drop = FALSE], 2, weighted.mean, w = w[d == 0]),
               smd_raw = apply(V, 2, function(v) (mean(v[d == 1]) - mean(v[d == 0])) / sqrt((var(v[d == 1]) + var(v[d == 0])) / 2)),
               smd_weighted = apply(V, 2, function(v) (mean(v[d == 1]) - weighted.mean(v[d == 0], w[d == 0])) / sqrt((var(v[d == 1]) + var(v[d == 0])) / 2)))
  }
  W(bal_tab(r_exp, cbind(pre_total_expenditure = r_exp$PRE[, "total_expenditure"], pre_any_claim = r_exp$PRE[, "any_claim"], pre_outpatient_days = r_exp$PRE[, "outpatient_days"], age_72_74 = as.numeric(r_exp$B$agecell >= 4))), "balance_expenditure.csv")

  # ============================================================================
  # S3 Sensitivity analyses of the total medical expenditure estimate (Tables 3(b), S1)
  # ============================================================================
  Y1 <- "total_expenditure"
  rob <- function(r, label) r$summary[, .(spec = label, outcome, n_treat, n_ctrl, est = drdid, dist_lo, dist_hi, dist_p, n_districts)]
  B0 <- r_exp$B
  # (a) Residents who do not reach 75 during follow-up (71 or under in May 2022)
  R <- list(rob(run_did(panel_exp[a <= AGE_MAX], p, Y1, cv, "x", N_DIST2), "Aged 71 or under in May 2022 (never reach 75 in follow-up)"))
  # (b) Pre-period outcomes added as covariates (row version)
  X_ldv <- cbind(model.matrix(~ factor(agecell) + female, B0)[, -1, drop = FALSE], r_exp$PRE[, c("total_expenditure", "any_claim")])
  R[[2]] <- run_did_rows(B0, r_exp$DY[, Y1, drop = FALSE], X_ldv, "Adding pre-period medical expenditure and claim share as covariates", N_DIST3)
  # (c) Registrants who joined the app before policy onset (registration after onset may itself reflect the project)
  R[[3]] <- rob(run_did(panel_exp[person_id %in% p[reg_pre == 1, person_id]], p, Y1, cv, "x", N_DIST2), "Registered in the app before Sep 2021")
  # (d) Residents with an eligible month in all 87 months
  R[[4]] <- rob(run_did(panel_exp[person_id %in% panel_exp[, .N, by = person_id][N == 87, person_id]], p, Y1, cv, "x", N_DIST2), "Observed in all 87 months")
  # (e) Eligible months truncated at the last claim month (months with JPY 0 after leaving NHI may remain in the extract)
  lc <- cm[any_claim == 1, .(last_claim = max(t)), by = person_id]; cmS <- merge(cm, lc, by = "person_id")[t <= last_claim]
  R[[5]] <- rob(run_did(cmS, p, Y1, cv, "x", N_DIST2, min_m = 12L), "Follow-up truncated at the last claim month")
  # (f) Without winsorization
  R[[6]] <- rob(run_did(panel_exp, p, "total_expenditure_raw", cv, "x", N_DIST2), "Total medical expenditure without winsorization")
  skip_placebo_draws(B0, N_DIST2)                                           # stream only (see DESIGN NOTES)
  # (g) Alternative control groups (Toyono is unchanged; Minami Ward of Sakai City is excluded in every definition)
  MAIN_C <- SEL[role == "control", city_code]
  ctl <- function(cities, tag, panel = panel_exp_all, extra = TRUE, min_m = 1L) {
    ids_c <- p_all[treat == 1 | (city_code %chin% cities & extra), person_id]; rob(run_did(panel[person_id %chin% ids_c], p_all, Y1, cv, "x", N_DIST2, min_m = min_m), tag) }
  NAT2 <- setdiff(NAT_CITY, LATE_CITY)                                      # Kawachinagano and Shijonawate
  R[[7]] <- ctl(c(MAIN_C, NAT2), "Controls: not excluding the two nationally selected cities")
  R[[8]] <- ctl(c(MAIN_C, NAT2), "Controls: excluding only the Nankadai and Tawara districts", extra = p_all$excl_dist == 0)
  # Adding the four cities whose claims start in January 2019 and that were not nationally selected
  # (Suita, Izumisano, Matsubara, Higashiosaka), with the pre-period starting in January 2019
  cm19 <- cm_all[t >= mi(2019, 1)]
  skip_placebo_draws(p_all[.(person_table(cm19[person_id %chin% p_all[treat == 1 | city_code %chin% MAIN_C, person_id]], Y1, "post", 12L)$ids)], N_DIST2)   # stream only (see DESIGN NOTES)
  R[[9]] <- ctl(c(MAIN_C, setdiff(LATE_CITY, NAT_CITY)), "Pre-period from Jan 2019, adding four cities with claims from Jan 2019", panel = cm19, min_m = 12L); rm(cm19)
  rm(cm_all, panel_exp_all); invisible(gc())                                # frees memory before the event study
  ROB <- rbindlist(R, use.names = TRUE); W(ROB, "robustness.csv"); say("S3 done: sensitivity analyses")

  # Influence of single residents and single control municipalities (total medical expenditure)
  cl <- r_exp$cl; Z <- cl$Zc; i1 <- which(r_exp$d == 1); i0 <- which(r_exp$d == 0); DYc <- r_exp$DY[, "total_expenditure", drop = FALSE]; t0 <- cell_tab(cl, i0, DYc); t1 <- cell_tab(cl, i1, DYc)
  loo_res  <- vapply(i1, function(i) { a <- cell_tab(cl, setdiff(i1, i), DYc); est_cells(Z, a$n, a$S, t0$n, t0$S)$att }, numeric(1))
  top3     <- i1[order(DYc[i1, 1])][1:3]; a3 <- cell_tab(cl, setdiff(i1, top3), DYc)
  loo_city <- vapply(r_exp$cities, function(cj) { a <- cell_tab(cl, i0[r_exp$B$city_code[i0] != cj], DYc); est_cells(Z, t1$n, t1$S, a$n, a$S)$att }, numeric(1))
  W(data.table(quantity = c("leave_one_resident_out_min", "leave_one_resident_out_max", "drop_3_largest_decreases", "leave_one_municipality_out_min", "leave_one_municipality_out_max",
                            "median_change_toyono", "median_change_controls"),
               value = c(min(loo_res), max(loo_res), est_cells(Z, a3$n, a3$S, t0$n, t0$S)$att, min(loo_city), max(loo_city), median(DYc[i1, 1]), median(DYc[i0, 1]))), "other_quantities.csv")

  # ============================================================================
  # S4 Event study and fixed-effects models (Figures 4, 5(a-c); Table S1(c))
  #    Six-month bins of exactly six months: March 2018 - February 2025 for
  #    claims (k = -7 to 6) and March 2020 - February 2025 for app data (k = -3 to 6).
  # ============================================================================
  EV_C <- c(T0 - 42L, T0 + 41L); EV_S <- c(T0 - 18L, T0 + 41L)
  E <- rbind(event_study(panel_exp[t >= EV_C[1] & t <= EV_C[2]], r_exp$weights, c("total_expenditure", "noninpatient_expenditure", "outpatient_days"), "expenditure", USE_FIXEST),
             event_study(panel_steps[t >= EV_S[1] & t <= EV_S[2]], r_steps$weights, "daily_steps", "steps", USE_FIXEST),
             event_study(panel_steps[t >= EV_S[1] & t <= EV_S[2]], r_sm$weights, "self_monitoring_days", "self_monitoring", USE_FIXEST))
  W(E, "event_study.csv")
  # Three fixed-effects models for total medical expenditure: person + month / person + age cell x month /
  # person + month with the propensity-score weights. dp = Toyono x post-period
  dt <- panel_exp[, .(person_id, t, treat, post, total_expenditure)]; dt[, dp := treat * post][, w := r_exp$weights[.(dt$person_id), w]][, ageg := p[.(dt$person_id), agecell]]
  fe <- function(by_age = FALSE, weighted = FALSE) {
    if (USE_FIXEST) { fml <- if (by_age) total_expenditure ~ dp | person_id + t^ageg else total_expenditure ~ dp | person_id + t
      m <- if (weighted) fixest::feols(fml, dt, weights = ~w, cluster = ~person_id) else fixest::feols(fml, dt, cluster = ~person_id); c(est = unname(coef(m)["dp"]), se = unname(fixest::se(m)["dp"]))
    } else { f <- feols2(as.matrix(dt$total_expenditure), as.matrix(dt$dp), dt$person_id, if (by_age) dt$t * 10L + dt$ageg else dt$t, if (weighted) dt$w else rep(1, nrow(dt))); c(est = f$coef[1, 1], se = sqrt(f$V[[1]][1, 1])) }
  }
  W(rbind(data.table(spec = "twfe", t(fe())), data.table(spec = "twfe_agecell_month", t(fe(by_age = TRUE))), data.table(spec = "twfe_weighted", t(fe(weighted = TRUE)))), "robustness_twfe.csv"); rm(dt)
  say("S4 done: event study", if (USE_FIXEST) "(fixest)" else "(feols2)")

  # ============================================================================
  # S5 Alternative definitions of policy onset (Table 5(a))
  #    The main row of Table 5 repeats the estimates of S2.
  #    For each window (w0 to w1) and onset month Tf, the cohort is rebuilt from
  #    the unrestricted panels cm and st (at least min_m months on each side),
  #    so that an analysis with a fake onset is not conditioned on enrollment
  #    after September 2021. Months in "drop" are not used.
  # ============================================================================
  spec <- function(panel, ycols, covs, label, kind, Tf, w0, w1, drop = NULL, min_m = 12L) {
    s <- panel[t >= w0 & t <= w1]; if (!is.null(drop)) s <- s[t < drop[1] | t > drop[2]]
    s[, pp := as.integer(t >= Tf)]
    r <- run_did(s, p, ycols, covs, label, N_DIST2, postcol = "pp", min_m = min_m)$summary
    r[, .(kind = kind, spec = label, outcome, n_treat, n_ctrl, est = drdid, dist_lo, dist_hi, dist_p, n_districts)]
  }
  Y2 <- c("total_expenditure", "outpatient_days")
  S0 <- mi(2018, 1); E0 <- mi(2025, 3); S1 <- mi(2019, 10)
  skip_placebo_draws(r_exp$B, N_DIST2)                                      # stream only (see DESIGN NOTES)
  TP <- rbind(
    spec(cm, Y2, cv, "Onset 2021-03 (six months earlier)", "onset", mi(2021, 3), S0, E0),
    spec(cm, Y2, cv, "Onset 2022-06 (national grant)", "onset", mi(2022, 6), S0, E0),
    spec(cm, Y2, cv, "Mar-Aug 2021 excluded", "onset", mi(2021, 9), S0, E0, drop = c(mi(2021, 3), mi(2021, 8))),
    spec(cm, Y2, cv, "Pre-period Mar-Aug 2021 only", "onset", mi(2021, 9), mi(2021, 3), E0, min_m = 4L),
    { skip_placebo_draws(r_steps$B, N_DIST2); NULL },                        # stream only (see DESIGN NOTES)
    spec(st, "daily_steps", sv, "Onset 2021-03 (six months earlier)", "onset", mi(2021, 3), S1, E0, min_m = 6L),
    spec(st, "daily_steps", sv, "Onset 2022-06 (national grant)", "onset", mi(2022, 6), S1, E0, min_m = 6L),
    spec(st, "daily_steps", sv, "Mar-Aug 2021 excluded", "onset", mi(2021, 9), S1, E0, drop = c(mi(2021, 3), mi(2021, 8)), min_m = 6L),
    spec(st, "daily_steps", sv, "Fake onset 2020-09 (data to Aug 2021)", "placebo_time", mi(2020, 9), S1, mi(2021, 8), min_m = 5L))
  say("S5 done: policy onset")

  # ============================================================================
  # S6 Follow-up period (Table 5(c); exploratory)
  #    The post-period is split into months 1-18 (September 2021 - February
  #    2023) and months 19-43 (March 2023 - March 2025); the pre-period is that
  #    of the main analysis. The cohort is rebuilt for each window (12 eligible
  #    months; 6 valid months for steps). The later cohort is smaller because
  #    residents leave at age 75. The split point was chosen after inspecting
  #    the event study.
  # ============================================================================
  M18 <- mi(2023, 2)
  FU <- rbind(
    spec(cm, Y2, cv, "Follow-up: first 18 months (Sep 2021-Feb 2023)", "followup", mi(2021, 9), S0, M18),
    spec(cm, Y2, cv, "Follow-up: months 19-43 (Mar 2023-Mar 2025)", "followup", mi(2021, 9), S0, E0, drop = c(mi(2021, 9), M18)),
    spec(st, "daily_steps", sv, "Follow-up: first 18 months (Sep 2021-Feb 2023)", "followup", mi(2021, 9), S1, M18, min_m = 6L),
    spec(st, "daily_steps", sv, "Follow-up: months 19-43 (Mar 2023-Mar 2025)", "followup", mi(2021, 9), S1, E0, drop = c(mi(2021, 9), M18), min_m = 6L))
  TP <- rbind(TP, FU); W(TP, "onset_followup.csv"); say("S6 done: follow-up period")

  # ============================================================================
  # S7 Placebo tests in time (Table 5(b))
  #    Only months before policy onset are used; the cohort is rebuilt with at
  #    least 12 months on each side of a fake onset month, as in the main
  #    analysis. The first row places March-August 2021 in the fake post-period.
  # ============================================================================
  PT <- rbind(
    spec(cm, Y2, cv, "Fake onset 2020-09 (data to Aug 2021)", "placebo_time", mi(2020, 9), S0, mi(2021, 8)),
    spec(cm, Y2, cv, "Fake onset 2020-03 (data to Feb 2021)", "placebo_time", mi(2020, 3), S0, mi(2021, 2)),
    spec(cm, Y2, cv, "Fake onset 2019-09 (data to Aug 2020)", "placebo_time", mi(2019, 9), S0, mi(2020, 8)))
  W(PT[, .(spec, outcome, n_treat, n_ctrl, est, dist_lo, dist_hi, dist_p, n_districts)], "placebo_in_time.csv"); say("S7 done: placebo tests in time")

  # ============================================================================
  # S8 Check-up result recorded in the app (Table 4; Figure 5(d))
  #    Outcome: whether a check-up result is recorded in the app for the fiscal
  #    year (April to March); it measures recording in the app, not attendance.
  #    Results appear in the app only from the fiscal year of registration, so
  #    the cohort is limited to members of the medical-expenditure cohort who
  #    registered by March 2021 and were aged 40 or over in April 2020. A fiscal
  #    year counts when it has at least 6 eligible months before the 75th
  #    birthday. Pre-period: FY2020; post-period: mean of FY2022-2024. FY2021
  #    contains policy onset and is not used. Estimation and inference as in S2.
  # ============================================================================
  ck <- unique(read_input("checkups", select = c("person_id", "fy"), colClasses = list(character = "person_id")))[, fy := as.integer(fy)][, rec := 1]
  el <- panel_exp[, .(person_id, fy = (t - 1L) %/% 12L - as.integer((t - 1L) %% 12L + 1L < 4L))][, .(m = .N), by = .(person_id, fy)][m >= 6L]   # eligible months by fiscal year
  el <- merge(el, ck, by = c("person_id", "fy"), all.x = TRUE)[is.na(rec), rec := 0]
  Wd <- dcast(el, person_id ~ fy, value.var = "rec"); setkey(Wd, person_id)                # person x fiscal year (NA: year not counted)
  checkup_did <- function(label, post_fy, min_age = 40, reg_max = "2021-03", pre_fy = 2020L) {
    B <- p[.(Wd$person_id)]; keep <- !is.na(B$reg_ym) & B$reg_ym != "" & B$reg_ym <= reg_max & (mi(2020, 4) - ym_index(B$birth_ym)) / 12 >= min_age
    X <- Wd[keep]; pre <- X[[as.character(pre_fy)]]; post <- rowMeans(as.matrix(X[, as.character(post_fy), with = FALSE]), na.rm = TRUE)
    ok <- !is.na(pre) & !is.nan(post); ids <- X$person_id[ok]
    r <- run_did_core(p[.(ids)], matrix(pre[ok], dimnames = list(NULL, "checkup_record")), matrix(post[ok], dimnames = list(NULL, "checkup_record")), cv, "checkup", N_DIST)
    w <- r$weights[.(ids), w]; c0 <- r$d == 0
    list(r = r, ids = ids, w = w, row = r$summary[, .(spec = label, outcome, n_treat, n_ctrl, pre_T, post_T, pre_C, post_C, pre_Cw = weighted.mean(pre[ok][c0], w[c0]), post_Cw = weighted.mean(post[ok][c0], w[c0]),
                                                      drdid, dist_lo, dist_hi, dist_p, n_districts)])
  }
  ck_main <- checkup_did("Main: registered by Mar 2021; FY2020 vs FY2022-2024; aged 40 or over", 2022:2024)
  CK <- rbind(ck_main$row, checkup_did("FY2021 counted as post-period", 2021:2024)$row)
  W(CK, "checkup_did.csv")
  # Share with a record by fiscal year (Figure 5(d)): main cohort, Toyono and the weighted controls
  d_ck <- ck_main$r$d
  W(rbindlist(lapply(2020:2024, function(fy) { x <- Wd[.(ck_main$ids)][[as.character(fy)]]; o <- !is.na(x)
    data.table(fy = fy, toyono = mean(x[o & d_ck == 1]), controls_w = weighted.mean(x[o & d_ck == 0], ck_main$w[o & d_ck == 0]), n_toyono = sum(o & d_ck == 1), n_controls = sum(o & d_ck == 0)) })), "checkup_by_fy.csv")
  say("S8 done: check-up record")

  # ============================================================================
  # S9 Article tables and figures; run record
  # ============================================================================
  writeLines(c(paste("finished", format(Sys.time())), paste("DID_QUICK =", QUICK), paste("SEED =", SEED),
               paste("N_DIST =", N_DIST, " N_DIST2 =", N_DIST2, " N_DIST3 =", N_DIST3, " N_SKIP =", N_SKIP),
               paste("excluded municipalities:", paste(sort(EXCL_CITY), collapse = ","), "; excluded postal codes:", EXCL_POSTAL),
               paste("control municipalities:", SEL[role == "control", .N]),
               paste("fixed-effects models:", if (USE_FIXEST) paste("fixest", packageVersion("fixest")) else "feols2 (fixest not used)")),
             file.path(DIR_OUT, "run_settings.txt"))
  writeLines(capture.output(sessionInfo()), file.path(DIR_OUT, "sessionInfo.txt"))
  make_tables(DIR_OUT); make_figures(DIR_OUT, DIR_REP)
  say("ALL DONE. minutes:", round(as.numeric(difftime(Sys.time(), tic, units = "mins")), 1))
  if (QUICK) message("DID_QUICK = TRUE: intervals and p-values are NOT those of the article.")
  invisible(NULL)
}

pipeline_status <- function() {
  paths <- vapply(names(INPUTS), input_path, character(1))
  cat("Inputs (", DIR_DATA, "/):\n", sep = ""); for (s in names(INPUTS)) cat(sprintf("  %-14s %s\n", s, if (is.na(paths[[s]])) "MISSING" else basename(paths[[s]])))
  cat("Estimation outputs: ", if (file.exists(file.path(DIR_OUT, "run_settings.txt"))) paste(readLines(file.path(DIR_OUT, "run_settings.txt"))[1:2], collapse = "; ") else "none", "\n", sep = "")
}

if (!is.null(prepare_inputs())) {
  pipeline_status()
  message("Run run_all(force = TRUE) for the full pipeline. Smoke test: options(DID_QUICK = TRUE); run_all(force = TRUE)")
}
