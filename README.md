# Evaluating a smart city project in a small-sized city through residents' medical expenditure

Replication code for:

> Evaluating a smart city project in a small-sized city through residents'
> medical expenditure: A difference-in-differences study of Toyono Town, Japan.
> *Manuscript under review.*

This repository contains the R pipeline used to evaluate whether the smart city project of Toyono Town, Osaka Prefecture (national selection in August 2021; policy onset September 2021) was followed by a change in residents' medical expenditure. Registrants of the prefectural mHealth app who are enrolled in National Health Insurance (NHI) are followed at the individual level from January 2018 to March 2025, and Toyono registrants are compared with registrants in 29 non-selected municipalities by a person-level doubly robust difference-in-differences (DID) estimator. Because only one municipality was treated, 95% confidence intervals and p-values are derived from placebo estimates for pseudo-districts of the control municipalities. The pipeline reproduces all model-based quantities in the article: the main estimates for total and non-inpatient medical expenditure, the behavioral outcomes (daily steps, self-monitoring, outpatient visit days, check-up recording), the event studies, the alternative definitions of policy onset, the placebo tests in time, the split of the follow-up period, and the checks on samples, outcome scales, control groups and estimators.

The repository also holds a browser tool (`docs/index.html`) that runs the main estimator on a CSV panel chosen by the visitor, without the data leaving the browser (see "Web tool").

## Repository structure

```
├── did_medical_expenditure_pipeline.R   # Full estimation pipeline (v1.0.0)
├── did_functions.R                      # Doubly robust DID, pseudo-district placebo inference, event study
├── make_tables.R                        # Article tables (CSV) from the estimation outputs
├── make_figures.R                       # Figures 3-5 (PDF and PNG) from the estimation outputs
├── data/
│   └── schema.csv                       # Variable definitions and sources of the five input files and of the web-tool file (no data)
├── docs/
│   └── index.html                       # Web tool: DID in the browser (built page, served by GitHub Pages)
├── web/                                 # Source of the web tool
│   ├── did_core.py                      # The main estimator in Python (runs in the browser; importable)
│   ├── template.html                    # The page; did_core.py is inlined by the build script
│   ├── build_site.py                    # template.html + did_core.py -> docs/index.html
│   ├── tests/test_core.py               # Checks the point estimate against a row-wise computation
│   ├── requirements.txt
│   └── README.md                        # Method, CSV format, security and deployment of the web tool
├── .gitignore                           # Prevents accidental data/output commits
├── CITATION.cff
├── LICENSE
└── README.md
```

Running the pipeline creates `output/` (estimation CSVs and article tables), `report/` (figures) and `data/did_web_panel_cohort.csv` (the individual-level file read by the web tool). None of these is tracked in the repository.

## Data availability

No data are included in this repository. The five input files (`data/registrants.csv`, `data/claims_panel.csv`, `data/steps_panel.csv`, `data/records_panel.csv`, `data/checkups.csv`) are not redistributed and cannot be reconstructed from public sources. They are individual-level records of A-smile, the official mHealth app of Osaka Prefecture, linked by the prefecture to NHI claims, and were provided for approved academic research under an agreement with Osaka Prefecture that does not permit redistribution to third parties; researchers seeking access must apply to Osaka Prefecture under its designated data-use procedures (see the article's Data availability statement). `data/schema.csv` lists the variables of the five files (file, name, type, unit, definition, source, and access conditions) so that researchers who obtain an equivalent extract can run the pipeline without modification.

The pipeline also writes `data/did_web_panel_cohort.csv`, the medical-expenditure cohort as one person-by-month file for the web tool. It is derived from the five files, is individual-level data under the same conditions, and is not redistributed either; `.gitignore` keeps everything in `data/` except `schema.csv` out of the repository.

The step that turns the provided records into the five files is not part of this repository. As described in Section 2.3 of the article, registrants were assigned to municipalities by the postal code recorded in the app; claims were aggregated by person and month; eligible months were approximated as the months from the first claim to the recorded loss of eligibility or the end of the data; and daily steps and daily records (body weight, blood pressure) were summarized by person and month.

## Requirements

R pipeline:

- R ≥ 4.3 (the article's analyses were run on R 4.3.3 with `data.table` 1.14.10)
- Required package: `data.table`
- Optional packages: `R.utils` (only to read inputs supplied as `.csv.gz`), `fixest` (only with `options(DID_USE_FIXEST = TRUE)`)

```r
install.packages("data.table")
```

Web tool: a current browser is all a visitor needs. Python 3 with `numpy`, `pandas`, `scipy` and `matplotlib` (`web/requirements.txt`) is needed only to rebuild the page, to run `web/tests/test_core.py`, or to use `web/did_core.py` directly.

## How to run

1. Obtain an equivalent extract, arrange it as documented in `data/schema.csv`, and save the five files in `data/`.
2. Set the working directory to the repository root and run `source("did_medical_expenditure_pipeline.R", encoding = "UTF-8")` — loads the functions, validates the input files, then prints the status.
3. `run_all(force = TRUE)` — full pipeline (100 placebo draws per pseudo-district; 20 for the specification with continuous covariates). It also writes `data/did_web_panel_cohort.csv` for the web tool.
   For a quick smoke test (does **not** reproduce the published values): `options(DID_QUICK = TRUE); run_all(force = TRUE)`.

**Runtime.** The full pipeline takes roughly 15 minutes on the article's extract (24,678 persons in the medical-expenditure cohort); the smoke test takes about 2 minutes. `run_all(force = FALSE)` does not re-estimate when the outputs of a completed run exist; it only rebuilds the article tables and figures from them. Estimation always runs from the first step to the last (see Reproducibility notes).

## Output ↔ article mapping

| Output | Article element |
|---|---|
| `output/figure2_sample_flow.csv` (from `sample_flow.csv`, `control_selection.csv`) | Figure 2 (numbers in the sample flow) |
| `output/table2_cohort_characteristics.csv` (from `balance_expenditure.csv`) | Table 2 |
| `output/table3_medical_expenditure.csv` (from `did_summary.csv`, `robustness.csv`) | Table 3 |
| `output/table4_behavioral_outcomes.csv` (from `did_summary.csv`, `checkup_did.csv`, `event_study.csv`) | Table 4 |
| `output/table5_onset_placebo_followup.csv` (from `onset_followup.csv`, `placebo_in_time.csv`) | Table 5 |
| `output/tableS1_further_checks.csv` (from `robustness.csv`, `robustness_twfe.csv`, `other_quantities.csv`) | Table S1 |
| `output/tableS2_control_municipalities.csv` (from `control_selection.csv`) | Table S2 |
| `output/text_numbers.csv` | Numbers quoted in Sections 2.4, 3.1, 3.2 and 3.4.1 |
| `report/figure3_placebo_distribution` (from `placebo_distribution.csv`, `did_summary.csv`) | Figure 3 |
| `report/figure4_event_study_expenditure` (from `event_study.csv`) | Figure 4 |
| `report/figure5_behavioral_outcomes` (from `event_study.csv`, `checkup_by_fy.csv`) | Figure 5 |

The `table*.csv` files hold the cells as printed in the article (thousands separators, a true minus sign, intervals in brackets); the unrounded values are in the estimation CSVs named in parentheses. In those files, `drdid` (`est` in the files with one row per specification) is the doubly robust DID estimate in the unit of the outcome (JPY per person per month for medical expenditure), `did_raw` is the unadjusted difference in changes, `dist_lo`, `dist_hi` and `dist_p` are the placebo-based 95% CI and two-sided p-value, and `n_districts` is the number of pseudo-districts behind them. In `event_study.csv`, `k` indexes six-month bins from policy onset (`k = -1`, March to August 2021, is the reference), and `se` is clustered by person; these standard errors reflect person-level sampling error only and are narrower than the placebo-based intervals.

Table 1 (implementation timeline) is compiled from public documents, and Figure 1 (location map) and the flow chart of Figure 2 are drawn separately; they are not produced by the pipeline. The figures in `report/` are the direct output of `make_figures.R`; the article's figures were typeset from them. The remaining files in `output/` (`followup_summary.csv`, `pseudo_district_summary.csv`, `sample_flow_exclusion.csv`) hold the numbers quoted in the text.

## Web tool

`docs/index.html` is a static page that computes the article's main estimator in the visitor's browser: the person-level doubly robust DID, the placebo-based 95% CI and p-value from pseudo-districts, and the event study. The visitor chooses a person-by-month CSV (or `.csv.gz`), the columns for the outcome, the exposure group, the covariates, the area and the sub-area, and the policy onset; everything else is fixed as in the article (persons with at least 12 months on each side of the onset, 100 placebo draws per pseudo-district, 95% intervals, six-month event-study bins). The computation runs as Python in WebAssembly (Pyodide) on the visitor's machine, and the file is not sent anywhere.

- **Relation to the R pipeline.** `web/did_core.py` implements the main specification of `did_functions.R`. On a simulated panel of 1.1 million person-months the cohort, the means, the unadjusted and doubly robust estimates, the event-study coefficients and standard errors and the pre-trend test agree with the R code to about 1e-9. The placebo-based interval and p-value agree within Monte-Carlo error but not digit for digit, because the two languages use different random-number generators. The values in the article are those of the R pipeline.
- **From the R pipeline to the page.** Step S1 of the pipeline writes `data/did_web_panel_cohort.csv`: one row per person and eligible month of the medical-expenditure cohort, with the winsorized total medical expenditure, outpatient days, exposure group, age cell, sex, municipality and postal code (`data/schema.csv`). Chosen in the page with the columns below and policy onset 2021-09, this file returns the cohort, the pseudo-districts and the doubly robust estimates of S2 for total medical expenditure and outpatient days. On simulated inputs the page's estimates from this file equal those in `output/did_summary.csv`.

  | Page setting | Column |
  |---|---|
  | Person identifier | `person_id` |
  | Month | `month` |
  | Outcome | `total_expenditure` or `outpatient_days` |
  | Exposure group | `exposed` |
  | Covariates | `age_cell`, `sex` |
  | Area / sub-area | `city_code` / `postal_code` |

- **Scope.** The page covers one outcome at a time under the main specification. It does not winsorize the outcome, select control municipalities or build the cohort; the R pipeline does these before it writes the file. The other analyses of the article (alternative onsets, placebo tests in time, check-up recording, further checks) are in the R pipeline only.
- **Data.** No data file is part of the page or of this repository. The "Load demo data" button generates a small random panel in the browser with the columns of the analyzed file; its period (2001-01 to 2004-12, onset 2003-01), municipality codes (99xxxx) and postal codes (000-xxxx) are fictitious.
- **Publishing the page.** *Settings → Pages → Build and deployment → Source: Deploy from a branch → Branch: `main`, folder `/docs`*. The page is then served at `https://harukakato-omu.github.io/smartcity-medical-expenditure-did/`.
- **Rebuilding.** After editing `web/template.html` or `web/did_core.py`, run `python web/build_site.py` from the repository root and commit `docs/index.html`.

`web/README.md` documents the method step by step, the CSV format, the security design (Content-Security-Policy, no backend) and the checks that were run.

## Reproducibility notes

- One random seed (`SEED`) is set at the start of `run_all()`, and all placebo draws consume the same random-number stream in a fixed order. Point estimates do not depend on the seed; the placebo-based intervals and p-values do. For this reason the estimation steps cannot be run in isolation or in another order.
- The internal version that produced the article's values also drew placebos for a few specifications that the article does not report (a municipality-scale placebo in the main analysis, two sensitivity analyses, and a second run of the main specification). These specifications are not estimated here. At the points where they stood, the pipeline only advances the random-number stream by the same draws (`n_skip`, `skip_placebo_draws()`), so that the reported intervals and p-values are unchanged.
- The event study and the fixed-effects models are computed by `feols2()` in `did_functions.R`, a weighted two-way fixed-effects estimator with person-clustered standard errors, with which the article's values were obtained. `options(DID_USE_FIXEST = TRUE)` fits the same models with `fixest`; coefficients agree, and standard errors can differ slightly through the small-sample correction.
- v1.0.0 is a cleaned release of the internal pipeline that produced the manuscript results. The two versions were run on the same simulated inputs, with the smoke-test and the full settings, and every reported estimate, interval and p-value agreed.
- `output/run_settings.txt` and `output/sessionInfo.txt` record the settings and the exact R and package versions of each run.

## Citation

If you use this code, please cite the paper above (citation metadata for this repository is provided in `CITATION.cff`).

## License

MIT — see LICENSE. The license applies to the code only and does not extend to the A-smile and NHI claims data, which remain subject to the data-use conditions of Osaka Prefecture.

## Contact

Haruka Kato, Associate Professor, Osaka Metropolitan University
