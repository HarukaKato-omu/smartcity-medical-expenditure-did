# DID in the browser

Upload a person-by-month CSV panel, choose the outcome, the exposure group, the covariates, the area codes and the
policy onset, and get a doubly robust difference-in-differences (DID) estimate with placebo-based inference for a
single treated area — the summary table, the analysis report, the event study, the placebo distribution, and
downloadable `summary.txt` / `estimates.csv` / `plot.pdf` — **without the data ever leaving the browser**.

It runs the main estimator of this repository's R pipeline (`../did_functions.R`) as Python in WebAssembly
(Pyodide: numpy, pandas, scipy) inside a Web Worker on the visitor's machine.

**Web tool (GitHub Pages):** `../docs/index.html`, served at
`https://harukakato-omu.github.io/smartcity-medical-expenditure-did/` once Pages is enabled.

## What it computes

| Step | Implementation (as in the R replication code) |
|---|---|
| Cohort | persons with at least 12 observed months on each side of the policy onset |
| Outcome | person-level change: post-period monthly mean minus pre-period monthly mean |
| Estimator | doubly robust DID for two-period panels (Sant'Anna and Zhao, 2020): propensity score (logistic) and outcome regression among the controls, both on the selected covariate categories, computed on covariate cells |
| Inference | sub-areas of each control area, sorted by code, are bundled into pseudo-districts at least as large as the exposed group; from each, 100 groups of the same size are drawn without replacement and treated as exposed, with all controls outside the district as their controls |
| Interval and p | 95% CI = estimate − (97.5th, 2.5th percentile of the placebo estimates); two-sided p = twice the smaller tail share, with the estimate counted once |
| Event study | six-month bins from the onset (reference: the six months before it), person and month fixed effects, weights from the propensity score, standard errors clustered by person, joint test of the pre-period coefficients |
| Balance | standardized mean differences of the covariate categories and of the pre-period outcome, before and after weighting (written to `estimates.csv`) |
| Text | summary table and a plain-language report |
| Figure | matplotlib: event study and placebo distribution |

On a simulated panel of 1.1 million person-months, `did_core.py` matches the R code to about 1e-9 in every analytic
quantity (cohort, means, unadjusted and doubly robust estimates, event-study coefficients, standard errors and
pre-trend p, balance) and within Monte-Carlo noise in the placebo-based interval and p-value, which depend on the
random-number generator. `tests/test_core.py` checks the point estimate against a row-wise computation.

**The specification is fixed and not adjustable from the page** (doubly robust DID on person-level changes,
persons with at least 12 observed months on each side of the onset, 100 draws per pseudo-district, 95% intervals,
seed 20261126, six-month event-study bins). The analytic choices a visitor makes are the columns and the policy onset,
and both are written into the header of every downloaded `summary.txt`. This is deliberate: a public tool that exposes estimator switches invites
specification searching. The page does not transform the outcome (no winsorization) and does not select control
areas; both belong to the research design and are done before upload.

## Layout

```
web/did_core.py           the algorithm (also importable in Python: see below)
web/template.html         the page; {{DID_CORE}} is inlined by the build script
web/build_site.py         template.html + did_core.py -> docs/index.html
web/tests/test_core.py    runs the core on the generated demo panel and checks the point estimate
docs/index.html           the built page served by GitHub Pages (at the repository root, as Pages requires)
```

No data file is part of the repository. The "Load demo data" button generates a random panel in the browser
(`did_core.make_demo()`: a small panel of one exposed town and 12 control municipalities with a built-in decrease
after onset, with the columns of the file analyzed in the article, a fictitious period and fictitious area codes); it is not
derived from any real data.

## Deploy on GitHub Pages

1. Push the repository to GitHub.
2. *Settings → Pages → Build and deployment → Source: Deploy from a branch → Branch: `main`, folder `/docs`*.
3. The page is served at `https://harukakato-omu.github.io/smartcity-medical-expenditure-did/`.

After editing `template.html` or `did_core.py`, rebuild from the repository root and commit `docs/index.html`:

```
python web/build_site.py
```

(`--repo-url URL` changes the repository link shown on the page, e.g. for a fork.)

The page loads the Python runtime from the Pyodide CDN (`https://cdn.jsdelivr.net/pyodide/v314.0.7/full/`,
cached by the browser after first use) and Plotly from cdnjs. Nothing else is fetched; the CSV is parsed and
analysed locally. `docs/index.html` also works when opened directly from disk.

## Security: why the data cannot leave the browser

1. **No backend.** The page is a static file; there is no server, database or form. The CSV is read with
   the File API into memory and passed to an ES-module Web Worker in the same tab, where Pyodide computes
   everything. Downloads (summary.txt, estimates.csv, PDF/PNG) are generated locally.
2. **Only three kinds of requests, all downloads, all before/independent of the data:** the Python runtime
   and packages from `cdn.jsdelivr.net` (pinned: Pyodide 314.0.7), Plotly 2.35.3 from `cdnjs.cloudflare.com`,
   IBM Plex from Google Fonts. No request carries file contents.
3. **Enforced by the browser.** `docs/index.html` declares a Content-Security-Policy:
   `connect-src https://cdn.jsdelivr.net` (no other connection can be opened), `worker-src` limited to the page's own
   worker and the pinned runtime, `form-action 'none'`,
   `img-src 'self' data: blob:` (no tracking pixels), `script-src` limited to the file and the two pinned CDNs,
   `object-src 'none'`, `base-uri 'none'`. `'unsafe-eval'` is required by Pyodide's Emscripten glue
   (WebAssembly + EM_JS); it does not open a network path.
4. **Verifiable.** DevTools → Network while running an analysis shows only those hosts and no POST;
   after "Runtime ready", disconnecting from the network does not stop the analysis.
5. **Auditable.** One readable HTML file; libraries pinned by version. GitHub Pages runs no server-side code.
6. **Out of scope.** Browser extensions and the machine itself; the CDNs see an ordinary download request
   (IP address, no data). Whether a data-use agreement allows processing on the visitor's own machine in this
   way is for the visitor to confirm. For fully offline use, self-host the Pyodide distribution next to the
   page and change `PYODIDE_INDEX` in `template.html`.

## CSV format

For the article, the file is `data/did_web_panel_cohort.csv`, written by step S1 of the R pipeline
(`../did_medical_expenditure_pipeline.R`; variables in `../data/schema.csv`). It is individual-level data and is not
part of the repository.

A plain `.csv` or a gzip-compressed `.csv.gz` can be chosen; a compressed file is decompressed in the browser.

One header row; one row per person and month (months without a row are treated as not observed).

```
person_id,month,total_expenditure,outpatient_days,exposed,age_cell,sex,city_code,postal_code
1,2001-01,11850.0,1,1,70-71,M,990010,000-0102
1,2001-02,24093.0,2,1,70-71,M,990010,000-0102
...
```

These rows are from the demo data ("Download demo data (CSV)" on the page, `did_core.make_demo()` in Python).
The demo data are random numbers with the columns of the file analyzed in the article: a small panel (about
40,000 rows, 2 MB) of monthly records for one exposed town and 12 control municipalities, rows ending before the
75th birthday, persons entering and leaving, and a decrease built in after the onset. The period (2001-01 to
2004-12, onset 2003-01), the municipality codes (99xxxx) and the postal codes (000-xxxx) are fictitious; no real
record is included.

| Column | Role |
|---|---|
| person identifier | any string or number |
| month | `2021-09`, `2021/09`, `2021-09-01` or `202109` |
| outcome | numeric; prepared before upload (e.g. winsorized expenditure) |
| exposure group | 1 for persons in the exposed area, 0 for the controls; fixed for each person |
| covariates (optional) | categories fixed before the policy (age band, sex); at most 20 distinct values each |
| area (optional) | unit within which sub-areas are bundled, e.g. municipality |
| sub-area (optional) | e.g. postal code; without it, each control area is one placebo unit |

Without an area column only the point estimate is reported. UTF-8 (with or without BOM) and Shift_JIS are
accepted; Japanese headers are fine. The file is held in the browser's memory, so keep only the columns you need;
in native Python the 1.1-million-row panel above (49 MB) takes about 10 seconds and 0.7 GB.

The page itself was run in Chrome against Pyodide 314.0.7 (served locally in place of the CDN): the demo, a CSV
upload and a `.csv.gz` upload return the same estimate and interval as native Python, and a random panel of 2.0
million rows (95 MB as CSV, 12 MB as `.csv.gz`) loads in about 20 seconds and runs in about 20 to 30 seconds. Served
over http(s) the computation runs in a Web Worker; opened as a local file it runs on the page's own thread.

## Using the core from Python

```python
import pandas as pd, did_core
df = pd.read_csv("panel.csv")
P = did_core.prepare(df, "person_id", "month", "total_expenditure", "exposed", ["age_cell", "sex"], "city_code", "postal_code")
res = did_core.run_did(P, onset="2021-09", min_periods=12)
print(did_core.summary_text(res))
print(did_core.report_text(res))
open("plot.pdf", "wb").write(did_core.make_figure(res, "pdf"))
open("estimates.csv", "w").write(did_core.estimates_csv(res))
```

Run it from `web/` (or add `web/` to `sys.path`). Requirements: `numpy pandas scipy` (+ `matplotlib` for the figure). Tested natively with numpy 2.5, pandas 3.0 and scipy 1.18, and in the browser with Pyodide 314.0.7 (numpy 2.4, pandas 3.0, scipy 1.18).

## Use, citation and responsible use

- **License.** Code and page: MIT (see `../LICENSE`). Use, copy, modify and redistribute freely — academic,
  institutional or commercial — keeping the copyright notice. Outputs computed from your own data are yours.
- **Citation.** If the tool or its outputs appear in a paper, report, thesis or policy document, please cite
  the software and the paper that set out the design. `../CITATION.cff` describes this repository;
  GitHub shows it under "Cite this repository".

  > Kato, H. (2026). *DID in the Browser: person-level difference-in-differences with placebo inference from a CSV panel* (Version 1.0) [Software]. https://github.com/HarukaKato-omu/smartcity-medical-expenditure-did
  >
  > Kato, H. (under review). Evaluating a smart city project in a small-sized city through residents' medical expenditure: A difference-in-differences study of Toyono Town, Japan.

- **Responsible use.** The computation is only as valid as the research design around it: running an
  arbitrary panel through the page does not produce a causal estimate. Learn from the paper how the exposure,
  the control areas, the covariates and the onset were chosen, and what the estimate could and could not show
  (one treated area, a self-selected cohort, dependence on the reference period and on a few large changes),
  before interpreting or publishing an output. The author accepts no responsibility for conclusions drawn
  from misuse.

## Acknowledgment

This tool is an outcome of research supported by the following grants. Haruka Kato was supported by the JST COI-Next
(JPMJPF2115) and OMU Co-Creation Research Incubation Fund.

本ツールは、JST 共創の場形成支援プログラム（COI-NEXT、JPMJPF2115）および大阪公立大学
都市シンクタンク共創研究グループ結成支援事業の支援を受けた研究の成果物です。

## References

- Sant'Anna, P.H.C., Zhao, J. (2020). Doubly robust difference-in-differences estimators. *Journal of Econometrics*, 219, 101–122. https://doi.org/10.1016/j.jeconom.2020.06.003
- Conley, T.G., Taber, C.R. (2011). Inference with "difference in differences" with a small number of policy changes. *Review of Economics and Statistics*, 93, 113–125. https://doi.org/10.1162/REST_a_00049
- Ferman, B., Pinto, C. (2019). Inference in differences-in-differences with few treated groups and heteroskedasticity. *Review of Economics and Statistics*, 101, 452–467. https://doi.org/10.1162/rest_a_00759

---

### 日本語メモ（公開手順）

1. リポジトリ `smartcity-medical-expenditure-did` を GitHub に push する。
2. *Settings → Pages → Source: Deploy from a branch → main / `/docs`* を選ぶ。
3. 数分後 `https://harukakato-omu.github.io/smartcity-medical-expenditure-did/` で公開される。
4. `web/template.html` や `web/did_core.py` を直した後は、リポジトリの直下で `python web/build_site.py` を実行して `docs/index.html` を作り直し、commit する。

計算はすべて閲覧者のブラウザ内（Pyodide）で完結し、CSV はどこにも送信されない。データファイルはリポジトリに含めていない（デモデータはブラウザ内で生成する乱数で、論文のファイルと同じ形をとるが、期間・市町村コード・郵便番号はすべて架空）。
