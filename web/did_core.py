"""
Person-level difference-in-differences (DID) for the browser.

Implements the estimator and the inference of the replication code
(https://github.com/HarukaKato-omu/smartcity-medical-expenditure-did):

* doubly robust DID for two-period panels (Sant'Anna and Zhao, 2020) on
  person-level changes (post-period mean minus pre-period mean), with discrete
  covariates handled as cells;
* placebo-based intervals and p-values for a single treated area: sub-areas of
  the control areas are bundled into pseudo-districts at least as large as the
  exposed group, same-sized groups are drawn from each pseudo-district, and the
  same estimator is applied (Conley and Taber, 2011; Ferman and Pinto, 2019);
* an event study in six-month bins with person and month fixed effects,
  propensity-score weights and standard errors clustered by person.

Only numpy, pandas and scipy are required (matplotlib for the static figure).
"""
import io
import json
import math
import re
import time

import numpy as np
import pandas as pd
from scipy import stats

BIN = 6  # months per event-study bin


# --------------------------------------------------------------------------- #
# Data loading
# --------------------------------------------------------------------------- #
def month_index(values):
    """'YYYY-MM', 'YYYY/MM', 'YYYY-MM-DD' or 'YYYYMM' -> running month index (year * 12 + month); NaN if unparseable."""
    s = pd.Series(values).astype(str).str.strip()
    m = s.str.extract(r"^(\d{4})\D(\d{1,2})(?:\D.*)?$")
    m2 = s.str.extract(r"^(\d{4})(\d{2})(?:\d{2})?$")
    y = pd.to_numeric(m[0].fillna(m2[0]), errors="coerce")
    mo = pd.to_numeric(m[1].fillna(m2[1]), errors="coerce")
    ok = mo.between(1, 12) & y.between(1900, 2200)
    return (y * 12 + mo).where(ok)


def month_label(t):
    t = int(t)
    return f"{(t - 1) // 12:04d}-{(t - 1) % 12 + 1:02d}"


def describe(df):
    """Column summary used by the page to suggest roles."""
    info = {"columns": [], "n_rows": int(len(df))}
    head = df.head(2000)
    for c in df.columns:
        col = df[c]
        numeric = pd.to_numeric(col, errors="coerce")
        n_num = int(numeric.notna().sum())
        vals = numeric.dropna().unique()
        info["columns"].append({
            "name": c,
            "numeric": bool(n_num >= len(col) * 0.9),
            "binary": bool(len(vals) > 0 and set(vals.tolist()) <= {0, 1}),
            "month": bool(month_index(head[c]).notna().mean() >= 0.9) if len(head) else False,
            "n_unique": int(col.nunique(dropna=True)),
            "n_missing": int(col.isna().sum()),
        })
    info["preview"] = df.head(5).astype(str).values.tolist()
    return info


def load_csv(text):
    """Parse CSV text -> (DataFrame, column summary)."""
    df = pd.read_csv(io.StringIO(text), low_memory=False)
    df.columns = [str(c).strip() for c in df.columns]
    return df, describe(df)


DEMO_FIRST, DEMO_LAST, DEMO_ONSET = "2001-01", "2004-12", "2003-01"      # fictitious period of the demo panel
DEMO_COLUMNS = {"id": "person_id", "time": "month", "y": "total_expenditure", "group": "exposed",
                "covs": ["age_cell", "sex"], "area": "city_code", "block": "postal_code"}


def make_demo(seed=14):
    """Small simulated person x month panel for the demo button. Random numbers, NOT real data.

    The columns follow the file analyzed in the article (monthly claims of one exposed town and its control
    municipalities, rows ending before the 75th birthday, persons entering and leaving the scheme), but the panel
    is kept small, the period (2001-01 to 2004-12, onset 2003-01), the municipality codes (99xxxx) and the postal
    codes (000-xxxx) are fictitious, and a decrease after the onset is built into the exposed town.
    """
    rng = np.random.default_rng(seed)
    ip = np.intp                                                         # counts and indices must be intp (32-bit in the browser)
    t0, t1, onset = (int(month_index(pd.Series([m])).iloc[0]) for m in (DEMO_FIRST, DEMO_LAST, DEMO_ONSET))
    t_ref = onset + 8                                                    # month at which the age band is taken
    n_areas = 13                                                         # exposed town + 12 control municipalities
    cells = np.array(["54 or under", "55-64", "65-69", "70-71", "72", "73", "74"])
    lo = np.array([40, 55, 65, 70, 72, 73, 74]) * 12                     # age in months at t_ref, lower bound
    hi = np.array([55, 65, 70, 72, 73, 74, 75]) * 12
    sizes = np.concatenate([[28], rng.integers(50, 101, n_areas - 1)]).astype(ip)
    n = int(sizes.sum())
    k = np.repeat(np.arange(n_areas, dtype=ip), sizes)                   # area index of each person
    exposed = (k == 0).astype(np.int64)
    block = np.empty(n, dtype=np.int64)                                  # postal codes of unequal size within each area
    for a in range(n_areas):
        nb = int(rng.integers(3, 7))
        block[k == a] = rng.choice(np.arange(1, nb + 1), int(sizes[a]), p=rng.dirichlet(np.full(nb, 1.5)))
    p_cell = np.where(exposed[:, None] == 1, [0.10, 0.17, 0.28, 0.17, 0.10, 0.10, 0.08], [0.24, 0.24, 0.24, 0.12, 0.06, 0.05, 0.05])
    c = (rng.random(n)[:, None] > np.cumsum(p_cell, axis=1)).sum(axis=1).clip(0, 6).astype(ip)
    age_ref = lo[c] + np.floor(rng.random(n) * (hi[c] - lo[c])).astype(np.int64)
    t75 = t_ref - age_ref + 75 * 12                                      # month of the 75th birthday
    sex = rng.choice(np.array(["F", "M"]), n, p=[0.58, 0.42])
    start = np.where(rng.random(n) < 0.8, t0, rng.integers(t0, onset + 4, n))
    end = np.minimum(np.where(rng.random(n) < 0.88, t1, rng.integers(onset - 3, t1 + 1, n)), t75 - 1)
    length = np.maximum(end - start + 1, 0).astype(ip)
    who = np.repeat(np.arange(n, dtype=ip), length)
    t = np.repeat(start, length) + (np.arange(int(length.sum())) - np.repeat(np.cumsum(length) - length, length))
    base = np.exp(rng.normal(9.2, 0.45, n)) * np.array([1.0, 1.05, 1.2, 1.3, 1.35, 1.35, 1.4])[c]
    visits = rng.gamma(4.0, 0.3, n)                                      # person's usual outpatient days in a month with care
    m = len(t)
    post_exposed = (exposed[who] == 1) & (t >= onset)
    any_care = rng.random(m) < 0.7
    y = base[who] * (1 + 0.004 * (t - t0)) * np.exp(rng.normal(0, 0.6, m)) * any_care
    y = np.where(post_exposed, 0.8 * y, y)                               # built-in decrease after the onset
    days = np.where(any_care, 1 + rng.poisson(visits[who] * np.where(post_exposed, 0.8, 1.0)), 0)
    labels = np.array([month_label(v) for v in range(t0, t1 + 1)])
    postal = np.array([f"000-{a + 1:02d}{b:02d}" for a, b in zip(k.tolist(), block.tolist())])
    return pd.DataFrame({
        "person_id": (who + 1).astype(np.int64), "month": labels[(t - t0).astype(ip)],
        "total_expenditure": np.round(y), "outpatient_days": days.astype(np.int64), "exposed": exposed[who],
        "age_cell": cells[c[who]], "sex": sex[who],
        "city_code": (990010 + 10 * k.astype(np.int64))[who], "postal_code": postal[who]})


# --------------------------------------------------------------------------- #
# Analysis frame
# --------------------------------------------------------------------------- #
def prepare(df, id_col, time_col, y_col, group_col, cov_cols=(), area_col=None, block_col=None):
    """Validate the selected columns and build the arrays used by run_did()."""
    cov_cols = [c for c in cov_cols if c not in (id_col, time_col, y_col, group_col)]
    notes = []
    t = month_index(df[time_col])
    if t.isna().any():
        bad = df[time_col][t.isna()].astype(str).head(3).tolist()
        raise ValueError(f"Unparseable months in column '{time_col}': {bad} (use YYYY-MM)")
    y = pd.to_numeric(df[y_col], errors="coerce")
    keep = y.notna().to_numpy() & df[id_col].notna().to_numpy()
    if (~keep).any():
        notes.append(f"{int((~keep).sum())} row(s) with a missing outcome or identifier were dropped")
    pid, ids = pd.factorize(df[id_col].astype(str), sort=True)
    pid, t, y = pid[keep], t.to_numpy()[keep].astype(np.int64), y.to_numpy()[keep].astype(float)
    if pd.DataFrame({"p": pid, "t": t}).duplicated().any():
        raise ValueError(f"Some persons have more than one row for the same month (columns '{id_col}', '{time_col}')")
    n = len(ids)
    first = np.full(n, -1, dtype=np.int64)
    idx = np.flatnonzero(keep)
    first[pid[::-1]] = idx[::-1]                                         # first kept row of each person
    seen = first >= 0

    def person_level(col):
        v = df[col].to_numpy()[np.where(seen, first, 0)]
        return np.where(seen, v.astype(object), None)

    g = pd.to_numeric(pd.Series(person_level(group_col)), errors="coerce").to_numpy()
    if not set(np.unique(g[seen & ~np.isnan(g)]).tolist()) <= {0.0, 1.0} or np.isnan(g[seen]).any():
        raise ValueError(f"Exposure column '{group_col}' must be 1 for the exposed group and 0 for the controls")
    gr = pd.to_numeric(df[group_col], errors="coerce").to_numpy()[keep]
    if (gr != g[pid]).any():
        raise ValueError(f"Exposure column '{group_col}' changes within a person; the exposure group must be fixed (place of residence)")
    covs = {}
    for c in cov_cols:
        v = pd.Series(person_level(c)).astype(str)
        if v[seen].nunique() > 20:
            raise ValueError(f"Covariate '{c}' has more than 20 distinct values; group it into categories (e.g. age bands) first")
        if (df[c].astype(str).to_numpy()[keep] != v.to_numpy()[pid]).any():
            notes.append(f"covariate '{c}' varies within some persons; the first value of each person is used")
        covs[c] = v.to_numpy()
    area = pd.Series(person_level(area_col)).astype(str).to_numpy() if area_col else None
    block = pd.Series(person_level(block_col)).astype(str).to_numpy() if block_col else np.full(n, "", dtype=object)
    return {"pid": pid, "t": t, "y": y, "ids": np.asarray(ids), "seen": seen, "group": np.where(seen, g, 0).astype(int),
            "covs": covs, "area": area, "block": block, "notes": notes,
            "cols": {"id": id_col, "time": time_col, "y": y_col, "group": group_col, "covs": list(covs), "area": area_col, "block": block_col}}


# --------------------------------------------------------------------------- #
# Doubly robust DID on covariate cells
# --------------------------------------------------------------------------- #
def make_cells(cov_codes):
    """Persons with the same covariate values form one cell. Returns (cell index, cell-level design matrix)."""
    n = len(next(iter(cov_codes.values()))) if cov_codes else 0
    if not cov_codes:
        return np.zeros(n, dtype=np.int64), np.ones((1, 1))
    M = np.column_stack(list(cov_codes.values()))
    key, cell = np.unique(M, axis=0, return_inverse=True)
    cols = [np.ones(len(key))]
    for j in range(key.shape[1]):
        for lv in np.unique(key[:, j])[1:]:                             # dummies, first level dropped
            cols.append((key[:, j] == lv).astype(float))
    return cell.ravel(), np.column_stack(cols)


def _solve(A, b):
    try:
        return np.linalg.solve(A, b)
    except np.linalg.LinAlgError:
        return np.linalg.lstsq(A, b, rcond=None)[0]


def _expit(x):
    return 1.0 / (1.0 + np.exp(-np.clip(x, -30, 30)))


def logit_cells(Z, n1, n0):
    """Propensity score by cell: maximum likelihood (Newton's method) with n1 exposed and n0 control persons per cell."""
    b = np.zeros(Z.shape[1])
    n = n1 + n0
    ridge = 1e-8 * np.eye(Z.shape[1])                                   # stabilizes draws in which a level has no exposed person
    for _ in range(100):
        mu = _expit(Z @ b)
        st = _solve(Z.T @ (Z * (n * mu * (1 - mu))[:, None]) + ridge, Z.T @ (n1 - n * mu))
        b = b + st
        if np.max(np.abs(st)) < 1e-10:
            break
    return _expit(Z @ b)


def est_cells(Z, n1, S1, n0, S0):
    """Doubly robust DID (Sant'Anna and Zhao, 2020) from cell counts n and cell sums S of the person-level change."""
    ps = logit_cells(Z, n1, n0)
    odds = ps / (1 - ps)
    beta = _solve(Z.T @ (Z * n0[:, None]), Z.T @ S0)                    # outcome regression among the controls
    pred = Z @ beta
    att = np.sum(S1 - n1 * pred) / np.sum(n1) - np.sum(odds * (S0 - n0 * pred)) / np.sum(odds * n0)
    return att, ps


def make_districts(area, block, i0, n_t):
    """Pseudo-districts: within each control area, sub-areas sorted by code are bundled until they hold n_t persons."""
    out = []
    a0, b0 = area[i0], block[i0]
    for a in sorted(set(a0.tolist())):
        ii = i0[a0 == a]
        bb = b0[a0 == a]
        cur, blk = [], []
        for b in sorted(set(bb.tolist())):
            cur.extend(ii[bb == b].tolist())
            if len(cur) >= n_t:
                blk.append(cur)
                cur = []
        if cur:
            if blk:
                blk[-1].extend(cur)
            else:
                blk.append(cur)
        out.extend(np.asarray(x) for x in blk if len(x) >= n_t)
    return out


def p_equal_tail(plac, a):
    n = len(plac)
    return min(1.0, 2 * min((1 + np.sum(plac <= a)) / (n + 1), (1 + np.sum(plac >= a)) / (n + 1)))


# --------------------------------------------------------------------------- #
# Event study: person and month fixed effects, weights, person-clustered errors
# --------------------------------------------------------------------------- #
def feols2(y, X, f1, f2, w, tol=1e-9, maxit=5000):
    """Weighted least squares with two sets of fixed effects (alternating projections) and a cluster-robust variance (clusters f1)."""
    n1, n2 = int(f1.max()) + 1, int(f2.max()) + 1
    w1, w2, sw = np.bincount(f1, w, n1), np.bincount(f2, w, n2), w.sum()

    def demean(v):
        s0 = math.sqrt(np.sum(w * v * v) / sw)
        if s0 == 0:
            return v
        for _ in range(maxit):
            v1 = v - (np.bincount(f1, v * w, n1) / w1)[f1]
            v1 = v1 - (np.bincount(f2, v1 * w, n2) / w2)[f2]
            d = math.sqrt(np.sum(w * (v1 - v) ** 2) / sw)
            v = v1
            if d < tol * s0:
                break
        return v

    yd = demean(y)
    Xd = np.column_stack([demean(X[:, j].astype(float)) for j in range(X.shape[1])])
    A = np.linalg.inv(Xd.T @ (Xd * w[:, None]))
    b = A @ (Xd.T @ (w * yd))
    G, N, K = n1, len(y), X.shape[1] + n2 - 1
    adj = G / (G - 1) * (N - 1) / (N - K)
    e = yd - Xd @ b
    Sg = np.column_stack([np.bincount(f1, Xd[:, j] * w * e, n1) for j in range(X.shape[1])])
    return b, A @ (Sg.T @ Sg) @ A * adj


# --------------------------------------------------------------------------- #
# Main entry point
# --------------------------------------------------------------------------- #
def run_did(P, onset, min_periods=12, n_draws=100, seed=20261126, alpha=0.05, progress=None):
    """P: output of prepare(); onset: first post-period month ('YYYY-MM' or month index)."""
    t_start = time.time()
    say = progress or (lambda *_: None)
    T0 = int(month_index([onset])[0]) if isinstance(onset, str) else int(onset)
    pid, t, y, n = P["pid"], P["t"], P["y"], len(P["ids"])
    if not (t.min() < T0 <= t.max()):
        raise ValueError("The policy onset must lie inside the observed months, with months on both sides")
    post = t >= T0
    n_pre, n_post = np.bincount(pid[~post], minlength=n), np.bincount(pid[post], minlength=n)
    in_cohort = (n_pre >= min_periods) & (n_post >= min_periods)
    if not in_cohort.any():
        raise ValueError(f"No person has at least {min_periods} months on each side of the onset")
    with np.errstate(invalid="ignore", divide="ignore"):
        pre_m = np.bincount(pid[~post], y[~post], n) / n_pre
        post_m = np.bincount(pid[post], y[post], n) / n_post
    ix = np.flatnonzero(in_cohort)                                      # cohort, in sorted identifier order
    d = P["group"][ix]
    PRE, POST = pre_m[ix], post_m[ix]
    DY = POST - PRE
    i1, i0 = np.flatnonzero(d == 1), np.flatnonzero(d == 0)
    n_t, n_c = len(i1), len(i0)
    if n_t == 0 or n_c == 0:
        raise ValueError(f"The cohort holds {n_t} exposed and {n_c} control persons; both groups are needed")

    # cells and the main estimate
    cov_codes = {c: pd.factorize(v[ix], sort=True)[0] for c, v in P["covs"].items()}
    cov_codes = {c: v for c, v in cov_codes.items() if len(np.unique(v)) > 1}
    cell, Z = (make_cells(cov_codes) if cov_codes else (np.zeros(len(ix), dtype=np.int64), np.ones((1, 1))))
    K = Z.shape[0]
    tab = lambda idx: (np.bincount(cell[idx], minlength=K).astype(float), np.bincount(cell[idx], DY[idx], K))
    n1, S1 = tab(i1)
    n0, S0 = tab(i0)
    att, ps = est_cells(Z, n1, S1, n0, S0)
    w = np.where(d == 1, 1.0, (ps / (1 - ps))[cell])
    say("estimate")

    # placebo inference at sub-area scale
    plac, districts = np.empty(0), []
    if P["area"] is not None and n_draws > 0:
        districts = make_districts(P["area"][ix], P["block"][ix], i0, n_t)
        rng = np.random.default_rng(seed)
        plac = np.empty(len(districts) * n_draws)
        r = 0
        for j, ij in enumerate(districts):
            nj, Sj = tab(ij)
            no, So = n0 - nj, S0 - Sj                                   # all controls outside the district
            for _ in range(n_draws):
                a = ij[rng.choice(len(ij), n_t, replace=False)]
                na, Sa = tab(a)
                plac[r] = est_cells(Z, na, Sa, no, So)[0]
                r += 1
            if j % 5 == 4 or j == len(districts) - 1:
                say(("placebo", j + 1, len(districts)))
    have = len(plac) > 0
    ci_lo = att - np.quantile(plac, 1 - alpha / 2) if have else None
    ci_hi = att - np.quantile(plac, alpha / 2) if have else None

    # covariate balance (standardized mean differences before and after weighting)
    bal = []

    def smd_row(name, v):
        vt, vc = v[i1], v[i0]
        den = math.sqrt((np.var(vt, ddof=1) + np.var(vc, ddof=1)) / 2) if n_t > 1 and n_c > 1 else float("nan")
        mcw = np.average(vc, weights=w[i0])
        ok = den > 0                                                   # False for NaN and for a variable without variation
        bal.append({"variable": name, "mean_exposed": float(vt.mean()), "mean_controls": float(vc.mean()), "mean_controls_weighted": float(mcw),
                    "smd_unweighted": float((vt.mean() - vc.mean()) / den) if ok else None, "smd_weighted": float((vt.mean() - mcw) / den) if ok else None})
    for c, v in P["covs"].items():
        vv = v[ix]
        for lv in sorted(set(vv.tolist())):
            smd_row(f"{c} = {lv}", (vv == lv).astype(float))
    smd_row("pre-period outcome (not adjusted for)", PRE)

    # event study in complete six-month bins
    es, pre_p = [], None
    k_min, k_max = math.ceil((t.min() - T0) / BIN), (t.max() - T0 + 1) // BIN - 1
    if k_min <= -2 and k_max >= 0:
        pos = np.full(n, -1, dtype=np.int64)
        pos[ix] = np.arange(len(ix))
        k = np.floor_divide(t - T0, BIN)
        rows = (pos[pid] >= 0) & (k >= k_min) & (k <= k_max)
        f1, tt, kk, yy = pos[pid][rows], t[rows], k[rows], y[rows]
        ks = [v for v in range(k_min, k_max + 1) if v != -1]
        X = np.column_stack([((kk == v) & (d[f1] == 1)).astype(float) for v in ks])
        f1c = pd.factorize(f1)[0]
        say("event study")
        b, V = feols2(yy, X, f1c, pd.factorize(tt)[0], w[f1])
        se = np.sqrt(np.diag(V))
        pre_i = [i for i, v in enumerate(ks) if v < 0]
        if pre_i:
            bp = b[pre_i]
            pre_p = float(stats.chi2.sf(bp @ np.linalg.solve(V[np.ix_(pre_i, pre_i)], bp), len(pre_i)))
        z = stats.norm.ppf(1 - alpha / 2)
        es = [{"bin": int(v), "from": month_label(T0 + v * BIN), "to": month_label(T0 + v * BIN + BIN - 1), "coef": float(bb), "se": float(s),
               "lower": float(bb - z * s), "upper": float(bb + z * s)} for v, bb, s in zip(ks, b, se)]
        es.append({"bin": -1, "from": month_label(T0 - BIN), "to": month_label(T0 - 1), "coef": 0.0, "se": 0.0, "lower": 0.0, "upper": 0.0})
        es.sort(key=lambda r: r["bin"])

    size = np.array([len(x) for x in districts])
    summary = {
        "n_exposed": int(n_t), "n_controls": int(n_c), "n_persons_in_file": int(P["seen"].sum()), "n_excluded": int(P["seen"].sum() - len(ix)),
        "pre_exposed": float(PRE[i1].mean()), "post_exposed": float(POST[i1].mean()), "pre_controls": float(PRE[i0].mean()), "post_controls": float(POST[i0].mean()),
        "did_unadjusted": float(DY[i1].mean() - DY[i0].mean()), "estimate": float(att),
        "ci_lower": None if ci_lo is None else float(ci_lo), "ci_upper": None if ci_hi is None else float(ci_hi),
        "p_value": float(p_equal_tail(plac, att)) if have else None, "placebo_sd": float(plac.std(ddof=1)) if len(plac) > 1 else None,
        "relative": float(att / PRE[i1].mean()) if PRE[i1].mean() else None,
        "n_districts": int(len(districts)), "n_placebo": int(len(plac)),
        "district_size_min": int(size.min()) if len(size) else None, "district_size_median": float(np.median(size)) if len(size) else None, "district_size_max": int(size.max()) if len(size) else None,
        "pretrend_p": pre_p, "n_cells": int(K),
    }
    return {"summary": summary, "event_study": es, "balance": bal, "placebo": plac, "alpha": alpha,
            "onset": month_label(T0), "first_month": month_label(t.min()), "last_month": month_label(t.max()),
            "pre_months": int(T0 - t.min()), "post_months": int(t.max() - T0 + 1), "min_periods": int(min_periods), "n_draws": int(n_draws), "seed": int(seed),
            "cols": P["cols"], "notes": list(P["notes"]), "seconds": time.time() - t_start}


# --------------------------------------------------------------------------- #
# Text output
# --------------------------------------------------------------------------- #
def _f(x, d=2):
    return "NA" if x is None or (isinstance(x, float) and math.isnan(x)) else f"{x:,.{d}f}"


def _pct(alpha):
    return f"{(1 - alpha) * 100:g}%"


def summary_text(res, digits=2):
    s, a = res["summary"], res["alpha"]
    f = lambda x: _f(x, digits)
    ci = f"[{f(s['ci_lower'])}, {f(s['ci_upper'])}]" if s["ci_lower"] is not None else "not available"
    L = [
        f"{'':38s}{'Exposed':>16s}{'Controls':>16s}",
        f"{'Persons in the cohort':38s}{s['n_exposed']:>16,d}{s['n_controls']:>16,d}",
        f"{'Pre-period mean':38s}{f(s['pre_exposed']):>16s}{f(s['pre_controls']):>16s}",
        f"{'Post-period mean':38s}{f(s['post_exposed']):>16s}{f(s['post_controls']):>16s}",
        f"{'Change':38s}{f(s['post_exposed'] - s['pre_exposed']):>16s}{f(s['post_controls'] - s['pre_controls']):>16s}",
        "",
        f"{'Unadjusted difference in changes':38s}{f(s['did_unadjusted']):>16s}",
        f"{'Doubly robust DID estimate':38s}{f(s['estimate']):>16s}",
        f"{'Placebo-based ' + _pct(a) + ' CI':38s}{ci:>16s}" if len(ci) <= 16 else f"Placebo-based {_pct(a)} CI: {ci}",
        f"{'Two-sided placebo p':38s}{_f(s['p_value'], 3):>16s}",
        f"{'Estimate / exposed pre-period mean':38s}{(_f(100 * s['relative'], 1) + '%') if s['relative'] is not None else 'NA':>16s}",
        f"{'Pseudo-districts (placebo draws)':38s}{str(s['n_districts']) + ' (' + format(s['n_placebo'], ',d') + ')':>16s}",
        f"{'Event-study pre-trend p':38s}{_f(s['pretrend_p'], 3):>16s}",
    ]
    return "\n".join(L)


def report_text(res, digits=2):
    s, a, c = res["summary"], res["alpha"], res["cols"]
    f = lambda x: _f(x, digits)
    P = []
    P.append(
        f"The cohort holds {s['n_exposed']:,d} exposed and {s['n_controls']:,d} control persons with at least {res['min_periods']} months\n"
        f"on each side of the policy onset ({res['onset']}); {s['n_excluded']:,d} of the {s['n_persons_in_file']:,d} persons in the file did not meet this criterion.\n"
        f"The pre-period is {res['first_month']} to the month before onset ({res['pre_months']} months) and the post-period runs to {res['last_month']} ({res['post_months']} months).")
    P.append(
        f"Between the two periods, the monthly mean of '{c['y']}' changed from {f(s['pre_exposed'])} to {f(s['post_exposed'])} in the exposed group\n"
        f"and from {f(s['pre_controls'])} to {f(s['post_controls'])} among the controls. The unadjusted difference in these changes is {f(s['did_unadjusted'])}.")
    adj = ("adjusted for " + ", ".join(c["covs"])) if c["covs"] else "without covariates"
    rel = f" This corresponds to {_f(100 * s['relative'], 1)}% of the exposed group's pre-period mean." if s["relative"] is not None else ""
    if s["ci_lower"] is None:
        P.append(
            f"The doubly robust difference-in-differences estimate, {adj}, is {f(s['estimate'])}.{rel}\n"
            "No interval or p-value is reported: no control area holds as many cohort members as the exposed group\n"
            "(or no area column was selected), so no placebo group of the same size can be drawn.")
    else:
        P.append(
            f"The doubly robust difference-in-differences estimate, {adj}, is {f(s['estimate'])}\n"
            f"(placebo-based {_pct(a)} CI [{f(s['ci_lower'])}, {f(s['ci_upper'])}]; two-sided placebo p = {_f(s['p_value'], 3)}).{rel}")
        unit = "the sub-areas" if c["block"] else "each control area as a whole"
        P.append(
            f"The interval and the p-value come from {s['n_placebo']:,d} placebo estimates: {unit} of the control areas were bundled into\n"
            f"{s['n_districts']} pseudo-districts of {s['district_size_min']:,d} to {s['district_size_max']:,d} persons, and {res['n_draws']} groups of {s['n_exposed']:,d} persons were drawn from each\n"
            "and treated as if they were the exposed group. They describe how large an estimate arises among groups of the\n"
            "same size without the policy; they assume that the policy shifts the estimate without changing its spread.")
        if s["ci_lower"] > 0 or s["ci_upper"] < 0:
            P.append("The interval excludes zero: a difference of this size was rare among same-sized groups drawn from the control areas.")
        else:
            P.append("The interval includes zero: differences of this size arise among same-sized groups drawn from the control\nareas, so the estimate is compatible with no difference.")
        if s["n_districts"] < 20:
            P.append(f"Only {s['n_districts']} pseudo-districts are available; with so few placebo units the interval is itself imprecise.")
    if s["pretrend_p"] is not None:
        P.append(
            f"Event study (six-month bins, reference: the six months before onset): the joint test that all pre-period\n"
            f"coefficients equal zero gives p = {_f(s['pretrend_p'], 3)}. " +
            ("The pre-period trajectories differ between the groups, which casts doubt on\nthe parallel-trends assumption; the estimate should not be read as an effect dated to the onset."
             if s["pretrend_p"] < 0.05 else
             "Failing to reject this test does not establish parallel trends;\ninspect the pre-period coefficients in the figure."))
    P.append(
        "A difference-in-differences estimate is causal only under the design assumptions: the control group stands in for\n"
        "the change the exposed group would have experienced without the policy, the groups are comparable given the\n"
        "covariates, and nothing else happened only in the exposed area at the same time. With a single exposed area the\n"
        "last point cannot be ruled out by any computation.")
    if res["notes"]:
        P.append("Data notes: " + "; ".join(res["notes"]) + ".")
    return "\n\n".join(P)


# --------------------------------------------------------------------------- #
# JSON packaging for the browser
# --------------------------------------------------------------------------- #
def estimates_csv(res):
    rows = [("summary", k, "", v) for k, v in res["summary"].items()]
    for r in res["event_study"]:
        for k in ("coef", "se", "lower", "upper"):
            rows.append(("event_study", f"bin {r['bin']} ({r['from']} to {r['to']})", k, r[k]))
    for r in res["balance"]:
        for k in ("mean_exposed", "mean_controls", "mean_controls_weighted", "smd_unweighted", "smd_weighted"):
            rows.append(("balance", r["variable"], k, r[k]))
    for i, v in enumerate(res["placebo"]):
        rows.append(("placebo", f"draw {i + 1}", "estimate", float(v)))
    return pd.DataFrame(rows, columns=["section", "item", "statistic", "value"]).to_csv(index=False)


def _clean(v):
    """Recursively convert to JSON-safe values (NaN / inf -> None; numpy scalars -> Python scalars)."""
    if isinstance(v, dict):
        return {k: _clean(x) for k, x in v.items()}
    if isinstance(v, (list, tuple)):
        return [_clean(x) for x in v]
    if isinstance(v, (np.floating, float)):
        return None if (math.isnan(v) or math.isinf(v)) else float(v)
    if isinstance(v, (np.integer,)):
        return int(v)
    if isinstance(v, np.bool_):
        return bool(v)
    return v


def result_to_json(res):
    plac = res["placebo"]
    hist = None
    if len(plac):
        counts, edges = np.histogram(plac, bins=40)
        hist = {"counts": counts.tolist(), "edges": edges.tolist()}
    out = {k: res[k] for k in ("summary", "event_study", "balance", "alpha", "onset", "first_month", "last_month", "pre_months", "post_months",
                               "min_periods", "n_draws", "seed", "cols", "notes", "seconds")}
    out.update(hist=hist, summary_text=summary_text(res), report_text=report_text(res), estimates_csv=estimates_csv(res))
    return _clean(out)


# --------------------------------------------------------------------------- #
# Static figure (matplotlib)
# --------------------------------------------------------------------------- #
def make_figure(res, fmt="pdf", dpi=200, figsize=(11, 4.4)):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    s, es, plac = res["summary"], res["event_study"], res["placebo"]
    mark, band, grey = "#1F4E79", "#7BA7CC", "#BDBDBD"
    fig, axes = plt.subplots(1, 2, figsize=figsize)
    ax = axes[0]
    if es:
        x = np.array([r["bin"] * BIN + BIN / 2 for r in es])
        b = np.array([r["coef"] for r in es])
        ax.errorbar(x, b, yerr=[b - np.array([r["lower"] for r in es]), np.array([r["upper"] for r in es]) - b], fmt="o-", color=mark, ecolor=band, capsize=3, lw=1, ms=4)
        ax.axhline(0, color="#888888", lw=0.8)
        ax.axvline(0, color="#222222", lw=0.9, ls="--")
        if s["pretrend_p"] is not None:
            ax.text(0.03, 0.04, f"Pre-trend p = {s['pretrend_p']:.2f}", transform=ax.transAxes, color="#666666")
    else:
        ax.text(0.5, 0.5, "Event study not available\n(fewer than two complete six-month bins before onset)", ha="center", va="center", transform=ax.transAxes, color="#666666")
    ax.set_title("(a)  Event study", loc="left", fontweight="bold")
    ax.set_xlabel(f"Months from policy onset ({res['onset']})")
    ax.set_ylabel("Exposed minus weighted controls")
    ax = axes[1]
    if len(plac):
        ax.hist(plac, bins=40, color=grey, edgecolor="white", lw=0.4)
        ax.axvline(s["estimate"], color=mark, lw=2)
        ax.text(0.97, 0.95, f"Estimate {s['estimate']:,.2f}\np = {s['p_value']:.3f}\n{s['n_districts']} pseudo-districts\n{s['n_placebo']:,d} placebo draws",
                transform=ax.transAxes, ha="right", va="top", color=mark)
    else:
        ax.text(0.5, 0.5, "Placebo distribution not available", ha="center", va="center", transform=ax.transAxes, color="#666666")
    ax.set_title("(b)  Estimate against the placebo distribution", loc="left", fontweight="bold")
    ax.set_xlabel("Placebo estimate")
    ax.set_ylabel("Placebo draws")
    for ax in axes:
        ax.spines[["top", "right"]].set_visible(False)
        ax.grid(axis="y", color="#E6E6E6", lw=0.6)
        ax.set_axisbelow(True)
    fig.tight_layout()
    buf = io.BytesIO()
    fig.savefig(buf, format=fmt, bbox_inches="tight", dpi=dpi)
    plt.close(fig)
    return buf.getvalue()
