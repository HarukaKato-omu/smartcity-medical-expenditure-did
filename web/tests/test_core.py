"""Smoke test: run the core on the generated demo panel and check it against a row-wise computation.
    python web/tests/test_core.py   (from the repository root)
"""
import pathlib, sys, warnings
import numpy as np
import pandas as pd
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1]))  # web/
warnings.simplefilter("ignore")
import did_core

df = did_core.make_demo()
C = did_core.DEMO_COLUMNS
P = did_core.prepare(df, C["id"], C["time"], C["y"], C["group"], C["covs"], C["area"], C["block"])
res = did_core.run_did(P, did_core.DEMO_ONSET, 12)
print(did_core.summary_text(res))
s = res["summary"]
assert s["ci_upper"] < 0, "the demo has a built-in decrease after onset"

# Independent check of the point estimate: the same doubly robust DID computed row by row
# (logistic regression by Newton's method and least squares on person-level dummies) instead of on cells.
d = df.assign(t=did_core.month_index(df["month"]).astype(int))
d["post"] = d["t"] >= int(did_core.month_index(pd.Series([did_core.DEMO_ONSET])).iloc[0])
m = d.pivot_table(index="person_id", columns="post", values="total_expenditure", aggfunc=["mean", "size"])
m = m[(m[("size", False)] >= 12) & (m[("size", True)] >= 12)]
per = d.drop_duplicates("person_id").set_index("person_id").loc[m.index]
dy = (m[("mean", True)] - m[("mean", False)]).to_numpy()
g = per["exposed"].to_numpy().astype(float)
X = np.column_stack([np.ones(len(per))] + [(per[c] == v).to_numpy().astype(float) for c in ("age_cell", "sex") for v in sorted(per[c].unique())[1:]])
b = np.zeros(X.shape[1])
for _ in range(100):
    mu = 1 / (1 + np.exp(-X @ b))
    st = np.linalg.solve(X.T @ (X * (mu * (1 - mu))[:, None]), X.T @ (g - mu))
    b += st
    if np.abs(st).max() < 1e-12:
        break
ps = 1 / (1 + np.exp(-X @ b))
beta = np.linalg.lstsq(X[g == 0], dy[g == 0], rcond=None)[0]
r = dy - X @ beta
w0 = ps * (1 - g) / (1 - ps)
att = r[g == 1].mean() - np.sum(w0 * r) / np.sum(w0)
print(f"\nrow-wise estimate {att:.6f}  vs  core {s['estimate']:.6f}")
assert abs(att - s["estimate"]) < 1e-6 * max(1, abs(att))
assert len(did_core.make_figure(res, "png", 80)) > 1000
print("OK")
