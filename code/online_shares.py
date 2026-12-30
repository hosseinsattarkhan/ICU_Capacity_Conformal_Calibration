"""Online learning of regional shares of the pool from past unmet demand (United States ICU data).

The loss is convex in the allocation; the step size is chosen on validation days.
"""
import numpy as np, pandas as pd
from allocation import required_pool, crc_index
from hhs_data import Y, R, dates, wide, HOR, WIN
from network import HHS, unmet

TAU, ALPHA, NCAL, CAP, S_REF = 0.005, 0.005, 90, 0.2, 1000.0
S_GRID = np.arange(0, 8001, 10.0)
states = list(wide.columns)
G = [np.array([states.index(s) for s in g if s in states]) for g in HHS]
DAYS = np.array([t for t in range(14 + HOR + WIN, len(dates) - HOR) if dates[t] >= pd.Timestamp("2021-05-01")])
day_date = dates[DAYS]
val = (day_date >= "2021-05-01") & (day_date <= "2021-10-24")
test = day_date >= "2021-11-01"
rng = np.random.default_rng(7)

def softmax(a):
    a = np.exp(a - a.max()); return a / a.sum()

def grad(t, w):
    x = Y[t + HOR] - Y[t] - S_REF * w
    g = np.zeros(R)
    for idx in G:
        xh, kap = x[idx], TAU * Y[t, idx].sum()
        a, b = np.maximum(xh, 0).sum() - kap, xh.sum()
        if max(a, b) > 0:
            g[idx] = -(xh > 0).astype(float) if a >= b else -1.0
    return g

def run(eta):
    theta, W = np.zeros(R), []
    for t in range(14, len(dates) - HOR):
        s = t - HOR                                      # newest outcome known on day t
        if s >= 14:
            w = softmax(np.log(Y[s]) + theta)
            g = grad(s, w)
            theta -= eta * (g - w @ g)
            theta *= 0.99                                # mild forgetting
        W.append(softmax(np.log(Y[t]) + theta))
    W = dict(zip(range(14, len(dates) - HOR), W))
    return np.array([unmet(Y[t] + S_GRID[:, None] * W[t], Y[t + HOR], TAU * np.array([Y[t, i].sum() for i in G]), G)
                     for t in DAYS])

etas = [0.0, 0.01, 0.03, 0.1, 0.3]
L = {e: run(e) for e in etas}
best = min(etas, key=lambda e: required_pool(L[e][val], S_GRID, ALPHA))
n_test, BL = int(test.sum()), 14
boot = [np.concatenate([np.arange(s, s + BL) for s in rng.integers(0, n_test - BL, n_test // BL + 1)])[:n_test]
        for _ in range(300)]
rows = []
for name, e in (("proportional", 0.0), ("online shares", best)):
    got, beds = [], []
    for i in np.flatnonzero(test):
        j = crc_index(L[e][i - HOR - NCAL + 1:i - HOR + 1], ALPHA, CAP)
        got.append(L[e][i, j]); beds.append(S_GRID[j])
    diff = [required_pool(L[e][test][b], S_GRID, ALPHA) - required_pool(L[0.0][test][b], S_GRID, ALPHA) for b in boot]
    lo, hi = np.nanquantile(diff, [.025, .975])
    rows.append((name, e, round(required_pool(L[e][test], S_GRID, ALPHA)), round(lo), round(hi),
                 round(100 * np.mean(got), 3), round(np.mean(beds))))
table = pd.DataFrame(rows, columns=["rule", "eta", "beds_needed", "ci_lo", "ci_hi", "crc_unmet_pct", "crc_beds"])
table.to_csv("../results/online_shares.csv", index=False)
print("validation beds by eta:", {e: round(required_pool(L[e][val], S_GRID, ALPHA)) for e in etas})
print(table.to_string(index=False))
