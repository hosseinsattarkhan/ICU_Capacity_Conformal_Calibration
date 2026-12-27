"""Separable allocation (no transfers) on United States ICU occupancy, 7 days ahead.

Demand is occupancy at t+7, capacity in place is occupancy at t, and the shared pool covers growth.
Output: ../results/separable_hhs.csv
"""
import numpy as np, pandas as pd
from allocation import (P, family, loss_curve, proportional_curve, quantiles, drift,
                        required_pool, crc_index)

HOR, WIN, NCAL, ALPHA = 7, 90, 90, 0.01
CAP = 0.2                                    # CRC is applied to the loss min(unmet, CAP)
S_GRID = np.arange(0, 12001, 10.0)
C_GRID = [0.1, 0.25, 0.5, 1, 2, 4]

from hhs_data import Y, F, Sg, Z, T, R, dates, wide

first = 14 + HOR + WIN                       # first day with a full residual window
days = list(range(first, T - HOR))
curves = {}
for t in days:
    res = Z[t - HOR - WIN + 1:t - HOR + 1]   # outcomes known by day t
    Q, w = quantiles(res), drift(res)
    f, s, e, d = F[t], Sg[t], Y[t], Y[t + HOR]
    rules = {"common quantile": family(np.tile(quantiles(res.reshape(-1, 1)), (R, 1))),
             "regional SAA": family(Q)}
    pooled = np.tile(quantiles(res.reshape(-1, 1)), (R, 1))
    for c in C_GRID:
        rules[f"DRO pooled+regional|{c}"] = family(pooled, rho=c * w)
        rules[f"buffer pooled+regional|{c}"] = family(pooled, add=c * w)
        rules[f"DRO uniform|{c}"] = family(Q, rho=c * 0.3)
        rules[f"DRO regional|{c}"] = family(Q, rho=c * w)
        rules[f"buffer regional|{c}"] = family(Q, add=c * w)
    for k, u in rules.items():
        curves.setdefault(k, []).append(loss_curve(u, f, s, e, d, S_GRID))
    curves.setdefault("proportional", []).append(proportional_curve(e, d, S_GRID, e))
curves = {k: np.array(v) for k, v in curves.items()}

day_date = dates[days]
val = (day_date >= "2021-05-01") & (day_date <= "2021-10-24")
test = day_date >= "2021-11-01"
chosen = {k: k for k in ("proportional", "common quantile", "regional SAA")}
for fam in ("DRO uniform", "DRO regional", "buffer regional", "DRO pooled+regional", "buffer pooled+regional"):
    chosen[fam] = f"{fam}|" + str(min(C_GRID, key=lambda c: required_pool(curves[f"{fam}|{c}"][val], S_GRID, ALPHA)))
print("chosen on validation:", chosen)

def crc_run(L, adaptive, gamma=0.05):
    """Rolling CRC over the test days; the adaptive version moves the working level with past losses."""
    a, got, beds, hist = ALPHA, [], [], {}
    for i in np.flatnonzero(test):
        if adaptive and (i - HOR) in hist:
            a = float(np.clip(a + gamma * (ALPHA - hist[i - HOR]), CAP / (NCAL + 1), 5 * ALPHA))
        j = crc_index(L[i - HOR - NCAL + 1:i - HOR + 1], a, CAP)
        hist[i] = L[i, j]; got.append(L[i, j]); beds.append(S_GRID[j])
    return 100 * np.mean(got), np.mean(beds)

rng = np.random.default_rng(7)
n_test, BL = int(test.sum()), 14
boot = [np.concatenate([np.arange(s, s + BL) for s in rng.integers(0, n_test - BL, n_test // BL + 1)])[:n_test]
        for _ in range(500)]
base_boot = np.array([required_pool(curves["common quantile"][test][b], S_GRID, ALPHA) for b in boot])
rows = []
for name, key in chosen.items():
    L = curves[key]
    need = required_pool(L[test], S_GRID, ALPHA)
    nb = np.array([required_pool(L[test][b], S_GRID, ALPHA) for b in boot])
    lo, hi = np.nanquantile(nb - base_boot, [0.025, 0.975])
    u1, b1 = crc_run(L, False); u2, b2 = crc_run(L, True)
    rows.append((key, round(need), round(lo), round(hi), round(u1, 3), round(b1), round(u2, 3), round(b2)))
table = pd.DataFrame(rows, columns=["rule", "beds_needed", "ci_lo_beds_vs_common", "ci_hi_beds_vs_common",
                                    "crc_unmet_pct", "crc_beds", "adaptive_unmet_pct", "adaptive_beds"])
table.to_csv("../results/separable_hhs.csv", index=False)
print("largest daily unmet fraction with no pool:", round(float(curves["regional SAA"][:, 0].max()), 3))
print(f"test days: {n_test}; target unmet {100*ALPHA}%; unmet with no pool: {100*curves['regional SAA'][test][:,0].mean():.2f}%")
print(table.to_string(index=False))
