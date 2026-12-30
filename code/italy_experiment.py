"""Table 'Italy': daily COVID-19 ICU patients in 21 regions (Protezione Civile, CC BY 4.0).

Transfers are capped at 0.5% of occupancy within five macro-areas; the target is half of the unmet fraction
without a pool on the validation period.

Usage: python italy_experiment.py run   (repeat until "complete")  |  python italy_experiment.py report
"""
import os, sys, time
import numpy as np, pandas as pd
from allocation import TAIL, required_pool, crc_index, validation_selected
from network import B, H, solve, unmet

HOR, WIN, NCAL, CAP, TAU, OFFSET = 7, 90, 90, 0.5, 0.005, 5.0
LEVELS = np.array([.2, .35, .5, .6, .7, .8, .85, .9, .93, .96, .98, .995])
S_GRID = np.arange(0, 4000.1, 2.0)
TUNE = [0.1, 0.25, 0.5, 1.0]
AREAS = [["Piemonte", "Valle d'Aosta", "Lombardia", "Liguria"],
         ["P.A. Bolzano", "P.A. Trento", "Veneto", "Friuli Venezia Giulia", "Emilia-Romagna"],
         ["Toscana", "Umbria", "Marche", "Lazio"],
         ["Abruzzo", "Molise", "Campania", "Puglia", "Basilicata", "Calabria"],
         ["Sicilia", "Sardegna"]]

df = pd.read_csv("../data/italy_icu_regions.csv", parse_dates=["date"])
wide = df.pivot(index="date", columns="region", values="icu_patients").loc["2020-09-01":"2022-07-28"]
dates, Y, names = wide.index, wide.to_numpy(float), list(wide.columns)
T, R = Y.shape
GROUPS = [np.array([names.index(n) for n in a]) for a in AREAS]
assert sorted(np.concatenate(GROUPS).tolist()) == list(range(R))

diff1 = np.zeros((T, R)); diff1[1:] = (Y[1:] - Y[:-1]) / (Y[:-1] + OFFSET)
def features(t):
    nat = (Y[t].sum() - Y[t - 7].sum()) / Y[t - 7].sum()
    return np.c_[np.ones(R), (Y[t] - Y[t - 7]) / (Y[t - 7] + OFFSET), (Y[t] - Y[t - 14]) / (Y[t - 14] + OFFSET),
                 np.full(R, nat)]
vol = lambda t: np.abs(diff1[t - 13:t + 1]).mean(0)
target = lambda t: (Y[t + HOR] - Y[t]) / (Y[t] + OFFSET)

train = [t for t in range(14, T - HOR) if dates[t + HOR] <= pd.Timestamp("2021-01-31")]
X, g = np.vstack([features(t) for t in train]), np.concatenate([target(t) for t in train])
beta = np.linalg.lstsq(X, g, rcond=None)[0]
V = np.concatenate([vol(t) for t in train])
sig = np.linalg.lstsq(np.c_[np.ones(len(V)), V], np.abs(g - X @ beta), rcond=None)[0]
F, Sg, Z = (np.full((T, R), np.nan) for _ in range(3))
for t in range(14, T):
    F[t] = Y[t] + (Y[t] + OFFSET) * (features(t) @ beta)
    Sg[t] = (Y[t] + OFFSET) * np.maximum(sig[0] + sig[1] * vol(t), 0.01)
    if t + HOR < T:
        Z[t] = (Y[t + HOR] - F[t]) / Sg[t]

DAYS = np.array([t for t in range(14 + HOR + WIN, T - HOR) if dates[t] >= pd.Timestamp("2021-05-01")])
kap = lambda t: np.array([TAU * Y[t, a].sum() for a in GROUPS])
window = lambda t: Z[t - HOR - WIN + 1:t - HOR + 1]
pool_marginals = lambda res: np.quantile(res, (res.argsort(0).argsort(0) + 0.5) / len(res))

def network_path(t, pooled, rho, buf):
    f, s, e, kp = F[t], Sg[t], Y[t], kap(t)
    xi = (pool_marginals(window(t)) if pooled else window(t)) + buf
    Q = np.quantile(xi, LEVELS, axis=0)
    nu = LEVELS * (B + H) - B
    kk = (B - H) / (2 * np.sqrt(B * H - nu * (B - H)))
    y = np.empty((len(LEVELS), R))
    for h, a in enumerate(GROUPS):
        x = np.ascontiguousarray(xi[:, a])
        for l, p in enumerate(LEVELS):
            start = np.maximum(f[a] + s[a] * (Q[l, a] + rho * kk[l]), e[a])
            y[l, a] = solve(start, e[a], f[a], s[a], x, rho, B - p * (B + H), kp[h], 250)
    return y

SPECS = {}
for pooled, tag in ((False, "regional"), (True, "pooled")):
    SPECS[f"SAA {tag}"] = (pooled, 0.0, 0.0)
    for c in TUNE:
        SPECS[f"DRO {tag}|{c}"] = (pooled, c, 0.0)
        SPECS[f"SAA+buffer {tag}|{c}"] = (pooled, 0.0, c)
file = lambda k: f"../cache/ita_{list(SPECS).index(k)}.npy"

if sys.argv[1] == "run":
    os.makedirs("../cache", exist_ok=True)
    start = time.time()
    for k, spec in SPECS.items():
        if os.path.exists(file(k)):
            continue
        if time.time() - start > 220:
            sys.exit(f"stopped before {k}; run again")
        np.save(file(k), np.stack([network_path(t, *spec) for t in DAYS]))
    print("complete")
    sys.exit()

def curve(y, t):
    e = Y[t]
    y = np.maximum.accumulate(np.maximum(y, e), axis=0)
    y = np.vstack([e, y, y[-1] + TAIL[:, None] * Sg[t]])
    total = (y - e).sum(1)
    grid = np.stack([np.interp(S_GRID, total, y[:, j]) for j in range(R)], 1)
    return unmet(grid, Y[t + HOR], kap(t), GROUPS)

day = dates[DAYS]
val = (day >= "2021-05-01") & (day <= "2021-10-24")
test = day >= "2021-11-01"
curves = {k: np.array([curve(y, t) for y, t in zip(np.load(file(k)), DAYS)]) for k in SPECS}
curves["proportional"] = np.array([unmet(Y[t] + S_GRID[:, None] * Y[t] / Y[t].sum(), Y[t + HOR], kap(t), GROUPS) for t in DAYS])
curves["common quantile"] = np.array([curve(F[t] + Sg[t] * np.quantile(window(t), LEVELS)[:, None], t) for t in DAYS])
ALPHA = 0.5 * curves["proportional"][val, 0].mean()

chosen = {k: k for k in ("proportional", "common quantile", "SAA regional", "SAA pooled")}
for fam in ("DRO regional", "DRO pooled", "SAA+buffer regional", "SAA+buffer pooled"):
    base = "SAA " + fam.split()[-1]
    cands = [f"{fam}|{c}" for c in TUNE] + ([base] if "buffer" in fam else [])
    chosen[fam] = min(cands, key=lambda k: required_pool(curves[k][val], S_GRID, ALPHA))

need = {n: required_pool(curves[k][test], S_GRID, ALPHA) for n, k in chosen.items()}
ref = min((n for n in need if not n.startswith("DRO")), key=need.get)
rng = np.random.default_rng(7)
n_test, BL = int(test.sum()), 14
boot = [np.concatenate([np.arange(s, s + BL) for s in rng.integers(0, n_test - BL, n_test // BL + 1)])[:n_test]
        for _ in range(300)]
ref_boot = np.array([required_pool(curves[chosen[ref]][test][b], S_GRID, ALPHA) for b in boot])
rows = []
for n, k in chosen.items():
    L = curves[k]
    d = np.array([required_pool(L[test][b], S_GRID, ALPHA) for b in boot]) - ref_boot
    got, beds = [], []
    for i in np.flatnonzero(test):
        j = crc_index(L[i - HOR - NCAL + 1:i - HOR + 1], ALPHA, CAP)
        got.append(L[i, j]); beds.append(S_GRID[j])
    rows.append((n, k, need[n], 100 * (need[n] / need[ref] - 1), np.nanquantile(d, .025), np.nanquantile(d, .975),
                 100 * np.mean(got), np.mean(beds)))
t = pd.DataFrame(rows, columns=["rule", "setting", "beds_needed", "pct_vs_best_nonDRO", "ci_lo_beds", "ci_hi_beds",
                                "crc_unmet_pct", "crc_beds"]).sort_values("beds_needed").round(2)
t.to_csv("../results/italy.csv", index=False)
pre = pd.DataFrame([validation_selected(curves, chosen, val, test, S_GRID, ALPHA)])
pre.to_csv("../results/validation_selected_italy.csv", index=False)
print(pre.to_string(index=False))
print(f"target unmet {100*ALPHA:.2f}%; reference {ref}; test days {n_test}; "
      f"max daily unmet with no pool {curves['proportional'][:, 0].max():.3f}")
print(t.to_string(index=False))

# Adaptive CRC, same update and step size (gamma = 0.05) as in separable_experiment.py
rows = []
for n, k in chosen.items():
    L, a, got, beds, hist = curves[k], ALPHA, [], [], {}
    for i in np.flatnonzero(test):
        if (i - HOR) in hist:
            a = float(np.clip(a + 0.05 * (ALPHA - hist[i - HOR]), CAP / (NCAL + 1), 5 * ALPHA))
        j = crc_index(L[i - HOR - NCAL + 1:i - HOR + 1], a, CAP)
        hist[i] = L[i, j]; got.append(L[i, j]); beds.append(S_GRID[j])
    rows.append((n, round(100 * np.mean(got), 2), round(np.mean(beds), 1)))
ad = pd.DataFrame(rows, columns=["rule", "adaptive_unmet_pct", "adaptive_beds"])
ad.to_csv("../results/italy_adaptive.csv", index=False)
print(ad.to_string(index=False))
