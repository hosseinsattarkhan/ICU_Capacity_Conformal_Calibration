"""Table 'United States': network allocation with capped transfers within HHS regions, target 0.5% unmet demand.

Usage: python network_experiment.py run <rule> [<rule> ...]   (caches allocation paths in ../cache)
       python network_experiment.py report
"""
import os, sys, time
import numpy as np, pandas as pd
from allocation import P, KAPPA, TAIL, quantiles, required_pool, crc_index, validation_selected
from hhs_data import Y, F, Sg, Z, R, dates, wide, HOR, WIN
from network import B, H, HHS, solve, unmet

LEVELS = np.array([.2, .35, .5, .6, .7, .8, .85, .9, .93, .96, .98, .995])
S_GRID = np.arange(0, 8001, 10.0)
RHOS = [0.1, 0.25, 0.5]
ALPHA, NCAL, CAP = 0.005, 90, 0.2    # 1% is met with almost no pool once transfers exist
states = list(wide.columns)
GROUPS = [np.array([states.index(s) for s in g if s in states]) for g in HHS]
assert sorted(np.concatenate(GROUPS).tolist()) == list(range(R))
DAYS = np.array([t for t in range(14 + HOR + WIN, len(dates) - HOR) if dates[t] >= pd.Timestamp("2021-05-01")])

args = sys.argv[1:]
TAU = float(args[args.index("--tau") + 1]) if "--tau" in args else 0.005
if "--tau" in args:
    args = args[:args.index("--tau")]

def kappa_of(t):
    return np.array([TAU * Y[t, g].sum() for g in GROUPS])

def samples(t, pooled):
    res = Z[t - HOR - WIN + 1:t - HOR + 1]
    if not pooled:
        return res
    ranks = (res.argsort(0).argsort(0) + 0.5) / len(res)          # regional dependence, pooled marginals
    return np.quantile(res, ranks)

def path(rule, t):
    """Nested capacity path (levels, R) for one day, before the tail extension."""
    kind, _, rho = rule.partition(":")
    rho = float(rho or 0)
    f, s, e, xi, kap = F[t], Sg[t], Y[t], samples(t, kind.endswith("pooled")), kappa_of(t)
    if kind.startswith("buf"):                      # network SAA plus a constant standardised buffer
        xi, rho = xi + rho, 0.0
    Q = np.quantile(xi, LEVELS, axis=0)                           # (levels, R)
    nu = LEVELS * (B + H) - B
    k = (B - H) / (2 * np.sqrt(B * H - nu * (B - H)))
    start = np.maximum(f + s * (Q + rho * k[:, None]), e)
    if kind.startswith("sep"):
        return start
    y = np.empty_like(start)
    for h, g in enumerate(GROUPS):
        x = np.ascontiguousarray(xi[:, g])
        for l, p in enumerate(LEVELS):
            y[l, g] = solve(np.ascontiguousarray(start[l, g]), e[g], f[g], s[g], x, rho,
                            B - p * (B + H), kap[h], 300)
    return y

def cache(rule):
    return f"../cache/{rule.replace(':', '_')}_tau{TAU}.npy"

def curve(y, t):
    """Loss against pool size along a nested path."""
    e, s, d = Y[t], Sg[t], Y[t + HOR]
    y = np.maximum.accumulate(np.maximum(y, e), axis=0)
    y = np.vstack([e, y, y[-1] + TAIL[:, None] * s])
    pool = (y - e).sum(1)
    grid = np.stack([np.interp(S_GRID, pool, y[:, j]) for j in range(R)], 1)
    return unmet(grid, d, kappa_of(t), GROUPS)

if args[0] == "run":
    os.makedirs("../cache", exist_ok=True)
    for rule in args[1:]:
        t0 = time.time()
        np.save(cache(rule), np.stack([path(rule, t) for t in DAYS]))
        print(f"{rule} tau={TAU}: {time.time() - t0:.0f} s", flush=True)
    sys.exit()

# ------------------------------------------------------------------------------------- report
day_date = dates[DAYS]
val = (day_date >= "2021-05-01") & (day_date <= "2021-10-24")
test = day_date >= "2021-11-01"
curves, violations = {}, {}

pooledQ = {t: np.tile(quantiles(Z[t - HOR - WIN + 1:t - HOR + 1].reshape(-1, 1)), (R, 1)) for t in DAYS}
prop, common = [], []
for t in DAYS:
    share = Y[t] / Y[t].sum()
    prop.append(unmet(Y[t] + S_GRID[:, None] * share, Y[t + HOR], kappa_of(t), GROUPS))
    q = np.stack([np.interp(LEVELS, P, pooledQ[t][j]) for j in range(R)], 1)
    common.append(curve(F[t] + Sg[t] * q, t))
curves["proportional"], curves["common quantile"] = np.array(prop), np.array(common)

names = ["sep-regional", "net-regional", "net-pooled"] + [f"{k}:{r}" for k in ("sep-regional", "sep-pooled", "net-regional", "net-pooled", "buf-regional", "buf-pooled") for r in RHOS]
for rule in names:
    if os.path.exists(cache(rule)):
        y = np.load(cache(rule))
        violations[rule] = 100 * np.mean((np.diff(y, axis=0 + 1) < -0.5).any((1, 2)))
        curves[rule] = np.array([curve(y[i], t) for i, t in enumerate(DAYS)])

chosen = {k: k for k in curves if ":" not in k}
for fam in ("sep-regional", "sep-pooled", "net-regional", "net-pooled", "buf-regional", "buf-pooled"):
    c = [f"{fam}:{r}" for r in RHOS if f"{fam}:{r}" in curves]
    if fam.startswith("buf"):
        c += [fam.replace("buf", "net")] if fam.replace("buf", "net") in curves else []
    if c:
        chosen[("SAA+buffer " if fam.startswith("buf") else "DRO ") + fam] = min(c, key=lambda k: required_pool(curves[k][val], S_GRID, ALPHA))

def crc_run(L):
    got, beds = [], []
    for i in np.flatnonzero(test):
        j = crc_index(L[i - HOR - NCAL + 1:i - HOR + 1], ALPHA, CAP)
        got.append(L[i, j]); beds.append(S_GRID[j])
    return 100 * np.mean(got), np.mean(beds)

rng = np.random.default_rng(7)
n_test, BL = int(test.sum()), 14
boot = [np.concatenate([np.arange(s, s + BL) for s in rng.integers(0, n_test - BL, n_test // BL + 1)])[:n_test]
        for _ in range(300)]
need = {n: required_pool(curves[k][test], S_GRID, ALPHA) for n, k in chosen.items()}
ref = min((n for n in need if not n.startswith("DRO")), key=need.get)
ref_boot = np.array([required_pool(curves[chosen[ref]][test][b], S_GRID, ALPHA) for b in boot])
rows = []
for name, key in chosen.items():
    L = curves[key]
    diff = np.array([required_pool(L[test][b], S_GRID, ALPHA) for b in boot]) - ref_boot
    lo, hi = np.nanquantile(diff, [0.025, 0.975])
    unm, beds = crc_run(L)
    rows.append((name, key, round(need[name]), round(100 * (need[name] / need[ref] - 1), 1), round(lo), round(hi),
                 round(required_pool(L[test], S_GRID, ALPHA / 2)), round(unm, 3), round(beds),
                 round(float(violations.get(key, 0)), 1)))
table = pd.DataFrame(rows, columns=["rule", "setting", "beds_needed", "pct_vs_best_nonDRO", "ci_lo_beds", "ci_hi_beds",
                                    "beds_needed_quarter_pct", "crc_unmet_pct", "crc_beds", "pct_days_path_not_nested"])
table = table.sort_values("beds_needed")
table.to_csv(f"../results/network_real_tau{TAU}.csv", index=False)
print(f"tau={TAU}, reference non-DRO rule: {ref}, test days {n_test}")
print(table.to_string(index=False))
pre = pd.DataFrame([validation_selected(curves, chosen, val, test, S_GRID, ALPHA)])
# block-bootstrap interval of the validation-selected difference
a_, b_ = curves[chosen[pre.val_nonDRO[0]]], curves[chosen[pre.val_DRO[0]]]
d_ = [100 * (required_pool(b_[test][i], S_GRID, ALPHA) / required_pool(a_[test][i], S_GRID, ALPHA) - 1) for i in boot]
pre["ci_lo_pct"], pre["ci_hi_pct"] = np.nanquantile([x for x in d_ if np.isfinite(x)], [.025, .975]).round(2)
pre.to_csv("../results/validation_selected_hhs.csv", index=False)
print(pre.to_string(index=False))
